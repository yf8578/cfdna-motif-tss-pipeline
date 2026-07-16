#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

try:
    from .end_motif_utils import (
        canonical_kmers,
        count_end_motifs,
        ReferenceAccessor,
        stream_end_motifs_to_tsv,
        write_frequency_table_from_counts,
    )
    from .tss_coverage import compute_tss_coverage, load_tss_bed, write_tss_outputs
except ImportError:  # Direct execution: python motif_pipeline/end_motif_batch.py
    from end_motif_utils import (
        canonical_kmers,
        count_end_motifs,
        ReferenceAccessor,
        stream_end_motifs_to_tsv,
        write_frequency_table_from_counts,
    )
    from tss_coverage import compute_tss_coverage, load_tss_bed, write_tss_outputs


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Single-end cfDNA/NIPT motif and TSS feature extraction",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    input_group = parser.add_mutually_exclusive_group(required=True)
    input_group.add_argument("--bam-list", help="TSV: group<TAB>sample<TAB>bam_path")
    input_group.add_argument("--bam", help="Single input BAM")
    parser.add_argument("--sample", default=None, help="Sample name for --bam")
    parser.add_argument("--group", default="all", help="Group name for --bam")

    parser.add_argument("--fasta", required=True, help="Reference FASTA")
    parser.add_argument("--outdir", required=True, help="Output directory")
    parser.add_argument("--k", type=int, default=4, help="5-prime motif length")
    parser.add_argument("--min-mapq", type=int, default=20, help="Minimum mapping quality")
    parser.add_argument("--max-nm", type=int, default=2, help="Maximum NM edit distance")
    parser.add_argument(
        "--keep-duplicates", action="store_true", help="Retain duplicate-marked reads"
    )
    parser.add_argument(
        "--keep-noncanonical", action="store_true", help="Retain alt/random contigs"
    )
    truncation_group = parser.add_mutually_exclusive_group()
    truncation_group.add_argument(
        "--ignore-truncation",
        action="store_true",
        help="Allow BAMs without an EOF marker (not recommended for production)",
    )
    truncation_group.add_argument(
        "--strict-bam",
        dest="ignore_truncation",
        action="store_false",
        help=argparse.SUPPRESS,
    )
    parser.set_defaults(ignore_truncation=False)
    parser.add_argument(
        "--reference-backend",
        choices=["auto", "pyfastx", "pysam"],
        default="auto",
        help="Reference sequence access backend",
    )
    parser.add_argument("--workers", default="auto", help="Worker count or auto")
    parser.add_argument(
        "--write-detail", action="store_true", help="Write one row per retained read"
    )
    parser.add_argument(
        "--skip-existing", action="store_true", help="Reuse validated matching outputs"
    )
    parser.add_argument(
        "--sample-limit", type=int, default=None, help="Stop after this many valid motifs"
    )
    parser.add_argument("--merge-out", default=None, help="Optional merged motif/MDS matrix")
    parser.add_argument(
        "--tss-bed",
        default=None,
        help="Optional BED3/BED6 or legacy BED7 TSS reference",
    )
    parser.add_argument(
        "--tss-window", type=int, default=1000, help="Bases upstream/downstream of TSS"
    )
    parser.add_argument(
        "--tss-mid-start", type=int, default=-250, help="TSS center start offset"
    )
    parser.add_argument(
        "--tss-mid-end", type=int, default=250, help="TSS center end offset"
    )
    return parser.parse_args()


def resolve_workers(value: str) -> int:
    if value != "auto":
        workers = int(value)
        if workers < 1:
            raise ValueError("--workers must be >= 1")
        return workers
    cpu_count = os.cpu_count() or 1
    return max(1, min(cpu_count - 2, 8))


def validate_args(args: argparse.Namespace) -> None:
    if not 1 <= args.k <= 8:
        raise ValueError("--k must be between 1 and 8")
    if not 0 <= args.min_mapq <= 255:
        raise ValueError("--min-mapq must be between 0 and 255")
    if args.max_nm is not None and args.max_nm < 0:
        raise ValueError("--max-nm must be >= 0")
    if args.sample_limit is not None and args.sample_limit < 1:
        raise ValueError("--sample-limit must be >= 1")
    if args.tss_bed:
        if args.tss_window < 0:
            raise ValueError("--tss-window must be >= 0")
        if not (
            -args.tss_window
            <= args.tss_mid_start
            <= args.tss_mid_end
            <= args.tss_window
        ):
            raise ValueError(
                "TSS middle region must satisfy "
                "-window <= mid-start <= mid-end <= window"
            )
        load_tss_bed(args.tss_bed)


def load_samples(args: argparse.Namespace) -> list[dict]:
    if args.bam_list:
        samples = []
        with open(args.bam_list, "r", encoding="utf-8") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    raise ValueError(f"Invalid bam-list line: {line.rstrip()}")
                group, sample, bam_path = parts[:3]
                samples.append({"group": group, "sample": sample, "bam_path": bam_path})
        return samples
    bam_path = Path(args.bam)
    sample = args.sample or bam_path.name
    if not args.sample:
        for suffix in (
            ".sorted.rmdup.BQSR.bam",
            ".sorted.rmdup.bam",
            ".sorted.bam",
            ".bam",
        ):
            if sample.endswith(suffix):
                sample = sample[: -len(suffix)]
                break
    return [{"group": args.group, "sample": sample, "bam_path": str(bam_path)}]


def sample_output_paths(outdir: str | Path, group: str, sample: str, k: int) -> tuple[Path, Path]:
    sample_dir = Path(outdir) / group / sample
    return (
        sample_dir / f"{sample}.end_motif.{k}mer.tsv",
        sample_dir / f"{sample}.end_motif.{k}mer.freq.tsv",
    )


def validate_unique_output_paths(tasks: list[dict]) -> None:
    seen: dict[str, tuple[str, str]] = {}
    for task in tasks:
        path = str(Path(task["freq_path"]).resolve())
        current = (task["group"], task["sample"])
        if path in seen:
            raise ValueError(
                f"Duplicate output path {path} for {seen[path]} and {current}; "
                "group/sample pairs must be unique"
            )
        seen[path] = current


def entropy_base_n(freqs: list[float], base: int) -> float:
    log_base = math.log(base)
    value = 0.0
    for freq in freqs:
        if freq > 0:
            value -= freq * (math.log(freq) / log_base)
    return value


def read_freq_table(freq_path: str | Path) -> tuple[list[str], list[int], list[float]]:
    motifs, counts, freqs = [], [], []
    with open(freq_path, "r", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if header != ["motif", "count", "freq"]:
            raise ValueError(f"Unexpected freq header in {freq_path}: {header}")
        for row in reader:
            motifs.append(row[0])
            counts.append(int(row[1]))
            freqs.append(float(row[2]))
    return motifs, counts, freqs


def validate_frequency_table(freq_path: str | Path, k: int) -> bool:
    try:
        motifs, counts, freqs = read_freq_table(freq_path)
        if motifs != canonical_kmers(k) or len(counts) != len(freqs):
            return False
        if any(count < 0 for count in counts):
            return False
        if any(not math.isfinite(freq) or freq < 0 for freq in freqs):
            return False
        total = sum(counts)
        expected_sum = 1.0 if total else 0.0
        if not math.isclose(sum(freqs), expected_sum, rel_tol=1e-9, abs_tol=1e-9):
            return False
        return all(
            math.isclose(freq, count / total, rel_tol=1e-9, abs_tol=1e-12)
            for count, freq in zip(counts, freqs)
        ) if total else all(freq == 0 for freq in freqs)
    except (OSError, StopIteration, ValueError, IndexError):
        return False


def _file_identity(path: str | Path) -> dict:
    path = Path(path).resolve()
    stat = path.stat()
    return {"path": str(path), "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}


def task_signature(task: dict) -> dict:
    signature = {
        "schema_version": 1,
        "bam": _file_identity(task["bam_path"]),
        "fasta": _file_identity(task["fasta"]),
        "k": task["k"],
        "min_mapq": task["min_mapq"],
        "max_nm": task["max_nm"],
        "keep_duplicates": task["keep_duplicates"],
        "canonical_only": task["canonical_only"],
        "ignore_truncation": task["ignore_truncation"],
        "sample_limit": task["sample_limit"],
    }
    if task.get("tss_bed"):
        signature["tss"] = {
            "bed": _file_identity(task["tss_bed"]),
            "window": task["tss_window"],
            "mid_start": task["tss_mid_start"],
            "mid_end": task["tss_mid_end"],
        }
    return signature


def metadata_matches(task: dict, metadata_path: str | Path) -> bool:
    try:
        with Path(metadata_path).open("r", encoding="utf-8") as handle:
            return json.load(handle) == task_signature(task)
    except (OSError, ValueError, TypeError):
        return False


def write_task_metadata(task: dict, metadata_path: str | Path) -> None:
    metadata_path = Path(metadata_path)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = metadata_path.with_name(f".{metadata_path.name}.{os.getpid()}.tmp")
    try:
        with tmp_path.open("w", encoding="utf-8") as handle:
            json.dump(task_signature(task), handle, ensure_ascii=False, indent=2, sort_keys=True)
            handle.write("\n")
        tmp_path.replace(metadata_path)
    finally:
        tmp_path.unlink(missing_ok=True)


def read_metric_table(path: str | Path) -> dict[str, str]:
    metrics: dict[str, str] = {}
    try:
        with Path(path).open("r", newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle, delimiter="\t")
            if next(reader, None) != ["metric", "value"]:
                return metrics
            for row in reader:
                if len(row) >= 2:
                    metrics[row[0]] = row[1]
    except OSError:
        pass
    return metrics


def write_summary_files(summary_rows: list[dict], outdir: str | Path) -> tuple[Path, Path]:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary_path = outdir / "run_summary.tsv"
    manifest_path = outdir / "freq_manifest.tsv"

    summary_header = [
        "group",
        "sample",
        "status",
        "bam_path",
        "freq_path",
        "detail_path",
        "total_reads_seen",
        "motif_records",
        "reference_backend",
        "tss_profile_path",
        "tss_scores_path",
        "tss_summary_path",
        "valid_tss",
        "skipped_tss",
        "tss_passing_reads",
        "elapsed_sec",
        "error",
    ]
    with summary_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_header, delimiter="\t")
        writer.writeheader()
        for row in summary_rows:
            writer.writerow({key: row.get(key, "") for key in summary_header})

    with manifest_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["group", "sample", "freq_path"])
        for row in summary_rows:
            if row["status"] in {"ok", "skipped"} and row.get("freq_path"):
                writer.writerow([row["group"], row["sample"], row["freq_path"]])

    return summary_path, manifest_path


def write_merged_matrix(summary_rows: list[dict], merge_out: str | Path, k: int) -> None:
    merge_out = Path(merge_out)
    merge_out.parent.mkdir(parents=True, exist_ok=True)
    motif_order = canonical_kmers(k)
    with merge_out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["Group", "Sample", "TotalMotifCount", "MDS"] + motif_order)
        for row in summary_rows:
            if row["status"] not in {"ok", "skipped"}:
                continue
            motifs, counts, freqs = read_freq_table(row["freq_path"])
            if motifs != motif_order:
                raise ValueError(f"Motif order mismatch in {row['freq_path']}")
            writer.writerow(
                [row["group"], row["sample"], sum(counts), entropy_base_n(freqs, len(motif_order))]
                + freqs
            )


def process_one(task: dict) -> dict:
    start = time.time()
    detail_path = Path(task["detail_path"])
    freq_path = Path(task["freq_path"])
    metadata_path = Path(f"{freq_path}.meta.json")
    tss_output_paths = [
        Path(task[key])
        for key in ("tss_profile_path", "tss_scores_path", "tss_summary_path")
        if task.get(key)
    ]

    detail_ready = not task["write_detail"] or (
        detail_path.exists() and detail_path.stat().st_size > 0
    )
    tss_ready = not task.get("tss_bed") or all(
        path.exists() and path.stat().st_size > 0 for path in tss_output_paths
    )
    if (
        task["skip_existing"]
        and detail_ready
        and tss_ready
        and validate_frequency_table(freq_path, task["k"])
        and metadata_matches(task, metadata_path)
    ):
        _, existing_counts, _ = read_freq_table(freq_path)
        tss_metrics = (
            read_metric_table(task["tss_summary_path"]) if task.get("tss_bed") else {}
        )
        return {
            "group": task["group"],
            "sample": task["sample"],
            "status": "skipped",
            "bam_path": task["bam_path"],
            "freq_path": str(freq_path),
            "detail_path": str(detail_path) if task["write_detail"] else "",
            "tss_profile_path": task.get("tss_profile_path", ""),
            "tss_scores_path": task.get("tss_scores_path", ""),
            "tss_summary_path": task.get("tss_summary_path", ""),
            "motif_records": sum(existing_counts),
            "valid_tss": tss_metrics.get("valid_tss", ""),
            "skipped_tss": tss_metrics.get("skipped_tss", ""),
            "tss_passing_reads": tss_metrics.get("passing_reads", ""),
            "elapsed_sec": round(time.time() - start, 2),
            "error": "",
        }

    try:
        if task["write_detail"]:
            stats = stream_end_motifs_to_tsv(
                bam_path=task["bam_path"],
                fasta_path=task["fasta"],
                motif_out_path=detail_path,
                freq_out_path=freq_path,
                k=task["k"],
                min_mapq=task["min_mapq"],
                max_nm=task["max_nm"],
                keep_duplicates=task["keep_duplicates"],
                canonical_only=task["canonical_only"],
                ignore_truncation=task["ignore_truncation"],
                limit=task["sample_limit"],
                reference_backend=task["reference_backend"],
            )
        else:
            motif_order, counts, stats = count_end_motifs(
                bam_path=task["bam_path"],
                fasta_path=task["fasta"],
                k=task["k"],
                min_mapq=task["min_mapq"],
                max_nm=task["max_nm"],
                keep_duplicates=task["keep_duplicates"],
                canonical_only=task["canonical_only"],
                ignore_truncation=task["ignore_truncation"],
                limit=task["sample_limit"],
                reference_backend=task["reference_backend"],
            )
            write_frequency_table_from_counts(motif_order, counts, freq_path)

        if not stats.get("motif_records"):
            raise ValueError(
                "No valid motif records were produced; check filters, chromosome names, "
                "and the BAM/reference pairing"
            )

        tss_stats = {}
        if task.get("tss_bed"):
            tss_result = compute_tss_coverage(
                bam_path=task["bam_path"],
                sites=load_tss_bed(task["tss_bed"]),
                window=task["tss_window"],
                mid_start=task["tss_mid_start"],
                mid_end=task["tss_mid_end"],
                min_mapq=task["min_mapq"],
                max_nm=task["max_nm"],
                keep_duplicates=task["keep_duplicates"],
                ignore_truncation=task["ignore_truncation"],
            )
            write_tss_outputs(
                result=tss_result,
                out_prefix=task["tss_out_prefix"],
                window=task["tss_window"],
                mid_start=task["tss_mid_start"],
                mid_end=task["tss_mid_end"],
                group=task["group"],
                sample=task["sample"],
            )
            tss_stats = {
                "valid_tss": tss_result.valid_tss,
                "skipped_tss": tss_result.skipped_tss,
                "tss_passing_reads": tss_result.passing_reads,
            }

        write_task_metadata(task, metadata_path)

        return {
            "group": task["group"],
            "sample": task["sample"],
            "status": "ok",
            "bam_path": task["bam_path"],
            "freq_path": str(freq_path),
            "detail_path": str(detail_path) if task["write_detail"] else "",
            "total_reads_seen": stats.get("total_reads_seen", ""),
            "motif_records": stats.get("motif_records", ""),
            "reference_backend": stats.get("reference_backend", ""),
            "tss_profile_path": task.get("tss_profile_path", ""),
            "tss_scores_path": task.get("tss_scores_path", ""),
            "tss_summary_path": task.get("tss_summary_path", ""),
            **tss_stats,
            "elapsed_sec": round(time.time() - start, 2),
            "error": "",
        }
    except Exception as exc:
        return {
            "group": task["group"],
            "sample": task["sample"],
            "status": "error",
            "bam_path": task["bam_path"],
            "freq_path": str(freq_path),
            "detail_path": str(detail_path) if task["write_detail"] else "",
            "tss_profile_path": task.get("tss_profile_path", ""),
            "tss_scores_path": task.get("tss_scores_path", ""),
            "tss_summary_path": task.get("tss_summary_path", ""),
            "elapsed_sec": round(time.time() - start, 2),
            "error": str(exc),
        }


def main() -> int:
    args = parse_args()
    validate_args(args)
    # Build/verify the reference index once before worker processes open it.
    reference = ReferenceAccessor(args.fasta, backend=args.reference_backend)
    reference.close()
    samples = load_samples(args)
    if not samples:
        raise SystemExit("No BAM samples found")

    workers = resolve_workers(args.workers)
    tasks = []
    for sample in samples:
        detail_path, freq_path = sample_output_paths(args.outdir, sample["group"], sample["sample"], args.k)
        tss_out_prefix = freq_path.parent / sample["sample"]
        tasks.append(
            {
                "group": sample["group"],
                "sample": sample["sample"],
                "bam_path": sample["bam_path"],
                "detail_path": str(detail_path),
                "freq_path": str(freq_path),
                "fasta": args.fasta,
                "k": args.k,
                "min_mapq": args.min_mapq,
                "max_nm": args.max_nm,
                "keep_duplicates": args.keep_duplicates,
                "canonical_only": not args.keep_noncanonical,
                "ignore_truncation": args.ignore_truncation,
                "sample_limit": args.sample_limit,
                "reference_backend": args.reference_backend,
                "write_detail": args.write_detail,
                "skip_existing": args.skip_existing,
                "tss_bed": args.tss_bed,
                "tss_window": args.tss_window,
                "tss_mid_start": args.tss_mid_start,
                "tss_mid_end": args.tss_mid_end,
                "tss_out_prefix": str(tss_out_prefix),
                "tss_profile_path": (
                    f"{tss_out_prefix}.tss.profile.tsv" if args.tss_bed else ""
                ),
                "tss_scores_path": (
                    f"{tss_out_prefix}.tss.scores.tsv" if args.tss_bed else ""
                ),
                "tss_summary_path": (
                    f"{tss_out_prefix}.tss.summary.tsv" if args.tss_bed else ""
                ),
            }
        )
    validate_unique_output_paths(tasks)

    print(
        f"[INFO] samples={len(tasks)} workers={workers} k={args.k} "
        f"write_detail={args.write_detail} skip_existing={args.skip_existing}",
        flush=True,
    )

    summary_rows = []
    pending_limit = max(workers * 3, 8)
    task_iter = iter(tasks)
    pending = {}
    completed = 0

    with ProcessPoolExecutor(max_workers=workers) as executor:
        while True:
            while len(pending) < pending_limit:
                try:
                    task = next(task_iter)
                except StopIteration:
                    break
                future = executor.submit(process_one, task)
                pending[future] = (task["group"], task["sample"])

            if not pending:
                break

            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                completed += 1
                group, sample = pending.pop(future)
                result = future.result()
                summary_rows.append(result)
                print(
                    f"[{completed}/{len(tasks)}] {group}/{sample} "
                    f"status={result['status']} motif_records={result.get('motif_records', '')} "
                    f"elapsed={result['elapsed_sec']}s",
                    flush=True,
                )

    summary_rows.sort(key=lambda row: (row["group"], row["sample"]))
    summary_path, manifest_path = write_summary_files(summary_rows, args.outdir)
    print(f"[OK] summary: {summary_path}", flush=True)
    print(f"[OK] manifest: {manifest_path}", flush=True)

    if args.merge_out:
        write_merged_matrix(summary_rows, args.merge_out, args.k)
        print(f"[OK] merged matrix: {args.merge_out}", flush=True)

    failed = sum(1 for row in summary_rows if row["status"] == "error")
    if failed:
        print(f"[WARN] failed_samples={failed}", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
