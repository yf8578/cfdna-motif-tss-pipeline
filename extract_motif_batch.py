#!/usr/bin/env python3
"""Extract end-motif features for BAM files listed in a two-column TSV."""

from __future__ import annotations

import argparse
import csv
import math
import os
import stat
import tempfile
import time
import unicodedata
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass
from itertools import repeat
from pathlib import Path
from typing import Iterator, TextIO

from cfdna_features import (
    AnalysisConfig,
    MotifFeatures,
    SampleFeatures,
    __version__,
    analyze_sample,
)
from cfdna_features.motif import FILTER_REASONS, ReferenceAccessor, canonical_kmers


DEFAULT_CONFIG = AnalysisConfig()


@dataclass(frozen=True)
class BatchSample:
    sample: str
    bam_path: Path
    output_dir: Path


@dataclass(frozen=True)
class SampleExecution:
    sample: BatchSample
    features: SampleFeatures | None
    status: str
    elapsed_seconds: float
    error: str = ""


@contextmanager
def _atomic_text_writer(path: Path) -> Iterator[TextIO]:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_handle = tempfile.NamedTemporaryFile(
        mode="w",
        newline="",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    )
    temporary = Path(temporary_handle.name)
    try:
        with temporary_handle:
            yield temporary_handle
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


@contextmanager
def _output_directory_lock(output_dir: Path) -> Iterator[None]:
    output_dir.mkdir(parents=True, exist_ok=True)
    lock_path = output_dir / ".cfdna_motif_batch.lock"
    open_flags = os.O_RDWR | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(
            lock_path,
            open_flags | os.O_CREAT | os.O_EXCL,
            0o600,
        )
    except FileExistsError:
        descriptor = os.open(lock_path, open_flags)
    try:
        path_stat = os.lstat(lock_path)
        descriptor_stat = os.fstat(descriptor)
    except OSError:
        os.close(descriptor)
        raise
    if not stat.S_ISREG(path_stat.st_mode) or not os.path.samestat(
        path_stat, descriptor_stat
    ):
        os.close(descriptor)
        raise OSError(f"Unsafe output lock file: {lock_path}")
    handle = os.fdopen(descriptor, "r+", encoding="utf-8")
    locked = False
    try:
        try:
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise OSError(
                f"Output directory is already locked by another batch: {output_dir}"
            ) from exc
        locked = True
        yield
    finally:
        if locked:
            handle.seek(0)
            if os.name == "nt":
                import msvcrt

                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl

                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)
        handle.close()


def load_batch_samples(
    input_path: str | Path, output_dir: str | Path
) -> list[BatchSample]:
    """Read sample names and BAM paths from a TSV file."""
    input_path = Path(input_path).expanduser().resolve()
    base_dir = input_path.parent
    output_dir = Path(output_dir).expanduser().resolve()
    samples: list[BatchSample] = []

    with input_path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for line_number, fields in enumerate(reader, start=1):
            if not fields or not any(field.strip() for field in fields):
                continue
            if fields[0].lstrip().startswith("#"):
                continue

            values = [field.strip() for field in fields]
            if not samples and _is_header(values):
                continue
            if len(values) != 2:
                raise ValueError(
                    f"Invalid input line {line_number}: expected exactly 2 tab-separated columns"
                )

            sample, bam_text = values
            _validate_sample_name(sample, line_number)
            if not bam_text:
                raise ValueError(
                    f"Invalid input line {line_number}: BAM path is required"
                )

            bam_path = _resolve_from(base_dir, bam_text)
            samples.append(BatchSample(sample, bam_path, output_dir))

    if not samples:
        raise ValueError(f"No samples found in {input_path}")

    output_identities = [
        unicodedata.normalize("NFC", str(sample.output_dir / sample.sample)).casefold()
        for sample in samples
    ]
    if len(output_identities) != len(set(output_identities)):
        raise ValueError(
            "Input contains duplicate or case-colliding sample output names"
        )
    return samples


def _is_header(fields: list[str]) -> bool:
    if len(fields) != 2:
        return False
    normalized = [field.lower().replace("-", "_") for field in fields]
    return (
        normalized[0] in {"sample", "sample_name"}
        and normalized[1] in {"bam", "bam_path"}
    )


def _validate_sample_name(sample: str, line_number: int) -> None:
    if not sample:
        raise ValueError(f"Invalid input line {line_number}: sample name is empty")
    if sample in {".", ".."} or "/" in sample or "\\" in sample:
        raise ValueError(
            f"Invalid input line {line_number}: sample name cannot contain path separators"
        )


def _resolve_from(base_dir: Path, value: str) -> Path:
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (base_dir / path).resolve()


def _sample_output_paths(sample: BatchSample, k: int) -> tuple[Path, Path]:
    motif_path = sample.output_dir / f"{sample.sample}.motif.{k}mer.tsv"
    summary_path = sample.output_dir / f"{sample.sample}.motif.{k}mer.summary.tsv"
    return motif_path, summary_path


def _remove_sample_outputs(sample: BatchSample, k: int) -> None:
    for path in _sample_output_paths(sample, k):
        path.unlink(missing_ok=True)


def _expected_metadata(
    sample: BatchSample, reference_fasta: Path, config: AnalysisConfig
) -> dict[str, str]:
    bam_stat = sample.bam_path.stat()
    reference_stat = reference_fasta.stat()
    return {
        "sample": sample.sample,
        "software_version": __version__,
        "bam": str(sample.bam_path),
        "bam_size": str(bam_stat.st_size),
        "bam_mtime_ns": str(bam_stat.st_mtime_ns),
        "reference_fasta": str(reference_fasta),
        "reference_size": str(reference_stat.st_size),
        "reference_mtime_ns": str(reference_stat.st_mtime_ns),
        "k": str(config.k),
        "min_mapq": str(config.min_mapq),
        "max_nm": "none" if config.max_nm is None else str(config.max_nm),
        "keep_duplicates": str(config.keep_duplicates),
        "canonical_only": str(config.canonical_only),
        "ignore_truncation": str(config.ignore_truncation),
        "reference_backend_requested": config.reference_backend,
    }


def _load_existing_features(
    sample: BatchSample, reference_fasta: Path, config: AnalysisConfig
) -> SampleFeatures | None:
    motif_path, summary_path = _sample_output_paths(sample, config.k)
    if not motif_path.is_file() or not summary_path.is_file():
        return None
    try:
        with summary_path.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        if not rows or rows[0] != ["metric", "value"]:
            return None
        if any(len(row) != 2 for row in rows[1:]):
            return None
        metric_names = [row[0] for row in rows[1:]]
        if len(metric_names) != len(set(metric_names)):
            return None
        metadata = {row[0]: row[1] for row in rows[1:]}
        expected_metadata = _expected_metadata(sample, reference_fasta, config)
        if any(
            metadata.get(key) != value
            for key, value in expected_metadata.items()
        ):
            return None
        required_result_metrics = {
            "reference_backend_used",
            "total_reads_seen",
            "reads_passing_filters",
            "valid_motif_reads",
            "mds",
            *(f"filtered_{reason}" for reason in FILTER_REASONS),
        }
        if not required_result_metrics.issubset(metadata):
            return None

        with motif_path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames != ["motif", "count", "frequency"]:
                return None
            motif_rows = list(reader)
        expected_motifs = canonical_kmers(config.k)
        if [row.get("motif") for row in motif_rows] != expected_motifs:
            return None
        counts = [int(row["count"]) for row in motif_rows]
        if any(count < 0 for count in counts):
            return None
        total = sum(counts)
        if total < 1 or int(metadata["valid_motif_reads"]) != total:
            return None
        frequencies = [float(row["frequency"]) for row in motif_rows]
        expected_frequencies = (
            [count / total for count in counts]
            if total
            else [0.0] * len(counts)
        )
        if any(
            not math.isfinite(observed)
            or observed < 0
            or abs(observed - expected) > 1e-12
            for observed, expected in zip(frequencies, expected_frequencies)
        ):
            return None
        filter_counts = {
            reason: int(metadata[f"filtered_{reason}"])
            for reason in FILTER_REASONS
        }
        if any(count < 0 for count in filter_counts.values()):
            return None
        total_reads_seen = int(metadata["total_reads_seen"])
        reads_passing_filters = int(metadata["reads_passing_filters"])
        motif_rejection_count = sum(
            filter_counts[reason]
            for reason in (
                "invalid_coordinates",
                "reference_boundary",
                "ambiguous_motif",
            )
        )
        if total_reads_seen != total + sum(filter_counts.values()):
            return None
        if reads_passing_filters != total + motif_rejection_count:
            return None
        if not metadata["reference_backend_used"]:
            return None
        motif_features = MotifFeatures(expected_motifs, counts, {})
        recorded_mds = float(metadata["mds"])
        if not math.isfinite(recorded_mds) or abs(recorded_mds - motif_features.mds) > 1e-12:
            return None
        stats = {
            "bam_path": str(sample.bam_path),
            "fasta_path": str(reference_fasta),
            "k": config.k,
            "total_reads_seen": total_reads_seen,
            "reads_passing_filters": reads_passing_filters,
            "motif_records": total,
            "filter_counts": filter_counts,
            "reference_backend": metadata.get("reference_backend_used", "unknown"),
            "reference_fallback_reason": None,
        }
        return SampleFeatures(MotifFeatures(expected_motifs, counts, stats), None)
    except (KeyError, OSError, TypeError, ValueError):
        return None


def write_sample_outputs(
    sample: BatchSample,
    features: SampleFeatures,
    reference_fasta: Path,
    config: AnalysisConfig,
) -> None:
    motif_path, summary_path = _sample_output_paths(sample, config.k)
    metadata = _expected_metadata(sample, reference_fasta, config)

    with _atomic_text_writer(motif_path) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["motif", "count", "frequency"])
        for motif, count, frequency in zip(
            features.motifs.motifs,
            features.motifs.counts,
            features.motifs.frequencies,
        ):
            writer.writerow([motif, count, frequency])

    with _atomic_text_writer(summary_path) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        rows: list[tuple[str, object]] = list(metadata.items())
        rows.extend(
            [
                (
                    "reference_backend_used",
                    features.motifs.stats["reference_backend"],
                ),
                ("total_reads_seen", features.motifs.stats["total_reads_seen"]),
                (
                    "reads_passing_filters",
                    features.motifs.stats["reads_passing_filters"],
                ),
                ("valid_motif_reads", features.motifs.total),
                ("mds", features.motifs.mds),
            ]
        )
        rows.extend(
            (f"filtered_{reason}", count)
            for reason, count in features.motifs.stats["filter_counts"].items()
        )
        writer.writerows(rows)


def write_batch_outputs(
    output_dir: Path,
    reference_fasta: Path,
    config: AnalysisConfig,
    successful: list[tuple[BatchSample, SampleFeatures, str, float]],
    batch_rows: list[dict[str, object]],
) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    frequency_path = output_dir / f"motif.{config.k}mer.frequency_matrix.tsv"
    count_path = output_dir / f"motif.{config.k}mer.count_matrix.tsv"
    summary_path = output_dir / f"motif.{config.k}mer.batch_summary.tsv"

    motif_order = canonical_kmers(config.k)
    with _atomic_text_writer(frequency_path) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", *motif_order])
        for sample, features, _, _ in successful:
            writer.writerow([sample.sample, *features.motifs.frequencies])

    with _atomic_text_writer(count_path) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", *motif_order])
        for sample, features, _, _ in successful:
            writer.writerow([sample.sample, *features.motifs.counts])

    filter_columns = [f"filtered_{reason}" for reason in FILTER_REASONS]
    common = {
        "software_version": __version__,
        "reference_fasta": reference_fasta,
        "k": config.k,
        "min_mapq": config.min_mapq,
        "max_nm": "none" if config.max_nm is None else config.max_nm,
        "keep_duplicates": config.keep_duplicates,
        "canonical_only": config.canonical_only,
        "reference_backend": config.reference_backend,
    }
    for row in batch_rows:
        row.update(common)
    columns = [
        "sample",
        "status",
        "bam",
        "software_version",
        "reference_fasta",
        "k",
        "min_mapq",
        "max_nm",
        "keep_duplicates",
        "canonical_only",
        "reference_backend",
        "valid_motif_reads",
        "mds",
        "elapsed_seconds",
        *filter_columns,
        "error",
    ]
    with _atomic_text_writer(summary_path) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(batch_rows)


def _process_sample(
    sample: BatchSample,
    reference_fasta: Path,
    config: AnalysisConfig,
    skip_existing: bool,
) -> SampleExecution:
    started = time.perf_counter()
    if not sample.bam_path.is_file():
        _remove_sample_outputs(sample, config.k)
        return SampleExecution(
            sample,
            None,
            "failed",
            time.perf_counter() - started,
            f"BAM not found: {sample.bam_path}",
        )
    if skip_existing:
        existing = _load_existing_features(sample, reference_fasta, config)
        if existing is not None:
            return SampleExecution(
                sample,
                existing,
                "skipped",
                time.perf_counter() - started,
            )

    _remove_sample_outputs(sample, config.k)
    try:
        features = analyze_sample(sample.bam_path, reference_fasta, config=config)
        write_sample_outputs(sample, features, reference_fasta, config)
        return SampleExecution(
            sample,
            features,
            "succeeded",
            time.perf_counter() - started,
        )
    except Exception as exc:
        _remove_sample_outputs(sample, config.k)
        return SampleExecution(
            sample,
            None,
            "failed",
            time.perf_counter() - started,
            str(exc),
        )


def run_batch(
    input_path: str | Path,
    reference_fasta: str | Path,
    output_dir: str | Path,
    config: AnalysisConfig | None = None,
    skip_existing: bool = False,
    workers: int = 1,
) -> tuple[int, int]:
    """Process all TSV samples, returning ``(succeeded_or_skipped, failed)``."""
    if workers < 1:
        raise ValueError("workers must be >= 1")
    config = config or AnalysisConfig()
    reference_fasta = Path(reference_fasta).expanduser().resolve()
    if not reference_fasta.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_fasta}")

    output_dir = Path(output_dir).expanduser().resolve()
    with _output_directory_lock(output_dir):
        return _run_batch_locked(
            input_path,
            reference_fasta,
            output_dir,
            config,
            skip_existing,
            workers,
        )


def _run_batch_locked(
    input_path: str | Path,
    reference_fasta: Path,
    output_dir: Path,
    config: AnalysisConfig,
    skip_existing: bool,
    workers: int,
) -> tuple[int, int]:
    samples = load_batch_samples(input_path, output_dir)
    if workers == 1:
        executions = [
            _process_sample(sample, reference_fasta, config, skip_existing)
            for sample in samples
        ]
    else:
        reference = ReferenceAccessor(str(reference_fasta), config.reference_backend)
        reference.close()
        with ProcessPoolExecutor(max_workers=workers) as executor:
            executions = list(
                executor.map(
                    _process_sample,
                    samples,
                    repeat(reference_fasta),
                    repeat(config),
                    repeat(skip_existing),
                )
            )

    successful: list[tuple[BatchSample, SampleFeatures, str, float]] = []
    batch_rows: list[dict[str, object]] = []
    for execution in executions:
        if execution.features is not None:
            successful.append(
                (
                    execution.sample,
                    execution.features,
                    execution.status,
                    execution.elapsed_seconds,
                )
            )
            batch_rows.append(
                _successful_batch_row(
                    execution.sample,
                    execution.features,
                    execution.status,
                    execution.elapsed_seconds,
                )
            )
            label = "SKIPPED" if execution.status == "skipped" else "OK"
            print(
                f"[{label}] {execution.sample.sample}: "
                f"{execution.features.motifs.total} motif reads, "
                f"MDS={execution.features.motifs.mds:.6f}"
            )
        else:
            batch_rows.append(
                {
                    "sample": execution.sample.sample,
                    "status": "failed",
                    "bam": execution.sample.bam_path,
                    "elapsed_seconds": execution.elapsed_seconds,
                    "error": execution.error,
                }
            )
            print(f"[FAILED] {execution.sample.sample}: {execution.error}")

    succeeded = len(successful)
    failed = len(executions) - succeeded
    write_batch_outputs(output_dir, reference_fasta, config, successful, batch_rows)
    print(f"Completed: {succeeded} succeeded or skipped, {failed} failed")
    return succeeded, failed


def _successful_batch_row(
    sample: BatchSample,
    features: SampleFeatures,
    status: str,
    elapsed: float,
) -> dict[str, object]:
    row: dict[str, object] = {
        "sample": sample.sample,
        "status": status,
        "bam": sample.bam_path,
        "valid_motif_reads": features.motifs.total,
        "mds": features.motifs.mds,
        "elapsed_seconds": elapsed,
        "error": "",
    }
    row.update(
        {
            f"filtered_{reason}": count
            for reason, count in features.motifs.stats["filter_counts"].items()
        }
    )
    return row


def _parse_max_nm(value: str) -> int | None:
    if value.lower() in {"none", "off"}:
        return None
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("max NM must be an integer or 'none'") from exc
    if parsed < 0:
        raise argparse.ArgumentTypeError("max NM must be >= 0 or 'none'")
    return parsed


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Extract 5-prime end-motif features from single-end NIPT/cfDNA BAM files."
    )
    parser.add_argument("-i", "--input", required=True, help="Two-column sample TSV")
    parser.add_argument("-r", "--reference", required=True, help="Reference FASTA")
    parser.add_argument("-o", "--output", required=True, help="Output directory")
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Reuse only complete outputs whose inputs and parameters still match",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=1,
        help="Number of BAM samples to process concurrently (default: 1)",
    )
    parser.add_argument(
        "--k",
        type=int,
        default=DEFAULT_CONFIG.k,
        help=f"Motif length (default: {DEFAULT_CONFIG.k})",
    )
    parser.add_argument(
        "--min-mapq",
        type=int,
        default=DEFAULT_CONFIG.min_mapq,
        help=f"Minimum MAPQ (default: {DEFAULT_CONFIG.min_mapq})",
    )
    parser.add_argument(
        "--max-nm",
        type=_parse_max_nm,
        default=DEFAULT_CONFIG.max_nm,
        help=(
            "Maximum NM tag value; use 'none' to disable "
            f"(default: {DEFAULT_CONFIG.max_nm})"
        ),
    )
    parser.add_argument(
        "--keep-duplicates",
        action="store_true",
        default=DEFAULT_CONFIG.keep_duplicates,
        help="Include reads marked as PCR/optical duplicates",
    )
    parser.add_argument(
        "--all-contigs",
        action="store_true",
        default=not DEFAULT_CONFIG.canonical_only,
        help="Include non-canonical/alternative contigs",
    )
    parser.add_argument(
        "--reference-backend",
        choices=["auto", "pysam", "pyfastx"],
        default=DEFAULT_CONFIG.reference_backend,
        help=f"FASTA reader backend (default: {DEFAULT_CONFIG.reference_backend})",
    )
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        _, failed = run_batch(
            input_path=args.input,
            reference_fasta=args.reference,
            output_dir=args.output,
            skip_existing=args.skip_existing,
            workers=args.workers,
            config=AnalysisConfig(
                k=args.k,
                min_mapq=args.min_mapq,
                max_nm=args.max_nm,
                keep_duplicates=args.keep_duplicates,
                canonical_only=not args.all_contigs,
                reference_backend=args.reference_backend,
            ),
        )
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}")
        return 2
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
