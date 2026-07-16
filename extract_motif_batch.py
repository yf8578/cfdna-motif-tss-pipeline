#!/usr/bin/env python3
"""Extract end-motif features for BAM files listed in a two-column TSV."""

from __future__ import annotations

import argparse
import csv
import os
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO

from cfdna_features import AnalysisConfig, SampleFeatures, analyze_sample


DEFAULT_CONFIG = AnalysisConfig()


@dataclass(frozen=True)
class BatchSample:
    sample: str
    bam_path: Path
    output_dir: Path


@contextmanager
def _atomic_text_writer(path: Path) -> Iterator[TextIO]:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with temporary.open("w", newline="", encoding="utf-8") as handle:
            yield handle
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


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

    output_paths = [sample.output_dir / f"{sample.sample}.motif.4mer.tsv" for sample in samples]
    if len(output_paths) != len(set(output_paths)):
        raise ValueError("Input contains duplicate sample/output-directory combinations")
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


def write_sample_outputs(
    sample: BatchSample,
    features: SampleFeatures,
    reference_fasta: Path,
    config: AnalysisConfig,
) -> None:
    motif_path, summary_path = _sample_output_paths(sample, config.k)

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
        writer.writerows(
            [
                ("sample", sample.sample),
                ("bam", sample.bam_path),
                ("reference_fasta", reference_fasta),
                ("k", config.k),
                ("min_mapq", config.min_mapq),
                ("max_nm", "none" if config.max_nm is None else config.max_nm),
                ("keep_duplicates", config.keep_duplicates),
                ("canonical_only", config.canonical_only),
                ("reference_backend_requested", config.reference_backend),
                (
                    "reference_backend_used",
                    features.motifs.stats["reference_backend"],
                ),
                ("valid_motif_reads", features.motifs.total),
                ("mds", features.motifs.mds),
            ]
        )


def run_batch(
    input_path: str | Path,
    reference_fasta: str | Path,
    output_dir: str | Path,
    config: AnalysisConfig | None = None,
) -> tuple[int, int]:
    """Process all TSV samples, returning ``(succeeded, failed)``."""
    config = config or AnalysisConfig()
    reference_fasta = Path(reference_fasta).expanduser().resolve()
    if not reference_fasta.is_file():
        raise FileNotFoundError(f"Reference FASTA not found: {reference_fasta}")

    samples = load_batch_samples(input_path, output_dir)
    succeeded = 0
    failed = 0
    for sample in samples:
        _remove_sample_outputs(sample, config.k)
        if not sample.bam_path.is_file():
            failed += 1
            print(f"[FAILED] {sample.sample}: BAM not found: {sample.bam_path}")
            continue
        try:
            features = analyze_sample(
                sample.bam_path,
                reference_fasta,
                config=config,
            )
            write_sample_outputs(sample, features, reference_fasta, config)
            succeeded += 1
            print(
                f"[OK] {sample.sample}: {features.motifs.total} motif reads, "
                f"MDS={features.motifs.mds:.6f}"
            )
        except Exception as exc:
            _remove_sample_outputs(sample, config.k)
            failed += 1
            print(f"[FAILED] {sample.sample}: {exc}")

    print(f"Completed: {succeeded} succeeded, {failed} failed")
    return succeeded, failed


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
