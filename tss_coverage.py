#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import pysam

try:
    from .end_motif_utils import read_passes_filters
except ImportError:  # Direct execution
    from end_motif_utils import read_passes_filters


@contextmanager
def _atomic_text_writer(path: Path):
    tmp_path = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        with tmp_path.open("w", newline="", encoding="utf-8") as handle:
            yield handle
        tmp_path.replace(path)
    finally:
        tmp_path.unlink(missing_ok=True)


@dataclass(frozen=True)
class TssSite:
    chrom: str
    tss0: int
    name: str
    strand: str


@dataclass
class TssCoverageResult:
    coverage: list[int]
    gene_mid_coverage: list[tuple[TssSite, int]]
    valid_tss: int
    skipped_tss: int
    passing_reads: int
    mid_start: int
    mid_end: int


def load_tss_bed(path: str | Path) -> list[TssSite]:
    """Load standard BED6 or the legacy BED7 format used by the old pipeline.

    BED6 uses column 4 as the name and column 6 as the strand.  In the legacy
    format column 4 is the strand and the last column is the gene/site name.
    A one-base interval denotes the TSS directly; wider, symmetric intervals
    denote a pre-expanded TSS window and their midpoint is used.
    """
    sites: list[TssSite] = []
    with Path(path).open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                raise ValueError(f"Invalid TSS BED line {line_number}: expected at least 3 columns")
            try:
                start0, end0 = int(fields[1]), int(fields[2])
            except ValueError as exc:
                raise ValueError(f"Invalid TSS BED coordinates on line {line_number}") from exc
            if start0 < 0 or end0 <= start0:
                raise ValueError(f"Invalid TSS BED interval on line {line_number}: {start0}-{end0}")

            if len(fields) >= 6 and fields[5] in {"+", "-"}:
                name = fields[3] or f"TSS_{line_number}"
                strand = fields[5]
            elif len(fields) >= 4 and fields[3] in {"+", "-"}:
                strand = fields[3]
                name = fields[-1] or f"TSS_{line_number}"
            else:
                name = fields[3] if len(fields) >= 4 and fields[3] else f"TSS_{line_number}"
                strand = "+"

            tss0 = start0 if end0 - start0 == 1 else (start0 + end0 - 1) // 2
            sites.append(TssSite(fields[0], tss0, name, strand))
    if not sites:
        raise ValueError(f"No TSS records found in {path}")
    return sites


def _add_span(diff: list[int], left: int, right: int) -> None:
    if left < right:
        diff[left] += 1
        diff[right] -= 1


def _coverage_from_diff(diff: list[int]) -> list[int]:
    coverage: list[int] = []
    current = 0
    for delta in diff[:-1]:
        current += delta
        coverage.append(current)
    return coverage


def _resolve_bam_chrom(chrom: str, contig_lengths: dict[str, int]) -> str | None:
    candidates = [chrom]
    if chrom.startswith("chr"):
        candidates.append(chrom[3:])
    else:
        candidates.append(f"chr{chrom}")
    if chrom in {"M", "MT", "chrM", "chrMT"}:
        candidates.extend(["M", "MT", "chrM", "chrMT"])
    return next((candidate for candidate in candidates if candidate in contig_lengths), None)


def compute_tss_coverage(
    bam_path: str | Path,
    sites: list[TssSite],
    window: int = 1000,
    mid_start: int = -250,
    mid_end: int = 250,
    min_mapq: int = 20,
    max_nm: int | None = 2,
    keep_duplicates: bool = False,
    ignore_truncation: bool = False,
) -> TssCoverageResult:
    """Aggregate observed single-end read-span coverage around oriented TSSs."""
    if window < 0:
        raise ValueError("window must be >= 0")
    if mid_start > mid_end or mid_start < -window or mid_end > window:
        raise ValueError("mid region must satisfy -window <= mid_start <= mid_end <= window")
    width = window * 2 + 1
    total_diff = [0] * (width + 1)
    gene_mid_coverage: list[tuple[TssSite, int]] = []
    skipped_tss = 0

    with pysam.AlignmentFile(
        str(bam_path), "rb", ignore_truncation=ignore_truncation
    ) as bam_file:
        if not bam_file.has_index():
            raise ValueError(f"TSS coverage requires an indexed BAM: {bam_path}")
        contig_lengths = dict(zip(bam_file.references, bam_file.lengths))

        valid_sites: list[TssSite] = []
        for site in sites:
            resolved_chrom = _resolve_bam_chrom(site.chrom, contig_lengths)
            chrom_length = contig_lengths.get(resolved_chrom) if resolved_chrom else None
            if (
                chrom_length is None
                or site.tss0 - window < 0
                or site.tss0 + window >= chrom_length
            ):
                skipped_tss += 1
                continue
            valid_sites.append(
                TssSite(resolved_chrom, site.tss0, site.name, site.strand)
            )
        if not valid_sites:
            raise ValueError(
                "No TSS windows are compatible with the BAM contigs and chromosome bounds"
            )

        for site in valid_sites:
            region_start = site.tss0 - window
            region_end = site.tss0 + window + 1
            site_diff = [0] * (width + 1)
            for read in bam_file.fetch(site.chrom, region_start, region_end):
                if not read_passes_filters(
                    read, min_mapq, max_nm, keep_duplicates, canonical_only=False
                ):
                    continue
                overlap_start = max(region_start, read.reference_start)
                overlap_end = min(region_end, read.reference_end)
                if overlap_start >= overlap_end:
                    continue
                if site.strand == "+":
                    left = overlap_start - region_start
                    right = overlap_end - region_start
                else:
                    left = window + site.tss0 - overlap_end + 1
                    right = window + site.tss0 - overlap_start + 1
                _add_span(site_diff, left, right)
                _add_span(total_diff, left, right)
            site_coverage = _coverage_from_diff(site_diff)
            mid_slice = slice(window + mid_start, window + mid_end + 1)
            gene_mid_coverage.append((site, sum(site_coverage[mid_slice])))

        bam_file.reset()
        passing_reads = 0
        for read in bam_file.fetch(until_eof=True):
            if read_passes_filters(
                read, min_mapq, max_nm, keep_duplicates, canonical_only=False
            ):
                passing_reads += 1

    return TssCoverageResult(
        coverage=_coverage_from_diff(total_diff),
        gene_mid_coverage=gene_mid_coverage,
        valid_tss=len(valid_sites),
        skipped_tss=skipped_tss,
        passing_reads=passing_reads,
        mid_start=mid_start,
        mid_end=mid_end,
    )


def write_tss_outputs(
    result: TssCoverageResult,
    out_prefix: str | Path,
    window: int,
    mid_start: int = -250,
    mid_end: int = 250,
    group: str = "",
    sample: str = "",
) -> dict[str, Path]:
    if mid_start > mid_end or mid_start < -window or mid_end > window:
        raise ValueError("mid region must satisfy -window <= mid_start <= mid_end <= window")
    if (mid_start, mid_end) != (result.mid_start, result.mid_end):
        raise ValueError("output mid region must match the region used during coverage calculation")
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    paths = {
        "profile": Path(f"{out_prefix}.tss.profile.tsv"),
        "scores": Path(f"{out_prefix}.tss.scores.tsv"),
        "summary": Path(f"{out_prefix}.tss.summary.tsv"),
    }

    denominator = result.valid_tss * result.passing_reads
    with _atomic_text_writer(paths["profile"]) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["relative_pos", "coverage_sum", "mean_coverage", "coverage_cpm"])
        for index, coverage in enumerate(result.coverage):
            mean_coverage = coverage / result.valid_tss if result.valid_tss else 0.0
            coverage_cpm = coverage * 1_000_000 / denominator if denominator else 0.0
            writer.writerow([index - window, coverage, mean_coverage, coverage_cpm])

    mid_slice = slice(window + mid_start, window + mid_end + 1)
    all_mid_coverage = sum(coverage for _, coverage in result.gene_mid_coverage)
    with _atomic_text_writer(paths["scores"]) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "group",
                "sample",
                "gene",
                "chrom",
                "tss0",
                "strand",
                "mid_coverage",
                "score_per_million_mid_coverage",
            ]
        )
        for site, coverage in result.gene_mid_coverage:
            score = coverage * 1_000_000 / all_mid_coverage if all_mid_coverage else 0.0
            writer.writerow(
                [group, sample, site.name, site.chrom, site.tss0, site.strand, coverage, score]
            )

    mid_values = result.coverage[mid_slice]
    background_values = result.coverage[: mid_slice.start] + result.coverage[mid_slice.stop :]
    mid_mean = sum(mid_values) / len(mid_values) if mid_values else 0.0
    background_mean = (
        sum(background_values) / len(background_values) if background_values else 0.0
    )
    mid_background_ratio = mid_mean / background_mean if background_mean else 0.0
    summary_rows = [
        ("group", group),
        ("sample", sample),
        ("window", window),
        ("mid_start", mid_start),
        ("mid_end", mid_end),
        ("valid_tss", result.valid_tss),
        ("skipped_tss", result.skipped_tss),
        ("passing_reads", result.passing_reads),
        ("all_mid_coverage", all_mid_coverage),
        ("mid_mean_coverage", mid_mean),
        ("background_mean_coverage", background_mean),
        ("mid_to_background_ratio", mid_background_ratio),
    ]
    with _atomic_text_writer(paths["summary"]) as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(summary_rows)
    return paths


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Single-end read coverage around transcription start sites",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--bam", required=True)
    parser.add_argument("--tss-bed", required=True, help="BED3/BED6 or legacy BED7")
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--group", default="", help="Optional group label")
    parser.add_argument("--sample", default="", help="Optional sample label")
    parser.add_argument("--window", type=int, default=1000, help="TSS flank length")
    parser.add_argument("--mid-start", type=int, default=-250, help="Center start offset")
    parser.add_argument("--mid-end", type=int, default=250, help="Center end offset")
    parser.add_argument("--min-mapq", type=int, default=20, help="Minimum mapping quality")
    parser.add_argument("--max-nm", type=int, default=2, help="Maximum NM edit distance")
    parser.add_argument(
        "--keep-duplicates", action="store_true", help="Retain duplicate-marked reads"
    )
    parser.add_argument(
        "--ignore-truncation", action="store_true", help="Allow BAMs without EOF marker"
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    sites = load_tss_bed(args.tss_bed)
    result = compute_tss_coverage(
        bam_path=args.bam,
        sites=sites,
        window=args.window,
        mid_start=args.mid_start,
        mid_end=args.mid_end,
        min_mapq=args.min_mapq,
        max_nm=args.max_nm,
        keep_duplicates=args.keep_duplicates,
        ignore_truncation=args.ignore_truncation,
    )
    paths = write_tss_outputs(
        result=result,
        out_prefix=args.out_prefix,
        window=args.window,
        mid_start=args.mid_start,
        mid_end=args.mid_end,
        group=args.group,
        sample=args.sample,
    )
    for name, path in paths.items():
        print(f"[OK] {name}: {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
