#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import subprocess
from pathlib import Path

import pysam

try:
    from .end_motif_utils import (
        VALID_CHROMS,
        canonical_kmers,
        count_end_motifs,
        write_frequency_table_from_counts,
    )
except ImportError:  # Direct execution
    from end_motif_utils import (
        VALID_CHROMS,
        canonical_kmers,
        count_end_motifs,
        write_frequency_table_from_counts,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compare software-copyright motif logic vs current Python motif logic"
    )
    parser.add_argument("--bam", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--sample-limit", type=int, default=200000)
    parser.add_argument("--min-mapq", type=int, default=15)
    parser.add_argument("--max-nm", type=int, default=3)
    parser.add_argument("--ignore-truncation", action="store_true")
    return parser.parse_args()


def entropy_base_256(freqs: list[float]) -> float:
    total = 0.0
    for value in freqs:
        if value > 0:
            total -= value * (math.log(value) / math.log(256.0))
    return total


def write_soft_logic_bed(
    bam_path: str,
    bed_path: str | Path,
    min_mapq: int,
    max_nm: int,
    sample_limit: int | None,
    ignore_truncation: bool,
) -> dict:
    bed_path = Path(bed_path)
    bed_path.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    seen = 0
    supplementary = 0

    with pysam.AlignmentFile(
        bam_path,
        "rb",
        ignore_truncation=ignore_truncation,
    ) as bam_file, bed_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for read in bam_file.fetch(until_eof=True):
            seen += 1
            if read.is_supplementary:
                supplementary += 1
            if read.reference_name not in VALID_CHROMS:
                continue
            if read.mapping_quality < min_mapq:
                continue
            if read.is_duplicate or read.is_unmapped or read.is_secondary:
                continue
            if read.get_tag("NM") > max_nm:
                continue
            writer.writerow(
                [
                    read.reference_name,
                    read.reference_start,
                    read.reference_end,
                    read.mapping_quality,
                    "-" if read.is_reverse else "+",
                ]
            )
            kept += 1
            if sample_limit is not None and kept >= sample_limit:
                break

    return {
        "reads_seen": seen,
        "bed_rows": kept,
        "supplementary_seen": supplementary,
    }


def read_freq_table(path: str | Path) -> dict[str, float]:
    out: dict[str, float] = {}
    with Path(path).open("r", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            out[row["motif"]] = float(row["freq"])
    return out


def compare_tables(soft_freq: dict[str, float], py_freq: dict[str, float]) -> list[dict]:
    rows = []
    for motif in canonical_kmers(4):
        soft = soft_freq[motif]
        py = py_freq[motif]
        rows.append(
            {
                "motif": motif,
                "soft_freq": soft,
                "python_freq": py,
                "abs_diff": abs(soft - py),
            }
        )
    rows.sort(key=lambda row: row["abs_diff"], reverse=True)
    return rows


def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    soft_bed = outdir / "soft_logic.bed"
    soft_freq_path = outdir / "soft_logic_biostrings.freq.tsv"
    py_freq_path = outdir / "python_logic.freq.tsv"
    diff_path = outdir / "soft_vs_python.diff.tsv"

    soft_stats = write_soft_logic_bed(
        bam_path=args.bam,
        bed_path=soft_bed,
        min_mapq=args.min_mapq,
        max_nm=args.max_nm,
        sample_limit=args.sample_limit,
        ignore_truncation=args.ignore_truncation,
    )

    r_script = Path(__file__).with_name("soft_logic_biostrings_compare.R")
    subprocess.run(
        [
            "Rscript",
            str(r_script),
            str(soft_bed),
            args.fasta,
            str(soft_freq_path),
        ],
        check=True,
    )

    motif_order, counts, py_stats = count_end_motifs(
        bam_path=args.bam,
        fasta_path=args.fasta,
        k=4,
        min_mapq=args.min_mapq,
        max_nm=args.max_nm,
        keep_duplicates=False,
        canonical_only=True,
        ignore_truncation=args.ignore_truncation,
        limit=args.sample_limit,
        reference_backend="pysam",
    )
    write_frequency_table_from_counts(motif_order, counts, py_freq_path)

    soft_freq = read_freq_table(soft_freq_path)
    py_freq = read_freq_table(py_freq_path)
    diff_rows = compare_tables(soft_freq, py_freq)

    with diff_path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["motif", "soft_freq", "python_freq", "abs_diff"],
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(diff_rows)

    soft_mds = entropy_base_256([soft_freq[m] for m in canonical_kmers(4)])
    py_mds = entropy_base_256([py_freq[m] for m in canonical_kmers(4)])

    print("soft_stats", soft_stats)
    print("python_stats", py_stats)
    print("soft_mds", soft_mds)
    print("python_mds", py_mds)
    print("max_abs_diff", diff_rows[0]["abs_diff"])
    print("top5_diff", diff_rows[:5])
    print("soft_freq_path", soft_freq_path)
    print("python_freq_path", py_freq_path)
    print("diff_path", diff_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
