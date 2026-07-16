#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path

try:
    from .end_motif_batch import write_merged_matrix
except ImportError:  # Direct execution
    from end_motif_batch import write_merged_matrix


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Merge existing per-sample motif frequency tables into one matrix"
    )
    parser.add_argument(
        "--manifest",
        required=True,
        help="TSV with columns: group<TAB>sample<TAB>freq_path",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Merged matrix output path",
    )
    parser.add_argument(
        "--k",
        type=int,
        default=4,
        help="Motif length used in the freq tables",
    )
    return parser.parse_args()


def load_manifest(path: str | Path) -> list[dict]:
    rows: list[dict] = []
    with Path(path).open("r", newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header == ["group", "sample", "freq_path"]:
            pass
        elif header is not None:
            rows.append(
                {
                    "group": header[0],
                    "sample": header[1],
                    "status": "ok",
                    "freq_path": header[2],
                }
            )
        for row in reader:
            if len(row) < 3:
                continue
            rows.append(
                {
                    "group": row[0],
                    "sample": row[1],
                    "status": "ok",
                    "freq_path": row[2],
                }
            )
    if not rows:
        raise ValueError(f"No valid rows found in manifest: {path}")
    return rows


def main() -> int:
    args = parse_args()
    summary_rows = load_manifest(args.manifest)
    write_merged_matrix(summary_rows, args.out, args.k)
    print(f"[OK] merged {len(summary_rows)} samples to {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
