#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
from pathlib import Path


DEFAULT_SUFFIXES = [
    ".sorted.rmdup.BQSR.bam",
    ".sorted.rmdup.bam",
    ".sorted.bam",
    ".bam",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build bam_list.tsv for end motif batch analysis"
    )
    parser.add_argument(
        "--bam-root",
        required=True,
        help="Root directory to scan recursively for BAM files",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output TSV path",
    )
    parser.add_argument(
        "--group-mode",
        choices=["all", "parent", "relative_parent"],
        default="all",
        help="How to assign group values",
    )
    parser.add_argument(
        "--group-name",
        default="all",
        help="Group name when --group-mode all",
    )
    parser.add_argument(
        "--glob",
        default="**/*.bam",
        help="Glob pattern relative to bam-root",
    )
    parser.add_argument(
        "--suffix",
        action="append",
        default=None,
        help="Suffix to remove from BAM filename when building sample name. Can be repeated.",
    )
    return parser.parse_args()


def strip_suffix(name: str, suffixes: list[str]) -> str:
    for suffix in suffixes:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def resolve_group(bam_path: Path, bam_root: Path, mode: str, group_name: str) -> str:
    if mode == "all":
        return group_name
    if mode == "parent":
        return bam_path.parent.name
    relative = bam_path.parent.relative_to(bam_root)
    return str(relative) if str(relative) != "." else group_name


def main() -> int:
    args = parse_args()
    bam_root = Path(args.bam_root)
    out_path = Path(args.out)
    suffixes = args.suffix or DEFAULT_SUFFIXES

    bam_paths = sorted(path for path in bam_root.glob(args.glob) if path.is_file())
    if not bam_paths:
        raise SystemExit(f"No BAM files found under {bam_root}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        for bam_path in bam_paths:
            group = resolve_group(bam_path, bam_root, args.group_mode, args.group_name)
            sample = strip_suffix(bam_path.name, suffixes)
            writer.writerow([group, sample, str(bam_path)])

    print(f"[OK] wrote {len(bam_paths)} rows to {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
