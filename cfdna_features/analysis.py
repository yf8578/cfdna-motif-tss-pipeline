from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .motif import count_end_motifs
from .tss import TssCoverageResult, compute_tss_coverage, load_tss_bed


@dataclass(frozen=True)
class AnalysisConfig:
    """Recommended defaults for 35 bp single-end NIPT/cfDNA reads."""

    k: int = 4
    min_mapq: int = 20
    max_nm: int | None = 2
    keep_duplicates: bool = False
    canonical_only: bool = True
    ignore_truncation: bool = False
    reference_backend: str = "auto"
    tss_window: int = 1000
    tss_mid_start: int = -250
    tss_mid_end: int = 250

    def __post_init__(self) -> None:
        if not 1 <= self.k <= 8:
            raise ValueError("k must be between 1 and 8")
        if not 0 <= self.min_mapq <= 255:
            raise ValueError("min_mapq must be between 0 and 255")
        if self.max_nm is not None and self.max_nm < 0:
            raise ValueError("max_nm must be >= 0 or None")
        if self.reference_backend not in {"auto", "pyfastx", "pysam"}:
            raise ValueError("reference_backend must be auto, pyfastx, or pysam")
        if self.tss_window < 0:
            raise ValueError("tss_window must be >= 0")
        if not (
            -self.tss_window
            <= self.tss_mid_start
            <= self.tss_mid_end
            <= self.tss_window
        ):
            raise ValueError(
                "TSS center must satisfy -window <= mid_start <= mid_end <= window"
            )


@dataclass(frozen=True)
class MotifFeatures:
    motifs: list[str]
    counts: list[int]
    stats: dict[str, Any] = field(repr=False)

    @property
    def total(self) -> int:
        return sum(self.counts)

    @property
    def frequencies(self) -> list[float]:
        total = self.total
        return [count / total for count in self.counts] if total else [0.0] * len(self.counts)

    @property
    def counts_by_motif(self) -> dict[str, int]:
        return dict(zip(self.motifs, self.counts))

    @property
    def frequencies_by_motif(self) -> dict[str, float]:
        return dict(zip(self.motifs, self.frequencies))

    @property
    def mds(self) -> float:
        if not self.total:
            return 0.0
        base = len(self.motifs)
        return -sum(
            frequency * (math.log(frequency) / math.log(base))
            for frequency in self.frequencies
            if frequency > 0
        )


@dataclass(frozen=True)
class SampleFeatures:
    motifs: MotifFeatures
    tss: TssCoverageResult | None


def analyze_sample(
    bam_path: str | Path,
    fasta_path: str | Path,
    *,
    tss_bed: str | Path | None = None,
    config: AnalysisConfig | None = None,
) -> SampleFeatures:
    """Calculate motif and optional TSS features for one single-end BAM."""
    config = config or AnalysisConfig()
    motif_order, counts, stats = count_end_motifs(
        bam_path=str(bam_path),
        fasta_path=str(fasta_path),
        k=config.k,
        min_mapq=config.min_mapq,
        max_nm=config.max_nm,
        keep_duplicates=config.keep_duplicates,
        canonical_only=config.canonical_only,
        ignore_truncation=config.ignore_truncation,
        reference_backend=config.reference_backend,
    )
    motifs = MotifFeatures(motif_order, counts, stats)
    if motifs.total == 0:
        raise ValueError(
            "No valid motif records were produced; check filters, NM tags, chromosome "
            "names, and the BAM/reference pairing"
        )

    tss_result = None
    if tss_bed is not None:
        tss_result = compute_tss_coverage(
            bam_path=bam_path,
            sites=load_tss_bed(tss_bed),
            window=config.tss_window,
            mid_start=config.tss_mid_start,
            mid_end=config.tss_mid_end,
            min_mapq=config.min_mapq,
            max_nm=config.max_nm,
            keep_duplicates=config.keep_duplicates,
            canonical_only=config.canonical_only,
            ignore_truncation=config.ignore_truncation,
        )
    return SampleFeatures(motifs=motifs, tss=tss_result)
