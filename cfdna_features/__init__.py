"""Feature extraction for 35 bp single-end cfDNA/NIPT BAM files."""

__version__ = "0.2.0"

from .analysis import AnalysisConfig, MotifFeatures, SampleFeatures, analyze_sample
from .motif import count_end_motifs
from .tss import TssCoverageResult, TssSite, compute_tss_coverage, load_tss_bed

__all__ = [
    "AnalysisConfig",
    "MotifFeatures",
    "SampleFeatures",
    "TssCoverageResult",
    "TssSite",
    "analyze_sample",
    "compute_tss_coverage",
    "count_end_motifs",
    "load_tss_bed",
    "__version__",
]
