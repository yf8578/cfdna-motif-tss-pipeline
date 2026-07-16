from __future__ import annotations

import unittest
import tempfile
from pathlib import Path

from cfdna_features import AnalysisConfig, analyze_sample


DATA = Path(__file__).resolve().parent / "data"


class PackageInterfaceTests(unittest.TestCase):
    def test_analyze_sample_returns_motif_features_with_recommended_defaults(self) -> None:
        result = analyze_sample(
            DATA / "toy.bam",
            DATA / "toy.fa",
            config=AnalysisConfig(reference_backend="pysam"),
        )

        self.assertEqual(result.motifs.total, 3)
        self.assertAlmostEqual(sum(result.motifs.frequencies), 1.0)
        self.assertEqual(sum(result.motifs.counts_by_motif.values()), 3)
        self.assertIsNone(result.tss)

    def test_analyze_sample_can_add_single_end_tss_features(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "tss.bed"
            bed_path.write_text("chr1\t10\t11\tGENE1\t0\t+\n", encoding="utf-8")
            result = analyze_sample(
                DATA / "toy.bam",
                DATA / "toy.fa",
                tss_bed=bed_path,
                config=AnalysisConfig(
                    reference_backend="pysam",
                    tss_window=5,
                    tss_mid_start=-1,
                    tss_mid_end=1,
                ),
            )

        self.assertIsNotNone(result.tss)
        self.assertEqual(list(result.tss.relative_positions), list(range(-5, 6)))
        self.assertEqual(result.tss.mid_coverage, 8)
        self.assertGreater(result.tss.mid_to_background_ratio, 1.0)


if __name__ == "__main__":
    unittest.main()
