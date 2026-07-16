from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from cfdna_features.tss import (
    TssSite,
    compute_tss_coverage,
    load_tss_bed,
    write_tss_outputs,
)


TOY_BAM = Path(__file__).resolve().parent / "data" / "toy.bam"


class TssCoverageTests(unittest.TestCase):
    def test_legacy_expanded_tss_bed_uses_midpoint_and_last_column_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "legacy.bed"
            bed_path.write_text(
                "chr1\t5\t16\t-\tlegacy1\tlegacy2\tGENE1\n", encoding="utf-8"
            )
            sites = load_tss_bed(bed_path)

        self.assertEqual((sites[0].tss0, sites[0].strand, sites[0].name), (10, "-", "GENE1"))

    def test_invalid_bed6_strand_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "invalid.bed"
            bed_path.write_text("chr1\t10\t11\tGENE1\t0\t.\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "strand"):
                load_tss_bed(bed_path)

    def test_invalid_tss_filter_values_are_rejected(self) -> None:
        sites = [TssSite("chr1", 10, "GENE1", "+")]
        with self.assertRaisesRegex(ValueError, "min_mapq"):
            compute_tss_coverage(
                TOY_BAM, sites, window=5, mid_start=-1, mid_end=1, min_mapq=256
            )
        with self.assertRaisesRegex(ValueError, "max_nm"):
            compute_tss_coverage(
                TOY_BAM, sites, window=5, mid_start=-1, mid_end=1, max_nm=-1
            )

    def test_single_end_alignment_spans_contribute_to_tss_coverage(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "tss.bed"
            bed_path.write_text("chr1\t10\t11\tGENE1\t0\t+\n", encoding="utf-8")

            sites = load_tss_bed(bed_path)
            result = compute_tss_coverage(
                bam_path=TOY_BAM,
                sites=sites,
                window=5,
                mid_start=-1,
                mid_end=1,
                min_mapq=15,
                max_nm=3,
            )

        self.assertEqual(result.valid_tss, 1)
        self.assertEqual(result.passing_reads, 3)
        self.assertEqual(result.coverage, [2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3])

    def test_negative_strand_profile_is_oriented_five_prime_to_three_prime(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "tss.bed"
            bed_path.write_text("chr1\t10\t11\tGENE1\t0\t-\n", encoding="utf-8")
            result = compute_tss_coverage(
                bam_path=TOY_BAM,
                sites=load_tss_bed(bed_path),
                window=5,
                mid_start=-1,
                mid_end=1,
                min_mapq=15,
                max_nm=3,
            )

        self.assertEqual(result.coverage, [3, 3, 3, 3, 3, 3, 2, 2, 2, 2, 2])

    def test_outputs_include_profile_gene_score_and_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            bed_path = tmp_path / "tss.bed"
            bed_path.write_text("chr1\t10\t11\tGENE1\t0\t+\n", encoding="utf-8")
            result = compute_tss_coverage(
                bam_path=TOY_BAM,
                sites=load_tss_bed(bed_path),
                window=5,
                mid_start=-1,
                mid_end=1,
                min_mapq=15,
                max_nm=3,
            )
            paths = write_tss_outputs(
                result=result,
                out_prefix=tmp_path / "toy",
                window=5,
                mid_start=-1,
                mid_end=1,
                group="all",
                sample="toy",
            )

            profile = paths["profile"].read_text(encoding="utf-8").splitlines()
            scores = paths["scores"].read_text(encoding="utf-8").splitlines()
            summary = paths["summary"].read_text(encoding="utf-8")

        self.assertEqual(profile[0], "relative_pos\tcoverage_sum\tmean_coverage\tcoverage_cpm")
        self.assertIn("GENE1\tchr1\t10\t+\t8\t1000000.0", scores[1])
        self.assertIn("valid_tss\t1", summary)


if __name__ == "__main__":
    unittest.main()
