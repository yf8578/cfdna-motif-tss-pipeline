from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import pysam

from cfdna_features.motif import count_end_motifs, is_canonical_chrom


DATA = Path(__file__).resolve().parent / "data"


class MotifTests(unittest.TestCase):
    def test_canonical_chromosomes_support_ucsc_and_ensembl_names(self) -> None:
        for chrom in ("chr1", "chr22", "chrX", "chrY", "chrM", "1", "22", "X", "Y", "MT"):
            with self.subTest(chrom=chrom):
                self.assertTrue(is_canonical_chrom(chrom))
        self.assertFalse(is_canonical_chrom("chr1_KI270706v1_random"))

    def test_recommended_defaults_keep_three_toy_reads(self) -> None:
        _, counts, stats = count_end_motifs(
            DATA / "toy.bam",
            DATA / "toy.fa",
            reference_backend="pysam",
        )

        self.assertEqual(sum(counts), 3)
        self.assertEqual(stats["motif_records"], 3)

    def test_bam_fasta_contig_mismatch_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = Path(tmpdir) / "wrong.fa"
            fasta.write_text(">chr2\n" + "ACGT" * 100 + "\n", encoding="utf-8")
            pysam.faidx(str(fasta))

            with self.assertRaisesRegex(ValueError, "BAM contigs missing from FASTA"):
                count_end_motifs(
                    DATA / "toy.bam",
                    fasta,
                    reference_backend="pysam",
                )


if __name__ == "__main__":
    unittest.main()
