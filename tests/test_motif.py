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
        self.assertEqual(stats["filter_counts"]["low_mapq"], 1)
        self.assertEqual(stats["filter_counts"]["high_nm"], 1)
        self.assertEqual(stats["filter_counts"]["secondary"], 1)
        self.assertEqual(sum(stats["filter_counts"].values()), 3)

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

    def test_filter_statistics_explain_every_rejected_read(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp_path = Path(tmpdir)
            fasta = tmp_path / "filters.fa"
            fasta.write_text(
                ">chr1\n" + "A" * 50 + "N" + "A" * 49 + "\n",
                encoding="utf-8",
            )
            pysam.faidx(str(fasta))
            bam = tmp_path / "filters.bam"
            header = {
                "HD": {"VN": "1.6"},
                "SQ": [
                    {"SN": "chr1", "LN": 100},
                    {"SN": "chrUn", "LN": 100},
                ],
            }
            with pysam.AlignmentFile(bam, "wb", header=header) as handle:
                self._write_read(handle, "valid", 0, 0, 60, 0)
                self._write_read(handle, "duplicate", 0, 10, 60, 0, flag=1024)
                self._write_read(handle, "supplementary", 0, 15, 60, 0, flag=2048)
                self._write_read(handle, "low_mapq", 0, 20, 5, 0)
                self._write_read(handle, "high_nm", 0, 25, 60, 3)
                self._write_read(handle, "missing_nm", 0, 30, 60, None)
                self._write_read(handle, "noncanonical", 1, 0, 60, 0)
                self._write_read(handle, "ambiguous", 0, 49, 60, 0)
                self._write_read(handle, "boundary", 0, 98, 60, 0, length=2)
                unmapped = pysam.AlignedSegment(handle.header)
                unmapped.query_name = "unmapped"
                unmapped.query_sequence = "A" * 35
                unmapped.flag = 4
                unmapped.reference_id = -1
                unmapped.reference_start = -1
                unmapped.mapping_quality = 0
                handle.write(unmapped)

            _, counts, stats = count_end_motifs(
                bam,
                fasta,
                reference_backend="pysam",
            )

        self.assertEqual(sum(counts), 1)
        for reason in (
            "unmapped",
            "supplementary",
            "duplicate",
            "low_mapq",
            "high_nm",
            "missing_nm",
            "noncanonical_contig",
            "ambiguous_motif",
            "reference_boundary",
        ):
            with self.subTest(reason=reason):
                self.assertEqual(stats["filter_counts"][reason], 1)

    @staticmethod
    def _write_read(
        handle: pysam.AlignmentFile,
        name: str,
        reference_id: int,
        start: int,
        mapq: int,
        nm: int | None,
        *,
        flag: int = 0,
        length: int = 35,
    ) -> None:
        read = pysam.AlignedSegment(handle.header)
        read.query_name = name
        read.query_sequence = "A" * length
        read.flag = flag
        read.reference_id = reference_id
        read.reference_start = start
        read.mapping_quality = mapq
        read.cigar = ((0, length),)
        if nm is not None:
            read.set_tag("NM", nm)
        handle.write(read)


if __name__ == "__main__":
    unittest.main()
