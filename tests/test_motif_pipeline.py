from __future__ import annotations

import tempfile
import unittest
import subprocess
import sys
from pathlib import Path

import pysam

try:
    from motif_pipeline.end_motif_utils import count_end_motifs, is_canonical_chrom
    from motif_pipeline.end_motif_batch import (
        validate_frequency_table,
        validate_unique_output_paths,
    )
except ImportError:  # Standalone repository root
    from end_motif_utils import count_end_motifs, is_canonical_chrom
    from end_motif_batch import validate_frequency_table, validate_unique_output_paths


TOY_BAM = Path(__file__).resolve().parent / "data" / "toy.bam"
TOY_FASTA = Path(__file__).resolve().parent / "data" / "toy.fa"
PIPELINE = Path(__file__).resolve().parents[1] / "end_motif_batch.py"


class MotifPipelineTests(unittest.TestCase):
    def test_single_bam_cli_computes_features_with_recommended_defaults(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            completed = subprocess.run(
                [
                    sys.executable,
                    str(PIPELINE),
                    "--bam",
                    str(TOY_BAM),
                    "--sample",
                    "toy",
                    "--group",
                    "all",
                    "--fasta",
                    str(TOY_FASTA),
                    "--outdir",
                    tmpdir,
                    "--workers",
                    "1",
                    "--reference-backend",
                    "pysam",
                ],
                capture_output=True,
                text=True,
            )
            freq_path = Path(tmpdir) / "all" / "toy" / "toy.end_motif.4mer.freq.tsv"
            freq_exists = freq_path.exists()
            total_motifs = 0
            if freq_exists:
                for line in freq_path.read_text(encoding="utf-8").splitlines()[1:]:
                    total_motifs += int(line.split("\t")[1])

        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertTrue(freq_exists)
        self.assertEqual(total_motifs, 3)

    def test_canonical_chromosomes_support_ucsc_and_ensembl_names(self) -> None:
        for chrom in ("chr1", "chr22", "chrX", "chrY", "chrM", "1", "22", "X", "Y", "MT"):
            with self.subTest(chrom=chrom):
                self.assertTrue(is_canonical_chrom(chrom))
        self.assertFalse(is_canonical_chrom("chr1_KI270706v1_random"))

    def test_bam_fasta_contig_mismatch_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = Path(tmpdir) / "wrong.fa"
            fasta.write_text(">chr2\n" + "ACGT" * 100 + "\n", encoding="utf-8")
            pysam.faidx(str(fasta))

            with self.assertRaisesRegex(ValueError, "BAM contigs missing from FASTA"):
                count_end_motifs(
                    str(TOY_BAM),
                    str(fasta),
                    min_mapq=15,
                    max_nm=3,
                    reference_backend="pysam",
                )

    def test_existing_frequency_file_must_be_complete(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            freq_path = Path(tmpdir) / "sample.freq.tsv"
            freq_path.write_text("incomplete\n", encoding="utf-8")
            self.assertFalse(validate_frequency_table(freq_path, k=4))

    def test_duplicate_sample_output_paths_are_rejected(self) -> None:
        tasks = [
            {"group": "all", "sample": "S1", "freq_path": "/tmp/S1.freq.tsv"},
            {"group": "all", "sample": "S1", "freq_path": "/tmp/S1.freq.tsv"},
        ]
        with self.assertRaisesRegex(ValueError, "Duplicate output path"):
            validate_unique_output_paths(tasks)


if __name__ == "__main__":
    unittest.main()
