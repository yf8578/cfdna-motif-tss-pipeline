from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data"
SCRIPT = ROOT / "extract_motif_batch.py"


class ExtractMotifBatchTests(unittest.TestCase):
    def test_cli_reads_two_column_tsv_and_writes_sample_features(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            input_path.write_text(
                f"sample\tbam\n"
                f"toy\t{DATA / 'toy.bam'}\n",
                encoding="utf-8",
            )

            completed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "-i",
                    str(input_path),
                    "-r",
                    str(DATA / "toy.fa"),
                    "-o",
                    str(workdir / "results"),
                    "--reference-backend",
                    "pysam",
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )

            motif_path = workdir / "results" / "toy.motif.4mer.tsv"
            summary_path = workdir / "results" / "toy.motif.4mer.summary.tsv"
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertTrue(motif_path.exists())
            self.assertTrue(summary_path.exists())

            with motif_path.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 256)
            self.assertEqual(sum(int(row["count"]) for row in rows), 3)
            self.assertAlmostEqual(sum(float(row["frequency"]) for row in rows), 1.0)

            summary = summary_path.read_text(encoding="utf-8")
            self.assertIn("sample\ttoy", summary)
            self.assertIn("valid_motif_reads\t3", summary)
            self.assertIn("min_mapq\t20", summary)
            self.assertIn(f"reference_fasta\t{DATA / 'toy.fa'}", summary)

    def test_failed_rerun_removes_stale_sample_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            input_path.write_text("toy\tmissing.bam\n", encoding="utf-8")
            output_dir = workdir / "results"
            output_dir.mkdir()
            motif_path = output_dir / "toy.motif.4mer.tsv"
            summary_path = output_dir / "toy.motif.4mer.summary.tsv"
            motif_path.write_text("stale\n", encoding="utf-8")
            summary_path.write_text("stale\n", encoding="utf-8")

            completed = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "-i",
                    str(input_path),
                    "-r",
                    str(DATA / "toy.fa"),
                    "-o",
                    str(output_dir),
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )

            self.assertEqual(completed.returncode, 1)
            self.assertFalse(motif_path.exists())
            self.assertFalse(summary_path.exists())


if __name__ == "__main__":
    unittest.main()
