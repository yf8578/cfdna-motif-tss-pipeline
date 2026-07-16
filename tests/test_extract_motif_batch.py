from __future__ import annotations

import csv
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from extract_motif_batch import _atomic_text_writer, _output_directory_lock


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data"
SCRIPT = ROOT / "extract_motif_batch.py"


class ExtractMotifBatchTests(unittest.TestCase):
    def test_output_directory_lock_rejects_a_concurrent_batch(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            output_dir = Path(tmpdir)
            with _output_directory_lock(output_dir):
                with self.assertRaisesRegex(OSError, "already locked"):
                    with _output_directory_lock(output_dir):
                        self.fail("a second batch acquired the same output lock")

    def test_output_writers_do_not_follow_precreated_symlinks(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            output_dir = Path(tmpdir)
            target = output_dir / "target.txt"
            target.write_text("do not modify", encoding="utf-8")
            lock_path = output_dir / ".cfdna_motif_batch.lock"
            lock_path.symlink_to(target)
            with self.assertRaises(OSError):
                with _output_directory_lock(output_dir):
                    self.fail("a symlink was accepted as the output lock")
            self.assertEqual(target.read_text(encoding="utf-8"), "do not modify")

            lock_path.unlink()
            predictable = output_dir / f".result.tsv.{os.getpid()}.tmp"
            predictable.symlink_to(target)
            with _atomic_text_writer(output_dir / "result.tsv") as handle:
                handle.write("new result")
            self.assertEqual(target.read_text(encoding="utf-8"), "do not modify")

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
            frequency_matrix = workdir / "results" / "motif.4mer.frequency_matrix.tsv"
            count_matrix = workdir / "results" / "motif.4mer.count_matrix.tsv"
            batch_summary = workdir / "results" / "motif.4mer.batch_summary.tsv"
            self.assertEqual(completed.returncode, 0, completed.stderr)
            self.assertTrue(motif_path.exists())
            self.assertTrue(summary_path.exists())
            self.assertTrue(frequency_matrix.exists())
            self.assertTrue(count_matrix.exists())
            self.assertTrue(batch_summary.exists())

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
            self.assertIn("software_version\t0.2.0", summary)
            self.assertIn(f"bam_size\t{(DATA / 'toy.bam').stat().st_size}", summary)
            self.assertIn("filtered_low_mapq\t1", summary)

            with frequency_matrix.open(encoding="utf-8") as handle:
                matrix_rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(matrix_rows[0]["sample"], "toy")
            self.assertEqual(len(matrix_rows[0]), 257)

            batch_text = batch_summary.read_text(encoding="utf-8")
            self.assertIn("toy\tsucceeded", batch_text)
            self.assertIn("software_version", batch_text.splitlines()[0])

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
            batch_summary = (
                output_dir / "motif.4mer.batch_summary.tsv"
            ).read_text(encoding="utf-8")
            self.assertIn("toy\tfailed", batch_summary)
            self.assertIn("BAM not found", batch_summary)

    def test_skip_existing_reuses_only_matching_complete_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            relative_bam = os.path.relpath(DATA / "toy.bam", workdir.resolve())
            input_path.write_text(f"toy\t{relative_bam}\n", encoding="utf-8")
            output_dir = workdir / "results"
            command = [
                sys.executable,
                str(SCRIPT),
                "-i",
                str(input_path),
                "-r",
                str(DATA / "toy.fa"),
                "-o",
                str(output_dir),
                "--reference-backend",
                "pysam",
            ]
            first = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
            self.assertEqual(first.returncode, 0, first.stderr)
            summary_path = output_dir / "toy.motif.4mer.summary.tsv"
            original_mtime = summary_path.stat().st_mtime_ns

            second = subprocess.run(
                [*command, "--skip-existing"],
                cwd=ROOT,
                text=True,
                capture_output=True,
            )

            self.assertEqual(second.returncode, 0, second.stderr)
            self.assertIn("[SKIPPED] toy", second.stdout)
            self.assertEqual(summary_path.stat().st_mtime_ns, original_mtime)
            batch_summary = (
                output_dir / "motif.4mer.batch_summary.tsv"
            ).read_text(encoding="utf-8")
            self.assertIn("toy\tskipped", batch_summary)

            changed = subprocess.run(
                [*command, "--skip-existing", "--min-mapq", "30"],
                cwd=ROOT,
                text=True,
                capture_output=True,
            )
            self.assertEqual(changed.returncode, 0, changed.stderr)
            self.assertIn("[OK] toy", changed.stdout)
            self.assertIn(
                "min_mapq\t30", summary_path.read_text(encoding="utf-8")
            )

    def test_workers_process_multiple_samples_and_preserve_input_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            input_path.write_text(
                f"first\t{DATA / 'toy.bam'}\nsecond\t{DATA / 'toy.bam'}\n",
                encoding="utf-8",
            )
            output_dir = workdir / "results"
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
                    "--reference-backend",
                    "pysam",
                    "--workers",
                    "2",
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )

            self.assertEqual(completed.returncode, 0, completed.stderr)
            with (output_dir / "motif.4mer.frequency_matrix.tsv").open(
                encoding="utf-8"
            ) as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual([row["sample"] for row in rows], ["first", "second"])

    def test_case_distinct_sample_names_that_share_an_output_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            input_path.write_text(
                f"SampleA\t{DATA / 'toy.bam'}\n"
                f"samplea\t{DATA / 'toy.bam'}\n",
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
                ],
                cwd=ROOT,
                text=True,
                capture_output=True,
                check=False,
            )
            self.assertEqual(completed.returncode, 2)
            self.assertIn("duplicate", completed.stdout.lower())

    def test_skip_existing_recomputes_truncated_or_nonfinite_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            workdir = Path(tmpdir)
            input_path = workdir / "samples.tsv"
            input_path.write_text(f"toy\t{DATA / 'toy.bam'}\n", encoding="utf-8")
            output_dir = workdir / "results"
            command = [
                sys.executable,
                str(SCRIPT),
                "-i",
                str(input_path),
                "-r",
                str(DATA / "toy.fa"),
                "-o",
                str(output_dir),
                "--reference-backend",
                "pysam",
            ]
            first = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
            self.assertEqual(first.returncode, 0, first.stderr)
            summary_path = output_dir / "toy.motif.4mer.summary.tsv"
            summary_lines = summary_path.read_text(encoding="utf-8").splitlines()
            summary_path.write_text(
                "\n".join(
                    line
                    for line in summary_lines
                    if not line.startswith("filtered_low_mapq\t")
                )
                + "\n",
                encoding="utf-8",
            )

            truncated = subprocess.run(
                [*command, "--skip-existing"],
                cwd=ROOT,
                text=True,
                capture_output=True,
            )
            self.assertEqual(truncated.returncode, 0, truncated.stderr)
            self.assertIn("[OK] toy", truncated.stdout)

            motif_path = output_dir / "toy.motif.4mer.tsv"
            motif_text = motif_path.read_text(encoding="utf-8")
            motif_path.write_text(
                motif_text.replace("\t0.0\n", "\tnan\n", 1),
                encoding="utf-8",
            )
            nonfinite = subprocess.run(
                [*command, "--skip-existing"],
                cwd=ROOT,
                text=True,
                capture_output=True,
            )
            self.assertEqual(nonfinite.returncode, 0, nonfinite.stderr)
            self.assertIn("[OK] toy", nonfinite.stdout)


if __name__ == "__main__":
    unittest.main()
