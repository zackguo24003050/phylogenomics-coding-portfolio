"""Exercise the public tools with invented coordinates only."""

import importlib.util
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
spec = importlib.util.spec_from_file_location(
    "sampler", SCRIPTS / "sample_stratified_loci.py"
)
sampler = importlib.util.module_from_spec(spec)
spec.loader.exec_module(sampler)


class IntervalTests(unittest.TestCase):
    def run_tool(self, name, *args):
        return subprocess.run(
            [sys.executable, str(SCRIPTS / name), *map(str, args)],
            text=True, capture_output=True,
        )

    def test_quota_rounding(self):
        quotas, _ = sampler.proportional_quotas({"toyA": 5, "toyB": 3}, 5)
        self.assertEqual(quotas, {"toyA": 3, "toyB": 2})
        with self.assertRaises(ValueError):
            sampler.proportional_quotas({"toyA": 2}, 3)

    def test_selection_sampling_and_validation(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            partition = root / "partition.bed"
            candidates = root / "candidates.bed"
            partition.write_text(
                "toyA\t0\t30\ntoyA\t40\t70\ntoyA\t80\t140\n"
                "toyB\t0\t25\ntoyB\t50\t75\n"
            )
            result = self.run_tool(
                "select_loci.py", "--bed", partition,
                "--output", candidates, "--summary", root / "selection.tsv",
                "--min-length", 20, "--max-length", 40, "--gap", 15,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            coordinates = [row.split("\t")[:3] for row in candidates.read_text().splitlines()]
            self.assertEqual(coordinates, [
                ["toyA", "0", "30"], ["toyA", "90", "130"],
                ["toyB", "0", "25"], ["toyB", "50", "75"],
            ])
            samples = [root / "sample1.bed", root / "sample2.bed"]
            for sample in samples:
                result = self.run_tool(
                    "sample_stratified_loci.py", "--input", candidates,
                    "--output", sample, "--summary", sample.with_suffix(".tsv"),
                    "--target", 3, "--seed", 7,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(samples[0].read_bytes(), samples[1].read_bytes())
            rows = samples[0].read_text().splitlines()
            self.assertEqual(len(set(rows)), 3)
            self.assertTrue(set(rows) <= set(candidates.read_text().splitlines()))
            result = self.run_tool(
                "validate_loci.py", "--partition", partition,
                "--loci", samples[0], "--min-length", 20,
                "--max-length", 40, "--gap", 15, "--expected", 3,
            )
            self.assertEqual(result.returncode, 0, result.stderr)

    def test_reject_locus_across_excluded_gap(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root / "partition.bed").write_text("toyA\t0\t30\ntoyA\t40\t70\n")
            (root / "loci.bed").write_text("toyA\t20\t50\n")
            result = self.run_tool(
                "validate_loci.py", "--partition", root / "partition.bed",
                "--loci", root / "loci.bed", "--min-length", 20,
                "--max-length", 40, "--gap", 0,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("outside one contiguous partition interval", result.stderr)


if __name__ == "__main__":
    unittest.main()
