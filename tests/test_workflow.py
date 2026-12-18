"""Synthetic regression and command-line checks."""
import gzip
import subprocess
import sys
import tempfile
import unittest
from io import StringIO
from pathlib import Path

from scripts.classify_segments import classify, category
from scripts.compare_go import compare
from scripts.merge_references import merge

GFA = Path("examples/input/mini.gfa").read_text()
GO = Path("examples/input/go.tsv").read_text()


class Workflow(unittest.TestCase):
    def test_thresholds(self):
        self.assertEqual([category(i, 7, 5) for i in range(8)],
                         ["unobserved", "cloud", "shell", "shell", "shell",
                          "soft-only", "soft-only", "hard-core"])

    def test_panel_expansion(self):
        extra = "".join(f"W\t{x}\t0\tchr1\t0\t4\t>1>5\n"
                        for x in ("Eri_fulvus", "Eri_rufipilus"))
        self.assertEqual(list(classify(StringIO(GFA + extra), "panc"))[2][-2], "shell")

    def test_union(self):
        extra = "W\tNp-XR\t1\tchr2\t0\t4\t<5<1\tXX:Z:tag\n"
        self.assertEqual(list(classify(StringIO(GFA + extra), "pan1")),
                         list(classify(StringIO(GFA), "pan1")))

    def test_missing_walk(self):
        row = list(classify(StringIO(GFA + "S\t6\t*\tLN:i:12\n"), "pan1"))[-1]
        self.assertEqual((row[1], row[-2]), (12, "unobserved"))

    def test_bad_records(self):
        for extra in ("S\t1\tA", "S\tx\t*", "W\tKK3\t0\tc\t0\t1\t>bad",
                      "W\tKK3\t0\tc\t0\t1\t>>1", "S\tx\tAC\tLN:i:1"):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                list(classify(StringIO(GFA + extra), "pan1"))

    def test_missing_sample(self):
        with self.assertRaises(ValueError):
            list(classify(StringIO(GFA), "panc"))

    def test_reference_pairs(self):
        lengths = "genotipo\tbases_distintas_no_grafo\nNp-X\t5\nNp-XR\t4\nLA-Purple\t5\nLA-PurpleR\t2\n"
        pairs = "genotipo_A\tgenotipo_B\tbases_intersecao\tbases_uniao\nNp-X\tNp-XR\t3\t6\nLA-PurpleR\tLA-Purple\t2\t5\n"
        self.assertEqual(merge(StringIO(lengths), StringIO(pairs)), {"Np-X": 6, "LA-Purple": 5})
        with self.assertRaises(ValueError):
            merge(StringIO(lengths), StringIO(pairs.replace("3\t6", "3\t9")))

    def test_go(self):
        self.assertEqual(compare(StringIO(GO)), (1, 1, 1, 3))
        with self.assertRaises(ValueError):
            compare(StringIO(GO.replace("< 1e-10", "< 0.5")))

    def test_commands(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample.gfa.gz"
            path.write_bytes(gzip.compress(GFA.encode()))
            for script, args, expected in [
                ("classify_segments", [path, "--panel", "pan1"], "matrix"),
                ("compare_go", ["examples/input/go.tsv"], "go"),
            ]:
                result = subprocess.check_output([sys.executable, f"scripts/{script}.py", *args], text=True)
                self.assertEqual(result, Path(f"examples/expected_output/{expected}.tsv").read_text())
