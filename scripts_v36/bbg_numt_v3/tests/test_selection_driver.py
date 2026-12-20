"""Integration test: run_selection_corrected.sh end to end on a synthetic 16,643-column alignment."""
import os
import random
import subprocess
import tempfile
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPT = os.path.join(ROOT, "run_selection_corrected.sh")
W = 16643


def make_aln(path, gap_col=None, n=4, seed=3):
    rnd = random.Random(seed)
    base = [rnd.choice("ACGT") for _ in range(W)]
    with open(path, "w") as fh:
        for i in range(n):
            s = base[:]
            for _ in range(15):
                s[rnd.randrange(W)] = rnd.choice("ACGT")
            if gap_col and i % 2 == 0:
                s[gap_col - 1] = "-"
            fh.write(f">an{i}\n{''.join(s)}\n")


def run(*args):
    return subprocess.run(["bash", SCRIPT, *args], capture_output=True, text=True)


class Driver(unittest.TestCase):
    def test_end_to_end_with_gap_in_trna_his(self):
        with tempfile.TemporaryDirectory() as d:
            aln, out = os.path.join(d, "a.fa"), os.path.join(d, "out")
            make_aln(aln, gap_col=11562)             # inside tRNA-His (11,546-11,616)
            r = run(aln, out)
            self.assertEqual(r.returncode, 0, r.stderr)
            for f in ("frame_check.txt", "variant_codons.txt", "dnds.csv", "pooled_dnds.txt"):
                self.assertTrue(os.path.exists(os.path.join(out, f)), f)
            self.assertIn("ND5", open(os.path.join(out, "dnds.csv")).read())
            self.assertIn("TOTAL", open(os.path.join(out, "variant_codons.txt")).read())

    def test_gap_inside_nd5_stops_before_any_statistic(self):
        with tempfile.TemporaryDirectory() as d:
            aln, out = os.path.join(d, "a.fa"), os.path.join(d, "out")
            make_aln(aln, gap_col=12000)             # inside ND5
            r = run(aln, out)
            self.assertNotEqual(r.returncode, 0)
            self.assertFalse(os.path.exists(os.path.join(out, "dnds.csv")))

    def test_refuses_nonempty_outdir_and_bad_width(self):
        with tempfile.TemporaryDirectory() as d:
            aln, out = os.path.join(d, "a.fa"), os.path.join(d, "out")
            make_aln(aln)
            os.makedirs(out)
            open(os.path.join(out, "keep"), "w").close()
            self.assertEqual(run(aln, out).returncode, 73)
            self.assertEqual(run(aln, os.path.join(d, "o2"), "16 643; rm -rf x").returncode, 64)

    def test_wrong_width_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "a.fa")
            make_aln(aln)
            r = run(aln, os.path.join(d, "o3"), "16642")
            self.assertNotEqual(r.returncode, 0)


if __name__ == "__main__":
    unittest.main()
