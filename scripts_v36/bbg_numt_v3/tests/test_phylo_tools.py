"""Tests for lib/phylo_tools.py with tiny synthetic inputs (needs dendropy for the tree-summary test)."""
import csv
import importlib.util
import json
import os
import random
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "lib"))
import bbglib as B  # noqa: E402
import phylo_tools as P  # noqa: E402

HAVE_DP = importlib.util.find_spec("dendropy") is not None

L = 1200


def rnd_seq(seed, n=L):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


class TestBuildInputs(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="phy_")
        base = rnd_seq(1)
        self.final = {"a1": base, "a2": base[:100] + "G" + base[101:]}
        self.old = {"a1": base, "a2": base}
        self.alndir = os.path.join(self.tmp, "aln")
        os.makedirs(self.alndir)
        rc = B.revcomp(base[300:] + base[:300])              # a reference stored rotated AND reverse-complemented
        with open(os.path.join(self.alndir, "bbg_complete_raw.fasta"), "w") as fh:
            fh.write(">a1\n%s\n>a2\n%s\n>REF1.1 Capra hircus\n%s\n" % (base, base, rc))
        seg = base[200:800]
        with open(os.path.join(self.alndir, "bbg_dloop_raw.fasta"), "w") as fh:
            fh.write(">a1\n%s\n>a2\n%s\n>REF1.1\n%s\n" % (seg, seg, seg))
        with open(os.path.join(self.alndir, "bbg_world_aligned.fasta"), "w") as fh:
            fh.write(">a1\n%s\n>a2\n%s\n>REF1.1 x\n%s\n>KP677508.1 moth\n%s\n" % (base, base, "-" + rc, rc))
        B.write_fasta(os.path.join(self.tmp, "final.fa"), self.final)
        B.write_fasta(os.path.join(self.tmp, "old.fa"), self.old)

    def run_build(self, out, **kw):
        args = ["build-inputs", "--final", os.path.join(self.tmp, "final.fa"), "--alignments", self.alndir,
                "--old-consensus", os.path.join(self.tmp, "old.fa"), "--outdir", out, "--n", "2"]
        P.main(args)

    def test_inputs_use_final_sequences_and_orient_references(self):
        out = os.path.join(self.tmp, "out")
        self.run_build(out)
        comp = B.read_fasta(os.path.join(out, "complete_final_raw.fa"))
        self.assertEqual(comp["a2"], self.final["a2"])
        self.assertEqual(comp["REF1.1"], self.final["a1"])           # rotated + reverse-complemented reference restored
        dl = B.read_fasta(os.path.join(out, "dloop_final_raw.fa"))
        self.assertEqual(dl["a2"], self.final["a2"][200:800])          # sliced from the FINAL sequence
        self.assertIn("G", dl["a2"])
        world = B.read_fasta(os.path.join(out, "world_final_raw.fa"))
        self.assertNotIn("KP677508.1", world)                        # excluded
        self.assertEqual(world["REF1.1"], self.final["a1"])

    def test_dloop_is_sliced_from_the_gapped_aligned_final_when_given(self):
        # an indel before the D-loop (one base removed in the ungapped copy) must not shift the D-loop slice
        out = os.path.join(self.tmp, "outg")
        ung = dict(self.final)
        ung["a2"] = self.final["a2"][:150] + self.final["a2"][151:]            # 1-bp deletion at 151
        ali = dict(self.final)
        ali["a2"] = self.final["a2"][:150] + "-" + self.final["a2"][151:]
        B.write_fasta(os.path.join(self.tmp, "ung.fa"), ung)
        B.write_fasta(os.path.join(self.tmp, "ali.fa"), ali)
        P.main(["build-inputs", "--final", os.path.join(self.tmp, "ung.fa"), "--final-aligned", os.path.join(self.tmp, "ali.fa"),
                "--alignments", self.alndir, "--old-consensus", os.path.join(self.tmp, "old.fa"), "--outdir", out, "--n", "2"])
        dl = B.read_fasta(os.path.join(out, "dloop_final_raw.fa"))
        self.assertEqual(dl["a2"], self.final["a2"][200:800])                  # same segment as without the indel
        comp = B.read_fasta(os.path.join(out, "complete_final_raw.fa"))
        self.assertEqual(len(comp["a2"]), len(self.final["a2"]) - 1)           # complete genome keeps the real (shorter) sequence

    def test_aligned_final_must_match_ungapped_final(self):
        B.write_fasta(os.path.join(self.tmp, "ali.fa"), {"a1": self.final["a1"], "a2": self.final["a2"][:-1] + "A"})
        with self.assertRaises(SystemExit):                                     # same names, but a base was changed: refuse
            P.main(["build-inputs", "--final", os.path.join(self.tmp, "final.fa"), "--final-aligned", os.path.join(self.tmp, "ali.fa"),
                    "--alignments", self.alndir, "--old-consensus", os.path.join(self.tmp, "old.fa"),
                    "--outdir", os.path.join(self.tmp, "outx"), "--n", "2"])

    def test_refuses_to_overwrite_and_checks_count(self):
        out = os.path.join(self.tmp, "out2")
        self.run_build(out)
        with self.assertRaises(FileExistsError):
            self.run_build(out)
        with self.assertRaises(SystemExit):
            P.main(["build-inputs", "--final", os.path.join(self.tmp, "final.fa"), "--alignments", self.alndir,
                    "--old-consensus", os.path.join(self.tmp, "old.fa"), "--outdir", os.path.join(self.tmp, "o3"), "--n", "22"])

    def test_missing_animal_stops(self):
        B.write_fasta(os.path.join(self.tmp, "final.fa"), {"a1": self.final["a1"], "zz": self.final["a2"]})
        with self.assertRaises(SystemExit):
            self.run_build(os.path.join(self.tmp, "o4"))


@unittest.skipUnless(HAVE_DP, "needs dendropy")
class TestTreeSummary(unittest.TestCase):
    def test_summary_monophyly_and_haplogroups(self):
        tmp = tempfile.mkdtemp(prefix="phy_")
        nwk = "(((b1:0.001,b2:0.001):0.002,(rA1:0.01,rA2:0.01):0.01):0.01,(rB1:0.02,rU:0.02):0.01,rC:0.05);"
        tree = os.path.join(tmp, "t.nwk")
        open(tree, "w").write(nwk)
        animals = os.path.join(tmp, "an.txt")
        open(animals, "w").write("b1\nb2\n")
        labels = os.path.join(tmp, "lab.json")
        json.dump({"rA1": "A", "rA2": "A", "rB1": "B", "rU": "-", "rC": "G"}, open(labels, "w"))
        r = P.summarise_tree(tree, ["b1", "b2"], json.load(open(labels)), k=3)
        self.assertTrue(r["bbg_forms_split"])
        self.assertEqual(r["nonbbg_in_bbg_mrca"], [])
        self.assertEqual({x["haplogroup_nearest_labelled"] for x in r["rows"]}, {"A"})
        self.assertEqual(r["rows"][0]["nearest_ref"] in ("rA1", "rA2"), True)
        out = os.path.join(tmp, "o.tsv")
        P.main(["tree-summary", "--tree", tree, "--animals", animals, "--labels", labels, "--out", out])
        self.assertEqual(len(list(csv.DictReader(open(out), delimiter="\t"))), 2)

    def test_missing_tip_raises(self):
        tmp = tempfile.mkdtemp(prefix="phy_")
        tree = os.path.join(tmp, "t.nwk")
        open(tree, "w").write("((a:1,b:1):1,c:1);")
        with self.assertRaises(ValueError):
            P.summarise_tree(tree, ["a", "zz"], {}, 2)


if __name__ == "__main__":
    unittest.main()
