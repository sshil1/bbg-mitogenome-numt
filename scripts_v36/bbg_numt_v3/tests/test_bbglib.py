import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
import bbglib as B  # noqa: E402

MT = "NC_005044.2"
HAVE_MAFFT = shutil.which("mafft") is not None
HAVE_AWK = shutil.which("awk") is not None


def rnd(n, seed):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


class TestIds(unittest.TestCase):
    def test_good(self):
        for x in ["803m", "4lb__f_", "Hir_13_m_", "4_Female", "a.b-c"]:
            self.assertEqual(B.safe_id(x), x)

    def test_bad(self):
        for x in ["", "a b", "a;rm", "$(id)", "../x", "a/b", "`x`", "x\ny", "-rf", "a" * 65]:
            with self.assertRaises(ValueError, msg=x):
                B.safe_id(x)


class TestSeqOps(unittest.TestCase):
    def test_revcomp(self):
        self.assertEqual(B.revcomp("AACG"), "CGTT")

    def test_rotate_back_roundtrip(self):
        s = rnd(1000, 1)
        sh = 300
        rot = s[sh:] + s[:sh]
        self.assertEqual(B.rotate_back(rot, sh), s)

    def test_orient_rotation_and_strand(self):
        ref = rnd(5000, 2)
        for start in (0, 1234, 4999):
            rot = ref[start:] + ref[:start]
            self.assertEqual(B.orient_to(ref, rot), ref)
            self.assertEqual(B.orient_to(ref, B.revcomp(rot)), ref)

    def test_orient_no_anchor(self):
        with self.assertRaises(ValueError):
            B.orient_to(rnd(3000, 3), rnd(3000, 4))

    def test_fasta_roundtrip_and_duplicate(self):
        with tempfile.TemporaryDirectory() as t:
            p = os.path.join(t, "a.fa")
            B.write_fasta(p, {"x": "ACGT" * 50, "y": "TTTT"})
            self.assertEqual(B.read_fasta(p), {"x": "ACGT" * 50, "y": "TTTT"})
            with open(p, "a") as fh:
                fh.write(">x\nAC\n")
            with self.assertRaises(ValueError):
                B.read_fasta(p)


class TestNumtLoci(unittest.TestCase):
    PAF_LINES = [
        # q, qlen, qs, qe, strand, t, tlen, ts, te, nmatch, block, mapq
        (MT, 16643, 0, 400, "+", "chr1", 100000, 5000, 5400, 380, 400, 0),     # passes 100/0.80
        (MT, 16643, 380, 700, "+", "chr1", 100000, 5380, 5700, 300, 320, 0),   # overlaps -> merge
        (MT, 16643, 5000, 5090, "+", "chr2", 50000, 100, 190, 88, 90, 0),      # too short
        (MT, 16643, 9000, 9300, "+", "chr3", 80000, 10, 310, 200, 300, 0),     # id .667 -> fails 0.80
        (MT, 16643, 100, 400, "+", MT, 16643, 100, 400, 300, 300, 60),         # the mt itself
        (MT, 16643, 12000, 12150, "+", "chr2", 50000, 40, 190, 140, 150, 0),   # near contig start
    ]

    def _write(self, t):
        p = os.path.join(t, "x.paf")
        with open(p, "w") as fh:
            for r in self.PAF_LINES:
                fh.write("\t".join(map(str, r)) + "\n")
        return p

    def test_python_rule(self):
        with tempfile.TemporaryDirectory() as t:
            hits = B.select_hits(B.parse_paf(self._write(t)), MT, 100, 0.80)
            self.assertEqual(len(hits), 3)
            self.assertEqual(B.numt_loci(hits, 300),
                             [("chr1", 4700, 6000), ("chr2", 0, 490)])

    @unittest.skipUnless(HAVE_AWK, "awk missing")
    def test_matches_repo_awk(self):
        """The Python rule must give the same loci as the awk one-liner in remap_mt_reads.sh."""
        awk = (r"""awk -F'\t' '$6!="%s" && $11>=100 && $10/$11>=0.80 { s=$8-300; if(s<0)s=0; print $6"\t"s"\t"($9+300) }' %s"""
               r""" | sort -k1,1 -k2,2n"""
               r""" | awk 'BEGIN{OFS="\t"} NR==1{c=$1;s=$2;e=$3;next} $1==c && $2<=e {if($3>e)e=$3; next} {print c,s,e; c=$1;s=$2;e=$3} END{if(NR)print c,s,e}'""")
        with tempfile.TemporaryDirectory() as t:
            p = self._write(t)
            out = subprocess.run(awk % (MT, p), shell=True, capture_output=True, text=True,
                                 executable="/bin/bash").stdout.strip().splitlines()
            ref = [tuple(l.split("\t")[:1]) + tuple(int(x) for x in l.split("\t")[1:]) for l in out]
            hits = B.select_hits(B.parse_paf(p), MT, 100, 0.80)
            self.assertEqual(B.numt_loci(hits, 300), ref)

    def test_threshold_monotone(self):
        with tempfile.TemporaryDirectory() as t:
            hits = B.parse_paf(self._write(t))
            n_loose = len(B.numt_loci(B.select_hits(hits, MT, 50, 0.60), 300))
            n_strict = len(B.numt_loci(B.select_hits(hits, MT, 300, 0.95), 300))
            self.assertGreaterEqual(n_loose, n_strict)

    def test_mt_coverage(self):
        with tempfile.TemporaryDirectory() as t:
            hits = B.select_hits(B.parse_paf(self._write(t)), MT, 100, 0.80)
            cov = B.mt_coverage(hits, 16643)
            self.assertEqual(cov[0], 1)       # first hit
            self.assertEqual(cov[390], 2)     # overlap of two hits
            self.assertEqual(cov[800], 0)
            self.assertEqual(cov[12100], 1)


class TestConsensusHelpers(unittest.TestCase):
    def setUp(self):
        base = rnd(600, 7)
        self.seqs = {}
        for i in range(10):
            s = list(base)
            if i < 6:
                s[49] = "R"      # pos 50: mixed in 6/10
            if i < 2:
                s[99] = "Y"      # pos 100: mixed in 2/10
            if i == 9:
                s[200] = "N"
            self.seqs["a%d" % i] = "".join(s)

    def test_recurrent(self):
        self.assertEqual(B.recurrent_mixed(self.seqs, 0.5), [(50, 6)])
        self.assertEqual([p for p, _ in B.recurrent_mixed(self.seqs, 0.2)], [50, 100])
        self.assertEqual(B.recurrent_mixed(self.seqs, 0.2, min_animals=3), [(50, 6)])

    def test_mask(self):
        m = B.mask_positions(self.seqs, [50])
        self.assertTrue(all(s[49] == "N" for s in m.values()))
        self.assertEqual(m["a0"][:49], self.seqs["a0"][:49])

    def test_cohort_metrics_known(self):
        seqs = {"a": "AAAAAAAAAA", "b": "AAAAAAAAAT", "c": "AAAAAAAATT", "d": "AAAAAAAANN"}
        m = B.cohort_metrics(seqs, first=5)
        self.assertEqual(m["variable_sites"], 2)
        self.assertEqual(m["variable_sites_1_5"], 0)
        # pairs: ab 1, ac 2, ad 0 (N), bc 1, bd 0 (pos10 N), cd 0 ; comparable: 10,10,8 ... computed by hand below
        # ab: diffs 1 /10 ; ac: 2/10 ; ad: 0/8 ; bc: 1/10 ; bd: 0/8 ; cd: 0/8
        self.assertAlmostEqual(m["pi"], 4 / 54)
        self.assertAlmostEqual(m["mean_N_per_animal"], 0.5)

    def test_compare_to_hifi(self):
        cons = "ACGTRNACGT"
        hifi = ["A", "C", "G", "T", "A", "A", "-", "C", "G", "A"]   # last base differs; gap at 7
        r = B.compare_to_hifi(cons, hifi)
        self.assertEqual(r["subs"], [(10, "T", "A")])
        self.assertEqual(r["ambig_compatible"], 1)
        self.assertEqual(r["N_vs_base"], 1)
        self.assertEqual(r["gap_in_hifi"], [7])
        self.assertEqual(r["comparable"], 7)


@unittest.skipUnless(HAVE_MAFFT, "mafft missing")
class TestProjection(unittest.TestCase):
    def test_project_with_rotation_snp_and_deletion(self):
        ref = rnd(4000, 11)
        other = list(ref)
        snp = "A" if ref[1500] != "A" else "C"
        other[1500] = snp                                    # SNP at 1501
        del other[2500]                                      # deletion at 2501
        other = "".join(other)
        other = other[900:] + other[:900]                    # rotated
        proj, n_ins = B.project_onto(ref, other)
        self.assertEqual(len(proj), 4000)
        self.assertEqual(n_ins, 0)
        self.assertEqual(proj[1500], snp)                    # SNP lands on the right ref position
        self.assertIn("-", proj[2495:2506])                  # deletion shows as a gap near 2501
        diffs = [i + 1 for i, (a, b) in enumerate(zip(ref, proj)) if a != b]
        self.assertLessEqual(len(diffs), 3)                  # SNP + gap (+ at most one shifted base)
        self.assertEqual(sum(1 for x in proj if x == "-"), 1)


if __name__ == "__main__":
    unittest.main()
