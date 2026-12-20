"""Unit tests for lib/selection_tools.py (frame check, per-animal split, pooled dN/dS)."""
import csv
import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(os.path.dirname(HERE), "lib")
sys.path.insert(0, LIB)
import selection_tools as S  # noqa: E402

TOOL = os.path.join(LIB, "selection_tools.py")
# toy gene table: PCG "G1" 4..12 (H), tRNA-X 13..16, PCG "G2" 17..25 (H)
GENES = [
    {"Gene": "ND1", "Strand": "H", "Start": "4", "Stop": "12"},
    {"Gene": "tRNA-His", "Strand": "H", "Start": "13", "Stop": "16"},
    {"Gene": "ND2", "Strand": "H", "Start": "17", "Stop": "25"},
]
BASE = "AAA" + "ATGAAATTT" + "CCCC" + "ATGGGGCCC" + "T"          # 26 columns


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


class FrameCheck(unittest.TestCase):
    def test_good_alignment_passes(self):
        seqs = {"a": BASE, "b": BASE[:14] + "-" + BASE[15:]}    # gap inside tRNA-His
        r = S.check_frame(seqs, GENES, expected_width=26)
        self.assertEqual(r["errors"], [])
        self.assertEqual(r["gap_columns"], [15])

    def test_width_mismatch_fails(self):
        r = S.check_frame({"a": BASE}, GENES, expected_width=27)
        self.assertTrue(any("width" in e for e in r["errors"]))

    def test_gap_inside_pcg_fails(self):
        seqs = {"a": BASE, "b": BASE[:5] + "-" + BASE[6:]}     # col 6 is inside ND1
        r = S.check_frame(seqs, GENES, expected_width=26)
        self.assertTrue(any("ND1" in e for e in r["errors"]))

    def test_unequal_rows_fail(self):
        r = S.check_frame({"a": BASE, "b": BASE[:-1]}, GENES, expected_width=26)
        self.assertTrue(any("unequal" in e for e in r["errors"]))

    def test_empty_input_fails(self):
        r = S.check_frame({}, GENES, expected_width=26)
        self.assertTrue(r["errors"])

    def test_fixed_coordinates_on_ungapped_shift_downstream_genes(self):
        # why the aligned file must be used: removing one base upstream of ND2
        # moves ND2 by one position when coordinates are applied to the ungapped sequence
        ungapped = (BASE[:14] + BASE[15:])
        aligned = BASE[:14] + "-" + BASE[15:]
        nd2_aligned = aligned[16:25]
        nd2_ungapped = ungapped[16:25]
        self.assertEqual(nd2_aligned, "ATGGGGCCC")
        self.assertNotEqual(nd2_ungapped, nd2_aligned)


class Fasta(unittest.TestCase):
    def test_read_fasta_rejects_duplicates(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.fa")
            write(p, ">a\nAC\n>a\nAC\n")
            with self.assertRaises(ValueError):
                S.read_fasta(p)

    def test_read_fasta_rejects_bad_characters(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.fa")
            write(p, ">a\nAC1T\n")
            with self.assertRaises(ValueError):
                S.read_fasta(p)

    def test_read_fasta_uppercases_and_joins(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "x.fa")
            write(p, ">a desc\nac\ngt\n>b\nNN-R\n")
            self.assertEqual(S.read_fasta(p), {"a": "ACGT", "b": "NN-R"})


class Split(unittest.TestCase):
    def test_split_writes_one_file_per_animal(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "per")
            S.split_per_animal({"a": "AC-T", "b": "ACGT"}, out)
            self.assertEqual(sorted(os.listdir(out)), ["a.fasta", "b.fasta"])
            self.assertEqual(open(os.path.join(out, "a.fasta")).read(), ">a\nAC-T\n")

    def test_split_refuses_unsafe_ids(self):
        with tempfile.TemporaryDirectory() as d:
            for bad in ("../evil", "a/b", ".hidden", "a b", ""):
                with self.assertRaises(ValueError):
                    S.split_per_animal({bad: "ACGT"}, os.path.join(d, "per"))

    def test_split_refuses_existing_nonempty_dir(self):
        with tempfile.TemporaryDirectory() as d:
            out = os.path.join(d, "per")
            os.makedirs(out)
            write(os.path.join(out, "keep.txt"), "x")
            with self.assertRaises(FileExistsError):
                S.split_per_animal({"a": "ACGT"}, out)


class Pooled(unittest.TestCase):
    def test_pooled_dnds_is_weighted_mean_dN_over_weighted_mean_dS(self):
        rows = [
            {"Gene": "G1", "N_codons": "100", "dN": "0.01", "dS": "0.10"},
            {"Gene": "G2", "N_codons": "300", "dN": "0.02", "dS": "0.20"},
            {"Gene": "G3", "N_codons": "50", "dN": "NA", "dS": "NA"},
        ]
        r = S.pooled_dnds(rows)
        self.assertAlmostEqual(r["mean_dN"], (100 * 0.01 + 300 * 0.02) / 400)
        self.assertAlmostEqual(r["mean_dS"], (100 * 0.10 + 300 * 0.20) / 400)
        self.assertAlmostEqual(r["ratio"], r["mean_dN"] / r["mean_dS"])
        self.assertEqual(r["coding_bases"], 1200)
        self.assertEqual(r["genes_used"], 2)

    def test_pooled_dnds_zero_dS_gives_none(self):
        r = S.pooled_dnds([{"Gene": "G", "N_codons": "10", "dN": "0.0", "dS": "0.0"}])
        self.assertIsNone(r["ratio"])


class Cli(unittest.TestCase):
    def _files(self, d, seqs):
        fa = os.path.join(d, "aln.fasta")
        write(fa, "".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        gt = os.path.join(d, "genes.csv")
        with open(gt, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["No", "Gene", "Strand", "Start", "Stop"])
            w.writeheader()
            for i, g in enumerate(GENES):
                w.writerow({"No": i, **g})
        return fa, gt

    def test_cli_check_exit_codes(self):
        with tempfile.TemporaryDirectory() as d:
            fa, gt = self._files(d, {"a": BASE, "b": BASE[:14] + "-" + BASE[15:]})
            ok = subprocess.run([sys.executable, "-I", TOOL, "check", fa, gt, "--expected-width", "26"],
                                capture_output=True, text=True)
            self.assertEqual(ok.returncode, 0, ok.stderr)
            bad = subprocess.run([sys.executable, "-I", TOOL, "check", fa, gt, "--expected-width", "99"],
                                 capture_output=True, text=True)
            self.assertEqual(bad.returncode, 3)

    def test_cli_split_and_pooled(self):
        with tempfile.TemporaryDirectory() as d:
            fa, gt = self._files(d, {"a": BASE, "b": BASE})
            out = os.path.join(d, "per")
            r = subprocess.run([sys.executable, "-I", TOOL, "split", fa, out], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(sorted(os.listdir(out)), ["a.fasta", "b.fasta"])
            csvp = os.path.join(d, "dnds.csv")
            write(csvp, "Gene,N_codons,dN,dS\nG1,100,0.01,0.10\n")
            r = subprocess.run([sys.executable, "-I", TOOL, "pooled", csvp], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("pooled dN/dS", r.stdout)


class RealGeneTable(unittest.TestCase):
    """The shipped gene table puts ND5 downstream of the 11,559 poly-A run."""
    def test_shipped_gene_table_pcg_ranges(self):
        gt = os.path.join(os.path.dirname(HERE), "selection", "gene_table_803m_MITOS2.csv")
        if not os.path.exists(gt):
            self.skipTest("gene table not shipped")
        rows = S.read_gene_table(gt)
        by = {r["Gene"]: r for r in rows}
        for g in ("ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYTB"):
            self.assertIn(g, by)
        self.assertEqual((int(by["ND5"]["Start"]), int(by["ND5"]["Stop"])), (11739, 13568))
        self.assertLess(int(by["ND4"]["Stop"]), 11559)
        self.assertLess(11559, int(by["ND5"]["Start"]))


if __name__ == "__main__":
    unittest.main()
