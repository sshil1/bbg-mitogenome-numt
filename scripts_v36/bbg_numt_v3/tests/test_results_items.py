"""Unit + integration tests for lib/results_items.py (written before the code, TDD)."""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(os.path.dirname(HERE), "lib")
sys.path.insert(0, LIB)
import results_items as R  # noqa: E402

TOOL = os.path.join(LIB, "results_items.py")
HAVE_MAFFT = shutil.which("mafft") is not None

# Toy frame (all H strand unless stated): 1-based columns
#  ND1 4..15  ATG AAA CCC TAA          (stop TAA)
#  tRNA-His 16..19  (a gap column is allowed here)
#  ND2 20..31 ATA GGG TTT TAG          (start ATA, stop TAG)
#  COX3 32..40 ATG AAA CCC T  -> 10 bases 32..41 (stop "T-")
#  ND6 (L) 42..53: reverse complement of ATG AAA CCC TAA
def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))

ND1 = "ATGAAACCCTAA"
ND2 = "ATAGGGTTTTAG"
COX3 = "ATGAAACCCT"
ND6 = rc("ATGAAAGGGTAA")
GENES = [
    {"Gene": "ND1", "Strand": "H", "Start": "4", "Stop": "15", "Start_codon": "ATG", "Stop_codon": "TAA"},
    {"Gene": "tRNA-Ser(AGY)", "Strand": "H", "Start": "16", "Stop": "19", "Start_codon": "-", "Stop_codon": "-"},
    {"Gene": "ND2", "Strand": "H", "Start": "20", "Stop": "31", "Start_codon": "ATA", "Stop_codon": "TAG"},
    {"Gene": "COX3", "Strand": "H", "Start": "32", "Stop": "41", "Start_codon": "ATG", "Stop_codon": "T-"},
    {"Gene": "ND6", "Strand": "L", "Start": "42", "Stop": "53", "Start_codon": "ATG", "Stop_codon": "TAA"},
]


def build(nd1=ND1, nd2=ND2, cox3=COX3, nd6=ND6, trna="GCGC"):
    return "AAA" + nd1 + trna + nd2 + cox3 + nd6 + "CCC"


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def fasta(d):
    return "".join(f">{k}\n{v}\n" for k, v in d.items())


class Organisation(unittest.TestCase):
    def setUp(self):
        self.seqs = {"a1": build(), "a2": build(), "a3": build(nd2="ATAGGGTTTTAA")}

    def test_clean_set_has_no_deviations(self):
        r = R.organisation(self.seqs, GENES, "a1")
        devs = [d for d in r["deviations"] if d[0] != "a3"]
        self.assertEqual(devs, [])

    def test_stop_codon_difference_is_reported_and_tallied(self):
        r = R.organisation(self.seqs, GENES, "a1")
        self.assertEqual(r["stop_tally"]["ND2"], {"TAG": 2, "TAA": 1})
        self.assertIn(("a3", "ND2", "stop", "TAA"), r["deviations"])

    def test_t_dash_stop_and_l_strand_are_handled(self):
        r = R.organisation(self.seqs, GENES, "a1")
        self.assertEqual(r["stop_tally"]["COX3"], {"T": 3})
        self.assertEqual(r["stop_tally"]["ND6"], {"TAA": 3})

    def test_ambiguous_base_counted_per_gene(self):
        s = dict(self.seqs)
        s["a2"] = build(nd1="ATGAAACNCTAA")
        r = R.organisation(s, GENES, "a1")
        self.assertEqual(r["nonacgt_genes"], {"ND1": 1})

    def test_rscu_counts_exclude_start_and_stop_and_complete_t_stop(self):
        r = R.organisation(self.seqs, GENES, "a1")
        # sense codons after the start codon, stop excluded: ND1 AAA CCC; ND2 GGG TTT; COX3 AAA CCC (T+AA = stop); ND6 AAA GGG
        self.assertEqual(r["codon_counts"]["AAA"], 3)
        self.assertEqual(r["codon_counts"]["CCC"], 2)
        self.assertEqual(r["codon_counts"]["GGG"], 2)
        self.assertEqual(r["codon_counts"]["TTT"], 1)
        self.assertEqual(sum(r["codon_counts"].values()), 8)

    def test_rscu_of_a_two_codon_family(self):
        r = R.organisation(self.seqs, GENES, "a1")
        # Lys: AAA only observed (AAG 0) -> RSCU(AAA) = 3 * 2 / 3 = 2.0
        self.assertAlmostEqual(r["rscu"]["AAA"], 2.0)
        self.assertAlmostEqual(r["rscu"]["AAG"], 0.0)

    def test_vertebrate_mito_code(self):
        self.assertEqual(R.CODE["ATA"], "M")
        self.assertEqual(R.CODE["TGA"], "W")
        self.assertEqual(R.CODE["AGA"], "*")
        self.assertEqual(R.CODE["AGG"], "*")

    def test_gap_column_inside_trna_is_removed_not_shifted(self):
        # insert one gap column inside the tRNA (column 18) in every row, as the poly-A fix does
        s = {k: v[:17] + "-" + v[17:] for k, v in self.seqs.items()}
        genes = [dict(g) for g in GENES]
        for g in genes:                                          # frame is 54 columns after one gap column
            if int(g["Start"]) >= 18:
                g["Start"], g["Stop"] = str(int(g["Start"]) + 1), str(int(g["Stop"]) + 1)
            elif g["Gene"].startswith("tRNA"):
                g["Stop"] = str(int(g["Stop"]) + 1)
        r = R.organisation(s, genes, "a1")
        self.assertEqual([d for d in r["deviations"] if d[0] != "a3"], [])

    def test_composition_and_skew(self):
        r = R.organisation({"x": "AACCGT"}, [], "x")
        c = r["composition"]
        self.assertAlmostEqual(c["A"], 2 / 6 * 100)
        self.assertAlmostEqual(c["AT_skew"], (2 - 1) / (2 + 1))
        self.assertAlmostEqual(c["GC_skew"], (1 - 2) / (1 + 2))

    def test_trna_variants(self):
        s = {"a1": build(), "a2": build(trna="GCGA")}
        r = R.organisation(s, GENES, "a1")
        self.assertEqual(sorted(r["trna_ser_agy"].items()), [("GCGA", ["a2"]), ("GCGC", ["a1"])])

    def test_unknown_reference_id_is_an_error(self):
        with self.assertRaises(ValueError):
            R.organisation(self.seqs, GENES, "nope")


@unittest.skipUnless(HAVE_MAFFT, "mafft not installed")
class HifiCompare(unittest.TestCase):
    def setUp(self):
        random.seed(7)
        self.hifi = "".join(random.choice("ACGT") for _ in range(600))

    def mutate(self, s, edits):
        s = list(s)
        for i, b in edits.items():
            s[i - 1] = b
        return "".join(s)

    def test_substitution_positions_in_both_coordinate_systems(self):
        alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
        cons = self.mutate(self.hifi, {100: alt[self.hifi[99]], 400: alt[self.hifi[399]]})
        r = R.hifi_compare(cons, self.hifi)
        self.assertEqual([(s[1], s[2]) for s in r["substitutions"]], [(100, 100), (400, 400)])
        self.assertEqual(r["comparable"], 600)

    def test_rotated_and_reverse_complemented_hifi(self):
        alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
        cons = self.mutate(self.hifi, {250: alt[self.hifi[249]]})
        for h, flipped in ((self.hifi[123:] + self.hifi[:123], False), (rc(self.hifi), True)):
            r = R.hifi_compare(cons, h)
            self.assertEqual(len(r["substitutions"]), 1)
            sub = r["substitutions"][0]
            self.assertEqual(sub[1], 250)                          # consensus position
            # bases are reported in the consensus orientation; the position is in the HiFi record as given
            rec_base = h[sub[2] - 1]
            self.assertEqual(rc(rec_base) if flipped else rec_base, sub[4])
            self.assertEqual(r["hifi_reverse_complemented"], flipped)
            self.assertEqual(r["comparable"], 600)

    def test_ambiguity_codes_are_not_substitutions_and_not_comparable(self):
        cons = self.mutate(self.hifi, {300: "N", 301: "R"})
        r = R.hifi_compare(cons, self.hifi)
        self.assertEqual(r["substitutions"], [])
        self.assertEqual(len(r["ambiguous"]), 2)
        self.assertEqual(r["comparable"], 598)

    def test_frame_column_uses_gapped_row(self):
        alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
        cons = self.mutate(self.hifi, {500: alt[self.hifi[499]]})
        # remove one base of the consensus after position 200 (like the poly-A fix) and keep a gap column in the row
        ungapped = cons[:200] + cons[201:]
        gapped = cons[:200] + "-" + cons[201:]
        r = R.hifi_compare(ungapped, self.hifi, cons_row=gapped)
        subs = r["substitutions"]
        self.assertEqual(len(subs), 1)
        self.assertEqual(subs[0][0], 500)       # column in the 600-column frame
        self.assertEqual(subs[0][1], 499)       # position in the ungapped consensus
        self.assertEqual(subs[0][2], 500)       # position in the HiFi record
        self.assertEqual(len(r["indels"]), 1)

    def test_refuses_sequences_with_no_anchor(self):
        with self.assertRaises(ValueError):
            R.hifi_compare("N" * 600, self.hifi)


class DloopAndBlast(unittest.TestCase):
    def test_unique_haplotypes_are_grouped_and_ungapped(self):
        seqs = {"a": "AC-GT", "b": "ACCGT", "c": "AC-GT", "d": "TTTTT"}
        groups = R.unique_haplotypes(seqs)
        self.assertEqual([(g[0], g[1]) for g in groups], [("ACGT", ["a", "c"]), ("ACCGT", ["b"]), ("TTTTT", ["d"])])

    def test_blast_summary_picks_best_hit_and_flags_exact(self):
        rows = [
            "H01_n2\tMK1.1\t99.5\t1200\t1210\t1\t1200\t1\t1200\t0.0\t2100\tCapra hircus mitochondrion",
            "H01_n2\tMK2.1\t98.0\t1210\t1210\t1\t1210\t1\t1210\t0.0\t2000\tCapra hircus other",
            "H02_n1\tMK3.1\t100.0\t1210\t1210\t1\t1210\t1\t1210\t0.0\t2236\tCapra hircus exact",
        ]
        s = R.summarise_blast(rows)
        self.assertEqual(s["H01_n2"]["subject"], "MK1.1")
        self.assertAlmostEqual(s["H01_n2"]["pident"], 99.5)
        self.assertFalse(s["H01_n2"]["exact"])
        self.assertTrue(s["H02_n1"]["exact"])

    def test_blast_summary_rejects_malformed_rows(self):
        with self.assertRaises(ValueError):
            R.summarise_blast(["only\tthree\tcolumns"])


class CommandLine(unittest.TestCase):
    def run_tool(self, *args):
        return subprocess.run([sys.executable, "-I", TOOL, *args], capture_output=True, text=True)

    def test_organisation_cli_writes_files_and_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "aln.fa")
            gt = os.path.join(d, "gt.csv")
            write(aln, fasta({"a1": build(), "a2": build()}))
            write(gt, "Gene,Strand,Start,Stop,Start_codon,Stop_codon\n" + "".join(
                f"{g['Gene']},{g['Strand']},{g['Start']},{g['Stop']},{g['Start_codon']},{g['Stop_codon']}\n" for g in GENES))
            out = os.path.join(d, "out")
            p = self.run_tool("organisation", aln, gt, "--ref", "a1", "--outdir", out, "--expected-width", str(len(build())))
            self.assertEqual(p.returncode, 0, p.stderr)
            for f in ("organisation_summary.txt", "rscu.tsv", "stop_codons_by_gene.tsv", "start_stop_deviations.tsv"):
                self.assertTrue(os.path.exists(os.path.join(out, f)), f)
            p2 = self.run_tool("organisation", aln, gt, "--ref", "a1", "--outdir", out, "--expected-width", str(len(build())))
            self.assertNotEqual(p2.returncode, 0)

    def test_organisation_cli_stops_on_wrong_width(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "aln.fa")
            gt = os.path.join(d, "gt.csv")
            write(aln, fasta({"a1": build()}))
            write(gt, "Gene,Strand,Start,Stop,Start_codon,Stop_codon\nND1,H,4,15,ATG,TAA\n")
            p = self.run_tool("organisation", aln, gt, "--ref", "a1", "--outdir", os.path.join(d, "o"), "--expected-width", "999")
            self.assertEqual(p.returncode, 3)

    def test_dloop_queries_cli(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "dl.fa")
            write(aln, fasta({"a": "AC-GT", "b": "ACCGT", "c": "AC-GT"}))
            out = os.path.join(d, "q")
            p = self.run_tool("dloop-queries", aln, "--outdir", out)
            self.assertEqual(p.returncode, 0, p.stderr)
            with open(os.path.join(out, "dloop_haplotypes.fasta")) as fh:
                q = fh.read()
            self.assertIn(">H01_n2", q)
            self.assertIn(">H02_n1", q)
            with open(os.path.join(out, "dloop_haplotype_members.tsv")) as fh:
                m = fh.read()
            self.assertIn("H01_n2\t2\ta,c", m)

    def test_unsafe_ids_are_rejected(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "dl.fa")
            write(aln, fasta({"../evil": "ACGT"}))
            p = self.run_tool("dloop-queries", aln, "--outdir", os.path.join(d, "q"))
            self.assertNotEqual(p.returncode, 0)
            self.assertFalse(os.path.exists(os.path.join(d, "evil")))

    @unittest.skipUnless(HAVE_MAFFT, "mafft not installed")
    def test_hifi_compare_cli(self):
        random.seed(3)
        hifi = "".join(random.choice("ACGT") for _ in range(500))
        cons = list(hifi)
        cons[199] = {"A": "C", "C": "G", "G": "T", "T": "A"}[hifi[199]]
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "aln.fa")
            hf = os.path.join(d, "hifi.fa")
            write(aln, fasta({"x1": "".join(cons), "x2": hifi}))
            write(hf, ">h\n" + hifi + "\n")
            out = os.path.join(d, "o")
            p = self.run_tool("hifi-compare", aln, hf, "--animal", "x1", "--outdir", out, "--label", "toy")
            self.assertEqual(p.returncode, 0, p.stderr)
            with open(os.path.join(out, "toy_hifi_comparison.txt")) as fh:
                txt = fh.read()
            self.assertIn("substitutions: 1", txt)
            self.assertIn("comparable sites: 500", txt)


class RnafoldAndBlastCli(unittest.TestCase):
    def test_rnafold_wrapper_parses_output(self):
        with tempfile.TemporaryDirectory() as d:
            fake = os.path.join(d, "RNAfold")
            write(fake, "#!/bin/sh\ncat > /dev/null\nprintf 'GCGC\\n(..)  ( -12.80)\\n'\n")
            os.chmod(fake, 0o755)
            self.assertEqual(R.fold_rnafold(fake, "GCGC"), ("(..)", -12.8))

    def test_rnafold_failure_is_an_error(self):
        with tempfile.TemporaryDirectory() as d:
            fake = os.path.join(d, "RNAfold")
            write(fake, "#!/bin/sh\nexit 2\n")
            os.chmod(fake, 0o755)
            with self.assertRaises(ValueError):
                R.fold_rnafold(fake, "GCGC")

    def test_blast_summary_cli(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "b.tsv")
            write(f, "H01_n1\tMK1.1\t99.1\t1200\t1210\t1\t1200\t1\t1200\t0.0\t2100\tCapra hircus\n")
            p = subprocess.run([sys.executable, "-I", TOOL, "blast-summary", f, "--outdir", os.path.join(d, "o")],
                               capture_output=True, text=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("identity of best hit: 99.1-99.1%", p.stdout)

    def test_blast_summary_cli_rejects_garbage(self):
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "b.tsv")
            write(f, "not a blast table\n")
            p = subprocess.run([sys.executable, "-I", TOOL, "blast-summary", f, "--outdir", os.path.join(d, "o")],
                               capture_output=True, text=True)
            self.assertEqual(p.returncode, 1)


class Hostile(unittest.TestCase):
    def run_tool(self, *args):
        return subprocess.run([sys.executable, "-I", TOOL, *args], capture_output=True, text=True)

    def test_missing_mafft_is_a_clean_error(self):
        with tempfile.TemporaryDirectory() as d:
            aln, hf = os.path.join(d, "a.fa"), os.path.join(d, "h.fa")
            seq = "ACGT" * 50
            write(aln, fasta({"x1": seq}))
            write(hf, ">h\n" + seq + "\n")
            p = self.run_tool("hifi-compare", aln, hf, "--animal", "x1", "--outdir", os.path.join(d, "o"),
                              "--label", "t", "--mafft", os.path.join(d, "no_such_mafft"))
            self.assertEqual(p.returncode, 1)
            self.assertNotIn("Traceback", p.stderr)

    def test_hifi_fasta_with_two_records_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            aln, hf = os.path.join(d, "a.fa"), os.path.join(d, "h.fa")
            write(aln, fasta({"x1": "ACGT" * 50}))
            write(hf, ">h1\n" + "ACGT" * 50 + "\n>h2\nACGT\n")
            p = self.run_tool("hifi-compare", aln, hf, "--animal", "x1", "--outdir", os.path.join(d, "o"), "--label", "t")
            self.assertEqual(p.returncode, 1)

    def test_label_with_path_characters_is_refused(self):
        with tempfile.TemporaryDirectory() as d:
            aln, hf = os.path.join(d, "a.fa"), os.path.join(d, "h.fa")
            write(aln, fasta({"x1": "ACGT" * 50}))
            write(hf, ">h\n" + "ACGT" * 50 + "\n")
            p = self.run_tool("hifi-compare", aln, hf, "--animal", "x1", "--outdir", os.path.join(d, "o"), "--label", "../x")
            self.assertEqual(p.returncode, 1)
            self.assertFalse(os.path.exists(os.path.join(d, "x_hifi_comparison.txt")))

    def test_invalid_characters_in_fasta_are_refused(self):
        with tempfile.TemporaryDirectory() as d:
            aln = os.path.join(d, "dl.fa")
            write(aln, ">a\nAC;GT\n")
            p = self.run_tool("dloop-queries", aln, "--outdir", os.path.join(d, "q"))
            self.assertEqual(p.returncode, 1)


if __name__ == "__main__":
    unittest.main()
