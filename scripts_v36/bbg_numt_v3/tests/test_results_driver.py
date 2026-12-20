"""Integration test of run_results_items.sh on a synthetic 16,643-bp frame (no network, no BLAST)."""
import os
import random
import shutil
import subprocess
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
DRIVER = os.path.join(PKG, "run_results_items.sh")
N = 16643
GAP = 11567


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def fa(d):
    return "".join(f">{k}\n{v}\n" for k, v in d.items())


@unittest.skipUnless(shutil.which("mafft"), "mafft not installed")
class Driver(unittest.TestCase):
    def setUp(self):
        random.seed(11)
        self.tmp = tempfile.mkdtemp()
        base = [random.choice("ACGT") for _ in range(N)]
        ids = ["803m", "814m", "2183f", "116f"]
        rows = {}
        for k in ids:
            s = list(base)
            for _ in range(3):
                i = random.randrange(12000, 16000)
                s[i] = random.choice("ACGT")
            rows[k] = s
        final = {k: "".join(v[:GAP - 1]) + "-" + "".join(v[GAP:]) for k, v in rows.items()}
        self.root = os.path.join(self.tmp, "root")
        os.makedirs(self.root)
        fu = os.path.join(self.root, "07_followup")
        write(os.path.join(fu, "polyA_fix", "final_polyA_aligned.fasta"), fa(final))
        write(os.path.join(fu, "dloop22_polyA_aligned.fasta"), fa({k: v[15433:] for k, v in final.items()}))
        write(os.path.join(self.root, "03_arms", "A_conventional.fasta"), fa({k: "".join(v) for k, v in rows.items()}))
        for q in (20, 30):
            write(os.path.join(self.root, "03_arms", f"B_q{q}.fasta"),
                  fa({k: "".join(v[:5000]) + "N" * 50 + "".join(v[5050:]) for k, v in rows.items()}))
        hifi = final["803m"].replace("-", "")
        write(os.path.join(self.tmp, "hifi.fasta"), ">hifi\n" + hifi + "\n")
        self.cfg = os.path.join(self.tmp, "config.env")
        write(self.cfg, f"ROOT={self.root}\nHIFI_803M={os.path.join(self.tmp, 'hifi.fasta')}\nWINDOW=15900-15990\n")

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def run_driver(self, *args):
        return subprocess.run(["bash", DRIVER, "--config", self.cfg, *args], capture_output=True, text=True)

    def test_all_stages_without_blast(self):
        p = self.run_driver()
        self.assertEqual(p.returncode, 0, p.stderr[-2000:])
        out = os.path.join(self.root, "07_followup", "results_items")
        for f in ("R1_final/organisation_summary.txt", "R1_armA/stop_codons_by_gene.tsv",
                  "R2_D_final/D_final_hifi_comparison.txt", "R2_A_conventional/A_conventional_hifi_comparison.txt",
                  "R3_A_conventional/final_summary.tsv", "R4_armA_selection/pooled_dnds.txt",
                  "R5_dloop/dloop_haplotypes.fasta"):
            self.assertTrue(os.path.exists(os.path.join(out, f)), f)
        with open(os.path.join(out, "R2_D_final", "D_final_hifi_comparison.txt")) as fh:
            txt = fh.read()
        self.assertIn("substitutions: 0", txt)
        self.assertIn("comparable sites: 16642", txt)

    def test_rerun_fails_instead_of_overwriting(self):
        self.assertEqual(self.run_driver("--only", "R3").returncode, 0)
        p = self.run_driver("--only", "R3")
        self.assertEqual(p.returncode, 1)

    def test_a_failed_stage_does_not_hide_the_others(self):
        os.remove(os.path.join(self.root, "03_arms", "B_q30.fasta"))
        p = self.run_driver("--only", "R3,R5")
        self.assertEqual(p.returncode, 1)
        self.assertTrue(os.path.exists(os.path.join(self.root, "07_followup", "results_items", "R5_dloop", "dloop_haplotypes.fasta")))

    def test_bad_arguments_are_rejected(self):
        self.assertNotEqual(self.run_driver("--only", "R9").returncode, 0)
        self.assertNotEqual(self.run_driver("--blast-db", "x; rm -rf /").returncode, 0)
        self.assertNotEqual(self.run_driver("--rnafold", "$(id)").returncode, 0)


if __name__ == "__main__":
    unittest.main()
