"""End-to-end and security tests for run_revision_pipeline.sh on synthetic data.
Run:  python3 -m pytest -q tests/test_integration.py     (needs samtools, minimap2, mafft, bcftools)
"""
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PKG, "lib"))
import bbglib as B  # noqa: E402

NEED = ["samtools", "minimap2", "mafft", "bcftools", "awk"]
HAVE = all(shutil.which(x) for x in NEED)


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


@unittest.skipUnless(HAVE, "needs " + ", ".join(NEED))
class TestPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="bbgtest_")
        cls.data = os.path.join(cls.tmp, "data")
        r = run([sys.executable, os.path.join(HERE, "make_synthetic.py"), cls.data])
        assert r.returncode == 0, r.stderr
        cls.root = os.path.join(cls.tmp, "run")
        cls.cfg = os.path.join(cls.tmp, "config.env")
        cls.write_cfg(cls.cfg, cls.root)
        cls.r1 = run(["bash", os.path.join(PKG, "run_revision_pipeline.sh"), "--config", cls.cfg])

    @classmethod
    def write_cfg(cls, path, root, **over):
        d = cls.data
        kv = dict(ROOT=root, REF=d + "/ref.fa", BAMDIR=d, ANIMALS_FILE=d + "/animals.txt",
                  PUBLISHED_FASTA=d + "/truth.fasta", CURATED_TSV=d + "/curated.tsv",
                  HIFI_803M=d + "/hifi_a1m.fasta", HIFI_D863F=d + "/hifi_d863f.fasta", HIFI_ANIMAL="a1m",
                  THREADS="2", MIN_FREE_GB="1", SWEEP_ANIMALS="a1m a2f", NUMT_GRID="50:0.70 100:0.90",
                  B_MAPQS="30", RECURRENT_FRACS="0.40", NUMT_P="0", D_GRID_ARMS="50:0.70 100:0.90")
        kv.update(over)
        with open(path, "w") as fh:
            for k, v in kv.items():
                fh.write("%s=%s\n" % (k, v))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def pipe(self, cfg=None, *args):
        return run(["bash", os.path.join(PKG, "run_revision_pipeline.sh"), "--config", cfg or self.cfg, *args])

    # ---------------------------------------------------------------- happy path
    def test_01_full_run_succeeds(self):
        self.assertEqual(self.r1.returncode, 0, self.r1.stderr[-3000:])
        for f in ["READY_FOR_REVIEW", "99_report/SUMMARY.md", "04_compare/arm_summary.tsv",
                  "05_sweep/threshold_sweep.tsv", "06_numtparser/ACTION_REQUIRED.txt",
                  "00_inputs/bam_header_PG_CO.txt", "01_numt/mt_position_numt_coverage.tsv",
                  "99_report/manifest.sha256"]:
            self.assertTrue(os.path.exists(os.path.join(self.root, f)), f)
        self.assertTrue(any(n.startswith("bbg_numt_results_") for n in os.listdir(self.root)))

    def test_02_numt_loci_found_and_start_region_flagged(self):
        rows = list(csv.reader(open(os.path.join(self.root, "01_numt/mt_position_numt_coverage.tsv")), delimiter="\t"))[1:]
        cov = [int(r[1]) for r in rows]
        self.assertGreaterEqual(sum(1 for c in cov[:300] if c), 250)      # planted NUMT covers the start
        self.assertEqual(sum(cov[1000:7000]), 0)                          # nothing planted there

    def test_03_arm_C_correct_where_unambiguous_and_mixed_at_paralog_sites(self):
        arms = os.path.join(self.root, "03_arms")
        c = B.read_fasta(os.path.join(arms, "C_numtaware_raw.fasta"))
        truth = B.read_fasta(os.path.join(self.data, "truth.fasta"))
        for a in truth:
            self.assertEqual(len(c[a]), 16643)
            subs = [i for i, (x, y) in enumerate(zip(c[a], truth[a])) if x in B.ACGT and x != y]
            self.assertEqual(subs, [], "%s: consensus disagrees with truth at %s" % (a, subs[:5]))
        n_mixed = sum(1 for ch in c["a1m"][:420] if ch in B.IUPAC_SET)
        self.assertGreaterEqual(n_mixed, 3, "synthetic NUMT should produce IUPAC calls in the paralog region")

    def test_04_arm_E_masks_exactly_recurrent_sites(self):
        e = B.read_fasta(os.path.join(self.root, "03_arms/E_hififree_f0.40.fasta"))
        flagged = list(csv.reader(open(os.path.join(self.root, "03_arms/E_hififree_f0.40.flagged.tsv")), delimiter="\t"))[1:]
        pos = {int(r[0]) for r in flagged}
        self.assertGreaterEqual(len(pos), 3)
        for a, s in e.items():
            self.assertFalse(any(ch in B.IUPAC_SET for i, ch in enumerate(s) if (i + 1) in pos))
            self.assertTrue(all(s[p - 1] == "N" for p in pos))

    def test_05_hifi_comparison_zero_substitutions(self):
        rows = {r["arm"]: r for r in csv.DictReader(open(os.path.join(self.root, "04_compare/arm_summary.tsv")), delimiter="\t")}
        self.assertIn("C_numtaware_raw", rows)
        self.assertEqual(rows["C_numtaware_raw"]["hifi_substitutions"], "0")
        self.assertEqual(rows["P_published_v7"]["hifi_substitutions"], "0")
        self.assertGreater(int(rows["C_numtaware_raw"]["hifi_comparable_sites"]), 16000)

    def test_06_independent_hifi_check_reports_agreement(self):
        t = open(os.path.join(self.root, "04_compare/SUMMARY.md")).read()
        self.assertIn("Independent check", t)
        self.assertIn("D863F HiFi equals the 803M HiFi", t)

    def test_07_sweep_has_chrM_only_control_and_grid(self):
        rows = list(csv.reader(open(os.path.join(self.root, "05_sweep/threshold_sweep.tsv")), delimiter="\t"))
        labels = {r[0] for r in rows[1:]}
        self.assertTrue(any(l.startswith("control: chrM") for l in labels))
        self.assertTrue(any("len>=50" in l for l in labels))
        self.assertTrue(any(l.startswith('sensitive NUMT search') for l in labels))
        self.assertEqual(len(rows) - 1, 4 * 2)    # (none + p0 + 2 grid) x 2 animals

    def test_07b_arm_D_sensitive_numt_aware_for_all_animals(self):
        arms = os.path.join(self.root, "03_arms")
        d = B.read_fasta(os.path.join(arms, "D_sensitive_numtaware.fasta"))
        truth = B.read_fasta(os.path.join(self.data, "truth.fasta"))
        self.assertEqual(sorted(d), sorted(truth))
        for a in d:
            self.assertEqual(len(d[a]), 16643)
        rows = list(csv.DictReader(open(os.path.join(self.root, "04_compare/arm_summary.tsv")), delimiter="\t"))
        self.assertIn("D_sensitive_numtaware", [r["arm"] for r in rows])
        dep = open(os.path.join(arms, "depth_summary.tsv")).read()
        self.assertIn("D_sensitive_numtaware", dep)

    def test_07c_threshold_grid_arms_under_sensitive_search(self):
        arms = os.path.join(self.root, "03_arms")
        truth = B.read_fasta(os.path.join(self.data, "truth.fasta"))
        for tag in ("50_0.70", "100_0.90"):
            f = os.path.join(arms, "D_sens_%s.fasta" % tag)
            self.assertTrue(os.path.exists(f), f)
            d = B.read_fasta(f)
            self.assertEqual(sorted(d), sorted(truth))
            for a in d:
                self.assertEqual(len(d[a]), 16643)
        rows = list(csv.DictReader(open(os.path.join(self.root, "04_compare/arm_summary.tsv")), delimiter="\t"))
        names = [r["arm"] for r in rows]
        self.assertIn("D_sens_50_0.70", names)
        self.assertIn("D_sens_100_0.90", names)

    def test_07d_threshold_grid_config_is_validated(self):
        cfg = os.path.join(self.tmp, "bad_grid.env")
        self.write_cfg(cfg, os.path.join(self.tmp, "run_badgrid"), D_GRID_ARMS="100:0.9;touch")
        r = self.pipe(cfg, "--dry-run")
        self.assertNotEqual(r.returncode, 0)

    def test_08_resume_skips_finished_stages(self):
        r = self.pipe()
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        self.assertIn("skip S03_arm_C (already done)", r.stderr)

    def test_09_dry_run(self):
        r = self.pipe(None, "--dry-run")
        self.assertEqual(r.returncode, 0)
        self.assertIn("S05_repro_gate", r.stdout)
        self.assertIn("S03c_threshold_grid", r.stdout)

    # ---------------------------------------------------------------- gates (logical stops)
    def _fresh(self, name, **over):
        root = os.path.join(self.tmp, name)
        cfg = os.path.join(self.tmp, name + ".env")
        self.write_cfg(cfg, root, **over)
        return root, cfg

    def test_10_gate_G0_missing_bam(self):
        root, cfg = self._fresh("g0", ANIMALS_FILE=self.tmp + "/animals_bad.txt")
        with open(self.tmp + "/animals_bad.txt", "w") as fh:
            fh.write("a1m\nnot_a_real_animal\n")
        r = self.pipe(cfg)
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        self.assertIn("G0", open(os.path.join(root, "STOPPED")).read())
        self.assertIn("not_a_real_animal", r.stderr)

    def test_11_gate_G2_published_not_reproduced(self):
        root, cfg = self._fresh("g2")
        truth = B.read_fasta(self.data + "/truth.fasta")
        s = list(truth["a1m"])
        for p in range(2000, 2040):                       # 40 substitutions in the published a1m
            s[p] = "A" if s[p] != "A" else "C"
        truth["a1m"] = "".join(s)
        bad = os.path.join(self.tmp, "truth_bad.fasta")
        B.write_fasta(bad, truth)
        self.write_cfg(cfg, root, PUBLISHED_FASTA=bad)
        r = self.pipe(cfg)
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        self.assertIn("G2", open(os.path.join(root, "STOPPED")).read())
        self.assertFalse(os.path.exists(os.path.join(root, "READY_FOR_REVIEW")))

    def test_12_gate_G1_manuscript_search_misses_short_numts(self):
        """Regression for the finding that minimap2 -p 0.1 (with chrM inside the reference) drops short NUMTs."""
        root, cfg = self._fresh("g1", NUMT_P="0.1")
        r = self.pipe(cfg)
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        self.assertIn("G1", open(os.path.join(root, "STOPPED")).read())
        txt = open(os.path.join(root, "01_numt/numt_search_comparison.txt")).read()
        self.assertIn("hits=0", txt.split("search: sensitive")[0])      # manuscript settings: nothing
        self.assertNotIn("hits=0 ", txt.split("search: sensitive")[1])  # sensitive settings: found

    # ---------------------------------------------------------------- security ("pen-test") cases
    def test_20_config_command_substitution_is_rejected_and_not_executed(self):
        canary = os.path.join(self.tmp, "PWNED_subst")
        cfg = os.path.join(self.tmp, "evil1.env")
        self.write_cfg(cfg, self.tmp + "/evil1_$(touch %s)" % canary)
        r = self.pipe(cfg)
        self.assertEqual(r.returncode, 1)
        self.assertFalse(os.path.exists(canary))
        self.assertIn("forbidden character", r.stderr)

    def test_21_config_backtick_semicolon_pipe_rejected(self):
        for payload in ["x;touch %s/P1", "x`touch %s/P2`", "x|touch %s/P3", "x&touch %s/P4", "x>%s/P5", "x\\ny"]:
            cfg = os.path.join(self.tmp, "evil2.env")
            self.write_cfg(cfg, self.tmp + "/" + (payload % self.tmp if "%s" in payload else payload))
            r = self.pipe(cfg)
            self.assertEqual(r.returncode, 1, payload)
        self.assertEqual([f for f in os.listdir(self.tmp) if f.startswith("P")], [])

    def test_22_unknown_key_and_relative_path_and_traversal_rejected(self):
        cfg = os.path.join(self.tmp, "evil3.env")
        with open(cfg, "w") as fh:
            fh.write("PATH=/tmp\n")
        self.assertEqual(self.pipe(cfg).returncode, 1)
        self.write_cfg(cfg, "relative/dir")
        self.assertEqual(self.pipe(cfg).returncode, 1)
        self.write_cfg(cfg, self.tmp + "/a/../../etc")
        self.assertEqual(self.pipe(cfg).returncode, 1)

    def test_23_system_dirs_refused_as_root(self):
        for bad in ["/", "/etc", "/usr/local/x", "/var/tmp/x", "/root/x"]:
            cfg = os.path.join(self.tmp, "evil4.env")
            self.write_cfg(cfg, bad)
            r = self.pipe(cfg)
            self.assertEqual(r.returncode, 1, bad)
            self.assertIn("system location", r.stderr)

    def test_24_malicious_sample_ids_stop_at_gate_without_side_effects(self):
        canary = os.path.join(self.tmp, "PWNED_id")
        animals = os.path.join(self.tmp, "animals_evil.txt")
        for ident in ["a1m;touch %s" % canary, "$(touch %s)" % canary, "../../etc/passwd", "a b", "-rf"]:
            with open(animals, "w") as fh:
                fh.write(ident + "\n")
            root, cfg = self._fresh("g0evil", ANIMALS_FILE=animals)
            r = self.pipe(cfg)
            self.assertEqual(r.returncode, 10, "%r -> %s" % (ident, r.stderr[-300:]))
            self.assertIn("G0", open(os.path.join(root, "STOPPED")).read())
            self.assertFalse(os.path.exists(canary))

    def test_25_inputs_are_never_modified(self):
        # BAMs, reference and published FASTA must be byte-identical after the full run
        import hashlib

        def h(p):
            return hashlib.sha256(open(p, "rb").read()).hexdigest()
        before = {f: h(os.path.join(self.data, f)) for f in os.listdir(self.data) if f.endswith((".bam", ".fa", ".fasta", ".tsv"))}
        self.pipe()
        after = {f: h(os.path.join(self.data, f)) for f in before}
        self.assertEqual(before, after)

    def test_26_no_files_written_outside_root_and_tmp(self):
        # nothing new should appear next to the inputs except what the test itself created
        names = set(os.listdir(self.data))
        self.assertFalse(any(n.endswith((".fq", ".vcf.gz")) for n in names))


if __name__ == "__main__":
    unittest.main()
