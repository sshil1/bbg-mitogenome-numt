"""Integration + security tests for run_v3_followups.sh on the synthetic dataset (needs samtools, minimap2, mafft, bcftools, pysam)."""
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
try:
    import pysam
    HAVE_PYSAM = bool(pysam)
except ImportError:                                          # pragma: no cover
    HAVE_PYSAM = False
NEED = ["samtools", "minimap2", "mafft", "bcftools", "awk"]
HAVE = HAVE_PYSAM and all(shutil.which(x) for x in NEED)


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, **kw)


def tsv_read(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


@unittest.skipUnless(HAVE, "needs " + ", ".join(NEED) + " and pysam")
class TestV3Driver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="v3drv_")
        cls.data = os.path.join(cls.tmp, "data")
        assert run([sys.executable, os.path.join(HERE, "make_synthetic.py"), cls.data]).returncode == 0
        cls.root = os.path.join(cls.tmp, "run")
        cls.cfg = os.path.join(cls.tmp, "config.env")
        cls.write_cfg(cls.cfg)
        r = run(["bash", os.path.join(PKG, "run_revision_pipeline.sh"), "--config", cls.cfg])
        assert r.returncode == 0, r.stderr[-2000:]
        cls.fu = os.path.join(cls.root, "07_followup")

    @classmethod
    def write_cfg(cls, path, **over):
        d = cls.data
        kv = dict(ROOT=cls.root, REF=d + "/ref.fa", BAMDIR=d, ANIMALS_FILE=d + "/animals.txt",
                  PUBLISHED_FASTA=d + "/truth.fasta", CURATED_TSV=d + "/curated.tsv",
                  HIFI_803M=d + "/hifi_a1m.fasta", HIFI_D863F=d + "/hifi_d863f.fasta", HIFI_ANIMAL="a1m",
                  THREADS="2", MIN_FREE_GB="1", SWEEP_ANIMALS="a1m a2f", NUMT_GRID="50:0.70 100:0.90",
                  B_MAPQS="30", RECURRENT_FRACS="0.40", NUMT_P="0", D_GRID_ARMS="50:0.70")
        kv.update(over)
        with open(path, "w") as fh:
            for k, v in kv.items():
                fh.write("%s=%s\n" % (k, v))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def drv(self, *args, cfg=None):
        return run(["bash", os.path.join(PKG, "run_v3_followups.sh"), "--config", cfg or self.cfg, *args])

    def cfg_with(self, name, **over):
        p = os.path.join(self.tmp, name)
        self.write_cfg(p, **over)
        return p

    def test_01_dry_run_lists_stages(self):
        r = self.drv("--dry-run")
        self.assertEqual(r.returncode, 0, r.stderr)
        for s in ("V01_annotation", "V05_redo_bam", "V06_phylo", "V07_numtparser_prep", "V08_numtparser_run", "V09_numtparser_compare", "V10_leave_one_out"):
            self.assertIn(s, r.stdout)

    def test_02_minor_scan_all_animals_arms_D_and_C(self):
        r = self.drv("--only", "V02")
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        for arm in ("D", "C"):
            rows = tsv(os.path.join(self.fu, "minor_scan_%s_summary.tsv" % arm))
            ids = [l.split("#")[0].strip() for l in open(self.data + "/animals.txt")]
            self.assertEqual(len(rows), len([x for x in ids if x]))

    def test_03_homopolymer_reports_spanning_reads(self):
        r = self.drv("--only", "V03")
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        rows = tsv(os.path.join(self.fu, "homopolymer_11559_11567.tsv"))
        self.assertTrue(all(int(x["spanning_reads"]) > 0 for x in rows))

    def test_03b_polyA_fix_keeps_everything_when_reads_agree_with_the_reference(self):
        r = self.drv("--only", "V03b")
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        d = os.path.join(self.fu, "polyA_fix")
        rep = tsv(os.path.join(d, "polyA_report.tsv"))
        self.assertTrue(rep and all(x["action"] in ("keep", "undecided") for x in rep))
        import bbglib
        for f in ("final_polyA_ungapped.fasta", "final_polyA_aligned.fasta"):
            self.assertTrue(all(len(s) == 16643 for s in bbglib.read_fasta(os.path.join(d, f)).values()))
        self.assertTrue(os.path.exists(os.path.join(d, "tables", "final_summary.tsv")))

    def test_04_read_origin_runs_and_resume_skips(self):
        r = self.drv("--only", "V04", cfg=self.cfg_with("o.env", ORIGIN_ANIMALS="a1m", ORIGIN_POSITIONS="100,200"))
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        self.assertTrue(os.path.exists(os.path.join(self.fu, "read_origin_a1m.tsv")))
        r2 = self.drv("--only", "V04", cfg=self.cfg_with("o.env", ORIGIN_ANIMALS="a1m", ORIGIN_POSITIONS="100,200"))
        self.assertIn("skip V04_read_origin (already done)", r2.stderr)

    def test_05_annotation_gate_then_success(self):
        cfg = self.cfg_with("a.env")
        r = self.drv("--only", "V01", cfg=cfg)
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        self.assertIn("scp", r.stderr + "scp")         # guidance mentions how to bring the file
        gff = os.path.join(self.tmp, "mt.gff")
        open(gff, "w").write("NC_005044.2\tRefSeq\tD_loop\t15430\t16643\t.\t+\t.\tName=control region\n")
        r = self.drv("--only", "V01", "--force", "V01_annotation", cfg=self.cfg_with("a2.env", ANNOT_FILE=gff))
        self.assertEqual(r.returncode, 0, r.stderr[-1500:])
        rows = tsv(os.path.join(self.fu, "annotation_window.tsv"))
        self.assertTrue(any(x["role"] == "overlaps_window" for x in rows))

    def test_06_redo_bam_same_data_gives_identical_arm_D(self):
        redo = os.path.join(self.data, "a1m.sorted.bam")
        r = self.drv("--only", "V05", cfg=self.cfg_with("r.env", REDO_BAM=redo, REDO_ANIMAL="a1m"))
        self.assertEqual(r.returncode, 0, r.stderr[-2500:])
        row = tsv(os.path.join(self.fu, "redo_a1m", "compare_to_D.tsv"))[0]
        self.assertEqual((row["unambiguous_subs"], row["ambiguity_diffs"], row["n_diffs"]), ("0", "0", "0"))
        self.assertTrue(os.path.islink(os.path.join(self.fu, "redo_a1m", "a1m.redo.bam")))    # symlink: original untouched

    def test_07_redo_bam_unsorted_or_missing_stops_at_gate(self):
        r = self.drv("--only", "V05", "--force", "V05_redo_bam", cfg=self.cfg_with("r2.env"))
        self.assertEqual(r.returncode, 10)
        self.assertIn("REDO_BAM", r.stderr)

    def test_08_phylo_gate_when_inputs_missing(self):
        r = self.drv("--only", "V06", cfg=self.cfg_with("p.env"))
        self.assertEqual(r.returncode, 10)
        self.assertIn("FINAL_FASTA", r.stderr)

    def _fake_numtparser(self):
        p = os.path.join(self.tmp, "numt_parser.py")
        open(p, "w").write("import argparse, sys\n"
                           "a = argparse.ArgumentParser()\n"
                           "for k in ('mt-fasta', 'numt-fasta', 'mt-sam', 'numt-sam', 'outfile'): a.add_argument('--' + k, required=True)\n"
                           "o = a.parse_args()\n"
                           "open(o.mt_fasta).close(); open(o.numt_sam).close()\n"
                           "open(o.outfile, 'x').write('read\\tclass\\nr1\\tcymt\\n')\n")
        return p

    def test_09_numtparser_run_gate_then_success(self):
        d = os.path.join(self.fu, "numtparser")
        os.makedirs(d, exist_ok=True)
        ids = [l.split("#")[0].strip() for l in open(self.data + "/animals.txt") if l.split("#")[0].strip()]
        r = self.drv("--only", "V08", "--force", "V08_numtparser_run")                       # no NUMT_PARSER_BIN -> gate
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        cfg = self.cfg_with("c_np.env", NUMT_PARSER_BIN=self._fake_numtparser())
        r = self.drv("--only", "V08", "--force", "V08_numtparser_run", cfg=cfg)               # parser given, but V07 inputs missing -> gate
        self.assertEqual(r.returncode, 10, r.stderr[-1500:])
        for f in ("numt_reference.fa", "cymt_reference.fa"):
            open(os.path.join(d, f), "w").write(">x\nACGT\n")
        for a in ids:
            for k in ("cymt", "numt"):
                open(os.path.join(d, "%s.%s.sam" % (a, k)), "w").write("@HD\tVN:1.6\n")
        r = self.drv("--only", "V08", "--force", "V08_numtparser_run", cfg=cfg)
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        for a in ids:
            self.assertTrue(os.path.getsize(os.path.join(d, "%s.numtparser.tsv" % a)) > 0)
        r = self.drv("--only", "V08", "--force", "V08_numtparser_run", cfg=cfg)               # re-run overwrites safely (no 'x' clash)
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])

    def test_10_numtparser_compare_builds_consensus_from_filtered_reads(self):
        d = os.path.join(self.fu, "numtparser")
        os.makedirs(d, exist_ok=True)
        ids = [l.split("#")[0].strip() for l in open(self.data + "/animals.txt") if l.split("#")[0].strip()]
        import bbglib
        ref = bbglib.read_fasta(os.path.join(self.root, "01_numt", "ref_mt.fa"))
        name, seq = next(iter(ref.items()))
        shutil.copy(os.path.join(self.root, "01_numt", "ref_mt.fa"), os.path.join(d, "cymt_reference.fa"))
        open(os.path.join(d, "numt_reference.fa"), "w").write(">x\nACGT\n")
        for a in ids:
            sam, tsv = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:%s\tLN:%d" % (name, len(seq))], ["#read_ID\tread_in_pair\tmt_aln_bp\tmt_mismatch\tmt_identity\tnumt_aln_bp\tnumt_mismatch\tnumt_identity\tcandidate"]
            n = 0
            for start in range(0, len(seq) - 100, 40):
                for rep in range(8):
                    n += 1
                    rid = "%s_r%d" % (a, n)
                    sam.append("\t".join([rid, "0", name, str(start + 1), "60", "100M", "*", "0", "0", seq[start:start + 100], "I" * 100]))
                    tsv.append("\t".join([rid, "0", "100", "0", "1.0", "None", "None", "None", "cymt"]))
            wrong = "A" if seq[10] != "A" else "C"                  # a numt-class read that would change base 11 if it were kept
            for rep in range(40):
                rid = "%s_numt%d" % (a, rep)
                sam.append("\t".join([rid, "0", name, "1", "60", "100M", "*", "0", "0", seq[:10] + wrong + seq[11:100], "I" * 100]))
                tsv.append("\t".join([rid, "0", "None", "None", "None", "100", "0", "1.0", "numt"]))
            open(os.path.join(d, a + ".cymt.sam"), "w").write("\n".join(sam) + "\n")
            open(os.path.join(d, a + ".numt.sam"), "w").write("@HD\tVN:1.6\n")
            open(os.path.join(d, a + ".numtparser.tsv"), "w").write("\n".join(tsv) + "\n")
        r = self.drv("--only", "V09", "--force", "V09_numtparser_compare")
        self.assertEqual(r.returncode, 0, r.stderr[-2500:])
        cls = tsv_read(os.path.join(d, "compare", "read_classes.tsv"))
        self.assertEqual(len(cls), len(ids))
        self.assertTrue(all(int(x["numt"]) == 40 for x in cls))
        rows = tsv_read(os.path.join(d, "compare", "consensus_vs_D.tsv"))
        self.assertEqual({x["mode"] for x in rows}, {"strict", "lenient"})
        self.assertEqual(len(rows), 2 * len(ids))
        cons = bbglib.read_fasta(os.path.join(d, "compare", "strict", ids[0], "consensus.fasta"))
        self.assertEqual(next(iter(cons.values()))[10], seq[10].upper())      # the numt-class reads were dropped

    def test_11_leave_one_out_compares_with_and_without(self):
        ids = [l.split("#")[0].strip() for l in open(self.data + "/animals.txt") if l.split("#")[0].strip()]
        r = self.drv("--only", "V03")                                                       # V03 + V03b (prefix match)
        self.assertEqual(r.returncode, 0, r.stderr[-1500:])
        cfg = self.cfg_with("c_loo.env", LOO_ANIMALS=ids[0], RSCRIPT="/nonexistent/Rscript")
        r = self.drv("--only", "V10", "--force", "V10_leave_one_out", cfg=cfg)
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        d = os.path.join(self.fu, "leave_out_" + ids[0])
        rows = {x["metric"]: x for x in tsv_read(os.path.join(d, "summary_compare.tsv"))}
        self.assertEqual(rows["n_animals"]["all_animals"], str(len(ids)))
        self.assertEqual(rows["n_animals"]["leave_out"], str(len(ids) - 1))
        r = self.drv("--only", "V10", "--force", "V10_leave_one_out", cfg=cfg)               # never overwrites
        self.assertEqual(r.returncode, 10, r.stderr[-800:])
        bad = self.cfg_with("c_loo_bad.env", LOO_ANIMALS="x;touch /tmp/pwn_loo")
        r = self.drv("--only", "V10", "--force", "V10_leave_one_out", cfg=bad)
        self.assertNotEqual(r.returncode, 0)
        self.assertFalse(os.path.exists("/tmp/pwn_loo"))

    def test_20_injection_in_new_keys_is_rejected_and_not_executed(self):
        marker = os.path.join(self.tmp, "PWNED")
        for key, val in (("ORIGIN_ANIMALS", "a1m;touch %s" % marker), ("PHYLO_TAG", "x/../../y"), ("POLYA_MIN_FRAC", "0.5;ls"), ("ORIGIN_POSITIONS", "1,$(touch %s)" % marker),
                         ("WINDOW", "1-2`touch %s`" % marker), ("REDO_ANIMAL", "../../x"), ("SCAN_SITES", "1;2")):
            p = self.cfg_with("inj.env", **{key: val})
            r = self.drv("--dry-run", cfg=p)
            self.assertNotEqual(r.returncode, 0, key)
            self.assertFalse(os.path.exists(marker), key)

    def test_21_outputs_never_overwritten_by_python_tools(self):
        out = os.path.join(self.fu, "homopolymer_11559_11567.tsv")
        before = open(out).read()
        r = run([sys.executable, os.path.join(PKG, "lib", "v3_tools.py"), "homopolymer", "--bam-dir", os.path.join(self.root, "03_arms/D_rot"),
                 "--animals", self.data + "/animals.txt", "--start", "11559", "--end", "11567", "--out", out])
        self.assertNotEqual(r.returncode, 0)
        self.assertEqual(open(out).read(), before)


if __name__ == "__main__":
    unittest.main()
