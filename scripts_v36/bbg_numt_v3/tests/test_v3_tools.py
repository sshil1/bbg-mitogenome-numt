"""Unit tests for lib/v3_tools.py (synthetic BAMs; needs samtools + pysam)."""
import csv
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "lib"))
import v3_tools as V  # noqa: E402

try:
    import pysam
except ImportError:                                         # pragma: no cover
    pysam = None
HAVE = pysam is not None and shutil.which("samtools") is not None
CONTIG, L, SHIFT = "NC_005044.2", 200, 50      # tiny genome: orig pos = rot0 + 51 (for rot0 < 150)


def make_ref(path, seed=7):
    rnd = random.Random(seed)
    s = [rnd.choice("CGT") for _ in range(L)]          # no A anywhere ...
    for i in range(49, 58):                            # ... except the 9-A run at rot0 49..57 (orig 100..108)
        s[i] = "A"
    seq = "".join(s)
    with open(path, "w") as fh:
        fh.write(">%s\n%s\n" % (CONTIG, seq))
    subprocess.run(["samtools", "faidx", path], check=True)
    return seq


def write_bam(path, ref, reads):
    """reads: list of (name, start0, cigar_tuples, query_seq, flag)"""
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CONTIG, "LN": L}]}
    recs = []
    with pysam.AlignmentFile(path + ".unsorted", "wb", header=hdr) as bam:
        for name, st, cig, q, flag in reads:
            r = pysam.AlignedSegment(bam.header)
            r.query_name, r.reference_id, r.reference_start = name, 0, st
            r.cigartuples, r.query_sequence, r.flag, r.mapping_quality = cig, q, flag, 60
            r.query_qualities = pysam.qualitystring_to_array("I" * len(q))
            recs.append(r)
        for r in sorted(recs, key=lambda x: x.reference_start):
            bam.write(r)
    pysam.sort("-o", path, path + ".unsorted")
    os.remove(path + ".unsorted")
    pysam.index(path)


class TestPure(unittest.TestCase):
    def test_rotation_roundtrip(self):
        for o in (1, 51, 100, 150, 200):
            self.assertEqual(V.to_orig(V.to_rot(o, SHIFT, L), SHIFT, L), o)
        self.assertEqual(V.to_rot(11559, 8000, 16643), 3559)

    def test_run_length_no_indel_deletion_insertion_and_nonspanning(self):
        left, right, anc = 46, 60, 2
        full = [(i, 40 + i) for i in range(0, 40)]                      # query i <-> ref 40+i, spans both anchors
        self.assertEqual(V.run_length_from_pairs(full, left, right, anc), 9)
        dele = [(i, 40 + i) if 40 + i < 57 else (i - 1 if 40 + i > 57 else None, 40 + i) for i in range(0, 40)]
        dele = [(q if r != 57 else None, r) for q, r in [(i if 40 + i < 57 else i - 1, 40 + i) for i in range(40)]]
        self.assertEqual(V.run_length_from_pairs(dele, left, right, anc), 8)
        ins = [(i, 40 + i) if 40 + i <= 57 else (i + 1, 40 + i) for i in range(40)]
        self.assertEqual(V.run_length_from_pairs(ins, left, right, anc), 10)
        short = [(i, 40 + i) for i in range(0, 12)]                     # ends before the right anchor
        self.assertIsNone(V.run_length_from_pairs(short, left, right, anc))

    def test_window_and_ids(self):
        self.assertEqual(V.parse_window("15900-15990"), (15900, 15990))
        with self.assertRaises(ValueError):
            V.parse_window("15990-15900")
        self.assertTrue(V.in_window(15950, (15900, 15990)))
        self.assertFalse(V.in_window(1, None))
        for bad in ("../x", "a b", "a;b", "", ".."):
            with self.assertRaises(ValueError):
                V.safe_id(bad)

    def test_minor_info(self):
        from collections import Counter
        self.assertEqual(V.minor_info(Counter()), (0, None, None, 0.0))
        d, maj, mn, fr = V.minor_info(Counter({"A": 70, "G": 30}))
        self.assertEqual((d, maj, mn), (100, "A", "G"))
        self.assertAlmostEqual(fr, 0.30)

    def test_annotation_overlap_and_gff(self):
        tmp = tempfile.mkdtemp()
        try:
            p = os.path.join(tmp, "a.gff")
            open(p, "w").write("##gff\nNC_005044.2\tRefSeq\tD_loop\t15430\t16643\t.\t+\t.\tID=dloop1;Name=control region\n"
                                "NC_005044.2\tRefSeq\tgene\t100\t200\t.\t+\t.\tName=X\nchr1\tx\tgene\t1\t99999\t.\t+\t.\tName=nuclear\n")
            feats = V.parse_gff(p, "NC_005044.2")
            self.assertEqual(len(feats), 2)
            hits = V.features_overlapping(feats, 15900, 15990)
            self.assertEqual([h["type"] for h in hits], ["D_loop"])
            out = os.path.join(tmp, "o.tsv")
            V.main(["annot-window", "--annot", p, "--start", "15900", "--end", "15990", "--out", out])
            rows = list(csv.DictReader(open(out), delimiter="\t"))
            self.assertTrue(any(r["role"] == "overlaps_window" and r["contains_window"] == "1" for r in rows))
            with self.assertRaises(FileExistsError):
                V.main(["annot-window", "--annot", p, "--start", "1", "--end", "2", "--out", out])
        finally:
            shutil.rmtree(tmp)

    def test_tabulate_origin_is_by_read_name_not_mate(self):
        # the remap step makes reads single-end, so the rot BAM has no read1/read2 flag: match on the NAME only
        wanted = {"r1": {(227, "minor:C")}, "r2": {(227, "minor:C"), (283, "minor:A")}, "r3": {(227, "major:T")},
                  "r4": {(227, "major:T")}}
        sam = ["r1\t99\tchr1\t10\t0\t5M\t=\t1\t0\tAAAAA\tIIIII",           # r1 mate1 nuclear
               "r1\t147\tNC_005044.2\t10\t60\t5M\t=\t1\t0\tAAAAA\tIIIII",    # r1 mate2 chrM -> pair counted nuclear (any nuclear)
               "r2\t147\tNC_005044.2\t10\t60\t5M\t=\t1\t0\tAAAAA\tIIIII",    # r2 chrM only
               "r3\t77\t*\t0\t0\t*\t*\t0\t0\tAAAAA\tIIIII",                 # r3 unmapped
               "r2\t355\tchr9\t5\t0\t5M\t=\t1\t0\tAAAAA\tIIIII",           # secondary: ignored
               "zz\t99\tchr1\t10\t0\t5M\t=\t1\t0\tAAAAA\tIIIII"]           # not wanted
        t, names = V.tabulate_origin(sam, wanted, "NC_005044.2")
        self.assertEqual(t[(227, "minor:C")]["nuclear"], 1)
        self.assertEqual(t[(227, "minor:C")]["chrM"], 1)
        self.assertEqual(t[(283, "minor:A")]["chrM"], 1)
        self.assertEqual(t[(227, "major:T")]["unmapped"], 1)
        self.assertEqual(names, {"r1", "r2", "r3"})       # r4 never seen in the original BAM



class TestFixPolyA(unittest.TestCase):
    L, S, E = 60, 21, 29            # 60-bp toy genome; 9-A run at 21..29 (1-based)

    def seq(self, block="AAAAAAAAA"):
        return "C" * 20 + block + "G" * (self.L - 29)

    def test_decide_action(self):
        d = V.decide_polya_action
        self.assertEqual(d(1000, 0.05, 0.92, 9, 50, 0.5), "delete_one")
        self.assertEqual(d(1000, 0.90, 0.05, 9, 50, 0.5), "keep")
        self.assertEqual(d(10, 0.0, 1.0, 9, 50, 0.5), "undecided")         # too few reads
        self.assertEqual(d(1000, 0.40, 0.40, 9, 50, 0.5), "undecided")      # no majority

    def test_fix_block_replaces_ambiguity_codes_and_removes_one_a(self):
        s = self.seq("WAAAAAAAA")                                            # IUPAC W at the first A (the 11559 artefact)
        ung, ali = V.fix_polya(s, self.S, self.E, "delete_one")
        self.assertEqual(len(ung), self.L - 1)
        self.assertEqual(len(ali), self.L)
        self.assertEqual(ung[20:28], "AAAAAAAA")
        self.assertEqual(ali[20:29], "AAAAAAAA-")
        self.assertEqual(ung.replace("A", ""), s.replace("A", "").replace("W", ""))     # nothing else touched
        self.assertEqual(ali[:20], s[:20])
        self.assertEqual(ali[29:], s[29:])

    def test_keep_leaves_sequence_unchanged(self):
        s = self.seq()
        self.assertEqual(V.fix_polya(s, self.S, self.E, "keep"), (s, s))

    def test_refuses_block_with_unambiguous_non_a_base(self):
        with self.assertRaises(ValueError):
            V.fix_polya(self.seq("AAAAGAAAA"), self.S, self.E, "delete_one")     # a real G inside the run: do not touch

    def test_cli_end_to_end(self):
        tmp = tempfile.mkdtemp()
        try:
            fa, tb = os.path.join(tmp, "f.fa"), os.path.join(tmp, "h.tsv")
            open(fa, "w").write(">a1\n%s\n>a2\n%s\n>a3\n%s\n" % (self.seq("WAAAAAAAA"), self.seq(), self.seq()))
            hdr = "animal\tspanning_reads\tlen_6\tlen_7\tlen_8\tlen_9\tlen_10\tother\tfrac_9\tfrac_8\n"
            open(tb, "w").write(hdr + "a1\t1000\t0\t10\t900\t60\t30\t0\t0.06\t0.90\n"
                                "a2\t1000\t0\t10\t50\t900\t40\t0\t0.90\t0.05\n"
                                "a3\t20\t0\t0\t10\t10\t0\t0\t0.5\t0.5\n")
            o = {k: os.path.join(tmp, k) for k in ("u.fa", "a.fa", "r.tsv")}
            V.main(["fix-polya", "--fasta", fa, "--table", tb, "--start", "21", "--end", "29", "--out-ungapped", o["u.fa"],
                    "--out-aligned", o["a.fa"], "--out-report", o["r.tsv"]])
            import bbglib
            u, a = bbglib.read_fasta(o["u.fa"]), bbglib.read_fasta(o["a.fa"])
            self.assertEqual((len(u["a1"]), len(u["a2"]), len(u["a3"])), (59, 60, 60))
            self.assertTrue(all(len(x) == 60 for x in a.values()))
            rep = {r["animal"]: r for r in csv.DictReader(open(o["r.tsv"]), delimiter="\t")}
            self.assertEqual([rep[x]["action"] for x in ("a1", "a2", "a3")], ["delete_one", "keep", "undecided"])
            with self.assertRaises(FileExistsError):
                V.main(["fix-polya", "--fasta", fa, "--table", tb, "--start", "21", "--end", "29", "--out-ungapped", o["u.fa"],
                        "--out-aligned", o["a.fa"], "--out-report", o["r.tsv"]])
            open(tb, "a").write("zz\t1000\t0\t0\t900\t0\t0\t0\t0\t0.9\n")
            with self.assertRaises(SystemExit):                    # animal in the table but not in the FASTA
                V.main(["fix-polya", "--fasta", fa, "--table", tb, "--start", "21", "--end", "29", "--out-ungapped", o["u.fa"] + "2",
                        "--out-aligned", o["a.fa"] + "2", "--out-report", o["r.tsv"] + "2"])
        finally:
            shutil.rmtree(tmp)


class TestNumtParserHelpers(unittest.TestCase):
    TSV = ["#read_ID\tread_in_pair\tmt_aln_bp\tmt_mismatch\tmt_identity\tnumt_aln_bp\tnumt_mismatch\tnumt_identity\tcandidate",
           "r1\t0\tNone\tNone\tNone\t151\t2\t0.98\tnumt",
           "r2\t0\t151\t0\t1.0\tNone\tNone\tNone\tcymt",
           "r3\t0\t151\t0\t1.0\t151\t0\t1.0\tundetermined",
           "r4\t0\t151\t0\t1.0\tNone\tNone\tNone\tcymt",
           "r4\t0\tNone\tNone\tNone\t151\t1\t0.99\tnumt"]            # same name, two classes (both mates share a name)

    def test_parse_classes_skips_header_and_keeps_every_class_per_name(self):
        c = V.parse_np_classes(self.TSV)
        self.assertEqual(c["r1"], ["numt"])
        self.assertEqual(sorted(c["r4"]), ["cymt", "numt"])
        self.assertNotIn("#read_ID", c)

    def test_parse_rejects_unknown_class_and_short_rows(self):
        with self.assertRaises(ValueError):
            V.parse_np_classes(["r1\t0\t1\t0\t1\t1\t0\t1\tweird"])
        with self.assertRaises(ValueError):
            V.parse_np_classes(["r1\t0\tcymt"])

    def test_filter_keeps_header_and_only_reads_whose_every_call_is_allowed(self):
        c = V.parse_np_classes(self.TSV)
        sam = ["@HD\tVN:1.6", "@SQ\tSN:x\tLN:10", "r1\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII", "r2\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII",
               "r3\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII", "r4\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII", "r9\t0\tx\t1\t60\t4M\t*\t0\t0\tACGT\tIIII"]
        out, n_kept, n_total = V.filter_sam_lines(sam, c, {"cymt"})
        names = [l.split("\t")[0] for l in out if not l.startswith("@")]
        self.assertEqual(names, ["r2"])                       # r4 has a numt call too; r9 is unknown to the parser
        self.assertEqual((n_kept, n_total), (1, 5))
        self.assertEqual(sum(1 for l in out if l.startswith("@")), 2)
        out2, k2, _ = V.filter_sam_lines(sam, c, {"cymt", "undetermined"})
        self.assertEqual([l.split("\t")[0] for l in out2 if not l.startswith("@")], ["r2", "r3"])

    def test_summary_counts_and_fractions(self):
        c = V.parse_np_classes(self.TSV)
        s = V.np_summary(c)
        self.assertEqual(s["n_calls"], 5)
        self.assertEqual((s["cymt"], s["numt"], s["undetermined"]), (2, 2, 1))
        self.assertEqual(s["names_with_mixed_calls"], 1)
        self.assertAlmostEqual(s["frac_numt"], 2 / 5, places=4)


class TestLeaveOneOut(unittest.TestCase):
    def test_drop_seqs_removes_only_named_and_keeps_order(self):
        d = {"a": "AC", "b": "GT", "c": "TT"}
        self.assertEqual(list(V.drop_seqs(d, ["b"]).items()), [("a", "AC"), ("c", "TT")])

    def test_drop_seqs_refuses_unknown_or_empty_result(self):
        with self.assertRaises(ValueError):
            V.drop_seqs({"a": "AC"}, ["zz"])
        with self.assertRaises(ValueError):
            V.drop_seqs({"a": "AC"}, ["a"])

    def test_compare_kv_reports_both_values_and_delta_for_numbers(self):
        rows = V.compare_kv({"n_animals": "22", "pi_all_sites": "0.001007", "repeat_window": "15900-15990"},
                            {"n_animals": "21", "pi_all_sites": "0.000990", "repeat_window": "15900-15990"})
        r = {x[0]: x for x in rows}
        self.assertEqual(r["n_animals"][1:3], ("22", "21"))
        self.assertAlmostEqual(float(r["pi_all_sites"][3]), -0.000017, places=6)
        self.assertEqual(r["repeat_window"][3], "")                # not numeric -> no delta


class TestCompareSeq(unittest.TestCase):
    def test_counts_unambiguous_ambiguity_and_n_differences(self):
        a = "ACGTACGTAC"
        b = "ACGTRCGNAT"      # pos5 A->R (ambiguity), pos8 T->N, pos10 C->T (unambiguous substitution)
        r = V.compare_seqs(a, b)
        self.assertEqual(r["unambiguous_subs"], [10])
        self.assertEqual(r["ambiguity_diffs"], [5])
        self.assertEqual(r["n_diffs"], [8])
        self.assertEqual(r["comparable"], 8)

    def test_length_mismatch_raises(self):
        with self.assertRaises(ValueError):
            V.compare_seqs("ACGT", "ACG")

    def test_cli_writes_table_and_refuses_overwrite(self):
        tmp = tempfile.mkdtemp()
        try:
            fa, fb, out = (os.path.join(tmp, x) for x in ("a.fa", "b.fa", "o.tsv"))
            open(fa, "w").write(">s1\nACGTACGTAC\n>s2\nAAAA\n")
            open(fb, "w").write(">s1\nACGTRCGNAT\n")
            V.main(["compare-seq", "--a", fa, "--b", fb, "--id", "s1", "--out", out])
            row = list(csv.DictReader(open(out), delimiter="\t"))[0]
            self.assertEqual((row["unambiguous_subs"], row["ambiguity_diffs"], row["n_diffs"]), ("1", "1", "1"))
            self.assertEqual(row["subs_positions"], "10")
            with self.assertRaises(FileExistsError):
                V.main(["compare-seq", "--a", fa, "--b", fb, "--id", "s1", "--out", out])
            with self.assertRaises(SystemExit):
                V.main(["compare-seq", "--a", fa, "--b", fb, "--id", "nope", "--out", os.path.join(tmp, "z.tsv")])
        finally:
            shutil.rmtree(tmp)


@unittest.skipUnless(HAVE, "needs pysam and samtools")
class TestWithBam(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="v3test_")
        cls.ref = os.path.join(cls.tmp, "rot.fa")
        cls.seq = make_ref(cls.ref)
        cls.bamdir = os.path.join(cls.tmp, "bams")
        os.makedirs(cls.bamdir)
        # animal 'x1': 100 reads over rot0 30..79; at rot0 70 (orig 121): 70 ref / 30 alt (minor 0.30)
        # run: 60 reads keep 9 A, 40 reads delete one A
        reads = []
        alt = "G" if cls.seq[70] != "G" else "T"
        for i in range(100):
            q = list(cls.seq[30:80])
            if i < 30:
                q[70 - 30] = alt
            if i % 5 < 3:                                   # 60%: full 9-A run
                reads.append(("x%d" % i, 30, [(0, 50)], "".join(q), 0 if i % 2 else 16))
            else:                                           # 40%: one A deleted (query 49 bases)
                qq = "".join(q)
                qq = qq[:57 - 30] + qq[58 - 30:]
                reads.append(("x%d" % i, 30, [(0, 27), (2, 1), (0, 22)], qq, 0 if i % 2 else 16))
        write_bam(os.path.join(cls.bamdir, "x1_mt.bam"), cls.seq, reads)
        cls.animals = os.path.join(cls.tmp, "animals.txt")
        open(cls.animals, "w").write("x1\n")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def common(self):
        return ["--contig", CONTIG, "--shift", str(SHIFT), "--length", str(L), "--minq", "20"]

    def test_minor_scan_reports_fraction_in_original_coordinates(self):
        o1, o2 = os.path.join(self.tmp, "s1.tsv"), os.path.join(self.tmp, "s2.tsv")
        V.main(["minor-scan", "--bam-dir", self.bamdir, "--ref", self.ref, "--animals", self.animals, "--min-depth", "20",
                "--thr", "0.20", "--window", "300-310", "--out-sites", o1, "--out-summary", o2] + self.common())
        rows = list(csv.DictReader(open(o1), delimiter="\t"))
        hit = [r for r in rows if int(r["pos"]) == 70 + 51]
        self.assertEqual(len(hit), 1)
        self.assertAlmostEqual(float(hit[0]["minor_frac"]), 0.30, places=2)
        self.assertEqual(hit[0]["animal"], "x1")
        summ = list(csv.DictReader(open(o2), delimiter="\t"))[0]
        self.assertGreaterEqual(int(summ["sites_ge0.25"]), 1)

    def test_minor_scan_excludes_repeat_window_from_counts(self):
        o1, o2 = os.path.join(self.tmp, "w1.tsv"), os.path.join(self.tmp, "w2.tsv")
        V.main(["minor-scan", "--bam-dir", self.bamdir, "--ref", self.ref, "--animals", self.animals, "--min-depth", "20",
                "--thr", "0.20", "--window", "115-125", "--out-sites", o1, "--out-summary", o2] + self.common())
        self.assertFalse(any(int(r["pos"]) == 121 for r in csv.DictReader(open(o1), delimiter="\t")))
        summ = list(csv.DictReader(open(o2), delimiter="\t"))[0]
        self.assertEqual(int(summ["window_sites_ge0.20"]), 1)

    def test_homopolymer_distribution(self):
        out = os.path.join(self.tmp, "h.tsv")
        V.main(["homopolymer", "--bam-dir", self.bamdir, "--animals", self.animals, "--start", "100", "--end", "108",
                "--out", out] + self.common())
        r = list(csv.DictReader(open(out), delimiter="\t"))[0]
        self.assertEqual(int(r["spanning_reads"]), 100)
        self.assertEqual(int(r["len_9"]), 60)
        self.assertEqual(int(r["len_8"]), 40)
        self.assertAlmostEqual(float(r["frac_9"]), 0.6)

    def test_outputs_never_overwrite(self):
        out = os.path.join(self.tmp, "keep.tsv")
        open(out, "w").write("precious")
        with self.assertRaises(FileExistsError):
            V.main(["homopolymer", "--bam-dir", self.bamdir, "--animals", self.animals, "--start", "100", "--end", "108",
                    "--out", out] + self.common())
        self.assertEqual(open(out).read(), "precious")

    def test_unsafe_animal_id_rejected(self):
        bad = os.path.join(self.tmp, "bad.txt")
        open(bad, "w").write("../../etc/passwd\n")
        with self.assertRaises(ValueError):
            V.main(["homopolymer", "--bam-dir", self.bamdir, "--animals", bad, "--start", "100", "--end", "108",
                    "--out", os.path.join(self.tmp, "nope.tsv")] + self.common())

    def test_read_origin_end_to_end(self):
        # original BAM = same reads but the 30 alt reads are primary on a nuclear contig 'chr1'
        orig = os.path.join(self.tmp, "orig.sam")
        hdr = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:%s\tLN:%d\n@SQ\tSN:chr1\tLN:1000\n" % (CONTIG, L)
        lines = [hdr]
        for i in range(100):
            flag = 99 if i % 2 else 147
            contig = "chr1" if i < 30 else CONTIG
            lines.append("x%d\t%d\t%s\t10\t60\t5M\t=\t1\t0\tAAAAA\tIIIII\n" % (i, flag, contig))
        open(orig, "w").write("".join(lines))
        bam = orig[:-4] + ".bam"
        pysam.view("-b", "-o", bam + ".u", orig, catch_stdout=False)
        pysam.sort("-o", bam, bam + ".u")
        pysam.index(bam)
        bed = os.path.join(self.tmp, "r.bed")
        open(bed, "w").write("%s\t0\t%d\nchr1\t0\t1000\n" % (CONTIG, L))
        out = os.path.join(self.tmp, "ro.tsv")
        V.main(["read-origin", "--rot-bam", os.path.join(self.bamdir, "x1_mt.bam"), "--orig-bam", bam, "--bed", bed,
                "--positions", "121", "--out", out, "--threads", "1"] + self.common())
        rows = {r["allele_class"].split(":")[0]: r for r in csv.DictReader(open(out), delimiter="\t")}
        self.assertEqual(float(rows["minor"]["frac_nuclear"]), 1.0)
        self.assertEqual(float(rows["major"]["frac_nuclear"]), 0.0)


if __name__ == "__main__":
    unittest.main()
