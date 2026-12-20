#!/usr/bin/env python3
"""v3_tools.py - follow-up analyses for the Reviewer-2 revision (all read-only on inputs).

Subcommands
  annot-window   list annotation features overlapping a window of the mitochondrial genome (GFF3/GTF/GenBank)
  minor-scan     per-animal minor-allele fraction at every site of the mt genome (+ per-animal summary)
  homopolymer    run-length distribution of a homopolymer from reads that span it (is 11,559 an indel artefact?)
  fix-polya      delete one A from a poly-A run in animals whose reads say the run is one shorter than the reference
  read-origin    for reads carrying the minor / major allele at given sites: where did the ORIGINAL alignment put them?

Coordinates: 1-based positions of NC_005044.2 unless stated; the BAMs are on the rotated reference (rotate-back = ((r-1+shift) mod L)+1).
Outputs are opened with mode 'x' (refuse to overwrite). Animal IDs are validated before they touch a path.
"""
import argparse
import csv
import gzip
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from majority_consensus import parse_bases  # noqa: E402

ID_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


def safe_id(x):
    if not ID_RE.match(x) or x in (".", ".."):
        raise ValueError("unsafe sample id: %r" % x)
    return x


def to_rot(pos, shift, length):
    """original 1-based position -> rotated 1-based position."""
    return ((pos - 1 - shift) % length) + 1


def to_orig(rpos, shift, length):
    return ((rpos - 1 + shift) % length) + 1


def read_ids(path):
    ids = []
    for line in open(path):
        line = line.split("#")[0].strip()
        if line:
            ids.append(safe_id(line))
    return ids


def open_out(path):
    return open(path, "x", newline="")


# ----------------------------------------------------------------------------- annotation
def parse_gff(path, seqid):
    op = gzip.open if path.endswith(".gz") else open
    feats = []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != seqid:
                continue
            attrs = f[8]
            m = re.search(r"(?:Name|gene|product|ID|gene_id)[=\s\"]+([^;\"]+)", attrs)
            feats.append({"type": f[2], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                          "label": m.group(1) if m else attrs[:60], "attrs": attrs[:200]})
    return feats


def parse_genbank(path, seqid):
    from Bio import SeqIO  # noqa: PLC0415
    op = gzip.open if path.endswith(".gz") else open
    feats = []
    with op(path, "rt") as fh:
        for rec in SeqIO.parse(fh, "genbank"):
            if seqid not in (rec.id, rec.name):
                continue
            for ft in rec.features:
                q = ft.qualifiers
                label = (q.get("gene") or q.get("product") or q.get("note") or [""])[0]
                feats.append({"type": ft.type, "start": int(ft.location.start) + 1, "end": int(ft.location.end),
                              "strand": "+" if ft.location.strand != -1 else "-", "label": label,
                              "attrs": "; ".join("%s=%s" % (k, v[0]) for k, v in q.items())[:200]})
    return feats


def features_overlapping(feats, start, end):
    return sorted((f for f in feats if f["start"] <= end and f["end"] >= start), key=lambda f: (f["start"], f["end"]))


def cmd_annot_window(a):
    feats = parse_genbank(a.annot, a.seqid) if re.search(r"\.(gbff|gb|gbk)(\.gz)?$", a.annot) else parse_gff(a.annot, a.seqid)
    if not feats:
        sys.exit("no features for %s in %s" % (a.seqid, a.annot))
    hits = features_overlapping(feats, a.start, a.end)
    dloop = [f for f in feats if re.search(r"d.?loop|control", f["type"] + " " + f["label"] + " " + f["attrs"], re.I)]
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["role", "type", "start", "end", "strand", "label", "contains_window", "attributes"])
        for role, lst in (("overlaps_window", hits), ("d_loop_or_control_region", dloop)):
            for f in lst:
                w.writerow([role, f["type"], f["start"], f["end"], f["strand"], f["label"],
                            int(f["start"] <= a.start and f["end"] >= a.end), f["attrs"]])
    print("features on %s: %d; overlapping %d-%d: %d; D-loop/control entries: %d"
          % (a.seqid, len(feats), a.start, a.end, len(hits), len(dloop)))


# ----------------------------------------------------------------------------- minor-allele scan
def pileup_counts(bam, ref, contig, minq):
    """yield (rotated_pos, Counter of ACGT) using the same rules as majority_consensus.py (no MAPQ weighting)."""
    cmd = ["samtools", "mpileup", "-f", ref, "-Q", str(minq), "-q", "0", "-B", "-d", "1000000", "-r", contig, bam]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    for line in p.stdout:
        f = line.split("\t")
        if len(f) < 5:
            continue
        yield int(f[1]), Counter(b for b in parse_bases(f[4], f[2]) if b in "ACGT")
    if p.wait() != 0:
        sys.exit("samtools mpileup failed on %s" % bam)


def minor_info(cnt):
    d = sum(cnt.values())
    if d == 0:
        return 0, None, None, 0.0
    top = cnt.most_common(2)
    major = top[0][0]
    minor = top[1][0] if len(top) > 1 else None
    frac = (top[1][1] / d) if len(top) > 1 else 0.0
    return d, major, minor, frac


def in_window(pos, win):
    return win is not None and win[0] <= pos <= win[1]


def parse_window(s):
    if not s:
        return None
    m = re.match(r"^(\d+)-(\d+)$", s)
    if not m or int(m.group(1)) > int(m.group(2)):
        raise ValueError("bad window %r (use START-END)" % s)
    return int(m.group(1)), int(m.group(2))


def cmd_minor_scan(a):
    win = parse_window(a.window)
    ids = read_ids(a.animals)
    keep = set()
    if a.sites:
        keep = {int(x) for x in a.sites.split(",")}
    summ = []
    with open_out(a.out_sites) as fs:
        ws = csv.writer(fs, delimiter="\t")
        ws.writerow(["animal", "pos", "depth", "major", "minor", "minor_frac", "in_repeat_window"])
        for i in ids:
            bam = os.path.join(a.bam_dir, "%s_mt.bam" % i)
            n = Counter()
            for rpos, cnt in pileup_counts(bam, a.ref, a.contig, a.minq):
                d, maj, mn, fr = minor_info(cnt)
                if d < a.min_depth:
                    continue
                opos = to_orig(rpos, a.shift, a.length)
                if in_window(opos, win):
                    n["window_sites_ge%.2f" % a.thr] += fr >= a.thr
                    continue
                for t in (0.10, 0.15, 0.20, 0.25):
                    if fr >= t:
                        n["sites_ge%.2f" % t] += 1
                if fr >= a.thr or opos in keep:
                    ws.writerow([i, opos, d, maj, mn or "", "%.3f" % fr, 0])
            summ.append((i, n))
    with open_out(a.out_summary) as fo:
        w = csv.writer(fo, delimiter="\t")
        cols = ["sites_ge0.10", "sites_ge0.15", "sites_ge0.20", "sites_ge0.25", "window_sites_ge%.2f" % a.thr]
        w.writerow(["animal"] + cols)
        for i, n in summ:
            w.writerow([i] + [n[c] for c in cols])
    print("wrote", a.out_sites, a.out_summary)


# ----------------------------------------------------------------------------- homopolymer run length
def run_length_from_pairs(pairs, left_ref0, right_ref0, anchor):
    """pairs: list of (query_pos|None, ref_pos0|None) from pysam get_aligned_pairs(); the read must be aligned (not None, not
    deleted) at BOTH anchors (0-based reference positions left_ref0 < right_ref0). Returns the number of query bases strictly
    between the anchors minus 2*anchor (the flank bases that are not part of the run), or None if the read does not span."""
    ql = qr = None
    for q, r in pairs:
        if r == left_ref0 and q is not None:
            ql = q
        elif r == right_ref0 and q is not None:
            qr = q
    if ql is None or qr is None or qr <= ql:
        return None
    return (qr - ql - 1) - 2 * anchor


def cmd_homopolymer(a):
    import pysam  # noqa: PLC0415
    ids = read_ids(a.animals)
    lo = to_rot(a.start, a.shift, a.length) - 1          # 0-based rotated
    hi = to_rot(a.end, a.shift, a.length) - 1
    if hi < lo:
        sys.exit("run crosses the rotation point; choose another --shift")
    left, right = lo - 1 - a.anchor, hi + 1 + a.anchor
    lengths = list(range(a.min_len, a.max_len + 1))
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["animal", "spanning_reads"] + ["len_%d" % x for x in lengths] + ["other", "frac_%d" % (a.end - a.start + 1),
                                                                                   "frac_%d" % (a.end - a.start)])
        for i in ids:
            cnt = Counter()
            with pysam.AlignmentFile(os.path.join(a.bam_dir, "%s_mt.bam" % i), "rb") as bam:
                for rd in bam.fetch(a.contig, left, right + 1):
                    if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate or rd.is_qcfail:
                        continue
                    n = run_length_from_pairs(rd.get_aligned_pairs(), left, right, a.anchor)
                    if n is not None:
                        cnt[n] += 1
            tot = sum(cnt.values())
            ref_len = a.end - a.start + 1
            other = tot - sum(cnt[x] for x in lengths)
            w.writerow([i, tot] + [cnt[x] for x in lengths] + [other,
                       "%.3f" % (cnt[ref_len] / tot if tot else 0), "%.3f" % (cnt[ref_len - 1] / tot if tot else 0)])
    print("wrote", a.out)


# ----------------------------------------------------------------------------- read origin
def classify_origin(contig, mt_contig):
    if contig is None or contig == "*":
        return "unmapped"
    return "chrM" if contig == mt_contig else "nuclear"


def tabulate_origin(sam_lines, wanted, mt_contig):
    """sam_lines: SAM text lines; wanted: {read name: {(pos, class), ...}}. Matching is by read NAME only (the remap step
    makes reads single-end, so mate flags are not comparable between the two BAMs). A pair is 'nuclear' if ANY of its primary
    records is on a non-mt contig, else 'chrM' if any is on the mt contig, else 'unmapped'.
    Returns ({(pos, class): Counter(origin)}, set of read names found in the original BAM)."""
    seen = defaultdict(set)
    for line in sam_lines:
        f = line.split("\t", 6)
        if len(f) < 6 or f[0] not in wanted:
            continue
        flag = int(f[1])
        if flag & 0x900:
            continue
        seen[f[0]].add(classify_origin(None if flag & 4 else f[2], mt_contig))
    out = defaultdict(Counter)
    for name, kinds in seen.items():
        origin = "nuclear" if "nuclear" in kinds else "chrM" if "chrM" in kinds else "unmapped"
        for key in wanted[name]:
            out[key][origin] += 1
    return out, set(seen)


def cmd_read_origin(a):
    import pysam  # noqa: PLC0415
    sites = [int(x) for x in a.positions.split(",")]
    wanted = defaultdict(set)
    per = defaultdict(Counter)
    with pysam.AlignmentFile(a.rot_bam, "rb") as bam:
        for opos in sites:
            r0 = to_rot(opos, a.shift, a.length) - 1
            reads = defaultdict(list)
            for col in bam.pileup(a.contig, r0, r0 + 1, truncate=True, min_base_quality=a.minq, max_depth=1000000,
                                  stepper="all"):
                if col.reference_pos != r0:
                    continue
                for pr in col.pileups:
                    if pr.is_del or pr.is_refskip or pr.query_position is None:
                        continue
                    al = pr.alignment
                    b = al.query_sequence[pr.query_position]
                    reads[b].append(al.query_name)
            tot = Counter({b: len(v) for b, v in reads.items()})
            if not tot:
                continue
            (major, _), = tot.most_common(1)
            minors = [b for b, n in tot.items() if b != major and n / sum(tot.values()) >= a.min_minor]
            per[opos]["major"] = tot[major]
            for name in reads[major][:a.max_major]:
                wanted[name].add((opos, "major:" + major))
            for b in minors:
                per[opos]["minor:" + b] = tot[b]
                for name in reads[b]:
                    wanted[name].add((opos, "minor:" + b))
    cmd = ["samtools", "view", "-@", str(a.threads), "-M", "-L", a.bed, a.orig_bam]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, bufsize=1 << 20)
    tab, found = tabulate_origin(p.stdout, wanted, a.contig)
    if p.wait() != 0:
        sys.exit("samtools view failed on %s (the BAM must be coordinate-sorted AND indexed)" % a.orig_bam)
    if wanted and len(found) < 0.8 * len(wanted):
        sys.stderr.write("WARNING: only %d of %d read names were found in the original BAM (restricted to the BED): "
                         "the table is incomplete - check that --orig-bam is the BAM these reads came from\n" % (len(found), len(wanted)))
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pos", "allele_class", "reads_in_rot_bam", "matched_in_original", "primary_chrM", "primary_nuclear",
                    "primary_unmapped", "frac_nuclear"])
        for (pos, klass), c in sorted(tab.items()):
            m = sum(c.values())
            n_rot = per[pos]["major"] if klass.startswith("major") else per[pos][klass]
            w.writerow([pos, klass, n_rot, m, c["chrM"], c["nuclear"], c["unmapped"], "%.3f" % (c["nuclear"] / m if m else 0)])
    print("wrote", a.out)


# ----------------------------------------------------------------------------- poly-A indel correction
POLYA_OK = set("AWMRN")          # A and the IUPAC codes that contain A (plus N): the only characters allowed inside the run


def decide_polya_action(n, frac_ref, frac_minus1, ref_len, min_reads, min_frac):
    """Per animal: reads that span the run and show one base LESS than the reference run decide whether to delete one A."""
    if n < min_reads:
        return "undecided"
    if frac_minus1 >= min_frac and frac_minus1 > frac_ref:
        return "delete_one"
    if frac_ref >= min_frac:
        return "keep"
    return "undecided"


def fix_polya(seq, start, end, action):
    """Return (ungapped, aligned). 'aligned' keeps len(seq) columns (a '-' replaces the deleted base) so reference
    coordinates are unchanged; 'ungapped' is the true, one-base-shorter sequence."""
    if action != "delete_one":
        return seq, seq
    block = seq[start - 1:end]
    bad = set(block.upper()) - POLYA_OK
    if bad:
        raise ValueError("run %d-%d contains non-A bases %s (%r): not touching it" % (start, end, sorted(bad), block))
    n = len(block)
    return (seq[:start - 1] + "A" * (n - 1) + seq[end:],
            seq[:start - 1] + "A" * (n - 1) + "-" + seq[end:])


def cmd_fix_polya(a):
    fa = _fasta(a.fasta)
    rows = {r["animal"]: r for r in csv.DictReader(open(a.table), delimiter="\t")}
    for x in rows:
        safe_id(x)
    if set(rows) != set(fa):
        sys.exit("animals differ between the FASTA and the run-length table: only in FASTA %s; only in table %s"
                 % (sorted(set(fa) - set(rows)), sorted(set(rows) - set(fa))))
    ref_len = a.end - a.start + 1
    ung, ali, rep = {}, {}, []
    for animal, s in fa.items():
        r = rows[animal]
        n = int(r["spanning_reads"])
        f_ref, f_m1 = float(r["frac_%d" % ref_len]), float(r["frac_%d" % (ref_len - 1)])
        act = decide_polya_action(n, f_ref, f_m1, ref_len, a.min_reads, a.min_frac)
        ung[animal], ali[animal] = fix_polya(s, a.start, a.end, act)
        rep.append([animal, n, f_ref, f_m1, act, s[a.start - 1:a.end], ali[animal][a.start - 1:a.end]])
    for path, d in ((a.out_ungapped, ung), (a.out_aligned, ali)):
        with open_out(path) as fh:
            for k, v in d.items():
                fh.write(">%s\n" % k)
                for i in range(0, len(v), 80):
                    fh.write(v[i:i + 80] + "\n")
    with open_out(a.out_report) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["animal", "spanning_reads", "frac_ref_len", "frac_minus1", "action", "block_before", "block_after"])
        w.writerows(rep)
    cnt = Counter(r[4] for r in rep)
    print("poly-A %d-%d: %s; ungapped lengths: %s" % (a.start, a.end, dict(cnt), sorted({len(v) for v in ung.values()})))


# ----------------------------------------------------------------------------- Numt Parser (de Flamingh et al. 2023)
NP_CLASSES = ("cymt", "numt", "undetermined")


def parse_np_classes(lines):
    """Numt Parser TSV (9 columns, last = candidate) -> {read name: [classes]}; every row is kept, so a name used by both mates is visible."""
    out = defaultdict(list)
    for ln in lines:
        ln = ln.rstrip("\n")
        if not ln or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if len(f) < 9 or f[-1] not in NP_CLASSES:
            raise ValueError("unexpected Numt Parser row (need 9 tab-separated columns ending in %s): %r" % ("/".join(NP_CLASSES), ln[:120]))
        out[f[0]].append(f[-1])
    return dict(out)


def filter_sam_lines(sam_lines, classes, allowed):
    """Keep header lines and records whose name has Numt Parser calls ALL inside `allowed` (a name the parser did not see is dropped)."""
    kept, n_total, n_kept = [], 0, 0
    for ln in sam_lines:
        ln = ln.rstrip("\n")
        if ln.startswith("@"):
            kept.append(ln)
            continue
        n_total += 1
        cl = classes.get(ln.split("\t", 1)[0])
        if cl and all(x in allowed for x in cl):
            kept.append(ln)
            n_kept += 1
    return kept, n_kept, n_total


def np_summary(classes):
    cnt = Counter(x for v in classes.values() for x in v)
    n = sum(cnt.values())
    return {"n_calls": n, "cymt": cnt["cymt"], "numt": cnt["numt"], "undetermined": cnt["undetermined"],
            "frac_cymt": cnt["cymt"] / n if n else 0.0, "frac_numt": cnt["numt"] / n if n else 0.0,
            "frac_undetermined": cnt["undetermined"] / n if n else 0.0,
            "names_with_mixed_calls": sum(1 for v in classes.values() if len(set(v)) > 1)}


def cmd_np_filter(a):
    with open(a.tsv) as fh:
        classes = parse_np_classes(fh)
    allowed = set(a.keep.split(","))
    if not allowed <= set(NP_CLASSES):
        sys.exit("--keep must be a comma list from %s" % ",".join(NP_CLASSES))
    with open(a.sam) as fh:
        out, k, n = filter_sam_lines(fh, classes, allowed)
    with open_out(a.out) as fh:
        fh.write("\n".join(out) + "\n")
    print("%s: kept %d of %d alignment records (keep=%s)" % (a.id, k, n, a.keep))


def cmd_np_summary(a):
    rows = []
    for item in a.pair:
        animal, _, path = item.partition(":")
        safe_id(animal)
        with open(path) as fh:
            rows.append((animal, np_summary(parse_np_classes(fh))))
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["animal", "n_calls", "cymt", "numt", "undetermined", "frac_cymt", "frac_numt", "frac_undetermined", "names_with_mixed_calls"])
        for animal, s in rows:
            w.writerow([animal, s["n_calls"], s["cymt"], s["numt"], s["undetermined"], "%.4f" % s["frac_cymt"], "%.4f" % s["frac_numt"],
                        "%.4f" % s["frac_undetermined"], s["names_with_mixed_calls"]])
    print("wrote %s (%d animals)" % (a.out, len(rows)))


# ----------------------------------------------------------------------------- leave-one-out
def drop_seqs(seqs, drop):
    missing = [x for x in drop if x not in seqs]
    if missing:
        raise ValueError("not in the FASTA: %s" % ", ".join(missing))
    out = {k: v for k, v in seqs.items() if k not in set(drop)}
    if not out:
        raise ValueError("nothing left after dropping %s" % ", ".join(drop))
    return out


def compare_kv(full, loo):
    rows = []
    for k in full:
        a, b = full[k], loo.get(k, "")
        try:
            delta = "%.6f" % (float(b) - float(a))
        except ValueError:
            delta = ""
        rows.append((k, a, b, delta))
    return rows


def _read_kv(path):
    with open(path) as fh:
        return dict(ln.rstrip("\n").split("\t", 1) for ln in fh if "\t" in ln)


def cmd_drop_seqs(a):
    seqs = _fasta(a.fasta)
    kept = drop_seqs(seqs, a.drop.split())
    with open_out(a.out) as fh:
        for k, v in kept.items():
            fh.write(">%s\n" % k)
            for i in range(0, len(v), 80):
                fh.write(v[i:i + 80] + "\n")
    print("dropped %s; %d sequences kept" % (a.drop, len(kept)))


def cmd_kv_compare(a):
    rows = compare_kv(_read_kv(a.full), _read_kv(a.loo))
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["metric", "all_animals", "leave_out", "difference"])
        w.writerows(rows)
    print("wrote %s" % a.out)


# ----------------------------------------------------------------------------- compare two sequences
def compare_seqs(a, b):
    if len(a) != len(b):
        raise ValueError("sequences differ in length (%d vs %d)" % (len(a), len(b)))
    unamb, amb, nn, comp = [], [], [], 0
    for i, (x, y) in enumerate(zip(a.upper(), b.upper()), 1):
        if x == y:
            if x in "ACGT":
                comp += 1
            continue
        if x == "N" or y == "N":
            nn.append(i)
        elif x not in "ACGT" or y not in "ACGT":
            amb.append(i)
        else:
            unamb.append(i)
            comp += 1
    return {"unambiguous_subs": unamb, "ambiguity_diffs": amb, "n_diffs": nn, "comparable": comp}


def _fasta(path):
    import bbglib  # noqa: PLC0415
    return bbglib.read_fasta(path)


def cmd_compare_seq(a):
    fa, fb = _fasta(a.a), _fasta(a.b)
    if a.id not in fa or a.id not in fb:
        sys.exit("id %r not in both FASTA files" % a.id)
    r = compare_seqs(fa[a.id], fb[a.id])
    with open_out(a.out) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "comparable_sites", "unambiguous_subs", "ambiguity_diffs", "n_diffs", "subs_positions",
                    "ambiguity_positions", "n_positions"])
        w.writerow([a.id, r["comparable"], len(r["unambiguous_subs"]), len(r["ambiguity_diffs"]), len(r["n_diffs"]),
                    ";".join(map(str, r["unambiguous_subs"])), ";".join(map(str, r["ambiguity_diffs"])),
                    ";".join(map(str, r["n_diffs"]))])
    print("%s: %d unambiguous substitutions, %d ambiguity differences, %d N differences"
          % (a.id, len(r["unambiguous_subs"]), len(r["ambiguity_diffs"]), len(r["n_diffs"])))


# ----------------------------------------------------------------------------- CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    s = sp.add_parser("annot-window")
    s.add_argument("--annot", required=True)
    s.add_argument("--seqid", default="NC_005044.2")
    s.add_argument("--start", type=int, required=True)
    s.add_argument("--end", type=int, required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_annot_window)

    def common(s):
        s.add_argument("--contig", default="NC_005044.2")
        s.add_argument("--shift", type=int, default=8000)
        s.add_argument("--length", type=int, default=16643)
        s.add_argument("--minq", type=int, default=20)

    s = sp.add_parser("minor-scan")
    common(s)
    s.add_argument("--bam-dir", required=True, help="folder with <id>_mt.bam on the rotated reference (e.g. 03_arms/D_rot)")
    s.add_argument("--ref", required=True, help="rotated reference FASTA (01_numt/ref_mt_rot.fa)")
    s.add_argument("--animals", required=True)
    s.add_argument("--min-depth", type=int, default=100)
    s.add_argument("--thr", type=float, default=0.20)
    s.add_argument("--sites", default="", help="comma list of positions always written (e.g. the curated sites)")
    s.add_argument("--window", default="15900-15990", help="repeat window excluded from the genome-wide counts")
    s.add_argument("--out-sites", required=True)
    s.add_argument("--out-summary", required=True)
    s.set_defaults(fn=cmd_minor_scan)

    s = sp.add_parser("homopolymer")
    common(s)
    s.add_argument("--bam-dir", required=True)
    s.add_argument("--animals", required=True)
    s.add_argument("--start", type=int, required=True, help="first base of the run (original coordinates)")
    s.add_argument("--end", type=int, required=True)
    s.add_argument("--anchor", type=int, default=2, help="flank bases outside the run that must be aligned")
    s.add_argument("--min-len", type=int, default=6)
    s.add_argument("--max-len", type=int, default=12)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_homopolymer)

    s = sp.add_parser("read-origin")
    common(s)
    s.add_argument("--rot-bam", required=True)
    s.add_argument("--orig-bam", required=True)
    s.add_argument("--bed", required=True, help="NUMT BED used to extract the reads (01_numt/numt_p0_default.bed)")
    s.add_argument("--positions", required=True, help="comma list, original coordinates")
    s.add_argument("--min-minor", type=float, default=0.10)
    s.add_argument("--max-major", type=int, default=3000)
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_read_origin)

    s = sp.add_parser("drop-seqs")
    s.add_argument("--fasta", required=True)
    s.add_argument("--drop", required=True, help="space-separated sequence names")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_drop_seqs)

    s = sp.add_parser("kv-compare")
    s.add_argument("--full", required=True)
    s.add_argument("--loo", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_kv_compare)

    s = sp.add_parser("np-filter")
    s.add_argument("--sam", required=True)
    s.add_argument("--tsv", required=True)
    s.add_argument("--keep", default="cymt")
    s.add_argument("--id", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_np_filter)

    s = sp.add_parser("np-summary")
    s.add_argument("--pair", action="append", required=True, help="animal:path-to-numtparser.tsv (repeatable)")
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_np_summary)

    s = sp.add_parser("fix-polya")
    s.add_argument("--fasta", required=True, help="final consensus, reference coordinates (e.g. arm D)")
    s.add_argument("--table", required=True, help="homopolymer_<start>_<end>.tsv from the homopolymer subcommand")
    s.add_argument("--start", type=int, required=True)
    s.add_argument("--end", type=int, required=True)
    s.add_argument("--min-reads", type=int, default=50)
    s.add_argument("--min-frac", type=float, default=0.5)
    s.add_argument("--out-ungapped", required=True)
    s.add_argument("--out-aligned", required=True)
    s.add_argument("--out-report", required=True)
    s.set_defaults(fn=cmd_fix_polya)

    s = sp.add_parser("compare-seq")
    s.add_argument("--a", required=True)
    s.add_argument("--b", required=True)
    s.add_argument("--id", required=True)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_compare_seq)

    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
