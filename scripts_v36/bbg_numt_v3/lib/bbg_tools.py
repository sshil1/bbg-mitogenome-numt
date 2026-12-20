#!/usr/bin/env python3
"""bbg_tools.py - command-line front end used by run_revision_pipeline.sh.

Subcommands (all read-only on inputs, write only to the paths you give them):
  numt-loci        PAF -> BED of NUMT loci (+ optional mt coverage table)
  rotate-ref       write a rotated copy of the mitochondrial reference
  rotate-back      rotate a multi-FASTA of consensus sequences back to reference coordinates
  mask-recurrent   HiFi-free rule: N-mask positions that are IUPAC in >= FRAC of animals
  depth-summary    mean depth at positions 1-300 vs the rest from a BAM (samtools depth)
  repro-check      regenerated consensus vs published consensus outside curated positions
  compare          all arms vs HiFi, cohort metrics, curated-site tables, D863F independent check
"""
import argparse
import csv
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bbglib as B  # noqa: E402


def _tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def read_curated(path):
    """Returns {pos: group}. First two columns: position, group. Header row skipped."""
    out = {}
    with open(path) as fh:
        for i, line in enumerate(fh):
            f = line.rstrip("\n").split("\t")
            if i == 0 and not f[0].isdigit():
                continue
            if f and f[0].isdigit():
                out[int(f[0])] = f[1] if len(f) > 1 else ""
    return out


# ------------------------------------------------------------------ subcommands
def cmd_numt_loci(a):
    hits = B.select_hits(B.parse_paf(a.paf), a.mt, a.minlen, a.minid)
    loci = B.numt_loci(hits, a.flank)
    with open(a.bed_out, "w") as fh:
        fh.write("%s\t0\t%d\n" % (a.mt, a.mt_len))
        for c, s, e in loci:
            fh.write("%s\t%d\t%d\n" % (c, s, e))
    print("hits=%d loci=%d bp=%d" % (len(hits), len(loci), sum(e - s for _, s, e in loci)))
    if loci:
        sz = sorted(e - s for _, s, e in loci)
        print("locus_size_incl_flank min=%d median=%d max=%d" % (sz[0], sz[len(sz) // 2], sz[-1]))
    if a.cov_out:
        cov = B.mt_coverage(hits, a.mt_len)
        _tsv(a.cov_out, ["mt_pos", "n_numt_hits"], [(i + 1, c) for i, c in enumerate(cov)])
        first = cov[:300]
        print("mt positions covered by >=1 NUMT hit: %d of %d; positions 1-300 covered: %d of 300"
              % (sum(1 for c in cov if c), a.mt_len, sum(1 for c in first if c)))


def cmd_rotate_ref(a):
    d = B.read_fasta(a.inp)
    if len(d) != 1:
        sys.exit("expected exactly one sequence in %s" % a.inp)
    name, s = next(iter(d.items()))
    B.write_fasta(a.out, {name: s[a.shift:] + s[:a.shift]})


def cmd_rotate_back(a):
    d = B.read_fasta(a.inp)
    out = {}
    for k, s in d.items():
        if len(s) != a.length:
            sys.exit("%s has length %d, expected %d" % (k, len(s), a.length))
        out[B.safe_id(k)] = B.rotate_back(s, a.shift)
    B.write_fasta(a.out, out)


def cmd_mask_recurrent(a):
    seqs = B.read_fasta(a.inp)
    flagged = B.recurrent_mixed(seqs, a.frac)
    masked = B.mask_positions(seqs, [p for p, _ in flagged])
    B.write_fasta(a.out, masked)
    cur = read_curated(a.curated) if a.curated else {}
    rows = [(p, n, "%.2f" % (n / len(seqs)), cur.get(p, "-")) for p, n in flagged]
    _tsv(a.report, ["pos", "n_animals_mixed", "frac", "curated_group_in_manuscript"], rows)
    flagged_set = {p for p, _ in flagged}
    hit = sorted(p for p in cur if p in flagged_set)
    print("frac>=%.2f: %d positions flagged; %d of %d curated/masked positions recovered; "
          "%d flagged positions not in the curated list"
          % (a.frac, len(flagged), len(hit), len(cur), len(flagged_set - set(cur))))


def cmd_depth_summary(a):
    cmd = ["samtools", "depth", "-a", "-r", a.contig, a.bam]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    s1 = n1 = s2 = n2 = 0
    mn = None
    for line in p.stdout:
        f = line.split("\t")
        r, d = int(f[1]), int(f[2])
        o = ((r - 1 + a.shift) % a.length) + 1          # rotated -> original coordinate
        if o <= a.first:
            s1 += d
            n1 += 1
            mn = d if mn is None else min(mn, d)
        else:
            s2 += d
            n2 += 1
    if p.wait() != 0:
        sys.exit("samtools depth failed on %s" % a.bam)
    print("\t".join([a.label, "%.1f" % (s1 / max(n1, 1)), str(mn if mn is not None else 0),
                     "%.1f" % (s2 / max(n2, 1))]))


def cmd_repro_check(a):
    new = B.read_fasta(a.new)[a.animal]
    pub = B.read_fasta(a.published)[a.animal]
    if len(new) != len(pub):
        sys.exit("length differs: regenerated %d vs published %d" % (len(new), len(pub)))
    skip = set(read_curated(a.curated)) if a.curated else set()
    diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(new, pub))
             if x in B.ACGT and y in B.ACGT and x != y and (i + 1) not in skip]
    print("%s: %d substitutions vs published outside curated positions" % (a.animal, len(diffs)))
    for d in diffs[:50]:
        print("  pos %d regenerated=%s published=%s" % d)
    sys.exit(0 if len(diffs) <= a.max_diff else 3)


def _load_arms(items):
    arms = {}
    for it in items:
        name, path = it.split("=", 1)
        arms[name] = B.read_fasta(path)
    return arms


def cmd_compare(a):
    os.makedirs(a.outdir, exist_ok=True)
    arms = _load_arms(a.arm)
    cur = read_curated(a.curated) if a.curated else {}
    hifi = B.read_fasta(a.hifi)
    hifi_seq = next(iter(hifi.values()))
    d863 = B.read_fasta(a.d863f) if a.d863f else None
    ref_arm = arms[a.ref_arm]
    ref_seq = ref_arm[a.hifi_animal]
    proj_803, ins_803 = B.project_onto(ref_seq, hifi_seq, a.mafft)
    proj_d863 = B.project_onto(ref_seq, next(iter(d863.values())), a.mafft)[0] if d863 else None

    # 1. per-arm summary
    summ = []
    for name, seqs in arms.items():
        m = B.cohort_metrics(seqs)
        row = {"arm": name, **m}
        if a.hifi_animal in seqs:
            r = B.compare_to_hifi(seqs[a.hifi_animal], proj_803)
            row.update({"hifi_comparable_sites": r["comparable"], "hifi_substitutions": len(r["subs"]),
                        "hifi_ambig_compatible": r["ambig_compatible"],
                        "hifi_ambig_incompatible": len(r["ambig_incompatible"]),
                        "hifi_N_sites": r["N_vs_base"]})
            _tsv(os.path.join(a.outdir, "mismatch_%s_vs_%s_HiFi.tsv" % (name, a.hifi_animal)),
                 ["pos", "consensus", "hifi", "type"],
                 [(p, c, h, "substitution") for p, c, h in r["subs"]] +
                 [(p, c, h, "ambiguity_incompatible_with_hifi") for p, c, h in r["ambig_incompatible"]])
        summ.append(row)
    cols = ["arm", "n_animals", "length", "mean_N_per_animal", "mean_IUPAC_per_animal", "variable_sites",
            "variable_sites_1_300", "pi", "mean_pairwise_diff", "hifi_comparable_sites",
            "hifi_substitutions", "hifi_ambig_compatible", "hifi_ambig_incompatible", "hifi_N_sites"]
    _tsv(os.path.join(a.outdir, "arm_summary.tsv"), cols,
         [[("%.6g" % r[c]) if isinstance(r.get(c), float) else r.get(c, "") for c in cols] for r in summ])

    # 2. curated sites: allele calls per arm + both HiFi mitogenomes
    rows = []
    for pos in sorted(cur):
        h803 = proj_803[pos - 1]
        hd = proj_d863[pos - 1] if proj_d863 else "NA"
        agree = ("yes" if h803 == hd else "NO") if proj_d863 else "NA"
        row = [pos, cur[pos], h803, hd, agree]
        for name, seqs in arms.items():
            cnt = B.call_counts(seqs, pos)
            row.append(";".join("%s:%d" % kv for kv in sorted(cnt.items())))
        rows.append(row)
    _tsv(os.path.join(a.outdir, "curated_sites_by_arm.tsv"),
         ["pos", "group", "HiFi_%s" % a.hifi_animal, "HiFi_D863F", "HiFi_803M_equals_D863F"] + list(arms), rows)

    # 3. independent check: 803M-derived curated alleles vs the other HiFi animal
    if proj_d863:
        nd = sum(1 for p in cur if cur[p] and not cur[p].startswith("masked") and proj_803[p - 1] != proj_d863[p - 1])
        nc = sum(1 for p in cur if cur[p] and not cur[p].startswith("masked"))
        print("D863F independent check: at %d curated positions, D863F HiFi differs from 803M HiFi at %d" % (nc, nd))
        r = B.compare_to_hifi("".join(proj_803), proj_d863)
        print("whole-genome 803M HiFi vs D863F HiFi: %d substitutions over %d comparable sites"
              % (len(r["subs"]), r["comparable"]))

    # 4. variable sites in positions 1-300 per arm
    out = []
    for name, seqs in arms.items():
        for i in range(300):
            cnt = B.Counter(s[i] for s in seqs.values() if s[i] in B.ACGT)
            if len(cnt) >= 2:
                out.append((name, i + 1, ";".join("%s:%d" % kv for kv in sorted(cnt.items()))))
    _tsv(os.path.join(a.outdir, "variable_sites_1_300_by_arm.tsv"), ["arm", "pos", "alleles"], out)
    print("wrote tables to", a.outdir)


def cmd_subset(a):
    ids = []
    with open(a.ids) as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                ids.append(B.safe_id(line))
    d = B.read_fasta(a.inp)
    missing = [i for i in ids if i not in d]
    if missing:
        sys.exit("ids missing from %s: %s" % (a.inp, ",".join(missing)))
    B.write_fasta(a.out, {i: d[i] for i in ids})
    print("subset: %d sequences" % len(ids))


def cmd_sweep_row(a):
    """One TSV row describing a single-animal consensus relative to a default consensus (and the HiFi)."""
    new = B.read_fasta(a.fasta)[a.animal]
    ref = B.read_fasta(a.default)[a.animal]
    n_sub = sum(1 for x, y in zip(new, ref) if x in B.ACGT and y in B.ACGT and x != y)
    n_amb_change = sum(1 for x, y in zip(new, ref) if x != y and not (x in B.ACGT and y in B.ACGT))
    row = [a.label, a.animal, a.reads, sum(1 for c in new if c in B.IUPAC_SET), new.count("N"),
           n_sub, n_amb_change]
    if a.hifi:
        hs = next(iter(B.read_fasta(a.hifi).values()))
        proj, _ = B.project_onto(ref, hs, a.mafft)
        r = B.compare_to_hifi(new, proj)
        row += [len(r["subs"]), len(r["ambig_incompatible"]), r["comparable"]]
    else:
        row += ["NA", "NA", "NA"]
    print("\t".join(map(str, row)))


def cmd_summarize(a):
    d = a.dir
    lines = ["# NUMT-revision analyses: summary of results", ""]
    p = os.path.join(d, "arm_summary.tsv")
    if os.path.exists(p):
        rows = list(csv.reader(open(p), delimiter="\t"))
        keep = ["arm", "n_animals", "mean_N_per_animal", "mean_IUPAC_per_animal", "variable_sites",
                "variable_sites_1_300", "pi", "hifi_comparable_sites", "hifi_substitutions",
                "hifi_ambig_incompatible"]
        idx = [rows[0].index(k) for k in keep if k in rows[0]]
        lines += ["## Arms compared", "", "| " + " | ".join(rows[0][i] for i in idx) + " |",
                  "|" + "---|" * len(idx)]
        for r in rows[1:]:
            lines.append("| " + " | ".join(r[i] for i in idx) + " |")
        lines.append("")
    p = os.path.join(d, "curated_sites_by_arm.tsv")
    if os.path.exists(p):
        rows = list(csv.reader(open(p), delimiter="\t"))
        if rows and "HiFi_803M_equals_D863F" in rows[0]:
            k = rows[0].index("HiFi_803M_equals_D863F")
            vals = [r[k] for r in rows[1:]]
            lines += ["## Independent check (second HiFi mitogenome)", "",
                      "At %d curated/masked positions the D863F HiFi equals the 803M HiFi at %d (differs at %d)."
                      % (len(vals), vals.count("yes"), vals.count("NO")), ""]
    p = os.path.join(d, "depth_summary.tsv")
    if os.path.exists(p):
        acc = {}
        for line in open(p):
            f = line.rstrip("\n").split("\t")
            if len(f) == 5 and f[0] != "arm":
                acc.setdefault(f[0], []).append((float(f[2]), float(f[4])))
        lines += ["## Mean depth: positions 1-300 vs rest (mean over animals)", "",
                  "| arm | depth 1-300 | depth 301-end | ratio |", "|---|---|---|---|"]
        for arm, v in acc.items():
            a1 = sum(x for x, _ in v) / len(v)
            a2 = sum(y for _, y in v) / len(v)
            lines.append("| %s | %.1f | %.1f | %.2f |" % (arm, a1, a2, a1 / a2 if a2 else float("nan")))
        lines.append("")
    open(os.path.join(d, "SUMMARY.md"), "w").write("\n".join(lines) + "\n")
    print("wrote", os.path.join(d, "SUMMARY.md"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    p = sp.add_parser("numt-loci")
    p.add_argument("--paf", required=True); p.add_argument("--mt", required=True)
    p.add_argument("--mt-len", type=int, required=True)
    p.add_argument("--minlen", type=int, default=100); p.add_argument("--minid", type=float, default=0.80)
    p.add_argument("--flank", type=int, default=300)
    p.add_argument("--bed-out", required=True); p.add_argument("--cov-out")
    p.set_defaults(f=cmd_numt_loci)

    p = sp.add_parser("rotate-ref")
    p.add_argument("--in", dest="inp", required=True); p.add_argument("--out", required=True)
    p.add_argument("--shift", type=int, required=True)
    p.set_defaults(f=cmd_rotate_ref)

    p = sp.add_parser("rotate-back")
    p.add_argument("--in", dest="inp", required=True); p.add_argument("--out", required=True)
    p.add_argument("--shift", type=int, required=True); p.add_argument("--length", type=int, required=True)
    p.set_defaults(f=cmd_rotate_back)

    p = sp.add_parser("mask-recurrent")
    p.add_argument("--in", dest="inp", required=True); p.add_argument("--out", required=True)
    p.add_argument("--report", required=True); p.add_argument("--frac", type=float, required=True)
    p.add_argument("--curated")
    p.set_defaults(f=cmd_mask_recurrent)

    p = sp.add_parser("depth-summary")
    p.add_argument("--bam", required=True); p.add_argument("--contig", required=True)
    p.add_argument("--shift", type=int, default=0); p.add_argument("--length", type=int, required=True)
    p.add_argument("--first", type=int, default=300); p.add_argument("--label", required=True)
    p.set_defaults(f=cmd_depth_summary)

    p = sp.add_parser("repro-check")
    p.add_argument("--new", required=True); p.add_argument("--published", required=True)
    p.add_argument("--animal", required=True); p.add_argument("--curated")
    p.add_argument("--max-diff", type=int, default=5)
    p.set_defaults(f=cmd_repro_check)

    p = sp.add_parser("compare")
    p.add_argument("--arm", action="append", required=True, help="NAME=FASTA (repeatable)")
    p.add_argument("--ref-arm", required=True, help="arm whose HIFI_ANIMAL sequence defines coordinates")
    p.add_argument("--hifi", required=True); p.add_argument("--hifi-animal", required=True)
    p.add_argument("--d863f"); p.add_argument("--curated")
    p.add_argument("--mafft", default="mafft"); p.add_argument("--outdir", required=True)
    p.set_defaults(f=cmd_compare)

    p = sp.add_parser("subset")
    p.add_argument("--in", dest="inp", required=True); p.add_argument("--ids", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(f=cmd_subset)

    p = sp.add_parser("sweep-row")
    p.add_argument("--fasta", required=True); p.add_argument("--default", required=True)
    p.add_argument("--animal", required=True); p.add_argument("--label", required=True)
    p.add_argument("--reads", default="NA"); p.add_argument("--hifi"); p.add_argument("--mafft", default="mafft")
    p.set_defaults(f=cmd_sweep_row)

    p = sp.add_parser("summarize")
    p.add_argument("--dir", required=True)
    p.set_defaults(f=cmd_summarize)

    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
