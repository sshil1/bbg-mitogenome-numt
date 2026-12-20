#!/usr/bin/env python3
"""phylo_tools.py - rebuild the phylogeny inputs from the FINAL 22 consensus sequences and summarise the trees.

  build-inputs   complete / D-loop / world raw FASTAs: the 22 final sequences + the same reference sequences as the manuscript
                 (oriented and rotated to NC_005044.2 coordinates; gaps stripped)
  tree-summary   BBG monophyly, nearest labelled reference, haplogroup call per animal, BBG-BBG distances (from an ML tree)

Read-only on inputs; outputs are opened with mode 'x' (never overwrite).
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bbglib as B  # noqa: E402


def open_x(path):
    return open(path, "x", newline="")


def write_fa(path, items):
    with open_x(path) as fh:
        for k, s in items:
            fh.write(">%s\n" % k)
            for i in range(0, len(s), 80):
                fh.write(s[i:i + 80] + "\n")


def read_fa_raw(path):
    """id (first token) -> (full header, sequence upper, gaps removed); keeps order."""
    out, k, h = {}, None, None
    for line in open(path):
        line = line.rstrip("\r\n")
        if line.startswith(">"):
            h = line[1:]
            k = h.split()[0]
            if k in out:
                raise ValueError("duplicate id %r in %s" % (k, path))
            out[k] = [h, []]
        elif k is not None:
            out[k][1].append(line.strip())
    return {k: (v[0], "".join(v[1]).replace("-", "").upper()) for k, v in out.items()}


def orient_refs(final, others):
    """others: {id: (header, seq)} -> list of (header, oriented seq); the anchor is the first final sequence."""
    ref = next(iter(final.values()))
    out, notes = [], []
    for k, (h, s) in others.items():
        try:
            s2 = B.orient_to(ref, s)
            notes.append((k, "oriented", len(s)))
        except ValueError:
            s2 = s
            notes.append((k, "NO_ANCHOR_left_as_is", len(s)))
        out.append((h, s2))
    return out, notes


def cut_dloop(seg_ref, old_seq, new_seq, k=30):
    a, b = old_seq.find(seg_ref[:k]), old_seq.find(seg_ref[-k:])
    if a < 0 or b < 0 or b + k <= a:
        raise ValueError("D-loop anchor not found")
    return new_seq[a:b + k]


def cmd_build_inputs(a):
    final = B.read_fasta(a.final)
    names = list(final)
    if len(names) != a.n:
        sys.exit("expected %d final sequences, found %d" % (a.n, len(names)))
    aligned = final
    if a.final_aligned:
        aligned = B.read_fasta(a.final_aligned)
        if list(aligned) != names:
            sys.exit("--final-aligned must hold the same animals in the same order")
        for n in names:
            if aligned[n].replace("-", "") != final[n]:
                sys.exit("--final-aligned differs from --final for %s beyond the gap characters" % n)
    lens = {len(s) for s in aligned.values()}
    if len(lens) != 1:
        sys.exit("final sequences differ in length: %s" % sorted(lens))
    os.makedirs(a.outdir, exist_ok=True)
    report = []
    # complete genomes
    comp = read_fa_raw(os.path.join(a.alignments, "bbg_complete_raw.fasta"))
    miss = [n for n in names if n not in comp]
    if miss:
        sys.exit("complete set lacks BBG animals: %s" % miss)
    refs, notes = orient_refs(final, {k: v for k, v in comp.items() if k not in final})
    write_fa(os.path.join(a.outdir, "complete_final_raw.fa"), [(n, final[n]) for n in names] + [(h, s) for h, s in refs])
    report += [("complete", k, st, n) for k, st, n in notes]
    # D-loop: segment boundaries from the old consensus, content from the final one
    old = B.read_fasta(a.old_consensus)
    dl = read_fa_raw(os.path.join(a.alignments, "bbg_dloop_raw.fasta"))
    miss = [n for n in names if n not in dl or n not in old]
    if miss:
        sys.exit("D-loop set or old consensus lacks BBG animals: %s" % miss)
    if len(next(iter(aligned.values()))) != len(next(iter(old.values()))):
        sys.exit("the aligned final sequences and the old consensus are not in the same coordinate frame")
    items = [(n, cut_dloop(dl[n][1], old[n], aligned[n]).replace("-", "")) for n in names]
    items += [(h, s) for k, (h, s) in dl.items() if k not in final]
    write_fa(os.path.join(a.outdir, "dloop_final_raw.fa"), items)
    # world
    wd = read_fa_raw(os.path.join(a.alignments, "bbg_world_aligned.fasta"))
    miss = [n for n in names if n not in wd]
    if miss:
        sys.exit("world set lacks BBG animals: %s" % miss)
    excl = set(a.exclude.split(",")) if a.exclude else set()
    refs, notes = orient_refs(final, {k: v for k, v in wd.items() if k not in final and k not in excl})
    write_fa(os.path.join(a.outdir, "world_final_raw.fa"), [(n, final[n]) for n in names] + [(h, s) for h, s in refs])
    report += [("world", k, st, n) for k, st, n in notes]
    with open_x(os.path.join(a.outdir, "build_inputs_report.tsv")) as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["set", "reference_id", "orientation", "length"])
        w.writerows(report)
    bad = [r for r in report if r[2] != "oriented"]
    print("complete=%d dloop=%d world=%d sequences; references without anchor (left as is): %d"
          % (len(names) + sum(1 for r in report if r[0] == "complete"), len(items),
             len(names) + sum(1 for r in report if r[0] == "world"), len(bad)))
    for r in bad:
        print("  NO ANCHOR:", r)


def summarise_tree(tree_path, bbg, labels, k=5):
    import dendropy  # noqa: PLC0415
    t = dendropy.Tree.get(path=tree_path, schema="newick", preserve_underscores=True)
    tips = [lf.taxon.label for lf in t.leaf_node_iter()]
    miss = [b for b in bbg if b not in tips]
    if miss:
        raise ValueError("BBG tips missing from the tree: %s" % miss)
    pdm = t.phylogenetic_distance_matrix()
    tx = {x.label: x for x in t.taxon_namespace}
    refs = [x for x in tips if x not in set(bbg)]
    # monophyly of the BBG set (unrooted split) and non-BBG tips inside the BBG MRCA clade
    t.is_rooted = False
    t.encode_bipartitions()
    mask = sum(1 << i for i, x in enumerate(t.taxon_namespace) if x.label in set(bbg))
    full = (1 << len(t.taxon_namespace)) - 1
    split = any(e.bipartition.split_bitmask in (mask, full ^ mask) for e in t.postorder_edge_iter() if e.bipartition)
    t.reroot_at_midpoint(update_bipartitions=True)         # MRCA/clade membership needs a root; midpoint is reproducible
    mrca = t.mrca(taxon_labels=bbg)
    inside = sorted(set(n.taxon.label for n in mrca.leaf_iter()) - set(bbg))
    rows = []
    for b in bbg:
        ds = sorted((pdm.patristic_distance(tx[b], tx[r]), r) for r in refs)
        lab = [(d, r) for d, r in ds if labels.get(r, "-") != "-"]
        nearest_lab = lab[0] if lab else (None, None)
        votes = Counter(labels[r] for _, r in lab[:k])
        rows.append({"animal": b, "nearest_ref": ds[0][1], "nearest_dist": round(ds[0][0], 5),
                     "nearest_labelled_ref": nearest_lab[1], "nearest_labelled_dist": round(nearest_lab[0], 5) if lab else "",
                     "haplogroup_nearest_labelled": labels.get(nearest_lab[1], "") if lab else "",
                     "haplogroup_vote_k%d" % k: ";".join("%s:%d" % x for x in votes.most_common())})
    bd = [pdm.patristic_distance(tx[x], tx[y]) for i, x in enumerate(bbg) for y in bbg[i + 1:]]
    return {"tips": len(tips), "bbg_forms_split": split, "nonbbg_in_bbg_mrca": inside, "rows": rows,
            "bbg_pair_mean": sum(bd) / len(bd), "bbg_pair_max": max(bd)}


def cmd_tree_summary(a):
    bbg = [x.strip() for x in open(a.animals) if x.strip() and not x.startswith("#")]
    for x in bbg:
        B.safe_id(x)
    labels = json.load(open(a.labels))
    r = summarise_tree(a.tree, bbg, labels, a.k)
    with open_x(a.out) as fh:
        w = csv.DictWriter(fh, fieldnames=list(r["rows"][0]), delimiter="\t")
        w.writeheader()
        w.writerows(r["rows"])
    print("tips=%d BBG_forms_a_split=%s non-BBG tips inside the BBG MRCA clade=%d BBG-BBG patristic mean=%.5f max=%.5f"
          % (r["tips"], r["bbg_forms_split"], len(r["nonbbg_in_bbg_mrca"]), r["bbg_pair_mean"], r["bbg_pair_max"]))
    print("haplogroup of nearest labelled reference:", dict(Counter(x["haplogroup_nearest_labelled"] for x in r["rows"])))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    s = sp.add_parser("build-inputs")
    s.add_argument("--final", required=True)
    s.add_argument("--alignments", required=True, help="folder with bbg_{complete,dloop}_raw.fasta and bbg_world_aligned.fasta")
    s.add_argument("--old-consensus", required=True, help="the earlier consensus FASTA that defined the D-loop slice (same frame)")
    s.add_argument("--final-aligned", default="", help="same animals, reference coordinates, '-' where a base was deleted")
    s.add_argument("--outdir", required=True)
    s.add_argument("--exclude", default="KP677508.1", help="comma list of world references to leave out")
    s.add_argument("--n", type=int, default=22)
    s.set_defaults(fn=cmd_build_inputs)
    s = sp.add_parser("tree-summary")
    s.add_argument("--tree", required=True)
    s.add_argument("--animals", required=True)
    s.add_argument("--labels", required=True, help="reference_haplogroup_labels.json")
    s.add_argument("--k", type=int, default=5)
    s.add_argument("--out", required=True)
    s.set_defaults(fn=cmd_tree_summary)
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
