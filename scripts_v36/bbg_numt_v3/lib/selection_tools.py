#!/usr/bin/env python3
"""Selection-analysis helpers for the corrected (poly-A fixed) BBG mitogenome set.

Why this exists: the gene table is in the 16,643-bp coordinate frame of the first 803M
consensus (nine A at 11,559-11,567).  The corrected sequences of 20 animals have eight A,
so they are one base shorter.  Fixed-coordinate extraction on the ungapped sequences would
shift ND5, ND6 and CYTB by one base (frameshift).  The gapped alignment keeps every animal
in the same 16,643-column frame, and the removed A sits in tRNA-His, so codons of all 13
protein-coding genes stay intact.  `check` proves that before any selection statistic is run.

Subcommands:
  check  ALIGNED GENE_TABLE --expected-width N   frame / gap sanity check (exit 3 on failure)
  split  ALIGNED OUTDIR                          one single-record FASTA per animal
  pooled DNDS_CSV                                length-weighted pooled dN/dS
"""
import argparse
import csv
import os
import re
import sys

PCG = ("ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYTB")
SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
VALID = set("ACGTNRYKMSWBDHV-")


def read_fasta(path):
    seqs, key = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                key = line[1:].split()[0] if line[1:].split() else ""
                if key in seqs:
                    raise ValueError(f"duplicate sequence id: {key}")
                seqs[key] = []
            elif key is None:
                raise ValueError("sequence data before first header")
            else:
                seqs[key].append(line.upper())
    out = {k: "".join(v) for k, v in seqs.items()}
    for k, v in out.items():
        bad = set(v) - VALID
        if bad:
            raise ValueError(f"{k}: invalid characters {sorted(bad)}")
    return out


def read_gene_table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def check_frame(seqs, genes, expected_width):
    errors = []
    if not seqs:
        return {"errors": ["no sequences"], "width": 0, "gap_columns": []}
    widths = {len(s) for s in seqs.values()}
    if len(widths) > 1:
        errors.append(f"unequal row lengths: {sorted(widths)}")
    width = max(widths)
    if width != expected_width:
        errors.append(f"width {width} != expected {expected_width}")
    gap_cols = sorted({i + 1 for s in seqs.values() for i, c in enumerate(s) if c == "-"})
    for g in genes:
        if g["Gene"] not in PCG:
            continue
        lo, hi = int(g["Start"]), int(g["Stop"])
        inside = [c for c in gap_cols if lo <= c <= hi]
        if inside:
            errors.append(f"gap column(s) {inside} inside {g['Gene']} ({lo}-{hi})")
    return {"errors": errors, "width": width, "gap_columns": gap_cols}


def split_per_animal(seqs, outdir):
    for k in seqs:
        if not SAFE_ID.match(k):
            raise ValueError(f"unsafe sequence id: {k!r}")
    if os.path.isdir(outdir) and os.listdir(outdir):
        raise FileExistsError(f"{outdir} exists and is not empty")
    os.makedirs(outdir, exist_ok=True)
    for k, s in seqs.items():
        with open(os.path.join(outdir, f"{k}.fasta"), "x") as fh:
            fh.write(f">{k}\n{s}\n")


def pooled_dnds(rows):
    num_n = num_s = bases = used = 0.0
    for r in rows:
        try:
            dn, ds = float(r["dN"]), float(r["dS"])
        except (ValueError, KeyError):
            continue
        w = int(r["N_codons"]) * 3
        num_n += w * dn
        num_s += w * ds
        bases += w
        used += 1
    if not bases:
        return {"mean_dN": None, "mean_dS": None, "ratio": None, "coding_bases": 0, "genes_used": 0}
    mn, ms = num_n / bases, num_s / bases
    return {"mean_dN": mn, "mean_dS": ms, "ratio": (mn / ms) if ms > 0 else None,
            "coding_bases": int(bases), "genes_used": int(used)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check")
    c.add_argument("aligned")
    c.add_argument("gene_table")
    c.add_argument("--expected-width", type=int, required=True)
    s = sub.add_parser("split")
    s.add_argument("aligned")
    s.add_argument("outdir")
    p = sub.add_parser("pooled")
    p.add_argument("dnds_csv")
    a = ap.parse_args(argv)
    try:
        if a.cmd == "check":
            seqs = read_fasta(a.aligned)
            r = check_frame(seqs, read_gene_table(a.gene_table), a.expected_width)
            print(f"animals={len(seqs)} width={r['width']} gap_columns={r['gap_columns']}")
            for k, v in seqs.items():
                print(f"  {k}\tungapped_length={len(v.replace('-', ''))}")
            for e in r["errors"]:
                print("ERROR:", e, file=sys.stderr)
            return 3 if r["errors"] else 0
        if a.cmd == "split":
            split_per_animal(read_fasta(a.aligned), a.outdir)
            return 0
        with open(a.dnds_csv, newline="") as fh:
            r = pooled_dnds(list(csv.DictReader(fh)))
        ratio = "NA" if r["ratio"] is None else f"{r['ratio']:.4f}"
        print(f"pooled dN/dS = {ratio} (mean dN {r['mean_dN']}, mean dS {r['mean_dS']}, "
              f"{r['coding_bases']} coding bases, {r['genes_used']} genes)")
        return 0
    except (ValueError, OSError) as e:
        print("ERROR:", e, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
