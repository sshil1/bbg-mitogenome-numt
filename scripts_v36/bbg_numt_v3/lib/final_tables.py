#!/usr/bin/env python3
"""Summary tables for the final (arm D, HiFi-free) mitogenome consensus set.

Read-only on the input FASTA. Writes five new files into OUTDIR and refuses to
overwrite anything that already exists. No shell calls, no eval, no network.

Conventions
  * positions are 1-based, window = (start, end) inclusive;
  * "unambiguous" means A, C, G or T; N and IUPAC codes are never counted as a difference;
  * pi = mean over animal pairs of (differences / comparable sites), pairwise deletion;
  * haplotypes are defined on sites that are unambiguous in every animal.
"""
import argparse
import collections
import itertools
import os
import sys

BASES = frozenset("ACGT")


def read_fasta(path):
    seqs, key = {}, None
    with open(path, encoding="ascii") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in seqs:
                    raise ValueError(f"duplicate sequence id: {key}")
                seqs[key] = []
            elif key is None:
                raise ValueError("sequence data before the first header")
            else:
                seqs[key].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def _check_equal_length(seqs):
    lengths = {len(s) for s in seqs.values()}
    if len(lengths) > 1:
        raise ValueError(f"sequences differ in length: {sorted(lengths)}")
    return lengths.pop() if lengths else 0


def per_animal_qc(seqs):
    out = {}
    for a, s in seqs.items():
        n = s.count("N")
        iupac = sum(1 for c in s if c not in BASES and c not in "N-")
        out[a] = {"n": n, "iupac": iupac, "gaps": s.count("-"), "length": len(s)}
    return out


def variable_sites(seqs):
    length = _check_equal_length(seqs)
    ids = list(seqs)
    sites = []
    for i in range(length):
        if len({seqs[a][i] for a in ids if seqs[a][i] in BASES}) > 1:
            sites.append(i + 1)
    return sites


def nucleotide_diversity(seqs, mask=()):
    length = _check_equal_length(seqs)
    masked = set(mask)
    keep = [i for i in range(length) if (i + 1) not in masked]
    total, pairs = 0.0, 0
    for a, b in itertools.combinations(sorted(seqs), 2):
        sa, sb = seqs[a], seqs[b]
        diff = comp = 0
        for i in keep:
            x, y = sa[i], sb[i]
            if x in BASES and y in BASES:
                comp += 1
                if x != y:
                    diff += 1
        if comp:
            total += diff / comp
            pairs += 1
    return total / pairs if pairs else 0.0


def haplotype_groups(seqs, mask=()):
    length = _check_equal_length(seqs)
    masked = set(mask)
    ids = sorted(seqs)
    keep = [i for i in range(length)
            if (i + 1) not in masked and all(seqs[a][i] in BASES for a in ids)]
    groups = collections.defaultdict(list)
    for a in ids:
        groups["".join(seqs[a][i] for i in keep)].append(a)
    return sorted(groups.values(), key=lambda g: (-len(g), g))


def depth_ratio(depth, first):
    head = [v for p, v in depth.items() if p <= first]
    rest = [v for p, v in depth.items() if p > first]
    if not head or not rest:
        raise ValueError("depth table must cover both sides of the boundary")
    return (sum(head) / len(head)) / (sum(rest) / len(rest))


def unambiguous_differences(a, b):
    if set(a) != set(b):
        raise ValueError("the two sets hold different animals")
    out = []
    for k in sorted(a):
        if len(a[k]) != len(b[k]):
            raise ValueError(f"length differs for {k}")
        for i, (x, y) in enumerate(zip(a[k], b[k]), 1):
            if x in BASES and y in BASES and x != y:
                out.append((k, i, x, y))
    return out


def _wrap(s, width=70):
    return "\n".join(s[i:i + width] for i in range(0, len(s), width))


def make_tables(fasta, outdir, window):
    seqs = read_fasta(fasta)
    if not seqs:
        raise ValueError("no sequences in input")
    length = _check_equal_length(seqs)
    start, end = window
    if not (1 <= start <= end <= length):
        raise ValueError(f"window {start}-{end} outside 1..{length}")
    names = ["final_consensus.fasta", "final_summary.tsv", "haplotypes.tsv",
             "per_animal_qc.tsv", "variable_sites.tsv"]
    os.makedirs(outdir, exist_ok=True)
    for n in names:
        if os.path.exists(os.path.join(outdir, n)):
            raise FileExistsError(os.path.join(outdir, n))
    mask = range(start, end + 1)
    qc = per_animal_qc(seqs)
    var = variable_sites(seqs)
    groups_all = haplotype_groups(seqs)
    groups_masked = haplotype_groups(seqs, mask)
    n = len(seqs)

    with open(os.path.join(outdir, names[0]), "x", encoding="ascii") as fh:
        for a in sorted(seqs):
            fh.write(f">{a}\n{_wrap(seqs[a])}\n")
    summary = [
        ("n_animals", str(n)),
        ("length", str(length)),
        ("mean_N_per_animal", f"{sum(v['n'] for v in qc.values()) / n:.2f}"),
        ("mean_IUPAC_per_animal", f"{sum(v['iupac'] for v in qc.values()) / n:.2f}"),
        ("variable_sites", str(len(var))),
        ("pi_all_sites", f"{nucleotide_diversity(seqs):.6f}"),
        ("pi_window_masked", f"{nucleotide_diversity(seqs, mask):.6f}"),
        ("repeat_window", f"{start}-{end}"),
        ("haplotypes_complete_sites", str(len(groups_all))),
        ("haplotypes_complete_sites_window_masked", str(len(groups_masked))),
    ]
    with open(os.path.join(outdir, names[1]), "x", encoding="ascii") as fh:
        for k, v in summary:
            fh.write(f"{k}\t{v}\n")
    with open(os.path.join(outdir, names[2]), "x", encoding="ascii") as fh:
        fh.write("haplotype\tn_animals\tanimals\n")
        for i, g in enumerate(groups_masked, 1):
            fh.write(f"H{i}\t{len(g)}\t{','.join(g)}\n")
    with open(os.path.join(outdir, names[3]), "x", encoding="ascii") as fh:
        fh.write("animal\tlength\tN\tIUPAC\tgaps\n")
        for a in sorted(qc):
            fh.write(f"{a}\t{qc[a]['length']}\t{qc[a]['n']}\t{qc[a]['iupac']}\t{qc[a]['gaps']}\n")
    with open(os.path.join(outdir, names[4]), "x", encoding="ascii") as fh:
        fh.write("position\talleles\tin_repeat_window\n")
        for p in var:
            cnt = collections.Counter(seqs[a][p - 1] for a in seqs if seqs[a][p - 1] in BASES)
            alleles = ";".join(f"{b}:{c}" for b, c in sorted(cnt.items()))
            fh.write(f"{p}\t{alleles}\t{'yes' if start <= p <= end else 'no'}\n")
    return dict(summary)


def _window(text):
    try:
        a, b = text.split("-")
        return int(a), int(b)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("window must look like 15900-15990") from exc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--window", required=True, type=_window,
                    help="1-based inclusive control-region repeat window, e.g. 15900-15990")
    a = ap.parse_args(argv)
    try:
        res = make_tables(a.fasta, a.outdir, a.window)
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    for k, v in res.items():
        print(f"{k}\t{v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
