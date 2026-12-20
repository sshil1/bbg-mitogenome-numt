#!/usr/bin/env python3
"""bbglib.py - shared helpers for the BBG NUMT-revision workflow.

Standard library only (so it runs in the server's base python). No function here
uses a shell: external programs (mafft) are called with an argument list.
"""
import os
import re
import subprocess
import tempfile
from collections import Counter

ACGT = set("ACGT")
IUPAC_SET = {"M": "AC", "R": "AG", "W": "AT", "S": "CG", "Y": "CT", "K": "GT"}
_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.\-]{0,63}$")
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def safe_id(x):
    """Sample IDs end up in file names: allow only [A-Za-z0-9_.-], 1-64 chars."""
    if not _ID_RE.match(x):
        raise ValueError("unsafe sample id: %r" % (x,))
    return x


def revcomp(s):
    return s.translate(_COMP)[::-1]


def read_fasta(path):
    """dict id -> UPPERCASE sequence; id = first token of the header."""
    d, k = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                toks = line[1:].split()
                k = toks[0] if toks else ""
                if k in d:
                    raise ValueError("duplicate FASTA id %r in %s" % (k, path))
                d[k] = []
            elif k is not None:
                d[k].append(line.strip())
    return {a: "".join(b).upper() for a, b in d.items()}


def write_fasta(path, d, width=80):
    with open(path, "w") as fh:
        for k, s in d.items():
            fh.write(">%s\n" % k)
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


# ---------------------------------------------------------------- orientation / alignment
def orient_to(ref, seq, k=25, tries=60):
    """Rotate (and reverse-complement if needed) circular `seq` so it starts like `ref`."""
    ref, seq = ref.upper(), seq.upper()
    step = max(1, (len(ref) - k - 300) // tries)
    for s in (seq, revcomp(seq)):
        for p in range(300, len(ref) - k - 1, step):
            kmer = ref[p:p + k]
            if set(kmer) <= ACGT and s.count(kmer) == 1:
                start = (s.find(kmer) - p) % len(s)
                return s[start:] + s[:start]
    raise ValueError("no unique anchor k-mer found to orient sequence")


def _parse_aln(text):
    d, k = {}, None
    for line in text.splitlines():
        if line.startswith(">"):
            k = line[1:].split()[0]
            d[k] = []
        elif k is not None:
            d[k].append(line.strip())
    return {a: "".join(b).upper() for a, b in d.items()}


def project_onto(ref, other, mafft="mafft"):
    """Align `other` to `ref`; return (proj, n_ins).
    proj[i] = base of `other` aligned to ref position i (0-based), '-' for a gap.
    n_ins = bases of `other` that fall in gaps of `ref` (insertions relative to ref)."""
    oth = orient_to(ref, other)
    with tempfile.TemporaryDirectory() as t:
        p = os.path.join(t, "in.fa")
        write_fasta(p, {"ref": ref, "oth": oth})
        out = subprocess.run([mafft, "--quiet", "--auto", p], capture_output=True,
                             text=True, check=True).stdout
    al = _parse_aln(out)
    a, b = al["ref"], al["oth"]
    proj, n_ins = [], 0
    for x, y in zip(a, b):
        if x != "-":
            proj.append(y)
        elif y != "-":
            n_ins += 1
    if len(proj) != len(ref):
        raise RuntimeError("projection length mismatch")
    return proj, n_ins


# ---------------------------------------------------------------- NUMT loci from a PAF
def parse_paf(path):
    hits = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            hits.append({"t": f[5], "ts": int(f[7]), "te": int(f[8]),
                         "qs": int(f[2]), "qe": int(f[3]),
                         "nm": int(f[9]), "bl": int(f[10])})
    return hits


def select_hits(hits, mt, minlen, minid):
    """Same rule as remap_mt_reads.sh:  tname != mt && block >= minlen && matches/block >= minid."""
    return [h for h in hits if h["t"] != mt and h["bl"] >= minlen and h["bl"] > 0
            and h["nm"] / h["bl"] >= minid]


def numt_loci(hits, flank):
    """Merge hits (+/- flank) into loci [(contig, start, end)], as in remap_mt_reads.sh."""
    iv = sorted((h["t"], max(h["ts"] - flank, 0), h["te"] + flank) for h in hits)
    out = []
    for c, s, e in iv:
        if out and out[-1][0] == c and s <= out[-1][2]:
            if e > out[-1][2]:
                out[-1][2] = e
        else:
            out.append([c, s, e])
    return [tuple(x) for x in out]


def mt_coverage(hits, length):
    """Number of NUMT hits covering each mt position (0-based list of len `length`)."""
    diff = [0] * (length + 1)
    for h in hits:
        diff[max(h["qs"], 0)] += 1
        diff[min(h["qe"], length)] -= 1
    cov, run = [], 0
    for i in range(length):
        run += diff[i]
        cov.append(run)
    return cov


# ---------------------------------------------------------------- consensus-level helpers
def rotate_back(rot_seq, shift):
    """Undo the rotation used for the rotated reference (rot = s[shift:] + s[:shift])."""
    L = len(rot_seq)
    return rot_seq[L - shift:] + rot_seq[:L - shift]


def recurrent_mixed(seqs, frac, min_animals=2):
    """1-based positions at which >= frac of animals carry an IUPAC two-base code.
    HiFi-free rule: needs no long-read mitogenome."""
    n = len(seqs)
    L = len(next(iter(seqs.values())))
    cnt = [0] * L
    for s in seqs.values():
        if len(s) != L:
            raise ValueError("sequences differ in length")
        for i, c in enumerate(s):
            if c in IUPAC_SET:
                cnt[i] += 1
    return [(i + 1, cnt[i]) for i in range(L) if cnt[i] >= min_animals and cnt[i] / n >= frac]


def mask_positions(seqs, positions):
    pos = {p - 1 for p in positions}
    return {k: "".join("N" if i in pos else c for i, c in enumerate(s)) for k, s in seqs.items()}


def _popcount(x):
    return bin(x).count("1")


def cohort_metrics(seqs, first=300):
    """Per-arm cohort summary (ACGT-only, pairwise deletion)."""
    ids = list(seqs)
    L = len(seqs[ids[0]])
    masks, nN, nIU = {}, 0, 0
    for k, s in seqs.items():
        m = 0
        for i, c in enumerate(s):
            if c in ACGT:
                m |= 1 << i
            elif c in IUPAC_SET:
                nIU += 1
            elif c == "N":
                nN += 1
        masks[k] = m
    var_cols = []
    for i in range(L):
        b = {seqs[k][i] for k in ids if seqs[k][i] in ACGT}
        if len(b) >= 2:
            var_cols.append(i)
    diffs = comps = 0
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            sa, sb = seqs[ids[a]], seqs[ids[b]]
            comps += _popcount(masks[ids[a]] & masks[ids[b]])
            for i in var_cols:
                x, y = sa[i], sb[i]
                if x in ACGT and y in ACGT and x != y:
                    diffs += 1
    return {"n_animals": len(ids), "length": L,
            "mean_N_per_animal": nN / len(ids), "mean_IUPAC_per_animal": nIU / len(ids),
            "variable_sites": len(var_cols),
            "variable_sites_1_%d" % first: sum(1 for i in var_cols if i < first),
            "pi": (diffs / comps) if comps else float("nan"),
            "mean_pairwise_diff": (diffs / (len(ids) * (len(ids) - 1) / 2)) if len(ids) > 1 else 0.0}


def compare_to_hifi(cons, proj):
    """cons: consensus string (ref coordinates); proj: HiFi base per consensus position."""
    subs, compat, incompat, n_n, gaps, comparable = [], 0, [], 0, [], 0
    for i, (c, h) in enumerate(zip(cons, proj)):
        if h == "-":
            gaps.append(i + 1)
            continue
        if c in ACGT and h in ACGT:
            comparable += 1
            if c != h:
                subs.append((i + 1, c, h))
        elif c in IUPAC_SET and h in ACGT:
            if h in IUPAC_SET[c]:
                compat += 1
            else:
                incompat.append((i + 1, c, h))
        elif c == "N":
            n_n += 1
    return {"comparable": comparable, "subs": subs, "ambig_compatible": compat,
            "ambig_incompatible": incompat, "N_vs_base": n_n, "gap_in_hifi": gaps}


def call_counts(seqs, pos1):
    return Counter(s[pos1 - 1] for s in seqs.values())
