#!/usr/bin/env python3
"""Items needed for the Results section of the revised BBG mitogenome manuscript.

Subcommands
  organisation ALIGNED GENE_TABLE --ref ID --outdir DIR --expected-width N [--rnafold PATH]
      start/stop codons of the 13 protein-coding genes in every animal, RSCU and base composition of
      the reference animal, tRNA-Ser(AGY) variants (and RNAfold MFE when RNAfold is given).
      Works on the gapped alignment so that every animal stays in the gene-table frame.
  hifi-compare ALIGNED HIFI_FASTA --animal ID --outdir DIR --label NAME
      mafft pairwise comparison of one consensus with the HiFi mitogenome: substitutions with their
      position in the frame (reference) coordinate, in the consensus and in the HiFi record,
      ambiguity codes, indels and the number of comparable sites.
  dloop-queries ALIGNED --outdir DIR
      unique D-loop sequences (gaps removed) as a query FASTA for megablast, plus a member table.
  blast-summary OUTFMT6 --outdir DIR
      best hit per query from `blastn -outfmt` columns:
      qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore stitle

Security: no shell=True, no eval, no network access in this file; sequence identifiers are checked
against a strict pattern before they are used in a file name; output files are created with mode
'x' and the program refuses to overwrite anything.
"""
import argparse
import collections
import itertools
import os
import re
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import selection_tools as ST  # noqa: E402

PCG = ST.PCG
SAFE_ID = ST.SAFE_ID
ACGT = frozenset("ACGT")
_B = "TCAG"
_AA = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"
CODE = {a + b + c: _AA[i] for i, (a, b, c) in enumerate(itertools.product(_B, _B, _B))}
CODE.update({"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"})        # vertebrate mitochondrial code (table 2)
FAMILY = collections.defaultdict(list)
for _c, _a in CODE.items():
    if _a != "*":
        FAMILY[_a].append(_c)
_COMP = str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def _composition(seq):
    c = collections.Counter(x for x in seq if x in ACGT)
    n = sum(c.values())
    if not n:
        raise ValueError("no A/C/G/T bases to count")
    a, cc, g, t = (c[x] for x in "ACGT")
    return {"n_acgt": n, "non_acgt": len(seq) - n, "A": a / n * 100, "C": cc / n * 100, "G": g / n * 100,
            "T": t / n * 100, "AT_pct": (a + t) / n * 100, "AT_skew": (a - t) / (a + t), "GC_skew": (g - cc) / (g + cc)}


def _gene_sequence(row, gene):
    seq = row[int(gene["Start"]) - 1:int(gene["Stop"])].replace("-", "")
    return revcomp(seq) if gene["Strand"] == "L" else seq


def organisation(seqs, genes, ref):
    if ref not in seqs:
        raise ValueError(f"reference animal {ref!r} not in the alignment")
    deviations, stop_tally, nonacgt = [], collections.defaultdict(collections.Counter), collections.Counter()
    for animal in sorted(seqs):
        for g in genes:
            if g["Gene"] not in PCG:
                continue
            seq = _gene_sequence(seqs[animal], g)
            if any(ch not in ACGT for ch in seq):
                nonacgt[g["Gene"]] += 1
            if seq[:3] != g["Start_codon"]:
                deviations.append((animal, g["Gene"], "start", seq[:3]))
            if g["Stop_codon"] == "T-":
                end = seq[-1:]
                if end != "T":
                    deviations.append((animal, g["Gene"], "stop", end))
            else:
                end = seq[-3:]
                if end != g["Stop_codon"]:
                    deviations.append((animal, g["Gene"], "stop", end))
            stop_tally[g["Gene"]][end] += 1
    counts, third = collections.Counter(), collections.Counter()
    for g in genes:
        if g["Gene"] not in PCG:
            continue
        q = _gene_sequence(seqs[ref], g)
        if g["Stop_codon"] == "T-":
            q += "AA"                                   # polyadenylation completes the stop codon
        for i in range(3, len(q) - 3, 3):               # skip the start codon and the final (stop) codon
            cod = q[i:i + 3]
            if cod in CODE and CODE[cod] != "*":
                counts[cod] += 1
                third[cod[2]] += 1
    rscu = {}
    for aa, cods in FAMILY.items():
        n = sum(counts[c] for c in cods)
        for c in cods:
            rscu[c] = (counts[c] * len(cods) / n) if n else float("nan")
    trna = collections.defaultdict(list)
    for g in genes:
        if g["Gene"] == "tRNA-Ser(AGY)":
            for animal in sorted(seqs):
                trna[_gene_sequence(seqs[animal], g)].append(animal)
    comp_all = {a: _composition(s.replace("-", "")) for a, s in seqs.items()}
    return {"deviations": deviations, "stop_tally": {k: dict(v) for k, v in stop_tally.items()},
            "nonacgt_genes": dict(nonacgt), "codon_counts": counts, "third": third, "rscu": rscu,
            "trna_ser_agy": dict(trna), "composition": comp_all[ref],
            "composition_range": {k: (min(v[k] for v in comp_all.values()), max(v[k] for v in comp_all.values()))
                                  for k in ("AT_pct", "AT_skew", "GC_skew")}}


def fold_rnafold(rnafold, seq):
    p = subprocess.run([rnafold, "--noPS"], input=seq + "\n", capture_output=True, text=True, timeout=60, check=False)
    lines = [l for l in p.stdout.splitlines() if l.strip()]
    if p.returncode != 0 or len(lines) < 2:
        raise ValueError("RNAfold failed: " + p.stderr.strip()[:200])
    m = re.match(r"^([().]+)\s+\(\s*(-?[0-9.]+)\)", lines[1])
    if not m:
        raise ValueError("cannot parse RNAfold output")
    return m.group(1), float(m.group(2))


# ---------------------------------------------------------------- HiFi comparison
def _find_anchor(cons, hifi):
    for st in range(0, len(cons) - 30, 5):
        k = cons[st:st + 30]
        if set(k) <= ACGT:
            for is_rc, ref in ((False, hifi), (True, revcomp(hifi))):
                if ref.count(k) == 1:
                    return st, ref.find(k), is_rc, ref
    raise ValueError("no unique 30-base A/C/G/T anchor shared by the consensus and the HiFi sequence")


def _mafft_pair(a, b, mafft="mafft"):
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "pair.fa")
        with open(fa, "w") as fh:
            fh.write(f">c\n{a}\n>h\n{b}\n")
        p = subprocess.run([mafft, "--quiet", "--auto", fa], capture_output=True, text=True, timeout=300, check=False)
    if p.returncode != 0:
        raise ValueError("mafft failed: " + p.stderr.strip()[:200])
    rows, key = {}, None
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            key = line[1:].strip()
            rows[key] = []
        elif key:
            rows[key].append(line.strip())
    return "".join(rows["c"]).upper(), "".join(rows["h"]).upper()


def hifi_compare(cons, hifi, cons_row=None, mafft="mafft"):
    cons, hifi = cons.upper(), hifi.upper()
    if cons_row is not None and cons_row.replace("-", "").upper() != cons:
        raise ValueError("cons_row does not match the ungapped consensus")
    frame_col = ([i + 1 for i, ch in enumerate(cons_row) if ch != "-"] if cons_row is not None
                 else list(range(1, len(cons) + 1)))
    anchor, hi, is_rc, hh = _find_anchor(cons, hifi)
    cr, hr = cons[anchor:] + cons[:anchor], hh[hi:] + hh[:hi]
    ca, ha = _mafft_pair(cr, hr, mafft)
    lc, lh = len(cons), len(hifi)
    subs, amb, indels, comparable = [], [], [], 0
    cpos = hpos = 0
    last_c, last_h = 0, 0
    for x, y in zip(ca, ha):
        c_orig = h_orig = None
        if x != "-":
            c_orig = (anchor + cpos) % lc + 1
            cpos += 1
            last_c = c_orig
        if y != "-":
            idx = (hi + hpos) % lh
            h_orig = (lh - idx) if is_rc else idx + 1
            hpos += 1
            last_h = h_orig
        if x == "-" or y == "-":
            cc = c_orig if c_orig is not None else last_c
            indels.append((frame_col[cc - 1] if cc else 0, cc, h_orig if h_orig is not None else last_h, x, y))
            continue
        fc = frame_col[c_orig - 1]
        if x in ACGT and y in ACGT:
            comparable += 1
            if x != y:
                subs.append((fc, c_orig, h_orig, x, y))
        else:
            amb.append((fc, c_orig, h_orig, x, y))
    return {"substitutions": sorted(subs), "ambiguous": sorted(amb), "indels": indels, "comparable": comparable,
            "anchor": anchor + 1, "hifi_reverse_complemented": is_rc, "cons_len": lc, "hifi_len": lh}


# ---------------------------------------------------------------- D-loop queries and BLAST
def unique_haplotypes(seqs):
    groups = collections.defaultdict(list)
    for k, v in seqs.items():
        groups[v.replace("-", "")].append(k)
    return sorted(((s, sorted(a)) for s, a in groups.items()), key=lambda g: (-len(g[1]), g[1]))


def summarise_blast(rows):
    best = {}
    for r in rows:
        f = r.rstrip("\n").split("\t")
        if len(f) < 12:
            raise ValueError(f"BLAST row has {len(f)} fields, expected 12: {r[:80]!r}")
        try:
            pid, ln, qlen, bit = float(f[2]), int(f[3]), int(f[4]), float(f[10])
        except ValueError as exc:
            raise ValueError(f"BLAST row is malformed: {r[:80]!r}") from exc
        if f[0] not in best or bit > best[f[0]]["bitscore"]:
            best[f[0]] = {"subject": f[1], "pident": pid, "length": ln, "qlen": qlen, "coverage": ln / qlen,
                          "bitscore": bit, "title": f[11], "exact": pid == 100.0 and ln >= qlen}
    return best


# ---------------------------------------------------------------- output helpers
def _claim(outdir, names):
    os.makedirs(outdir, exist_ok=True)
    for n in names:
        if os.path.exists(os.path.join(outdir, n)):
            raise FileExistsError(os.path.join(outdir, n))


def _w(outdir, name, text):
    with open(os.path.join(outdir, name), "x", encoding="ascii", errors="replace") as fh:
        fh.write(text)


def _need_id(label, value):
    if not SAFE_ID.match(value):
        raise ValueError(f"{label} {value!r} is not a safe identifier")


def cmd_organisation(a):
    seqs = ST.read_fasta(a.aligned)
    genes = ST.read_gene_table(a.gene_table)
    fr = ST.check_frame(seqs, genes, a.expected_width)
    if fr["errors"]:
        for e in fr["errors"]:
            print("ERROR:", e, file=sys.stderr)
        return 3
    names = ["organisation_summary.txt", "rscu.tsv", "stop_codons_by_gene.tsv", "start_stop_deviations.tsv", "trna_ser_agy.tsv"]
    _claim(a.outdir, names)
    r = organisation(seqs, genes, a.ref)
    c, cr = r["composition"], r["composition_range"]
    tot = sum(r["codon_counts"].values())
    th = r["third"]
    t3 = sum(th.values())
    top = sorted(((v, k) for k, v in r["rscu"].items() if len(FAMILY[CODE[k]]) > 1 and v == v), reverse=True)[:5]
    s = [f"animals: {len(seqs)}   alignment width: {fr['width']}   gap columns: {fr['gap_columns']}",
         f"reference animal for RSCU and composition: {a.ref}",
         f"{a.ref}: A {c['A']:.1f}%  C {c['C']:.1f}%  G {c['G']:.1f}%  T {c['T']:.1f}%  A+T {c['AT_pct']:.1f}%  "
         f"AT skew {c['AT_skew']:.3f}  GC skew {c['GC_skew']:.3f}  (A/C/G/T positions only: {c['n_acgt']}; other: {c['non_acgt']})",
         f"across animals: AT skew {cr['AT_skew'][0]:.3f} to {cr['AT_skew'][1]:.3f}; GC skew {cr['GC_skew'][0]:.3f} to "
         f"{cr['GC_skew'][1]:.3f}; A+T {cr['AT_pct'][0]:.2f}% to {cr['AT_pct'][1]:.2f}%",
         f"sense codons counted in {a.ref} (start and stop codons excluded): {tot}",
         "third-position composition: " + ", ".join(f"{b} {th[b] / t3 * 100:.1f}%" for b in "ACTG") if t3 else "no codons",
         "highest RSCU: " + ", ".join(f"{k} {v:.2f}" for v, k in top),
         f"start/stop deviations from the gene table across animals: {len(r['deviations'])}",
         "protein-coding genes with non-ACGT bases (number of animals): " + (str(r["nonacgt_genes"]) if r["nonacgt_genes"] else "none")]
    for g in ("ATP8", "COX2"):
        if g in r["stop_tally"]:
            s.append(f"stop codon {g}: {r['stop_tally'][g]}")
    _w(a.outdir, names[0], "\n".join(s) + "\n")
    _w(a.outdir, names[1], "amino_acid\tcodon\tcount\tRSCU\n" + "".join(
        f"{CODE[c]}\t{c}\t{r['codon_counts'][c]}\t{r['rscu'][c]:.2f}\n" for c in sorted(r["rscu"], key=lambda x: (CODE[x], x))))
    _w(a.outdir, names[2], "gene\tending\tn_animals\n" + "".join(
        f"{g}\t{e}\t{n}\n" for g in sorted(r["stop_tally"]) for e, n in sorted(r["stop_tally"][g].items())))
    _w(a.outdir, names[3], "animal\tgene\tkind\tobserved\n" + "".join("\t".join(d) + "\n" for d in r["deviations"]))
    rows = ["sequence\tn_animals\tanimals\tstructure\tMFE_kcal_per_mol\n"]
    for seq, an in sorted(r["trna_ser_agy"].items(), key=lambda x: -len(x[1])):
        st = mfe = "NA"
        if a.rnafold:
            try:
                st, m = fold_rnafold(a.rnafold, seq)
                mfe = f"{m:.2f}"
            except (ValueError, OSError, subprocess.SubprocessError) as exc:
                st = f"RNAfold_error:{exc}"[:60].replace("\t", " ")
        rows.append(f"{seq}\t{len(an)}\t{','.join(an)}\t{st}\t{mfe}\n")
    _w(a.outdir, names[4], "".join(rows))
    print("\n".join(s))
    return 0


def cmd_hifi(a):
    _need_id("--animal", a.animal)
    _need_id("--label", a.label)
    seqs = ST.read_fasta(a.aligned)
    if a.animal not in seqs:
        raise ValueError(f"animal {a.animal!r} not in {a.aligned}")
    hseqs = ST.read_fasta(a.hifi)
    if len(hseqs) != 1:
        raise ValueError("the HiFi FASTA must hold exactly one record")
    hifi = next(iter(hseqs.values()))
    row = seqs[a.animal]
    r = hifi_compare(row.replace("-", ""), hifi, cons_row=row, mafft=a.mafft)
    txt, tsv = f"{a.label}_hifi_comparison.txt", f"{a.label}_hifi_differences.tsv"
    _claim(a.outdir, [txt, tsv])
    s = [f"label: {a.label}   animal: {a.animal}",
         f"consensus length (ungapped): {r['cons_len']}   HiFi length: {r['hifi_len']}   HiFi reverse-complemented: {r['hifi_reverse_complemented']}",
         f"comparable sites: {r['comparable']}",
         f"substitutions: {len(r['substitutions'])}",
         f"ambiguous sites (N or IUPAC on either side): {len(r['ambiguous'])}",
         f"indel columns: {len(r['indels'])}"]
    for k, lst in (("substitution", r["substitutions"]), ("indel", r["indels"])):
        for t in lst:
            s.append(f"  {k}: frame_column {t[0]}  consensus_pos {t[1]}  HiFi_pos {t[2]}  consensus {t[3]}  HiFi {t[4]}")
    _w(a.outdir, txt, "\n".join(s) + "\n")
    _w(a.outdir, tsv, "kind\tframe_column\tconsensus_pos\tHiFi_pos\tconsensus_base\tHiFi_base\n" + "".join(
        f"{k}\t{t[0]}\t{t[1]}\t{t[2]}\t{t[3]}\t{t[4]}\n" for k, lst in (("substitution", r["substitutions"]), ("ambiguous", r["ambiguous"]), ("indel", r["indels"])) for t in lst))
    print("\n".join(s[:6]))
    return 0


def cmd_dloop(a):
    seqs = ST.read_fasta(a.aligned)
    for k in seqs:
        _need_id("sequence id", k)
    groups = unique_haplotypes(seqs)
    q, m = "dloop_haplotypes.fasta", "dloop_haplotype_members.tsv"
    _claim(a.outdir, [q, m])
    ids = [f"H{i:02d}_n{len(an)}" for i, (_, an) in enumerate(groups, 1)]
    _w(a.outdir, q, "".join(f">{i}\n{s}\n" for i, (s, _) in zip(ids, groups)))
    _w(a.outdir, m, "haplotype\tn_animals\tanimals\tlength\n" + "".join(
        f"{i}\t{len(an)}\t{','.join(an)}\t{len(s)}\n" for i, (s, an) in zip(ids, groups)))
    print(f"{len(seqs)} sequences -> {len(groups)} distinct sequences (query FASTA: {os.path.join(a.outdir, q)})")
    return 0


def cmd_blast(a):
    with open(a.outfmt6) as fh:
        best = summarise_blast([l for l in fh if l.strip()])
    names = ["blast_best_hits.tsv", "blast_summary.txt"]
    _claim(a.outdir, names)
    _w(a.outdir, names[0], "query\tsubject\tpident\talign_length\tquery_length\tcoverage\tbitscore\texact\ttitle\n" + "".join(
        f"{q}\t{b['subject']}\t{b['pident']}\t{b['length']}\t{b['qlen']}\t{b['coverage']:.3f}\t{b['bitscore']}\t{b['exact']}\t{b['title']}\n"
        for q, b in sorted(best.items())))
    pid = [b["pident"] for b in best.values()]
    ln = [b["length"] for b in best.values()]
    s = (f"queries with a hit: {len(best)}\nidentity of best hit: {min(pid):.1f}-{max(pid):.1f}%\n"
         f"aligned length of best hit: {min(ln)}-{max(ln)} bp\nqueries with an exact full-length match: {sum(b['exact'] for b in best.values())}\n")
    _w(a.outdir, names[1], s)
    print(s, end="")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    o = sub.add_parser("organisation")
    o.add_argument("aligned"); o.add_argument("gene_table")
    o.add_argument("--ref", required=True); o.add_argument("--outdir", required=True)
    o.add_argument("--expected-width", type=int, required=True); o.add_argument("--rnafold", default="")
    h = sub.add_parser("hifi-compare")
    h.add_argument("aligned"); h.add_argument("hifi")
    h.add_argument("--animal", required=True); h.add_argument("--outdir", required=True)
    h.add_argument("--label", required=True); h.add_argument("--mafft", default="mafft")
    d = sub.add_parser("dloop-queries")
    d.add_argument("aligned"); d.add_argument("--outdir", required=True)
    b = sub.add_parser("blast-summary")
    b.add_argument("outfmt6"); b.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    if getattr(a, "rnafold", "") and not (os.path.isfile(a.rnafold) and os.access(a.rnafold, os.X_OK)):
        found = shutil.which(a.rnafold)
        if not found:
            print(f"error: RNAfold not executable: {a.rnafold}", file=sys.stderr)
            return 1
        a.rnafold = found
    try:
        return {"organisation": cmd_organisation, "hifi-compare": cmd_hifi, "dloop-queries": cmd_dloop,
                "blast-summary": cmd_blast}[a.cmd](a)
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
