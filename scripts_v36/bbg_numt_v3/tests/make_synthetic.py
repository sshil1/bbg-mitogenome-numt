#!/usr/bin/env python3
"""make_synthetic.py OUTDIR - a tiny goat-like genome with planted NUMTs and 4 animals, for integration tests.

Biology mimicked (mechanics only, not a biological claim):
  * mt genome 16,643 bp named NC_005044.2; nuclear contigs chr1/chr2
  * NUMT copies of mt[0:420] (3% diverged) and mt[8000:8600] (4% diverged) planted in chr1
  * mt reads at ~60x vs NUMT reads at ~30x  -> the minor (NUMT) allele is ~33% at paralog-divergent mt sites,
    so the majority-rule consensus writes IUPAC codes there, as in the manuscript.
Writes: ref.fa(.fai), BAMs <id>.sorted.bam(+.bai), truth.fasta, curated.tsv, animals.txt, hifi_a1m.fasta, hifi_d863f.fasta
"""
import os
import random
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import bbglib as B  # noqa: E402

MT, L = "NC_005044.2", 16643


def mutate(seq, rate, rnd, protect=()):
    s, sites = list(seq), []
    for i, c in enumerate(s):
        if i not in protect and rnd.random() < rate:
            s[i] = rnd.choice([x for x in "ACGT" if x != c])
            sites.append(i)
    return "".join(s), sites


def simulate_reads(contigs, depth, rnd, prefix, rl=150, err=0.003):
    out = []
    n = 0
    for name, seq in contigs:
        npairs = int(len(seq) * depth / rl)
        for _ in range(npairs):
            st = rnd.randrange(0, len(seq) - rl)
            r = list(seq[st:st + rl])
            for i in range(rl):
                if rnd.random() < err:
                    r[i] = rnd.choice([x for x in "ACGT" if x != r[i]])
            n += 1
            out.append("@%s_%s_%d\n%s\n+\n%s\n" % (prefix, name, n, "".join(r), "I" * rl))
    return out


def main(outdir):
    os.makedirs(outdir, exist_ok=True)
    rnd = random.Random(20261219)
    mt = "".join(rnd.choice("ACGT") for _ in range(L))
    numt1, sites1 = mutate(mt[0:420], 0.03, rnd)
    numt2, _ = mutate(mt[8000:8600], 0.04, rnd)
    chr1 = "".join(rnd.choice("ACGT") for _ in range(120000))
    chr1 = chr1[:30000] + numt1 + chr1[30000:70000] + numt2 + chr1[70000:]
    chr2 = "".join(rnd.choice("ACGT") for _ in range(60000))
    B.write_fasta(os.path.join(outdir, "ref.fa"), {"chr1": chr1, "chr2": chr2, MT: mt})
    subprocess.run(["samtools", "faidx", os.path.join(outdir, "ref.fa")], check=True)
    # paralog-divergent sites inside mt[0:420] = "curated" positions (true allele = mt base)
    curated_pos = sorted(i + 1 for i in sites1)
    with open(os.path.join(outdir, "curated.tsv"), "w") as fh:
        fh.write("position\tgroup\tcurated_allele\n")
        for p in curated_pos:
            fh.write("%d\tuniversal_mixed_site\t%s\n" % (p, mt[p - 1]))
    ids = ["a1m", "a2f", "a3f", "a4m"]
    truth = {}
    for k, a in enumerate(ids):
        s, _ = mutate(mt, 0.0004, rnd, protect=set(range(0, 450)))   # private variants outside the NUMT-affected start
        truth[a] = s
    B.write_fasta(os.path.join(outdir, "truth.fasta"), truth)
    with open(os.path.join(outdir, "animals.txt"), "w") as fh:
        fh.write("# synthetic animals\n" + "\n".join(ids) + "\n")
    # HiFi of a1m: rotated by 700, one deleted base at 9000, and revcomp'd
    h = list(truth["a1m"])
    del h[9000]
    h = "".join(h)
    h = h[700:] + h[:700]
    B.write_fasta(os.path.join(outdir, "hifi_a1m.fasta"), {"hifi_a1m": B.revcomp(h)})
    d = list(truth["a2f"])
    for p in (3000, 12000):                                              # a second animal with 2 extra SNPs
        d[p] = "A" if d[p] != "A" else "C"
    B.write_fasta(os.path.join(outdir, "hifi_d863f.fasta"), {"hifi_d863f": "".join(d)[2000:] + "".join(d)[:2000]})
    for a in ids:
        nuc = [("chr1", chr1), ("chr2", chr2)]
        reads = simulate_reads(nuc, 30, rnd, a) + simulate_reads([(MT, truth[a])], 60, rnd, a + "mt")
        rnd.shuffle(reads)
        fq = os.path.join(outdir, a + ".fq")
        with open(fq, "w") as fh:
            fh.write("".join(reads))
        bam = os.path.join(outdir, a + ".sorted.bam")
        p1 = subprocess.Popen(["minimap2", "-ax", "sr", "-t", "2", os.path.join(outdir, "ref.fa"), fq],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        subprocess.run(["samtools", "sort", "-o", bam, "-"], stdin=p1.stdout, check=True)
        p1.wait()
        subprocess.run(["samtools", "index", bam], check=True)
        os.remove(fq)
    print("synthetic data in", outdir, "| curated (paralog-divergent) positions:", len(curated_pos))


if __name__ == "__main__":
    main(sys.argv[1])
