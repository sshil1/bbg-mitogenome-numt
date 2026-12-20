#!/usr/bin/env bash
set -uo pipefail
export PATH=/opt/conda/envs/results_tools/bin:$PATH
R=/data/bbg_mito_revision/run_20261219/07_followup/results_items
W=$R/R5b_chunks
mkdir -p "$W" && cd "$W" || exit 1
awk '/^>/{n++; f=sprintf("q%02d.fa", n)} {print > f}' "$R/R5_dloop/dloop_haplotypes.fasta"
ls q*.fa | xargs -P 3 -I{} sh -c 'timeout 1500 blastn -task megablast -db nt -remote -entrez_query "Capra hircus[Organism]" -query {} -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore stitle" -max_target_seqs 10 -out {}.out || echo "FAILED {}" >> failed.txt'
echo "queries: $(ls q*.fa | wc -l)  outputs with hits: $(find . -name 'q*.fa.out' -size +0 | wc -l)"
cat q*.fa.out > "$R/R5b_blast_outfmt6.tsv"
python3 -I /data/bbg_mito_revision/v36/bbg_numt_v3/lib/results_items.py blast-summary "$R/R5b_blast_outfmt6.tsv" --outdir "$R/R5b_summary"
