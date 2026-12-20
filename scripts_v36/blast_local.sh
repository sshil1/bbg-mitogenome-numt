#!/usr/bin/env bash
set -euo pipefail
export PATH=/opt/conda/envs/results_tools/bin:$PATH
R=/data/bbg_mito_revision/run_20261219/07_followup/results_items
W=$R/R5c_local
mkdir -p "$W" && cd "$W"
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
TERM_Q='Capra hircus[Organism] AND (mitochondrion[Title] OR mitochondrial[Title] OR D-loop[Title] OR control region[Title])'
curl -sS --retry 5 --get "$E/esearch.fcgi" --data-urlencode "db=nuccore" --data-urlencode "term=$TERM_Q" --data-urlencode "usehistory=y" --data-urlencode "retmax=0" -o es.xml
read -r COUNT WEB KEY < <(python3 -I - <<'PY'
import xml.etree.ElementTree as ET
r=ET.parse("es.xml").getroot()
print(r.findtext("Count"), r.findtext("WebEnv"), r.findtext("QueryKey"))
PY
)
echo "records: $COUNT"
if [ "$COUNT" -gt 40000 ] || [ "$COUNT" -lt 100 ]; then echo "unexpected count $COUNT, stopping"; exit 1; fi
: > goat_mito.fasta
for ((s=0; s<COUNT; s+=500)); do
  curl -sS --retry 5 --get "$E/efetch.fcgi" --data-urlencode "db=nuccore" --data-urlencode "query_key=$KEY" --data-urlencode "WebEnv=$WEB" --data-urlencode "retstart=$s" --data-urlencode "retmax=500" --data-urlencode "rettype=fasta" --data-urlencode "retmode=text" >> goat_mito.fasta
  sleep 0.5
done
echo "downloaded sequences: $(grep -c '>' goat_mito.fasta)"
makeblastdb -in goat_mito.fasta -dbtype nucl -out goat_mito -title goat_mito
blastn -task megablast -db goat_mito -query "$R/R5_dloop/dloop_haplotypes.fasta" -outfmt "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore stitle" -max_target_seqs 10 -num_threads 8 -out "$R/R5c_blast_outfmt6.tsv"
python3 -I /data/bbg_mito_revision/v36/bbg_numt_v3/lib/results_items.py blast-summary "$R/R5c_blast_outfmt6.tsv" --outdir "$R/R5c_summary"
