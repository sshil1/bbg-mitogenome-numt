#!/usr/bin/env bash
# Polymorphic codons and dN/dS on the corrected (poly-A fixed) alignment.
# Usage: run_selection_corrected.sh ALIGNED_FASTA OUTDIR [EXPECTED_WIDTH]
#   ALIGNED_FASTA  gapped alignment of the 22 final sequences (e.g. final_polyA_aligned.fasta)
#   OUTDIR         new directory (must not exist or must be empty)
#   EXPECTED_WIDTH alignment width = length of the gene-table frame (default 16643)
set -euo pipefail
umask 027
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${PYTHON:-python3}"
if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then sed -n '2,6p' "${BASH_SOURCE[0]}"; exit 64; fi
ALIGNED="$1"; OUT="$2"; WIDTH="${3:-16643}"
GT="$HERE/selection/gene_table_803m_MITOS2.csv"
case "$WIDTH" in ''|*[!0-9]*) echo "EXPECTED_WIDTH must be an integer" >&2; exit 64;; esac
[ -r "$ALIGNED" ] || { echo "cannot read $ALIGNED" >&2; exit 66; }
[ -r "$GT" ] || { echo "missing $GT" >&2; exit 66; }
if [ -e "$OUT" ] && [ -n "$(ls -A "$OUT" 2>/dev/null)" ]; then echo "$OUT exists and is not empty" >&2; exit 73; fi
mkdir -p "$OUT"

echo "== 1/4 frame check"
"$PY" -I "$HERE/lib/selection_tools.py" check "$ALIGNED" "$GT" --expected-width "$WIDTH" | tee "$OUT/frame_check.txt"
echo "== 2/4 split per animal"
"$PY" -I "$HERE/lib/selection_tools.py" split "$ALIGNED" "$OUT/per_animal"
echo "== 3/4 polymorphic codons (at most 2 animals missing)"
"$PY" -I "$HERE/selection/variant_codons.py" "$ALIGNED" "$GT" 2 | tee "$OUT/variant_codons.txt"
echo "== 4/4 Nei-Gojobori dN/dS"
"$PY" -I "$HERE/selection/dnds_analysis.py" "$GT" "$OUT/per_animal" "$OUT/dnds.csv" | tee "$OUT/dnds.log"
"$PY" -I "$HERE/lib/selection_tools.py" pooled "$OUT/dnds.csv" | tee "$OUT/pooled_dnds.txt"
echo "done: $OUT"
