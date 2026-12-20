#!/usr/bin/env bash
# run_results_items.sh - the four open Results items, recomputed on the corrected (poly-A fixed) set.
#
#   bash run_results_items.sh --config CONFIG [--rnafold PATH_OR_NAME] [--blast-db NAME | --blast-remote] [--only R1,R3]
#
# Stages (each writes to $ROOT/07_followup/results_items/<stage>/ and refuses to overwrite):
#   R1_organisation   start/stop codons, ATP8/COX2 stops, RSCU, composition, tRNA-Ser(AGY) fold  (final set and arm A)
#   R2_hifi_compare   803m vs the 803M HiFi: substitutions with positions (frame, consensus, HiFi) for D final, A, B20, B30
#   R3_arm_tables     mean N / IUPAC, variable sites, pi, haplotypes for arms A, B20, B30 (same code as the final set)
#   R4_armA_selection polymorphic codons and dN/dS of the standard (arm A) consensus
#   R5_dloop_blast    unique D-loop sequences -> megablast (local --blast-db, or NCBI --blast-remote) -> summary
# A failed stage does not stop the others; the exit status is 1 if any stage failed.
set -Eeuo pipefail
umask 027
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
# shellcheck source=lib/common.sh
source "$HERE/lib/common.sh"
CONFIG=""; RNAFOLD=""; BLAST_DB=""; BLAST_REMOTE=0; ONLY=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="${2:?}"; shift 2 ;;
    --rnafold) RNAFOLD="${2:?}"; shift 2 ;;
    --blast-db) BLAST_DB="${2:?}"; shift 2 ;;
    --blast-remote) BLAST_REMOTE=1; shift ;;
    --only) ONLY="${2:?}"; shift 2 ;;
    -h|--help) sed -n '2,13p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done
[[ -n "$CONFIG" ]] || die "--config is required"
load_config "$CONFIG"; apply_defaults
: "${WINDOW:=15900-15990}"
[[ "$WINDOW" =~ ^[0-9]+-[0-9]+$ ]] || die "WINDOW malformed"
[[ -z "$BLAST_DB" || "$BLAST_DB" =~ ^[A-Za-z0-9_./-]+$ ]] || die "--blast-db contains forbidden characters"
[[ -z "$RNAFOLD" || "$RNAFOLD" =~ ^[A-Za-z0-9_./-]+$ ]] || die "--rnafold contains forbidden characters"
[[ -z "$ONLY" || "$ONLY" =~ ^R[1-5](,R[1-5])*$ ]] || die "--only must look like R1,R3"
validate_root
PY="${PYTHON:-python3}"
FU="$ROOT/07_followup"; OUT="$FU/results_items"; ARMS="$ROOT/03_arms"
FINAL="${FINAL_ALIGNED:-$FU/polyA_fix/final_polyA_aligned.fasta}"
DLOOP="$FU/dloop22_polyA_aligned.fasta"
GT="$HERE/selection/gene_table_803m_MITOS2.csv"
RI=("$PY" -I "$HERE/lib/results_items.py")
mkdir -p "$OUT"
FAILED=()
want() { [[ -z "$ONLY" ]] || [[ ",$ONLY," == *",$1,"* ]]; }
need() { [[ -s "$1" ]] || { log "missing input: $1"; return 1; }; }
# Each stage runs in a subshell with errexit ON (a plain `if ( ... )` would switch errexit off inside it).
stage() {
  local n="$1" rc=0; shift
  want "$n" || return 0
  log "== $n"
  set +e; ( set -e; "$@" ); rc=$?; set -e
  if [[ "$rc" -eq 0 ]]; then log "$n done"; else log "$n FAILED (exit $rc)"; FAILED+=("$n"); fi
}

R1() {
  need "$FINAL"; need "$GT"
  local rf=(); if [[ -n "$RNAFOLD" ]]; then rf=(--rnafold "$RNAFOLD"); else log "RNAfold not given: tRNA folds will be NA (use --rnafold RNAfold if it is installed)"; fi
  "${RI[@]}" organisation "$FINAL" "$GT" --ref "${HIFI_ANIMAL:-803m}" --outdir "$OUT/R1_final" --expected-width "$MT_LEN" "${rf[@]}"
  if [[ -s "$ARMS/A_conventional.fasta" ]]; then
    "${RI[@]}" organisation "$ARMS/A_conventional.fasta" "$GT" --ref "${HIFI_ANIMAL:-803m}" --outdir "$OUT/R1_armA" --expected-width "$MT_LEN"
  else log "arm A FASTA not found: $ARMS/A_conventional.fasta"; return 1; fi
}
R2() {
  need "$HIFI_803M"; need "$FINAL"
  local ok=0 lab src
  for pair in "D_final:$FINAL" "A_conventional:$ARMS/A_conventional.fasta" "B_q20:$ARMS/B_q20.fasta" "B_q30:$ARMS/B_q30.fasta"; do
    lab="${pair%%:*}"; src="${pair#*:}"
    if [[ -s "$src" ]]; then
      "${RI[@]}" hifi-compare "$src" "$HIFI_803M" --animal "${HIFI_ANIMAL:-803m}" --label "$lab" --outdir "$OUT/R2_$lab" --mafft "${MAFFT:-mafft}" || ok=1
    else log "not found: $src"; ok=1; fi
  done
  return "$ok"
}
R3() {
  local ok=0 a
  for a in A_conventional B_q20 B_q30; do
    if [[ -s "$ARMS/$a.fasta" ]]; then
      "$PY" -I "$HERE/lib/final_tables.py" --fasta "$ARMS/$a.fasta" --outdir "$OUT/R3_$a" --window "$WINDOW" || ok=1
    else log "not found: $ARMS/$a.fasta"; ok=1; fi
  done
  return "$ok"
}
R4() {
  need "$ARMS/A_conventional.fasta"
  bash "$HERE/run_selection_corrected.sh" "$ARMS/A_conventional.fasta" "$OUT/R4_armA_selection" "$MT_LEN"
}
R5() {
  need "$DLOOP"
  "${RI[@]}" dloop-queries "$DLOOP" --outdir "$OUT/R5_dloop"
  local q="$OUT/R5_dloop/dloop_haplotypes.fasta" res="$OUT/R5_dloop/blast_outfmt6.tsv"
  local fmt="6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore stitle"
  if [[ -n "$BLAST_DB" ]]; then
    need_tool blastn
    blastn -task megablast -db "$BLAST_DB" -query "$q" -outfmt "$fmt" -max_target_seqs 10 -num_threads "$THREADS" -out "$res"
  elif [[ "$BLAST_REMOTE" -eq 1 ]]; then
    need_tool blastn
    timeout 3300 blastn -task megablast -db nt -remote -query "$q" -outfmt "$fmt" -max_target_seqs 10 -out "$res"
  else
    log "no BLAST database given: queries written to $q. Submit them to NCBI megablast (nt, Capra hircus) by hand, or rerun with --blast-db NAME or --blast-remote."
    return 0
  fi
  "${RI[@]}" blast-summary "$res" --outdir "$OUT/R5_dloop"
}
stage R1 R1; stage R2 R2; stage R3 R3; stage R4 R4; stage R5 R5
if [[ ${#FAILED[@]} -gt 0 ]]; then log "FAILED stages: ${FAILED[*]}"; exit 1; fi
log "all requested stages finished; results are in $OUT"
