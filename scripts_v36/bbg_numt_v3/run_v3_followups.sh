#!/usr/bin/env bash
# run_v3_followups.sh - follow-up analyses after "adopt D" (Mitochondrial DNA Part A, R1, Reviewer 2)
#
#   bash run_v3_followups.sh --config config.env [--only STAGE] [--from STAGE] [--force STAGE[,STAGE|all]] [--dry-run]
#
# Needs the main pipeline's ROOT (03_arms/D_rot BAMs, 01_numt/*). Results go to $ROOT/07_followup/. Stages:
#   V01_annotation      GenBank/GFF feature table for NC_005044.2 around the repeat window (WINDOW, default 15900-15990)   [gate V1]
#   V02_minor_scan      minor-allele fractions: all animals, genome-wide counts and the curated/problem sites (arms D and C)
#   V03_homopolymer     run-length distribution of the poly-A at HP_START-HP_END (default 11559-11567) in every animal
#   V03b_polyA_fix      delete one A in animals whose reads show a shorter run -> ungapped (true) and gapped (reference-coordinate) FASTAs
#   V04_read_origin     where did the ORIGINAL alignment put the reads that carry the minor / major allele (ORIGIN_ANIMALS)
#   V05_redo_bam        arm D for REDO_ANIMAL (3237m) from the newer BAM REDO_BAM, compared with the July-BAM result       [gate V2]
#   V06_phylo           trees (MAFFT + IQ-TREE), haplogroup calls, diversity/haplotypes from FINAL_FASTA                  [gate V3]
#   V07_numtparser_prep Numt Parser inputs from the SENSITIVE loci for all animals (bwa, MAPQ>=30, SAM)
#   V08_numtparser_run  runs numt_parser.py (NUMT_PARSER_BIN) per animal -> <id>.numtparser.tsv
#   V10_leave_one_out   drop LOO_ANIMALS (default 584f) from the aligned final set; tables + popgen, side-by-side with all animals
#   V09_numtparser_compare  read-class table + consensus from Numt Parser-filtered reads (strict: cymt; lenient: cymt+undetermined) vs arm D
# Exit codes: 0 finished, 10 stopped at a gate (needs a human), 1 error.
set -Eeuo pipefail
umask 027
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
# shellcheck source=lib/common.sh
source "$HERE/lib/common.sh"
CUR_STAGE="(startup)"
trap 'log "FAILED in stage ${CUR_STAGE} at line ${LINENO}. Nothing was marked done for this stage; re-run to retry."' ERR

CONFIG=""; FROM=""; ONLY=""; FORCE=""; DRY=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="${2:?}"; shift 2 ;;
    --from) FROM="${2:?}"; shift 2 ;;
    --only) ONLY="${2:?}"; shift 2 ;;
    --force) FORCE="${2:?}"; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    -h|--help) sed -n '2,16p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done
[[ -n "$CONFIG" ]] || die "--config is required"
load_config "$CONFIG"
apply_defaults
: "${WINDOW:=15900-15990}" "${HP_START:=11559}" "${HP_END:=11567}" "${REDO_ANIMAL:=3237m}"
: "${LOO_ANIMALS:=584f}" "${PHYLO_TAG:=phylo}" "${POLYA_MIN_READS:=50}" "${POLYA_MIN_FRAC:=0.5}" "${ORIGIN_ANIMALS:=584f 803m 116f}" "${ORIGIN_POSITIONS:=51,100,227,283,11559}"
: "${SCAN_SITES:=4,51,100,105,211,227,283,289,11559,14526}"
: "${IQTREE:=/opt/conda/envs/variants/bin/iqtree3}" "${RSCRIPT:=/opt/conda/bin/Rscript}"
[[ "$WINDOW" =~ ^[0-9]+-[0-9]+$ && "$HP_START" =~ ^[0-9]+$ && "$HP_END" =~ ^[0-9]+$ ]] || die "WINDOW/HP_START/HP_END malformed"
[[ "$ORIGIN_POSITIONS" =~ ^[0-9]+(,[0-9]+)*$ && "$SCAN_SITES" =~ ^[0-9]+(,[0-9]+)*$ ]] || die "position lists must be comma-separated integers"
valid_id "$REDO_ANIMAL" || die "REDO_ANIMAL malformed"
[[ "$PHYLO_TAG" =~ ^[A-Za-z0-9_]+$ && "$POLYA_MIN_READS" =~ ^[0-9]+$ && "$POLYA_MIN_FRAC" =~ ^(0|1)(\.[0-9]+)?$ ]] || die "PHYLO_TAG / POLYA_* malformed"
for a in $ORIGIN_ANIMALS $LOO_ANIMALS; do valid_id "$a" || die "ORIGIN_ANIMALS/LOO_ANIMALS entry malformed: $a"; done
PY="${PYTHON:-python3}"
V3=("$PY" "$HERE/lib/v3_tools.py")
BT=("$PY" "$HERE/lib/bbg_tools.py")
STAGES=(V01_annotation V02_minor_scan V03_homopolymer V03b_polyA_fix V04_read_origin V05_redo_bam V06_phylo V07_numtparser_prep V08_numtparser_run V09_numtparser_compare V10_leave_one_out)

W() { printf '%s/%s' "$ROOT" "$1"; }
bam_of() { printf '%s/%s%s' "$BAMDIR" "$1" "$BAM_SUFFIX"; }
FU="$ROOT/07_followup"; DONE="$ROOT/.done_v3"
want_stage() {
  local s="$1"
  [[ -n "$ONLY" && "$s" != "$ONLY"* ]] && return 1
  if [[ -n "$FROM" ]]; then
    local x seen=0; for x in "${STAGES[@]}"; do [[ "$x" == "$FROM"* ]] && seen=1; [[ "$x" == "$s" ]] && break; done; ((seen)) || return 1
  fi
  return 0
}
forced() { [[ "$FORCE" == all ]] || [[ ",$FORCE," == *",$1,"* ]]; }
animals_load() {
  ANIMALS=(); local line seen=" "
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="${line%%#*}"; line="${line//[[:space:]]/}"; [[ -z "$line" ]] && continue
    valid_id "$line" || gate_stop V0 "unsafe or malformed sample id: '$line'"
    [[ "$seen" == *" $line "* ]] && gate_stop V0 "duplicate sample id: $line"
    seen+="$line "; ANIMALS+=("$line")
  done < "$ANIMALS_FILE"
  ((${#ANIMALS[@]} > 0)) || gate_stop V0 "no animals in $ANIMALS_FILE"
}
fresh() { local p; for p in "$@"; do if [[ -e "$p" ]]; then safe_rm "$p"; fi; done; }   # outputs are written with mode 'x'
require_main_outputs() {
  [[ -d "$(W 03_arms/D_rot)" && -s "$(W 01_numt/ref_mt_rot.fa)" ]] || gate_stop V0 "main pipeline outputs not found under $ROOT (03_arms/D_rot, 01_numt). Run the main pipeline first."
}

# ------------------------------------------------------------------ stages
V01_annotation() {
  require_main_outputs
  local f="${ANNOT_FILE:-}" c cand=() ws we
  if [[ -z "$f" ]]; then
    mapfile -t cand < <(find "$(dirname -- "$REF")" "$(dirname -- "$(dirname -- "$REF")")" -maxdepth 3 -type f \
      \( -name '*.gff' -o -name '*.gff3' -o -name '*.gtf' -o -name '*.gbff' -o -name '*.gb' -o -name '*.gbk' -o -name '*.gff.gz' \
         -o -name '*.gff3.gz' -o -name '*.gtf.gz' -o -name '*.gbff.gz' \) 2>/dev/null | sort -u)
    log "annotation candidates: ${#cand[@]}"; printf '  %s\n' "${cand[@]}" >&2 || true
    for c in "${cand[@]}"; do
      if zcat -f -- "$c" 2>/dev/null | grep -m1 -q -- "$MT_CONTIG"; then f="$c"; break; fi
    done
  fi
  [[ -n "$f" && -r "$f" ]] || gate_stop V1 "no annotation file containing $MT_CONTIG was found next to the reference. Get the GenBank record on your PC (browser: https://www.ncbi.nlm.nih.gov/nuccore/NC_005044.2 -> Send to -> Complete Record -> File -> GenBank (full)), save as NC_005044.2.gb, copy it to the server (scp commands are in the reply), set ANNOT_FILE=/abs/path/NC_005044.2.gb in the config and resume."
  ws="${WINDOW%-*}"; we="${WINDOW#*-}"
  fresh "$FU/annotation_window.tsv" "$FU/window_sequence.fa"
  "${V3[@]}" annot-window --annot "$f" --seqid "$MT_CONTIG" --start "$ws" --end "$we" --out "$FU/annotation_window.tsv"
  samtools faidx "$(W 01_numt/ref_mt.fa)" "$MT_CONTIG:$ws-$we" > "$FU/window_sequence.fa"
  log "annotation used: $f ; table: $FU/annotation_window.tsv"
}

V02_minor_scan() {
  require_main_outputs
  local arm
  for arm in D C; do
    [[ -d "$(W 03_arms/${arm}_rot)" ]] || { log "no $arm BAMs - skipped"; continue; }
    fresh "$FU/minor_scan_${arm}_sites.tsv" "$FU/minor_scan_${arm}_summary.tsv"
    "${V3[@]}" minor-scan --bam-dir "$(W 03_arms/${arm}_rot)" --ref "$(W 01_numt/ref_mt_rot.fa)" --animals "$ANIMALS_FILE" \
      --contig "$MT_CONTIG" --shift "$SHIFT" --length "$MT_LEN" --minq "$MINQ" --min-depth 100 --thr 0.20 \
      --sites "$SCAN_SITES" --window "$WINDOW" --out-sites "$FU/minor_scan_${arm}_sites.tsv" --out-summary "$FU/minor_scan_${arm}_summary.tsv"
  done
}

V03_homopolymer() {
  require_main_outputs
  fresh "$FU/homopolymer_${HP_START}_${HP_END}.tsv"
  "${V3[@]}" homopolymer --bam-dir "$(W 03_arms/D_rot)" --animals "$ANIMALS_FILE" --contig "$MT_CONTIG" --shift "$SHIFT" \
    --length "$MT_LEN" --minq "$MINQ" --start "$HP_START" --end "$HP_END" --out "$FU/homopolymer_${HP_START}_${HP_END}.tsv"
}

V03b_polyA_fix() {
  require_main_outputs
  local tab="$FU/homopolymer_${HP_START}_${HP_END}.tsv" d="$FU/polyA_fix" in f
  in="${POLYA_INPUT:-$(W 03_arms/D_sensitive_numtaware.fasta)}"
  [[ -s "$tab" ]] || gate_stop V5 "run V03_homopolymer first ($tab missing)"
  [[ -s "$in" ]] || gate_stop V5 "input FASTA missing: $in"
  mkdir -p "$d/tables"
  for f in "$d"/final_polyA_ungapped.fasta "$d"/final_polyA_aligned.fasta "$d"/polyA_report.tsv "$d"/tables/*; do
    if [[ -f "$f" ]]; then safe_rm "$f"; fi
  done
  "${V3[@]}" fix-polya --fasta "$in" --table "$tab" --start "$HP_START" --end "$HP_END" --min-reads "$POLYA_MIN_READS" \
    --min-frac "$POLYA_MIN_FRAC" --out-ungapped "$d/final_polyA_ungapped.fasta" --out-aligned "$d/final_polyA_aligned.fasta" \
    --out-report "$d/polyA_report.tsv"
  "$PY" "$HERE/lib/final_tables.py" --fasta "$d/final_polyA_aligned.fasta" --outdir "$d/tables" --window "$WINDOW"
  log "poly-A corrected sequences: $d/final_polyA_ungapped.fasta (true lengths) and final_polyA_aligned.fasta (reference coordinates)"
}

V04_read_origin() {
  require_main_outputs
  local a
  for a in $ORIGIN_ANIMALS; do
    [[ -s "$(bam_of "$a")" ]] || gate_stop V0 "original BAM missing for $a"
    fresh "$FU/read_origin_$a.tsv"
    log "read-origin: $a (scans the original BAM restricted to the NUMT loci)"
    "${V3[@]}" read-origin --rot-bam "$(W "03_arms/D_rot/${a}_mt.bam")" --orig-bam "$(bam_of "$a")" --bed "$(W 01_numt/numt_p0_default.bed)" \
      --positions "$ORIGIN_POSITIONS" --contig "$MT_CONTIG" --shift "$SHIFT" --length "$MT_LEN" --minq "$MINQ" \
      --threads "$THREADS" --out "$FU/read_origin_$a.tsv"
  done
}

V05_redo_bam() {
  require_main_outputs
  [[ -n "${REDO_BAM:-}" && -s "$REDO_BAM" ]] || gate_stop V2 "set REDO_BAM=/abs/path/to/the/newer BAM in the config (e.g. /data/bam_redo/3237m/3237m.sorted.bam)"
  need_tool samtools; need_tool minimap2
  local a="$REDO_ANIMAL" d="$FU/redo_$REDO_ANIMAL" bam fq
  mkdir -p "$d"; bam="$d/$a.redo.bam"
  [[ -L "$bam" ]] || ln -s -- "$REDO_BAM" "$bam"          # symlink only; the original file is never modified
  samtools quickcheck -v "$bam" || gate_stop V2 "samtools quickcheck failed on $REDO_BAM (truncated or unfinished BAM?)"
  samtools view -H "$bam" | grep -E '^@(HD|PG)' > "$d/redo_bam_header.txt" || true
  grep -q 'SO:coordinate' "$d/redo_bam_header.txt" || gate_stop V2 "$REDO_BAM is not coordinate-sorted (see $d/redo_bam_header.txt); sort it into $d first"
  [[ -s "$bam.bai" || -s "$bam.csi" ]] || { log "indexing the symlink in $d (index is written next to the symlink)"; samtools index -@ "$THREADS" "$bam"; }
  samtools flagstat -@ "$THREADS" "$bam" > "$d/redo_flagstat.txt"
  samtools flagstat -@ "$THREADS" "$(bam_of "$a")" > "$d/july_flagstat.txt"
  fq="$d/$a.reads.fq"
  samtools view -@ "$THREADS" -b -M -L "$(W 01_numt/numt_p0_default.bed)" "$bam" | samtools fastq -@ "$THREADS" -F 0x900 -n - > "$fq" 2> "$d/fastq.log"
  [[ -s "$fq" ]] || gate_stop V2 "no reads recovered from the redo BAM at the NUMT loci"
  minimap2 -ax sr -t "$THREADS" "$(W 01_numt/ref_mt_rot.fa)" "$fq" 2> "$d/minimap2.log" | samtools sort -@ 4 -o "$d/${a}_mt.bam" -
  samtools index "$d/${a}_mt.bam"
  fresh "$d/consensus_rot.fasta" "$d/review.tsv" "$d/${a}_redo_D.fasta" "$d/depth.tsv" "$d/compare_to_D.tsv" "$d/compare_to_published.tsv"
  "${BT[@]}" depth-summary --bam "$d/${a}_mt.bam" --contig "$MT_CONTIG" --shift "$SHIFT" --length "$MT_LEN" --label "redo_D"$'\t'"$a" > "$d/depth.tsv"
  "$PY" "$HERE/lib/majority_consensus.py" --ref "$(W 01_numt/ref_mt_rot.fa)" --out "$d/consensus_rot.fasta" --report "$d/review.tsv" \
    --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" "$d/${a}_mt.bam" > "$d/consensus.log"
  "${BT[@]}" rotate-back --in "$d/consensus_rot.fasta" --out "$d/${a}_redo_D.fasta" --shift "$SHIFT" --length "$MT_LEN"
  "${V3[@]}" compare-seq --a "$(W 03_arms/D_sensitive_numtaware.fasta)" --b "$d/${a}_redo_D.fasta" --id "$a" --out "$d/compare_to_D.tsv"
  [[ -s "$(W 03_arms/P_published_v7.fasta)" ]] && "${V3[@]}" compare-seq --a "$(W 03_arms/P_published_v7.fasta)" --b "$d/${a}_redo_D.fasta" --id "$a" --out "$d/compare_to_published.tsv"
  log "redo-BAM arm D for $a: $(cat "$d/depth.tsv")"
}

V06_phylo() {
  require_main_outputs
  [[ -n "${FINAL_FASTA:-}" && -s "$FINAL_FASTA" && -n "${MT_ALIGN_DIR:-}" && -n "${OLD_CONSENSUS:-}" && -n "${HAPLO_LABELS:-}" ]] \
    || gate_stop V3 "set FINAL_FASTA (22 final sequences), MT_ALIGN_DIR (/data/mt/alignments), OLD_CONSENSUS (/data/mt/bbg_22S_mt_consensus.fasta) and HAPLO_LABELS (reference_haplogroup_labels.json) in the config"
  [[ -x "$IQTREE" ]] || gate_stop V3 "IQ-TREE not executable at IQTREE=$IQTREE (manuscript used /opt/conda/envs/variants/bin/iqtree3, v3.1.3)"
  need_tool "$MAFFT"
  local d="$FU/$PHYLO_TAG" s
  [[ -e "$d" ]] && { log "phylo folder exists - moving it aside is NOT automatic; remove it or use a new ROOT"; gate_stop V3 "$d already exists (outputs are never overwritten)"; }
  mkdir -p "$d/in" "$d/aln" "$d/trees" "$d/tables"
  "$PY" "$HERE/lib/phylo_tools.py" build-inputs --final "$FINAL_FASTA" ${FINAL_ALIGNED:+--final-aligned "$FINAL_ALIGNED"} --alignments "$MT_ALIGN_DIR" --old-consensus "$OLD_CONSENSUS" --outdir "$d/in" | tee "$d/build_inputs.log"
  { "$MAFFT" --version 2>&1 | head -1; "$IQTREE" --version 2>&1 | head -2; } > "$d/tool_versions.txt" || true
  for s in complete dloop world; do
    log "MAFFT + IQ-TREE: $s"
    "$MAFFT" --auto --thread "$THREADS" "$d/in/${s}_final_raw.fa" > "$d/aln/${s}_final_aligned.fa" 2> "$d/aln/${s}_mafft.log"
    "$IQTREE" -s "$d/aln/${s}_final_aligned.fa" -m MFP -B 1000 --alrt 1000 -T "$THREADS" --seed 20261219 --prefix "$d/trees/${s}_final" > "$d/trees/${s}.stdout" 2>&1
    grep -E "Input data|Best-fit model|Total tree length" "$d/trees/${s}_final.iqtree" | tee -a "$d/trees/model_summary.txt"
  done
  "$PY" "$HERE/lib/phylo_tools.py" tree-summary --tree "$d/trees/world_final.treefile" --animals "$ANIMALS_FILE" --labels "$HAPLO_LABELS" --out "$d/tables/world_haplogroup_calls.tsv" | tee "$d/tables/tree_summary.txt"
  "$PY" "$HERE/lib/final_tables.py" --fasta "${FINAL_ALIGNED:-$FINAL_FASTA}" --outdir "$d/tables/final_tables" --window "$WINDOW"
  "$RSCRIPT" "$HERE/lib/popgen_final.R" "${FINAL_ALIGNED:-$FINAL_FASTA}" "$d/tables/popgen_hd_tajima.tsv" | tee "$d/tables/popgen.log"
}

V07_numtparser_prep() {
  require_main_outputs; animals_load
  local d="$FU/numtparser" a aligner regions nref cref bed fq
  need_tool samtools
  if command -v bwa >/dev/null 2>&1; then aligner=bwa; elif command -v bwa-mem2 >/dev/null 2>&1; then aligner=bwa-mem2; else gate_stop V4 "neither bwa nor bwa-mem2 found"; fi
  mkdir -p "$d"; bed="$(W 01_numt/numt_p0_default.bed)"; regions="$d/numt_regions.txt"
  awk -F'\t' -v mt="$MT_CONTIG" '$1 != mt {printf "%s:%d-%d\n", $1, $2+1, $3}' "$bed" > "$regions"   # the BED's first row is chrM itself: it is NOT a NUMT
  nref="$d/numt_reference.fa"; cref="$d/cymt_reference.fa"
  samtools faidx -r "$regions" "$REF" > "$nref"; cp -- "$(W 01_numt/ref_mt.fa)" "$cref"
  "$aligner" index "$nref" 2> "$d/index_numt.log"; "$aligner" index "$cref" 2> "$d/index_cymt.log"
  log "numt_reference.fa: $(grep -c '>' "$nref") sequences (sensitive search, from $bed)"
  for a in "${ANIMALS[@]}"; do
    [[ -s "$d/$a.cymt.sam" && -s "$d/$a.numt.sam" ]] && continue
    fq="$d/$a.region_reads.fq"
    samtools view -@ "$THREADS" -b -M -L "$bed" "$(bam_of "$a")" | samtools fastq -@ "$THREADS" -F 0x900 -n - > "$fq" 2> "$d/$a.fastq.log"
    "$aligner" mem -t "$THREADS" "$cref" "$fq" 2> "$d/$a.cymt.log" | samtools view -h -F 4 -q 30 -o "$d/$a.cymt.sam" -
    "$aligner" mem -t "$THREADS" "$nref" "$fq" 2> "$d/$a.numt.log" | samtools view -h -F 4 -q 30 -o "$d/$a.numt.sam" -
    safe_rm "$fq"
    log "numt-parser inputs: $a  cymt reads=$(samtools view -c "$d/$a.cymt.sam")  numt reads=$(samtools view -c "$d/$a.numt.sam")"
  done
  cat > "$d/NEXT_STEPS.txt" <<TXT
Inputs for Numt Parser (de Flamingh et al. 2023) are ready: <id>.cymt.sam and <id>.numt.sam (BWA-MEM, unmapped and MAPQ<30 removed,
the filter used in the original paper), built from the SENSITIVE NUMT loci for all animals.
Next: get the program and send its usage text so the call can be wired in:
  cd ~ && git clone https://github.com/adeflamingh/NuMt_parser      (if the server has no internet: git clone on the PC, then scp -r the folder)
  ls NuMt_parser; python3 NuMt_parser/*.py -h 2>&1 | head -60; sed -n 1,80p NuMt_parser/README.md
TXT
}

V08_numtparser_run() {
  require_main_outputs; animals_load
  local d="$FU/numtparser" a
  [[ -n "${NUMT_PARSER_BIN:-}" && -r "$NUMT_PARSER_BIN" ]] || gate_stop V6 "set NUMT_PARSER_BIN=/abs/path/to/NuMt_parser/bin/numt_parser.py in the config"
  [[ -s "$d/numt_reference.fa" && -s "$d/cymt_reference.fa" ]] || gate_stop V6 "run V07_numtparser_prep first ($d has no reference FASTAs)"
  for a in "${ANIMALS[@]}"; do
    [[ -s "$d/$a.cymt.sam" && -s "$d/$a.numt.sam" ]] || gate_stop V6 "missing Numt Parser SAM inputs for $a (run V07_numtparser_prep)"
  done
  for a in "${ANIMALS[@]}"; do
    fresh "$d/$a.numtparser.tsv" "$d/$a.numtparser.log"
    "$PY" "$NUMT_PARSER_BIN" --mt-fasta "$d/cymt_reference.fa" --numt-fasta "$d/numt_reference.fa" \
      --mt-sam "$d/$a.cymt.sam" --numt-sam "$d/$a.numt.sam" --outfile "$d/$a.numtparser.tsv" > "$d/$a.numtparser.log" 2>&1
    [[ -s "$d/$a.numtparser.tsv" ]] || die "Numt Parser produced no output for $a (see $d/$a.numtparser.log)"
    log "numt_parser: $a -> $d/$a.numtparser.tsv"
  done
}

V09_numtparser_compare() {
  require_main_outputs; animals_load
  local d="$FU/numtparser" c="$FU/numtparser/compare" a mode keep ref dref hdr pairs=()
  need_tool samtools
  ref="$d/cymt_reference.fa"; dref="$(W 03_arms/D_sensitive_numtaware.fasta)"
  [[ -s "$ref" && -s "$dref" ]] || gate_stop V7 "missing $ref or $dref"
  for a in "${ANIMALS[@]}"; do
    [[ -s "$d/$a.numtparser.tsv" && -s "$d/$a.cymt.sam" ]] || gate_stop V7 "no Numt Parser output for $a (run V08_numtparser_run)"
    pairs+=(--pair "$a:$d/$a.numtparser.tsv")
  done
  mkdir -p "$c"; fresh "$c/read_classes.tsv" "$c/consensus_vs_D.tsv"
  "${V3[@]}" np-summary "${pairs[@]}" --out "$c/read_classes.tsv"
  for mode in strict lenient; do
    if [[ "$mode" == strict ]]; then keep="cymt"; else keep="cymt,undetermined"; fi
    for a in "${ANIMALS[@]}"; do
      mkdir -p "$c/$mode/$a"
      fresh "$c/$mode/$a/kept.sam" "$c/$mode/$a/${a}_mt.bam" "$c/$mode/$a/${a}_mt.bam.bai" "$c/$mode/$a/consensus.fasta" "$c/$mode/$a/review.tsv" "$c/$mode/$a/vs_D.tsv"
      "${V3[@]}" np-filter --sam "$d/$a.cymt.sam" --tsv "$d/$a.numtparser.tsv" --keep "$keep" --id "$a" --out "$c/$mode/$a/kept.sam"
      samtools sort -@ 4 -o "$c/$mode/$a/${a}_mt.bam" "$c/$mode/$a/kept.sam"
      samtools index "$c/$mode/$a/${a}_mt.bam"
      "$PY" "$HERE/lib/majority_consensus.py" --ref "$ref" --out "$c/$mode/$a/consensus.fasta" --report "$c/$mode/$a/review.tsv" \
        --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" "$c/$mode/$a/${a}_mt.bam" > "$c/$mode/$a/consensus.log"
      "${V3[@]}" compare-seq --a "$dref" --b "$c/$mode/$a/consensus.fasta" --id "$a" --out "$c/$mode/$a/vs_D.tsv"
      safe_rm "$c/$mode/$a/kept.sam"
    done
    hdr=0; if [[ -s "$c/consensus_vs_D.tsv" ]]; then hdr=1; fi
    awk -v m="$mode" -v h="$hdr" 'FNR==1 { if (!h) { print "mode\t" $0; h=1 } ; next } { print m "\t" $0 }' "$c/$mode"/*/vs_D.tsv >> "$c/consensus_vs_D.tsv"
    log "numt-parser $mode consensus vs arm D written for ${#ANIMALS[@]} animals"
  done
  log "results: $c/read_classes.tsv and $c/consensus_vs_D.tsv"
}

V10_leave_one_out() {
  require_main_outputs
  local src="${FINAL_ALIGNED:-$FU/polyA_fix/final_polyA_aligned.fasta}" d="$FU/leave_out_${LOO_ANIMALS// /_}" a
  [[ -s "$src" ]] || gate_stop V8 "aligned final FASTA not found ($src); run V03b_polyA_fix or set FINAL_ALIGNED"
  [[ -e "$d" ]] && gate_stop V8 "$d already exists (outputs are never overwritten)"
  mkdir -p "$d/all/tables" "$d/loo"
  "$PY" "$HERE/lib/final_tables.py" --fasta "$src" --outdir "$d/all/tables" --window "$WINDOW" > /dev/null
  "${V3[@]}" drop-seqs --fasta "$src" --drop "$LOO_ANIMALS" --out "$d/loo/final_aligned_without.fasta"
  "$PY" "$HERE/lib/final_tables.py" --fasta "$d/loo/final_aligned_without.fasta" --outdir "$d/loo/tables" --window "$WINDOW" > /dev/null
  "${V3[@]}" kv-compare --full "$d/all/tables/final_summary.tsv" --loo "$d/loo/tables/final_summary.tsv" --out "$d/summary_compare.tsv"
  if [[ -x "$RSCRIPT" ]]; then
    "$RSCRIPT" "$HERE/lib/popgen_final.R" "$src" "$d/all/popgen_hd_tajima.tsv" > "$d/all/popgen.log" 2>&1
    "$RSCRIPT" "$HERE/lib/popgen_final.R" "$d/loo/final_aligned_without.fasta" "$d/loo/popgen_hd_tajima.tsv" > "$d/loo/popgen.log" 2>&1
  else
    log "RSCRIPT not executable ($RSCRIPT): Hd and Tajima's D skipped"
  fi
  for a in $LOO_ANIMALS; do log "left out: $a"; done
  log "leave-one-out results: $d (summary_compare.tsv, all/ and loo/)"
}

# ------------------------------------------------------------------ driver
if ((DRY)); then
  echo "dry run: config OK; stages that would run:"
  for s in "${STAGES[@]}"; do want_stage "$s" && echo "  $s"; done
  exit 0
fi
validate_root
mkdir -p -- "$FU" "$DONE"
for s in "${STAGES[@]}"; do
  want_stage "$s" || continue
  CUR_STAGE="$s"
  if [[ -e "$DONE/$s" ]] && ! forced "$s"; then log "skip $s (already done)"; continue; fi
  log ">>> $s"
  "$s"
  : > "$DONE/$s"
done
log "follow-up stages finished; results in $FU"
