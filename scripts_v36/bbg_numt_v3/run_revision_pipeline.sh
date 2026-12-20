#!/usr/bin/env bash
# run_revision_pipeline.sh - automated workflow for the Reviewer-2 analyses (Mitochondrial DNA Part A, R1)
#
#   bash run_revision_pipeline.sh --config config.env [--from STAGE] [--only STAGE] [--force STAGE[,STAGE|all]] [--dry-run]
#
# Stages (finished ones are skipped on re-run; each leaves a marker in $ROOT/.done/):
#   S00_preflight   inputs, tools, disk, BAM headers, aligner provenance           [gate G0: stops if inputs are wrong]
#   S01_numt_loci   NUMT loci from a minimap2 PAF; threshold grid; mt coverage by NUMT hits   [gate G1: implausible loci count]
#   S02_arms_A_B    A = conventional consensus; B = combined-reference, nuclear-excluded (MAPQ sweep)
#   S03_arm_C       C = NUMT-aware remap to the (rotated) mitochondrial reference only, majority consensus
#   S03b_arm_D      NUMT-aware arm D: sensitive NUMT search (-p 0), all animals, no HiFi/curation
#   S03c_threshold_grid  arm D rebuilt at other length/identity cut-offs (D_GRID_ARMS), consensus level, all animals
#   S04_arm_E       E = HiFi-free masking of recurrent mixed sites (fraction sweep)
#   S05_repro_gate  regenerated C vs the published consensus                         [gate G2: stops if not reproducible]
#   S06_compare     all arms vs HiFi, cohort metrics, curated sites, independent D863F check
#   S07_sweep       NUMT-locus threshold sensitivity (length x identity grid)
#   S08_numtparser  prepares Numt Parser inputs; runs it if NUMT_PARSER_BIN is configured    [non-blocking: ACTION_REQUIRED.txt]
#   S99_report      summary, checksums, results tarball, scp commands                [ends at READY_FOR_REVIEW]
#
# Exit codes: 0 finished, 10 stopped at a gate (needs a human), 1 error.
set -Eeuo pipefail
umask 027
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
# shellcheck source=lib/common.sh
source "$HERE/lib/common.sh"
CUR_STAGE="(startup)"
trap 'log "FAILED in stage ${CUR_STAGE} at line ${LINENO}. Nothing was marked done for this stage; re-run to retry."' ERR

usage() { sed -n '2,22p' "${BASH_SOURCE[0]}"; }
CONFIG=""; FROM=""; ONLY=""; FORCE=""; DRY=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG="${2:?--config needs a file}"; shift 2 ;;
    --from)   FROM="${2:?}"; shift 2 ;;
    --only)   ONLY="${2:?}"; shift 2 ;;
    --force)  FORCE="${2:?}"; shift 2 ;;
    --dry-run) DRY=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown argument: $1" ;;
  esac
done
[[ -n "$CONFIG" ]] || { usage; die "--config is required"; }
load_config "$CONFIG"
apply_defaults
BT=("$PYTHON" "$HERE/lib/bbg_tools.py")

STAGES=(S00_preflight S01_numt_loci S02_arms_A_B S03_arm_C S03b_arm_D S03c_threshold_grid S04_arm_E S05_repro_gate S06_compare S07_sweep S08_numtparser S99_report)

# ------------------------------------------------------------------ helpers
bam_of() { printf '%s/%s%s' "$BAMDIR" "$1" "$BAM_SUFFIX"; }
W() { printf '%s/%s' "$ROOT" "$1"; }
animals_load() {
  ANIMALS=()
  local line seen=" "
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="${line%%#*}"; line="${line//[[:space:]]/}"
    [[ -z "$line" ]] && continue
    valid_id "$line" || gate_stop G0 "unsafe or malformed sample id in ANIMALS_FILE: '$line' (allowed: letters, digits, _ . -)"
    [[ "$seen" == *" $line "* ]] && gate_stop G0 "duplicate sample id in ANIMALS_FILE: $line"
    seen+="$line "; ANIMALS+=("$line")
  done < "$ANIMALS_FILE"
  ((${#ANIMALS[@]} > 0)) || gate_stop G0 "ANIMALS_FILE is empty"
}
want_stage() {
  local s="$1"
  if [[ -n "$ONLY" ]]; then [[ "$s" == "$ONLY"* ]]; return; fi
  if [[ -n "$FROM" ]]; then
    local seen=0 x
    for x in "${STAGES[@]}"; do
      [[ "$x" == "$FROM"* ]] && seen=1
      [[ "$x" == "$s" ]] && { ((seen)); return; }
    done
    return 1
  fi
  return 0
}
forced() { [[ "$FORCE" == "all" || ",$FORCE," == *",$1,"* ]]; }

# region_reads ID BEDFILE OUTFASTQ : reads overlapping chrM + NUMT loci (as in remap_mt_reads.sh)
region_reads() {
  local id="$1" bed="$2" out="$3" tmp="$ROOT/02_work/${1}.region.$$.bam"
  samtools view -@ "$THREADS" -b -M -L "$bed" "$(bam_of "$id")" > "$tmp"
  samtools fastq -@ "$THREADS" -F 0x900 -n "$tmp" > "$out" 2> "$ROOT/logs/${id}.fastq.log"
  safe_rm "$tmp"
}
count_reads() { awk 'END{print int(NR/4)}' "$1"; }
# remap_rot FASTQ OUTBAM : minimap2 -ax sr to the ROTATED mitochondrial reference only
remap_rot() {
  minimap2 -ax sr -t "$THREADS" "$ROT_REF" "$1" 2> "$ROOT/logs/minimap2_remap.$(basename -- "$2").log" \
    | samtools sort -@ 4 -o "$2" -
  samtools index "$2"
}

# ------------------------------------------------------------------ stages
S00_preflight() {
  validate_root
  local t
  for t in samtools minimap2 awk "$PYTHON" "$MAFFT"; do need_tool "$t"; done
  [[ -n "${REF:-}" && -r "$REF" ]]      || gate_stop G0 "REF (full goat genome FASTA) not readable: ${REF:-unset}"
  [[ -s "${REF}.fai" ]]                 || gate_stop G0 "no index ${REF}.fai. Create it yourself (this pipeline will not write into your reference folder), or copy the reference elsewhere and point REF at the copy."
  [[ -n "${BAMDIR:-}" && -d "$BAMDIR" ]] || gate_stop G0 "BAMDIR not a directory: ${BAMDIR:-unset}"
  [[ -n "${ANIMALS_FILE:-}" && -r "$ANIMALS_FILE" ]] || gate_stop G0 "ANIMALS_FILE not readable"
  [[ -n "${HIFI_803M:-}" && -r "$HIFI_803M" ]] || gate_stop G0 "HIFI_803M (HiFi mitogenome FASTA of the validation animal) not readable"
  [[ -z "${HIFI_D863F:-}" || -r "$HIFI_D863F" ]] || gate_stop G0 "HIFI_D863F not readable"
  [[ -n "${PUBLISHED_FASTA:-}" && -r "$PUBLISHED_FASTA" ]] || gate_stop G0 "PUBLISHED_FASTA (v7 consensus used in the manuscript) not readable"
  [[ -n "${CURATED_TSV:-}" && -r "$CURATED_TSV" ]] || gate_stop G0 "CURATED_TSV (Supplementary Table S1) not readable"
  animals_load
  in_array "$HIFI_ANIMAL" "${ANIMALS[@]}" || gate_stop G0 "HIFI_ANIMAL '$HIFI_ANIMAL' is not in ANIMALS_FILE"
  local a missing=() bam
  for a in "${ANIMALS[@]}"; do
    bam="$(bam_of "$a")"
    if [[ ! -r "$bam" ]]; then missing+=("$a (no BAM)"); continue; fi
    [[ -e "$bam.bai" || -e "${bam%.bam}.bai" || -e "$bam.csi" ]] || { missing+=("$a (no index)"); continue; }
    samtools view -H "$bam" | awk -v c="$MT_CONTIG" -v l="$MT_LEN" '$1=="@SQ" && $2=="SN:"c && $3=="LN:"l {f=1} END{exit !f}' \
      || missing+=("$a (header lacks $MT_CONTIG LN:$MT_LEN)")
  done
  ((${#missing[@]} == 0)) || gate_stop G0 "problems with ${#missing[@]} animal(s): ${missing[*]}"
  local sw
  for sw in ${SWEEP_ANIMALS:-$HIFI_ANIMAL} ${NUMTPARSER_ANIMALS:-}; do
    in_array "$sw" "${ANIMALS[@]}" || gate_stop G0 "SWEEP/NUMTPARSER animal '$sw' is not in ANIMALS_FILE"
  done
  local free_gb; free_gb=$(df -Pk "$ROOT" | awk 'NR==2{printf "%d", $4/1024/1024}')
  ((free_gb >= MIN_FREE_GB)) || gate_stop G0 "only ${free_gb} GB free under ROOT; need MIN_FREE_GB=${MIN_FREE_GB}"
  # provenance: the aligner/command behind the ORIGINAL BAMs (answers Reviewer 2's 'was mapping the same?')
  samtools view -H "$(bam_of "${ANIMALS[0]}")" | grep -E '^@(PG|CO)' > "$(W 00_inputs/bam_header_PG_CO.txt)" || true
  { echo -e "item\tvalue";
    echo -e "n_animals\t${#ANIMALS[@]}";
    echo -e "reference\t$REF"; echo -e "reference_sha256_first_1MB\t$(head -c 1048576 "$REF" | sha256sum | cut -d' ' -f1)";
    local f; for f in "$ANIMALS_FILE" "$HIFI_803M" "${HIFI_D863F:-}" "$PUBLISHED_FASTA" "$CURATED_TSV" "${CONVENTIONAL_FASTA:-}"; do
      if [[ -n "$f" && -r "$f" ]]; then echo -e "sha256\t$(sha256sum "$f" | cut -d' ' -f1)  $f"; fi; done
    for a in "${ANIMALS[@]}"; do echo -e "bam\t$(bam_of "$a")\t$(stat -c '%s bytes, mtime %y' "$(bam_of "$a")")"; done
  } > "$(W 00_inputs/provenance.tsv)"
  { samtools --version | head -1; minimap2 --version | sed 's/^/minimap2 /'; "$MAFFT" --version 2>&1 | head -1 | sed 's/^/mafft /'; "$PYTHON" --version 2>&1;
    if command -v bcftools >/dev/null; then bcftools --version | head -1; fi; } > "$(W 00_inputs/tool_versions.txt)"
  log "preflight OK: ${#ANIMALS[@]} animals; ${free_gb} GB free; aligner provenance saved to 00_inputs/bam_header_PG_CO.txt"
  grep '^@PG' "$(W 00_inputs/bam_header_PG_CO.txt)" | cut -c1-200 | sed 's/^/    /' >&2 || true
}

S01_numt_loci() {
  animals_load
  local d; d="$(W 01_numt)"
  MT_FA="$d/ref_mt.fa"; ROT_REF="$d/ref_mt_rot.fa"
  samtools faidx "$REF" "$MT_CONTIG" > "$MT_FA"; samtools faidx "$MT_FA"
  "${BT[@]}" rotate-ref --in "$MT_FA" --out "$ROT_REF" --shift "$SHIFT"; samtools faidx "$ROT_REF"
  local paf="$d/mt_vs_genome.paf" paf0="$d/mt_vs_genome_p0.paf"
  if [[ -n "${EXISTING_PAF:-}" && -s "$EXISTING_PAF" ]]; then
    log "using existing PAF: $EXISTING_PAF"; cp -- "$EXISTING_PAF" "$paf"
  else
    log "aligning the mitochondrial genome to the nuclear genome (minimap2 -x asm20 -N $NUMT_N -p $NUMT_P = the manuscript's settings); a few minutes"
    minimap2 -x asm20 -t "$THREADS" -N "$NUMT_N" -p "$NUMT_P" -c "$REF" "$MT_FA" > "$paf" 2> "$ROOT/logs/minimap2_numt.log"
  fi
  # Sensitivity search. With chrM inside the reference, the mt self-hit is the primary chain and -p 0.1 discards any
  # secondary chain scoring < 10% of it (~1.7 kb), i.e. short NUMTs. -p 0 keeps them.
  log "sensitive NUMT search (-p 0 -N 1000) for comparison"
  minimap2 -x asm20 -t "$THREADS" -N 1000 -p 0 -c "$REF" "$MT_FA" > "$paf0" 2> "$ROOT/logs/minimap2_numt_p0.log"

  local out out0 n
  out=$("${BT[@]}" numt-loci --paf "$paf" --mt "$MT_CONTIG" --mt-len "$MT_LEN" --minlen "$NUMT_MINLEN" \
        --minid "$NUMT_MINID" --flank "$NUMT_FLANK" --bed-out "$d/numt_default.bed" --cov-out "$d/mt_position_numt_coverage.tsv")
  out0=$("${BT[@]}" numt-loci --paf "$paf0" --mt "$MT_CONTIG" --mt-len "$MT_LEN" --minlen "$NUMT_MINLEN" \
        --minid "$NUMT_MINID" --flank "$NUMT_FLANK" --bed-out "$d/numt_p0_default.bed" --cov-out "$d/mt_position_numt_coverage_p0.tsv")
  { echo "search: manuscript (-p $NUMT_P -N $NUMT_N)"; echo "$out"; echo; echo "search: sensitive (-p 0 -N 1000)"; echo "$out0"; } > "$d/numt_search_comparison.txt"
  log "manuscript search: $(tr '\n' ' ' <<< "$out")"
  log "sensitive search : $(tr '\n' ' ' <<< "$out0")"
  n=$(sed -n 's/.*loci=\([0-9]*\).*/\1/p' <<< "$out" | head -1)
  [[ -n "$n" ]] || gate_stop G1 "could not parse the NUMT loci count"
  ((n >= 1)) || gate_stop G1 "the manuscript's NUMT search found NO loci (-p $NUMT_P). If the sensitive search (-p 0) found some (see 01_numt/numt_search_comparison.txt), short NUMTs are being discarded by minimap2's secondary-chain filter; decide whether to set NUMT_P=0 in the config."
  ((n <= 5000)) || gate_stop G1 "implausible number of NUMT loci ($n) - inspect $paf before continuing"
  local g len id
  printf '%s\t0\t%d\n' "$MT_CONTIG" "$MT_LEN" > "$d/numt_none.bed"     # control: chrM reads only, no NUMT-locus reads
  { echo -e "search\tmin_len\tmin_identity\tn_hits\tn_loci\tlocus_bp"
    for g in $NUMT_GRID "${NUMT_MINLEN}:${NUMT_MINID}"; do
      len="${g%%:*}"; id="${g##*:}"
      out=$("${BT[@]}" numt-loci --paf "$paf" --mt "$MT_CONTIG" --mt-len "$MT_LEN" --minlen "$len" --minid "$id" \
            --flank "$NUMT_FLANK" --bed-out "$d/numt_${len}_${id}.bed" | head -1)
      echo -e "manuscript\t${len}\t${id}\t$(sed -E 's/hits=([0-9]+) loci=([0-9]+) bp=([0-9]+)/\1\t\2\t\3/' <<< "$out")"
      out=$("${BT[@]}" numt-loci --paf "$paf0" --mt "$MT_CONTIG" --mt-len "$MT_LEN" --minlen "$len" --minid "$id" \
            --flank "$NUMT_FLANK" --bed-out "$d/numt_p0_${len}_${id}.bed" | head -1)
      echo -e "sensitive_p0\t${len}\t${id}\t$(sed -E 's/hits=([0-9]+) loci=([0-9]+) bp=([0-9]+)/\1\t\2\t\3/' <<< "$out")"
    done; } > "$d/threshold_grid_loci.tsv"
  if [[ -n "${EXISTING_BED:-}" && -r "$EXISTING_BED" ]]; then
    if diff -q <(sort "$EXISTING_BED") <(sort "$d/numt_default.bed") >/dev/null; then
      log "regenerated NUMT regions are IDENTICAL to the ones used for the manuscript ($EXISTING_BED)"
    else
      log "WARNING: regenerated NUMT regions differ from $EXISTING_BED (see 01_numt/); the manuscript used the older file"
      diff <(sort "$EXISTING_BED") <(sort "$d/numt_default.bed") | head -20 >&2 || true
    fi
  fi
}

load_paths() { MT_FA="$(W 01_numt/ref_mt.fa)"; ROT_REF="$(W 01_numt/ref_mt_rot.fa)"; BED_DEFAULT="$(W 01_numt/numt_default.bed)"; }

S02_arms_A_B() {
  animals_load; load_paths
  local arms; arms="$(W 03_arms)"; local a q d dsum; dsum="$arms/depth_summary.tsv"
  [[ -s "$dsum" ]] || echo -e "arm\tid\tmean_depth_1_300\tmin_depth_1_300\tmean_depth_rest" > "$dsum"
  printf '%s\n' "${ANIMALS[@]}" > "$arms/animals.txt"
  # ---- Arm P: published consensus (subset to the animals)
  "${BT[@]}" subset --in "$PUBLISHED_FASTA" --ids "$arms/animals.txt" --out "$arms/P_published_v7.fasta"
  # ---- Arm A: conventional consensus
  if [[ -n "${CONVENTIONAL_FASTA:-}" && -r "$CONVENTIONAL_FASTA" ]]; then
    "${BT[@]}" subset --in "$CONVENTIONAL_FASTA" --ids "$arms/animals.txt" --out "$arms/A_conventional.fasta"
  else
    need_tool bcftools
    log "CONVENTIONAL_FASTA not given: computing an APPROXIMATION of the conventional consensus with bcftools (the manuscript used mpileup | call -c | vcf2fq; indels skipped, zero-depth sites keep the reference base)"
    d="$arms/A_bcftools"; mkdir -p "$d"; : > "$arms/A_bcftools_approx.fasta"
    for a in "${ANIMALS[@]}"; do
      bcftools mpileup -Ou -f "$MT_FA" -r "$MT_CONTIG" -d 1000000 "$(bam_of "$a")" 2>/dev/null \
        | bcftools call -c --ploidy 1 -V indels -Oz -o "$d/$a.vcf.gz"
      bcftools index -f "$d/$a.vcf.gz"
      { echo ">$a"; bcftools consensus -f "$MT_FA" "$d/$a.vcf.gz" 2>/dev/null | grep -v '^>'; } >> "$arms/A_bcftools_approx.fasta"
    done
  fi
  # ---- Arm B: combined (nuclear+mt) reference as already mapped; keep chrM reads, drop nuclear-assigned ones
  for q in $B_MAPQS; do
    d="$arms/B_q${q}"; mkdir -p "$d"
    for a in "${ANIMALS[@]}"; do
      [[ -e "$d/.done_$a" ]] && continue
      samtools view -h -@ "$THREADS" -q "$q" -F 0x904 "$(bam_of "$a")" "$MT_CONTIG" \
        | MT="$MT_CONTIG" awk -f "$HERE/lib/filter_nuclear_reads.awk" \
        | samtools view -@ "$THREADS" -b -o "$d/${a}_mt.bam" -
      samtools index "$d/${a}_mt.bam"
      "${BT[@]}" depth-summary --bam "$d/${a}_mt.bam" --contig "$MT_CONTIG" --shift 0 --length "$MT_LEN" \
        --label "B_q${q}"$'\t'"$a" >> "$dsum"
      : > "$d/.done_$a"
    done
    "$PYTHON" "$HERE/lib/majority_consensus.py" --ref "$MT_FA" --out "$arms/B_q${q}.fasta" --report "$d/review.tsv" \
      --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" \
      "$d"/*_mt.bam > "$ROOT/logs/B_q${q}_consensus.log"
  done
}

# build_numt_arm LABEL BED SUBDIR OUTFASTA : NUMT-aware consensus for all animals using the NUMT loci in BED.
# Arm C (manuscript settings) and arm D (sensitive search) share this code so they differ ONLY in the BED.
build_numt_arm() {
  local label="$1" bed="$2" sub="$3" outname="$4"
  animals_load; load_paths
  [[ -s "$bed" ]] || gate_stop G1 "NUMT BED for arm $label missing or empty: $bed"
  local arms d a fq dsum; arms="$(W 03_arms)"; d="$arms/$sub"; mkdir -p "$d"; dsum="$arms/depth_summary.tsv"
  [[ -s "$dsum" ]] || echo -e "arm\tid\tmean_depth_1_300\tmin_depth_1_300\tmean_depth_rest" > "$dsum"
  for a in "${ANIMALS[@]}"; do
    if [[ -e "$d/.done_$a" ]]; then continue; fi
    log "$label: $a - extracting reads from chrM + NUMT loci and remapping to the rotated mitochondrial reference"
    fq="$ROOT/02_work/$a.$sub.reads.fq"
    region_reads "$a" "$bed" "$fq"
    echo -e "$a\t$(count_reads "$fq")" >> "$d/reads_recovered.tsv"
    remap_rot "$fq" "$d/${a}_mt.bam"
    safe_rm "$fq"
    "${BT[@]}" depth-summary --bam "$d/${a}_mt.bam" --contig "$MT_CONTIG" --shift "$SHIFT" --length "$MT_LEN" \
      --label "$label"$'\t'"$a" >> "$dsum"
    : > "$d/.done_$a"
  done
  "$PYTHON" "$HERE/lib/majority_consensus.py" --ref "$ROT_REF" --out "$d/consensus_rot.fasta" --report "$d/review_rot.tsv" \
    --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" \
    "$d"/*_mt.bam > "$ROOT/logs/${label}_consensus.log"
  "${BT[@]}" rotate-back --in "$d/consensus_rot.fasta" --out "$arms/$outname" --shift "$SHIFT" --length "$MT_LEN"
}

S03_arm_C() { load_paths; build_numt_arm C_numtaware_raw "$BED_DEFAULT" C_rot C_numtaware_raw.fasta; }

# arm D: same method, but the NUMT loci come from the sensitive search (-p 0 -N 1000). No HiFi, no curation.
S03b_arm_D() { load_paths; build_numt_arm D_sensitive_numtaware "$(W 01_numt/numt_p0_default.bed)" D_rot D_sensitive_numtaware.fasta; }
# Consensus-level threshold grid under the SENSITIVE search (reviewer asked: is the consensus robust to the 100 bp / 80% choice?)
S03c_threshold_grid() {
  load_paths
  local g len id
  for g in $D_GRID_ARMS; do
    len="${g%%:*}"; id="${g##*:}"
    build_numt_arm "D_sens_${len}_${id}" "$(W "01_numt/numt_p0_${len}_${id}.bed")" "Dg_${len}_${id}_rot" "D_sens_${len}_${id}.fasta"
  done
}

S04_arm_E() {
  local arms f; arms="$(W 03_arms)"
  for f in $RECURRENT_FRACS; do
    "${BT[@]}" mask-recurrent --in "$arms/C_numtaware_raw.fasta" --out "$arms/E_hififree_f${f}.fasta" \
      --report "$arms/E_hififree_f${f}.flagged.tsv" --frac "$f" --curated "$CURATED_TSV" | tee -a "$ROOT/logs/arm_E.log" >&2
  done
}

S05_repro_gate() {
  animals_load
  local arms a rc bad=0; arms="$(W 03_arms)"
  for a in "${ANIMALS[@]}"; do
    set +e
    "${BT[@]}" repro-check --new "$arms/C_numtaware_raw.fasta" --published "$arms/P_published_v7.fasta" --animal "$a" \
      --curated "$CURATED_TSV" --max-diff "$REPRO_MAX_DIFF" >> "$ROOT/logs/repro_check.log" 2>&1
    rc=$?; set -e
    if [[ "$a" == "$HIFI_ANIMAL" ]]; then
      ((rc == 0)) || bad=1
    fi
  done
  tail -n 3 "$ROOT/logs/repro_check.log" >&2 || true
  ((bad == 0)) || gate_stop G2 "regenerated NUMT-aware consensus for $HIFI_ANIMAL differs from the published v7 at more than REPRO_MAX_DIFF=$REPRO_MAX_DIFF non-curated positions (see logs/repro_check.log). Decide whether the BAMs/reference/thresholds changed before trusting any comparison."
}

S06_compare() {
  local arms out args=() f; arms="$(W 03_arms)"; out="$(W 04_compare)"
  for f in "$arms"/*.fasta; do
    case "$(basename -- "$f")" in consensus_rot.fasta) continue ;; esac
    args+=(--arm "$(basename -- "$f" .fasta)=$f")
  done
  "${BT[@]}" compare "${args[@]}" --ref-arm P_published_v7 --hifi "$HIFI_803M" --hifi-animal "$HIFI_ANIMAL" \
    ${HIFI_D863F:+--d863f "$HIFI_D863F"} --curated "$CURATED_TSV" --mafft "$MAFFT" --outdir "$out" | tee "$ROOT/logs/compare.log" >&2
  cp -- "$arms/depth_summary.tsv" "$out/depth_summary.tsv"
  cp -- "$(W 01_numt)/threshold_grid_loci.tsv" "$(W 01_numt)/mt_position_numt_coverage.tsv" "$out/"
  "${BT[@]}" summarize --dir "$out"
}

S07_sweep() {
  animals_load; load_paths
  local d g len id a fq base row outf; d="$(W 05_sweep)"; outf="$d/threshold_sweep.tsv"
  echo -e "setting\tanimal\treads_recovered\tn_IUPAC\tn_N\tsubs_vs_default_consensus\tambiguity_changes_vs_default\tsubs_vs_HiFi\tincompatible_ambig_vs_HiFi\tcomparable_sites_vs_HiFi" > "$outf"
  local bed label hifi_args
  for g in none p0 $NUMT_GRID; do
    if [[ "$g" == "none" ]]; then
      len="none"; id="chrM-only"; bed="$(W 01_numt/numt_none.bed)"; label="control: chrM reads only (no NUMT-locus reads)"
    elif [[ "$g" == "p0" ]]; then
      len="p0"; id="${NUMT_MINLEN}_${NUMT_MINID}"; bed="$(W 01_numt/numt_p0_default.bed)"
      label="sensitive NUMT search (-p 0 -N 1000), len>=${NUMT_MINLEN};id>=${NUMT_MINID}"
    else
      len="${g%%:*}"; id="${g##*:}"; bed="$(W "01_numt/numt_${len}_${id}.bed")"; label="len>=${len};id>=${id}"
    fi
    base="$d/${len}_${id}"; mkdir -p "$base"
    for a in ${SWEEP_ANIMALS:-$HIFI_ANIMAL}; do
      fq="$ROOT/02_work/${a}.sweep.fq"
      region_reads "$a" "$bed" "$fq"
      row="$(count_reads "$fq")"
      remap_rot "$fq" "$base/${a}_mt.bam"; safe_rm "$fq"
      "$PYTHON" "$HERE/lib/majority_consensus.py" --ref "$ROT_REF" --out "$base/${a}_rot.fasta" --report "$base/${a}_review.tsv" \
        --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" "$base/${a}_mt.bam" > /dev/null
      "${BT[@]}" rotate-back --in "$base/${a}_rot.fasta" --out "$base/${a}.fasta" --shift "$SHIFT" --length "$MT_LEN"
      hifi_args=()
      if [[ "$a" == "$HIFI_ANIMAL" ]]; then hifi_args=(--hifi "$HIFI_803M"); fi
      "${BT[@]}" sweep-row --fasta "$base/${a}.fasta" --default "$(W 03_arms/C_numtaware_raw.fasta)" --animal "$a" \
        --label "$label" --reads "$row" "${hifi_args[@]}" --mafft "$MAFFT" >> "$outf"
    done
  done
  log "threshold sweep written to $outf"
}

S08_numtparser() {
  animals_load; load_paths
  local d a fq regions; d="$(W 06_numtparser)"
  regions="$d/numt_regions.txt"
  awk -F'\t' -v mt="$MT_CONTIG" '$1 != mt {printf "%s:%d-%d\n", $1, $2+1, $3}' "$BED_DEFAULT" > "$regions"   # chrM row excluded
  samtools faidx -r "$regions" "$REF" > "$d/numt_reference.fa"
  cp -- "$MT_FA" "$d/cymt_reference.fa"
  log "Numt Parser inputs: cymt_reference.fa + numt_reference.fa ($(grep -c '>' "$d/numt_reference.fa") NUMT sequences)"
  for a in ${NUMTPARSER_ANIMALS:-$HIFI_ANIMAL}; do
    fq="$d/$a.region_reads.fq"; [[ -s "$fq" ]] || region_reads "$a" "$BED_DEFAULT" "$fq"
  done
  if [[ -z "${NUMT_PARSER_BIN:-}" ]]; then
    cat > "$d/ACTION_REQUIRED.txt" <<EOF
Numt Parser (de Flamingh et al. 2023, J Hered 114:120-130) is not configured, so the head-to-head comparison
asked for by Reviewer 2 has NOT been run. Everything else ran.
Inputs are ready in this folder: cymt_reference.fa, numt_reference.fa, <animal>.region_reads.fq.
Next: install Numt Parser (its README is in the Zenodo/Dryad record, doi 10.5061/dryad.6t1g1jx33), then set in the config:
  NUMT_PARSER_BIN=/absolute/path/to/executable
  NUMT_PARSER_ARGS=<its arguments with placeholders {id} {reads} {cymt_ref} {numt_ref} {outdir}>
  NUMT_PARSER_OUT={outdir}/{id}_cymt.bam        (the file holding reads it classified as mitochondrial; .bam/.sam/.fq)
and re-run:  bash run_revision_pipeline.sh --config <cfg> --force S08_numtparser --only S08
EOF
    log "Numt Parser not configured -> wrote 06_numtparser/ACTION_REQUIRED.txt (non-blocking)"; return 0
  fi
  [[ -x "$NUMT_PARSER_BIN" && -f "$NUMT_PARSER_BIN" ]] || gate_stop G3 "NUMT_PARSER_BIN is not an executable file: $NUMT_PARSER_BIN"
  [[ -n "${NUMT_PARSER_ARGS:-}" && -n "${NUMT_PARSER_OUT:-}" ]] || gate_stop G3 "set NUMT_PARSER_ARGS and NUMT_PARSER_OUT"
  local arg args outp od rows="$d/numtparser_vs_hifi.tsv"
  echo -e "setting\tanimal\treads_recovered\tn_IUPAC\tn_N\tsubs_vs_default_consensus\tambiguity_changes_vs_default\tsubs_vs_HiFi\tincompatible_ambig_vs_HiFi\tcomparable_sites_vs_HiFi" > "$rows"
  for a in ${NUMTPARSER_ANIMALS:-$HIFI_ANIMAL}; do
    od="$d/out_$a"; mkdir -p "$od"
    read -r -a args <<< "$NUMT_PARSER_ARGS"
    for i in "${!args[@]}"; do
      arg="${args[$i]}"; arg="${arg//\{id\}/$a}"; arg="${arg//\{reads\}/$d/$a.region_reads.fq}"
      arg="${arg//\{cymt_ref\}/$d/cymt_reference.fa}"; arg="${arg//\{numt_ref\}/$d/numt_reference.fa}"; arg="${arg//\{outdir\}/$od}"
      args[i]="$arg"
    done
    "$NUMT_PARSER_BIN" "${args[@]}" > "$ROOT/logs/numtparser_$a.log" 2>&1 || gate_stop G3 "Numt Parser failed for $a (see logs/numtparser_$a.log)"
    outp="${NUMT_PARSER_OUT//\{id\}/$a}"; outp="${outp//\{outdir\}/$od}"
    [[ -s "$outp" ]] || gate_stop G3 "expected Numt Parser output not found: $outp"
    local fqin="$od/$a.cymt.fq"
    case "$outp" in
      *.bam|*.sam) samtools fastq -F 0x900 -n "$outp" > "$fqin" 2>/dev/null ;;
      *.fq|*.fastq) cp -- "$outp" "$fqin" ;;
      *) gate_stop G3 "unsupported Numt Parser output type: $outp" ;;
    esac
    remap_rot "$fqin" "$od/${a}_mt.bam"
    "$PYTHON" "$HERE/lib/majority_consensus.py" --ref "$ROT_REF" --out "$od/${a}_rot.fasta" --report "$od/review.tsv" \
      --contig "$MT_CONTIG" --length "$MT_LEN" --min-depth "$MIN_DEPTH" --mixed-frac "$MIXED_FRAC" --minq "$MINQ" "$od/${a}_mt.bam" > /dev/null
    "${BT[@]}" rotate-back --in "$od/${a}_rot.fasta" --out "$od/${a}.fasta" --shift "$SHIFT" --length "$MT_LEN"
    local hifi_args=()
    if [[ "$a" == "$HIFI_ANIMAL" ]]; then hifi_args=(--hifi "$HIFI_803M"); fi
    "${BT[@]}" sweep-row --fasta "$od/${a}.fasta" --default "$(W 03_arms/C_numtaware_raw.fasta)" --animal "$a" \
      --label "NumtParser" --reads "$(count_reads "$fqin")" "${hifi_args[@]}" --mafft "$MAFFT" >> "$rows"
  done
}

S99_report() {
  local r tar; r="$(W 99_report)"
  if [[ -s "$(W 04_compare/SUMMARY.md)" ]]; then cp -- "$(W 04_compare/SUMMARY.md)" "$r/SUMMARY.md"; fi
  if [[ -s "$(W 06_numtparser/ACTION_REQUIRED.txt)" ]]; then cp -- "$(W 06_numtparser/ACTION_REQUIRED.txt)" "$r/ACTION_REQUIRED_numtparser.txt"; fi
  tar="$ROOT/bbg_numt_results_$(date +%Y%m%d).tar.gz"
  ( cd "$ROOT" && find . -type f \( -name '*.tsv' -o -name '*.fasta' -o -name '*.fa' -o -name '*.md' -o -name '*.txt' -o -name '*.bed' -o -name '*.log' -o -name '*.paf' \) \
      ! -path './02_work/*' -print0 | sort -z | xargs -0 sha256sum > "$r/manifest.sha256" )
  ( cd "$ROOT" && find . -type f ! -path './02_work/*' ! -name '*.bam' ! -name '*.bai' ! -name '*.csi' ! -name '*.fq' \
      ! -name '*.vcf.gz*' ! -name 'bbg_numt_results_*.tar.gz' ! -name '.done_*' -print0 | tar --null -T - -czf "$tar" )
  cat > "$r/COPY_RESULTS_BACK.txt" <<EOF
# run on your PC (PowerShell); key path as in your usual scp calls
scp -i "C:\\Users\\gmbl\\gmbluser.key" -P 22 gmbluser@10.0.0.2:$tar C:\\Users\\gmbl\\Downloads\\
EOF
  touch "$ROOT/READY_FOR_REVIEW"
  log "================ READY FOR REVIEW ================"
  log "results tarball (no BAMs/FASTQs): $tar  ($(du -h "$tar" | cut -f1))"
  log "summary: $r/SUMMARY.md"
  if [[ -s "$(W 06_numtparser/ACTION_REQUIRED.txt)" ]]; then
    log "ACTION REQUIRED: Numt Parser comparison not run yet - see $r/ACTION_REQUIRED_numtparser.txt"
  fi
  log "download:  scp -i \"C:\\Users\\gmbl\\gmbluser.key\" -P 22 gmbluser@10.0.0.2:$tar C:\\Users\\gmbl\\Downloads\\"
}

# ------------------------------------------------------------------ driver
if ((DRY)); then
  echo "dry run: config OK; stages that would run:"
  for s in "${STAGES[@]}"; do want_stage "$s" && echo "  $s"; done
  exit 0
fi
validate_root
rm -f -- "${ROOT:?}/STOPPED" "${ROOT:?}/READY_FOR_REVIEW"
for s in "${STAGES[@]}"; do
  want_stage "$s" || continue
  CUR_STAGE="$s"
  if [[ "$s" != "S00_preflight" ]]; then [[ -d "$ROOT/.done" ]] || die "ROOT not initialised: run S00_preflight first"; fi
  if [[ "$s" != "S00_preflight" ]] && is_done "$s" && ! forced "$s"; then log "skip $s (already done)"; continue; fi
  log ">>> $s"
  "$s"
  mark_done "$s"
done
log "all requested stages finished"
