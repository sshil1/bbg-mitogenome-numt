#!/usr/bin/env bash
# 00_discover_data.sh - READ-ONLY survey of gmbluserserver for the BBG mitogenome revision (Mitochondrial DNA Part A, R1).
#
# It finds everything the new analyses need and writes a report + a DRAFT config for run_revision_pipeline.sh:
#   * the 22 Illumina BAMs (and which aligner/command made them)  -> Reviewer 2 "was the mapping the same?"
#   * the reference FASTA and whether it is ARS1 or ARS1.2         -> Reviewer 2 "give the accession"
#   * the existing NUMT regions / PAF / consensus versions / mt scripts used for the manuscript
#   * the PacBio HiFi data and mitogenome FASTAs (803M, D863F)
#   * any Numt Parser installation; any Malabari / haplogroup-B1 reference sequences
#   * how big the NUMT loci actually are (tests whether minimap2 -p 0.1 dropped short NUMTs)
#
# Safety: nothing is modified, deleted, moved or downloaded. The ONLY writes are into $OUT (a new folder).
# It never opens shell-history, key, password or token files. All find calls run under nice and a timeout.
#
#   bash 00_discover_data.sh            (run inside tmux, see README)   env overrides: DATA_ROOT, OUT_BASE, FIND_TIMEOUT
set -uo pipefail     # no -e on purpose: one failing probe must not abort the survey
umask 027
DATA_ROOT="${DATA_ROOT:-/data}"
HOME_DIR="${HOME:-/nonexistent}"
STAMP="$(date +%Y%m%d_%H%M%S)"
OUT_BASE="${OUT_BASE:-$DATA_ROOT/bbg_mito_revision/00_discovery}"
OUT="$OUT_BASE/$STAMP"
FIND_TIMEOUT="${FIND_TIMEOUT:-300}"
PKG_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
mkdir -p -- "$OUT" || { echo "cannot create $OUT" >&2; exit 1; }

# the 22 animals of the manuscript (names as in the consensus FASTA)
ANIMALS=(116f 189f 1buck_m_ 2183f 246f 2869f 3237m 369m 4_Female 4lb__f_ 584f 7ps__f_ 803m 814m 836m 849m 855m 9ks__f_ Bk_6__m_ Hir_13_m_ Hir_5f Kh_5__m_)

say()  { printf '%s\n' "$*" | tee -a "$OUT/report.md"; }
hdr()  { printf '\n## %s\n\n' "$*" | tee -a "$OUT/report.md"; }
ff()   { timeout "$FIND_TIMEOUT" nice -n 19 find -P "$@" 2>/dev/null; }
exists_dirs() { local d; for d in "$@"; do [[ -d "$d" ]] && printf '%s\n' "$d"; done; }

# ---- search roots (only top-level folders that matter; NOT tmp/SALMONELLA/cattle etc.)
mapfile -t ROOTS < <(exists_dirs \
  "$DATA_ROOT"/mt "$DATA_ROOT"/bam "$DATA_ROOT"/bam_redo "$DATA_ROOT"/PacBio_HiFi "$DATA_ROOT"/ref "$DATA_ROOT"/db \
  "$DATA_ROOT"/reference_dbs "$DATA_ROOT"/NCBI_DATABASE "$DATA_ROOT"/public_genomics "$DATA_ROOT"/refpanel \
  "$DATA_ROOT"/BBGOATCHIP_V2 "$DATA_ROOT"/bbg_comparative "$DATA_ROOT"/bbg_pangenome "$DATA_ROOT"/BBG_annot_20261120 \
  "$DATA_ROOT"/BBG_QC_EXPORT "$DATA_ROOT"/WGS_MedGenome_2026 "$DATA_ROOT"/results "$DATA_ROOT"/raw "$DATA_ROOT"/tools \
  "$DATA_ROOT"/envs "$DATA_ROOT"/scripts "$DATA_ROOT"/GMBL_ARCHIVE "$DATA_ROOT"/gmbluser "$DATA_ROOT"/home_offload \
  "$HOME_DIR"/mt_remap "$HOME_DIR"/mt_remap_rot "$HOME_DIR"/mitos_out /opt/conda/envs)

echo "# BBG mitogenome revision: data discovery  ($STAMP, host $(hostname), user $(id -un))" > "$OUT/report.md"
say ""
say "Read-only survey. Output folder: \`$OUT\`"
say "Search roots (${#ROOTS[@]}): ${ROOTS[*]:-none}"

# ------------------------------------------------------------------------------------------------ 1 environment
hdr "1. Server and tools"
{
  echo "cores: $(nproc 2>/dev/null)   memory: $(free -g 2>/dev/null | awk '/^Mem:/{print $2" GB total, "$7" GB available"}')"
  df -h "$DATA_ROOT" "$HOME_DIR" 2>/dev/null
  echo; echo "tool                version"
  for t in samtools bcftools minimap2 bwa bwa-mem2 bowtie2 mafft iqtree3 iqtree2 python3 Rscript blastn seqkit bedtools tmux vcfutils.pl; do
    p="$(command -v "$t" 2>/dev/null || true)"
    if [[ -n "$p" ]]; then
      case "$t" in
        samtools|bcftools|bedtools) v="$("$t" --version 2>&1 | head -1)" ;;
        minimap2) v="$(minimap2 --version 2>&1 | head -1)" ;;
        mafft) v="$(mafft --version 2>&1 | head -1)" ;;
        iqtree*) v="$("$t" --version 2>&1 | head -1)" ;;
        python3|Rscript) v="$("$t" --version 2>&1 | head -1)" ;;
        *) v="(found)" ;;
      esac
      printf '%-18s %s   [%s]\n' "$t" "$v" "$p"
    else
      printf '%-18s NOT ON PATH\n' "$t"
    fi
  done
  echo; echo "python modules: $(python3 - <<'PY' 2>/dev/null
import importlib.util
print(", ".join("%s=%s" % (m, "yes" if importlib.util.find_spec(m) else "no") for m in ("numpy","pandas","pysam","Bio","dendropy")))
PY
)"
  echo "conda envs: $(ls /opt/conda/envs 2>/dev/null | tr '\n' ' ')"
} > "$OUT/01_environment.txt" 2>&1
sed 's/^/    /' "$OUT/01_environment.txt" | head -40 | tee -a "$OUT/report.md" >/dev/null
say "(full text: 01_environment.txt)"

# ------------------------------------------------------------------------------------------------ 2 candidate files
hdr "2. Candidate files by category"
CAND="$OUT/02_candidates.tsv"
printf 'category\tsize_bytes\tmodified\tpath\n' > "$CAND"
scan() {  # scan CATEGORY MAXDEPTH -- find-expression...
  local cat="$1" depth="$2"; shift 3
  local r
  for r in "${ROOTS[@]}"; do
    ff "$r" -maxdepth "$depth" -type f \( "$@" \) -printf "${cat}\t%s\t%TY-%Tm-%Td %TH:%TM\t%p\n" >> "$CAND"
  done
}
scan bam_cram          6 -- -name '*.bam' -o -name '*.cram'
scan hifi_or_mitohifi  6 -- -iname '*hifi*' -o -iname '*mitohifi*' -o -iname 'final_mitogenome*' -o -iname '*PZ80999*'
scan mt_consensus      5 -- -iname '*mt_consensus*' -o -iname '*mitogenome*.fa*' -o -iname '*_mt.fasta' -o -iname '*bbg*complete*.fa*'
scan numt_files        5 -- -iname '*numt*' -o -iname 'numt_regions*' -o -name 'mt_vs_genome*'
scan reference         4 -- -iname '*ARS1*' -o -iname '*GCF_001704415*' -o -iname 'goat*.fna' -o -iname 'goat*.fa' -o -iname 'goat*.fasta' -o -iname 'goat*.dict'
scan alignments_trees  5 -- -iname '*world*' -o -iname '*dloop*' -o -iname '*.treefile' -o -iname '*.contree' -o -iname '*aligned*.fa*'
scan scripts           4 -- -name '*.sh' -o -name '*.py' -o -name '*.R' -o -name '*.nf' -o -name 'Snakefile'
scan malabari_B1       6 -- -iname '*malabari*' -o -iname '*meriz*' -o -iname '*surti*' -o -iname '*haplogroup*B1*'
scan numt_parser_tool  4 -- -iname '*numt*parser*' -o -iname 'numtparser*' -o -iname 'numt_parser*'
{ printf 'category\tsize_bytes\tmodified\tpath\n'; tail -n +2 "$CAND" | sort -u; } > "$CAND.tmp" && mv -- "$CAND.tmp" "$CAND"
say "| category | files |"; say "|---|---|"
cut -f1 "$CAND" | tail -n +2 | sort | uniq -c | awk '{printf "| %s | %s |\n", $2, $1}' | tee -a "$OUT/report.md" >/dev/null
say ""
say "Full list with sizes: \`02_candidates.tsv\` (grep it by category)."

# ------------------------------------------------------------------------------------------------ 3 the 22 animals' BAMs
hdr "3. The 22 Illumina BAMs"
INV="$OUT/03_animal_bam_inventory.tsv"
printf 'animal\tbam_path\tsize_GB\tindexed\tmt_reads(NC_005044.2)\ttotal_mapped\tn_matching_bams\n' > "$INV"
BAMDIR_GUESS=""
for a in "${ANIMALS[@]}"; do
  mapfile -t hits < <(grep -P "^bam_cram\t" "$CAND" | cut -f4 | grep -E -- "/${a}[._-]" | grep -E '\.bam$' | grep -v -E 'region|_mt\.bam|rot|PacBio|hifi' | sort)
  best=""
  for h in "${hits[@]:-}"; do [[ "$h" == */sorted/*.sorted.bam ]] && { best="$h"; break; }; done
  [[ -z "$best" && ${#hits[@]} -gt 0 ]] && best="${hits[0]}"
  if [[ -n "$best" ]]; then
    idx="no"; [[ -e "$best.bai" || -e "${best%.bam}.bai" || -e "$best.csi" ]] && idx="yes"
    sz="$(stat -c %s "$best" 2>/dev/null | awk '{printf "%.1f", $1/1e9}')"
    mt="NA"; tot="NA"
    if [[ "$idx" == yes ]] && command -v samtools >/dev/null; then
      read -r mt tot < <(timeout 120 samtools idxstats "$best" 2>/dev/null | awk '$1=="NC_005044.2"{m=$3} {t+=$3} END{print m+0, t+0}')
    fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%d\n' "$a" "$best" "$sz" "$idx" "$mt" "$tot" "${#hits[@]}" >> "$INV"
    [[ -z "$BAMDIR_GUESS" ]] && BAMDIR_GUESS="$(dirname -- "$best")"
  else
    printf '%s\tNOT FOUND\t\t\t\t\t0\n' "$a" >> "$INV"
  fi
done
found=$(awk -F'\t' 'NR>1 && $2!="NOT FOUND"' "$INV" | wc -l)
say "Found BAMs for **$found of ${#ANIMALS[@]}** animals (table: \`03_animal_bam_inventory.tsv\`). Most likely BAM folder: \`${BAMDIR_GUESS:-unknown}\`"
if ((found < ${#ANIMALS[@]})); then say "**Missing:** $(awk -F'\t' 'NR>1 && $2=="NOT FOUND"{printf "%s ", $1}' "$INV")"; fi
multi=$(awk -F'\t' 'NR>1 && $7>1{printf "%s(%s) ", $1,$7}' "$INV")
[[ -n "$multi" ]] && say "Animals with more than one candidate BAM (check which is the one used in the paper): $multi"

# ------------------------------------------------------------------------------------------------ 4 aligner provenance
hdr "4. How were the original BAMs made? (Reviewer 2: 'was the mapping the same?')"
first_bam="$(awk -F'\t' 'NR>1 && $2!="NOT FOUND"{print $2; exit}' "$INV")"
if [[ -n "$first_bam" ]] && command -v samtools >/dev/null; then
  { echo "BAM: $first_bam"; samtools view -H "$first_bam" 2>/dev/null | grep -E '^@(PG|CO|RG)' | cut -c1-400; echo; echo "first @SQ lines:";
    samtools view -H "$first_bam" 2>/dev/null | awk '$1=="@SQ" && (++n<=3 || /SN:NC_005044/)'; } > "$OUT/04_bam_header.txt"
  sed 's/^/    /' "$OUT/04_bam_header.txt" | head -25 | tee -a "$OUT/report.md" >/dev/null
else
  say "No BAM found/samtools missing: cannot read the @PG line."
fi

# ------------------------------------------------------------------------------------------------ 5 reference
hdr "5. Reference genome (ARS1 vs ARS1.2)"
REFS="$OUT/05_reference_check.txt"; : > "$REFS"
mapfile -t REFCAND < <(grep -P "^reference\t" "$CAND" | cut -f4 | grep -E '\.(fna|fa|fasta)(\.gz)?$' | sort -u)
for f in "${REFCAND[@]:-}"; do
  [[ -z "$f" ]] && continue
  {
    echo "== $f   ($(stat -c %s "$f" 2>/dev/null | awk '{printf "%.2f GB", $1/1e9}'))"
    case "$f" in *.gz) ;; *) head -c 300 "$f" 2>/dev/null | head -1 ;; esac
    if [[ -s "$f.fai" ]]; then echo "  contigs: $(wc -l < "$f.fai")   NC_005044.2: $(awk '$1=="NC_005044.2"{print $2" bp"}' "$f.fai")   (.fai present)"; else echo "  NO .fai next to it"; fi
  } >> "$REFS"
done
# any text that names the assembly accession: tiny files only
for r in "$DATA_ROOT/db" "$DATA_ROOT/ref" "$DATA_ROOT/reference_dbs" "$DATA_ROOT/NCBI_DATABASE"; do
  [[ -d "$r" ]] || continue
  ff "$r" -maxdepth 4 -type f -size -2000k \( -iname '*README*' -o -iname '*assembly*report*' -o -iname '*.md' -o -iname '*.txt' -o -iname '*.dict' -o -iname '*md5*' \) -print0 2>/dev/null \
    | xargs -0 -r grep -l -I -E 'GCF_001704415|ARS1\.2|ARS1' 2>/dev/null | head -10
done | sort -u > "$OUT/05_files_naming_assembly.txt"
{ echo; echo "Files that mention the goat assembly accession (GCF_001704415.x / ARS1.x):"; cat "$OUT/05_files_naming_assembly.txt"; } >> "$REFS"
while read -r f; do [[ -n "$f" ]] && { echo "--- $f"; grep -I -m5 -E 'GCF_001704415|ARS1\.2|ARS1' "$f" | cut -c1-200; } >> "$REFS"; done < "$OUT/05_files_naming_assembly.txt"
sed 's/^/    /' "$REFS" | head -30 | tee -a "$OUT/report.md" >/dev/null
say ""
say "**Decide from this:** the manuscript says ARS1.2 (accession GCF_001704415.2). The file name in your scripts is \`goat_ARS1.fna\`; confirm which version it really is before the response letter repeats the accession."

# ------------------------------------------------------------------------------------------------ 6 existing mt work
hdr "6. Existing mitogenome work (what the manuscript was actually built from)"
W6="$OUT/06_existing_mt_work.txt"; : > "$W6"
for d in "$HOME_DIR/mt_remap" "$HOME_DIR/mt_remap_rot" "$DATA_ROOT/mt"; do
  [[ -d "$d" ]] || continue
  { echo "== ls $d"; ls -la --time-style=long-iso "$d" 2>/dev/null | head -60; } >> "$W6"
done
BED=""
for c in "$HOME_DIR/mt_remap/numt_regions.bed" "$DATA_ROOT/mt/numt_regions.bed"; do [[ -s "$c" ]] && { BED="$c"; break; }; done
if [[ -z "$BED" ]]; then BED="$(grep -P '^numt_files\t' "$CAND" | cut -f4 | grep 'numt_regions.bed' | head -1)"; fi
if [[ -n "$BED" ]]; then
  say "NUMT regions used for the manuscript: \`$BED\`"
  grep -v '^NC_005044.2' "$BED" | awk -F'\t' '{print $3-$2}' | sort -n | awk '{a[NR]=$1; t+=$1; if ($1<2300) small++}
      END{ if(!NR){print "   no nuclear loci"; exit}
           printf "   nuclear loci: %d | total %d bp | locus size min %d, median %d, max %d (sizes include 2 x 300 bp flank) | loci < 2.3 kb (hit < ~1.7 kb): %d\n", NR, t, a[1], a[int((NR+1)/2)], a[NR], small+0 }' | tee -a "$OUT/report.md" "$W6"
  say "   > If the smallest locus is already ~2 kb or more, short NUMTs were probably dropped by minimap2's \`-p 0.1\` secondary-chain filter (see README); the pipeline's sensitive search will quantify it."
else
  say "No numt_regions.bed found (it should be at \`~/mt_remap/numt_regions.bed\`)."
fi
for f in "$HOME_DIR/mt_remap/mt_vs_genome.paf" "$HOME_DIR/mt_remap/numt_nuclear.bed"; do [[ -s "$f" ]] && say "   found: \`$f\` ($(wc -l < "$f") lines)"; done
say ""
say "Consensus versions found:"
grep -P '^mt_consensus\t' "$CAND" | cut -f2,4 | awk -F'\t' '{printf "   %.1f MB  %s\n", $1/1e6, $2}' | head -25 | tee -a "$OUT/report.md"
CONV=""
if [[ -s "$DATA_ROOT/mt/bbg_22S_mt_consensus.fasta" ]]; then CONV="$DATA_ROOT/mt/bbg_22S_mt_consensus.fasta"; fi
if [[ -n "$CONV" ]]; then say "   conventional (non-NUMT-aware) consensus candidate: \`$CONV\` ($(grep -c '^>' "$CONV") sequences)"; fi
say ""
say "How the original BAMs were produced (grep of existing scripts; no history files were read):"
{ for r in "$DATA_ROOT/mt" "$DATA_ROOT/scripts" "$HOME_DIR/mt_remap" "$HOME_DIR"; do
    [[ -d "$r" ]] && ff "$r" -maxdepth 3 -type f \( -name '*.sh' -o -name '*.py' -o -name '*.smk' -o -name '*.nf' -o -name 'Snakefile' \) -size -1000k -print0 2>/dev/null; done
} | xargs -0 -r grep -n -I -E '\b(bwa(-mem2)? mem|bowtie2|minimap2 -ax|vcf2fq|bcftools call|mpileup)\b' 2>/dev/null | cut -c1-220 | head -25 | sed 's/^/   /' | tee -a "$OUT/report.md" "$W6"

# ------------------------------------------------------------------------------------------------ 7 HiFi and raw data
hdr "7. PacBio HiFi and raw data"
{ for d in "$DATA_ROOT/PacBio_HiFi" "$DATA_ROOT/WGS_MedGenome_2026" "$DATA_ROOT/BBGOATCHIP_V2"; do
    [[ -d "$d" ]] || continue
    echo "== $d (depth 3)"; ff "$d" -maxdepth 3 -printf '%y %s\t%p\n' | sort -k3 | head -80
  done; } > "$OUT/07_hifi_and_raw.txt"
say "Tree listings: \`07_hifi_and_raw.txt\`.  HiFi mitogenome FASTAs found:"
grep -P '^hifi_or_mitohifi\t' "$CAND" | cut -f4 | grep -i -E 'mitogenome|PZ80999|\.fa(sta)?$|\.gb$' | head -10 | sed 's/^/   /' | tee -a "$OUT/report.md"
say ""
say "HiFi read files (for a Numt Parser / mapping test on long reads, if wanted):"
grep -P '^(hifi_or_mitohifi|bam_cram)\t' "$CAND" | cut -f2,4 | grep -i -E 'hifi_reads|\.hifi\.|/m84|bc2074|C01|D01' | sort -u | awk -F'\t' '{printf "   %.1f GB  %s\n", $1/1e9, $2}' | head -10 | tee -a "$OUT/report.md"

# ------------------------------------------------------------------------------------------------ 8 Numt Parser
hdr "8. Numt Parser (de Flamingh et al. 2023) installed?"
{ command -v numt_parser numtparser NumtParser 2>/dev/null; grep -P '^numt_parser_tool\t' "$CAND" | cut -f4; for e in /opt/conda/envs/*; do case "${e##*/}" in *[Nn][Uu][Mm][Tt]*) echo "$e" ;; esac; done; } | sort -u > "$OUT/08_numtparser.txt"
if [[ -s "$OUT/08_numtparser.txt" ]]; then say "Possible installs:"; sed 's/^/   /' "$OUT/08_numtparser.txt" | tee -a "$OUT/report.md"; else say "Not found. It must be installed before the comparison can run (the pipeline prepares its inputs and then pauses with a clear note)."; fi

# ------------------------------------------------------------------------------------------------ 9 Malabari / B1 comparators
hdr "9. Malabari / haplogroup-B1 reference sequences"
{ grep -P '^malabari_B1\t' "$CAND" | cut -f4
  for f in "$DATA_ROOT"/mt/alignments/*.fa* "$DATA_ROOT"/mt/*world*.fa* "$HOME_DIR"/mt_remap/trees_v7/*.fa; do
    [[ -s "$f" ]] && grep -H -i -m3 -E '^>.*(malabari|meriz|surti|oman)' "$f" 2>/dev/null
  done; } 2>/dev/null | head -20 > "$OUT/09_malabari.txt"
if [[ -s "$OUT/09_malabari.txt" ]]; then sed 's/^/   /' "$OUT/09_malabari.txt" | tee -a "$OUT/report.md"
else say "Nothing named Malabari/Meriz/Surti on the server. The Malabari mitogenome paper (Mamm Genome 2026;37:101) post-dates the 101-taxon world set, so its accession is not in the trees. Get the accession from the paper's Data Availability section if you want it added."; fi

# ------------------------------------------------------------------------------------------------ 10 draft config
hdr "10. Draft config for the pipeline"
CFG="$OUT/config.env.draft"
pick() { local f; for f in "$@"; do [[ -n "$f" && -s "$f" ]] && { printf '%s' "$f"; return; }; done; }
REF_GUESS="$(pick "$DATA_ROOT/db/reference/goat_ARS1.fna" "${REFCAND[0]:-}")"
BED_G="$BED"
PAF_G="$(pick "$HOME_DIR/mt_remap/mt_vs_genome.paf")"
printf '%s\n' "${ANIMALS[@]}" > "$OUT/animals_22.txt"
{
  echo "# DRAFT written by 00_discover_data.sh on $STAMP - review every line, then save as config.env"
  echo "ROOT=$DATA_ROOT/bbg_mito_revision/run_$(date +%Y%m%d)"
  echo "REF=${REF_GUESS:-/ABSOLUTE/PATH/TO/goat_genome.fna}"
  echo "BAMDIR=${BAMDIR_GUESS:-/ABSOLUTE/PATH/TO/BAM_FOLDER}"
  echo "BAM_SUFFIX=.sorted.bam"
  echo "ANIMALS_FILE=$OUT/animals_22.txt"
  echo "HIFI_803M=$PKG_DIR/inputs/803M_HiFi_PZ809991.fasta"
  echo "HIFI_D863F=$PKG_DIR/inputs/D863F_HiFi_PZ809992.fasta"
  echo "PUBLISHED_FASTA=$PKG_DIR/inputs/bbg_22S_mt_consensus_v7.fasta"
  echo "CURATED_TSV=$PKG_DIR/inputs/curated_positions_v7.tsv"
  [[ -n "$CONV" ]]  && echo "CONVENTIONAL_FASTA=$CONV"  || echo "# CONVENTIONAL_FASTA=   (not found: the pipeline will compute a bcftools approximation)"
  [[ -n "$BED_G" ]] && echo "EXISTING_BED=$BED_G"       || echo "# EXISTING_BED=   (not found)"
  [[ -n "$PAF_G" ]] && echo "EXISTING_PAF=$PAF_G"       || echo "# EXISTING_PAF=   (not found: it will be recomputed, a few minutes)"
  echo "HIFI_ANIMAL=803m"
  echo "THREADS=16"
  echo "MIN_FREE_GB=100"
  echo "SWEEP_ANIMALS=803m 814m 2183f"
  echo "# NUMT_P=0.1      # the manuscript's minimap2 -p; keep 0.1 so the regenerated consensus reproduces the paper (gate G2)"
  echo "# NUMT_PARSER_BIN=/absolute/path/to/numt_parser  (set after installing; see 06_numtparser/ACTION_REQUIRED.txt)"
} > "$CFG"
sed 's/^/    /' "$CFG" | tee -a "$OUT/report.md" >/dev/null
unresolved=$(grep -c -E '/ABSOLUTE/' "$CFG" || true)

# ------------------------------------------------------------------------------------------------ summary
hdr "SUMMARY - what to do next"
say "- BAMs found: **$found / ${#ANIMALS[@]}**;  reference candidate: \`${REF_GUESS:-NONE}\`;  NUMT regions: \`${BED:-NONE}\`;  conventional consensus: \`${CONV:-NONE}\`"
say "- Unresolved placeholders in the draft config: **$unresolved**"
say "- Send me \`report.md\` (and \`03_animal_bam_inventory.tsv\`, \`04_bam_header.txt\`) so I can finalise the config."
say ""
say "Copy results back to your PC (PowerShell):"
say "    scp -i \"C:\\Users\\gmbl\\gmbluser.key\" -P 22 -r gmbluser@10.0.0.2:$OUT C:\\Users\\gmbl\\Downloads\\"
chmod -R go-w "$OUT" 2>/dev/null || true
echo; echo "DONE. Report: $OUT/report.md"
