#!/usr/bin/env bash
# lib/common.sh - sourced by run_revision_pipeline.sh. No side effects when sourced.
# Design rules (security): the config file is PARSED, never sourced or eval'ed; every value is
# whitelisted by character class; sample IDs are validated before they touch a path; deletion is
# limited to single files inside $ROOT; no network access anywhere in this package.

log()  { printf '[%s] %s\n' "$(date '+%F %T')" "$*" >&2; }
die()  { log "ERROR: $*"; exit 1; }

# gate_stop CODE MESSAGE...  -> a logical stopping point. Exit status 10 means "needs a human".
gate_stop() {
  local code="$1"; shift
  log "================ STOP at gate ${code} ================"
  log "$*"
  if [[ -n "${ROOT:-}" && -d "${ROOT}" ]]; then
    printf '%s\t%s\n' "$code" "$*" > "${ROOT}/STOPPED"
  fi
  log "Fix the cause, then resume with the same command; finished stages are skipped."
  exit 10
}

in_array() { local n="$1"; shift; local x; for x in "$@"; do [[ "$x" == "$n" ]] && return 0; done; return 1; }

ALLOWED_KEYS=(ROOT REF BAMDIR BAM_SUFFIX ANIMALS_FILE MT_CONTIG MT_LEN SHIFT THREADS MIN_DEPTH MIXED_FRAC MINQ
  NUMT_MINLEN NUMT_MINID NUMT_FLANK NUMT_P NUMT_N NUMT_GRID D_GRID_ARMS EXISTING_PAF EXISTING_BED B_MAPQS CONVENTIONAL_FASTA
  PUBLISHED_FASTA CURATED_TSV HIFI_803M HIFI_D863F HIFI_ANIMAL SWEEP_ANIMALS RECURRENT_FRACS
  REPRO_MAX_DIFF MIN_FREE_GB MAFFT NUMT_PARSER_BIN NUMT_PARSER_ARGS NUMT_PARSER_OUT NUMTPARSER_ANIMALS
  ANNOT_FILE FINAL_FASTA MT_ALIGN_DIR OLD_CONSENSUS HAPLO_LABELS REDO_BAM REDO_ANIMAL IQTREE RSCRIPT WINDOW HP_START HP_END
  ORIGIN_ANIMALS ORIGIN_POSITIONS SCAN_SITES FINAL_ALIGNED LOO_ANIMALS PHYLO_TAG POLYA_MIN_READS POLYA_MIN_FRAC POLYA_INPUT)
PATH_KEYS=(ROOT REF BAMDIR ANIMALS_FILE EXISTING_PAF EXISTING_BED CONVENTIONAL_FASTA PUBLISHED_FASTA
  CURATED_TSV HIFI_803M HIFI_D863F NUMT_PARSER_BIN ANNOT_FILE FINAL_FASTA MT_ALIGN_DIR OLD_CONSENSUS HAPLO_LABELS REDO_BAM IQTREE RSCRIPT FINAL_ALIGNED POLYA_INPUT)

# load_config FILE : KEY=VALUE lines only. Rejects anything that could act as shell syntax.
load_config() {
  local f="$1" line key val n=0
  local re_val='^[A-Za-z0-9_./:@%+=,{} -]*$'
  [[ -r "$f" ]] || die "config not readable: $f"
  while IFS= read -r line || [[ -n "$line" ]]; do
    n=$((n + 1))
    line="${line%%#*}"
    line="${line#"${line%%[![:space:]]*}"}"
    line="${line%"${line##*[![:space:]]}"}"
    [[ -z "$line" ]] && continue
    [[ "$line" =~ ^([A-Z][A-Z0-9_]*)=(.*)$ ]] || die "config line $n: expected KEY=VALUE"
    key="${BASH_REMATCH[1]}"; val="${BASH_REMATCH[2]}"
    in_array "$key" "${ALLOWED_KEYS[@]}" || die "config line $n: unknown key '$key'"
    val="${val#\"}"; val="${val%\"}"
    [[ "$val" =~ $re_val ]] || die "config line $n: forbidden character in the value of $key"
    printf -v "$key" '%s' "$val"
  done < "$f"
  local k
  for k in "${PATH_KEYS[@]}"; do
    if [[ -n "${!k:-}" ]]; then
      [[ "${!k}" == /* ]] || die "$k must be an absolute path (got '${!k}')"
      [[ "${!k}" != *..* ]] || die "$k must not contain '..'"
    fi
  done
}

apply_defaults() {
  : "${BAM_SUFFIX:=.sorted.bam}" "${MT_CONTIG:=NC_005044.2}" "${MT_LEN:=16643}" "${SHIFT:=8000}"
  : "${THREADS:=8}" "${MIN_DEPTH:=5}" "${MIXED_FRAC:=0.25}" "${MINQ:=20}"
  : "${NUMT_MINLEN:=100}" "${NUMT_MINID:=0.80}" "${NUMT_FLANK:=300}" "${NUMT_P:=0.1}" "${NUMT_N:=200}"
  : "${NUMT_GRID:=50:0.70 50:0.80 100:0.90 200:0.90 500:0.80}" "${D_GRID_ARMS:=50:0.70 500:0.80 100:0.90}"
  : "${B_MAPQS:=20 30}" "${HIFI_ANIMAL:=803m}" "${RECURRENT_FRACS:=0.25 0.40 0.50}"
  : "${REPRO_MAX_DIFF:=5}" "${MIN_FREE_GB:=100}" "${MAFFT:=mafft}"
  : "${PYTHON:=python3}"
  [[ "$THREADS" =~ ^[0-9]+$ && "$MT_LEN" =~ ^[0-9]+$ && "$SHIFT" =~ ^[0-9]+$ ]] || die "THREADS, MT_LEN, SHIFT must be integers"
  [[ "$MIN_DEPTH" =~ ^[0-9]+$ && "$MINQ" =~ ^[0-9]+$ && "$NUMT_MINLEN" =~ ^[0-9]+$ && "$NUMT_FLANK" =~ ^[0-9]+$ && "$NUMT_N" =~ ^[0-9]+$ ]] || die "numeric option malformed"
  local f
  for f in "$MIXED_FRAC" "$NUMT_MINID" "$NUMT_P" $RECURRENT_FRACS; do
    [[ "$f" =~ ^(0|1)(\.[0-9]+)?$ ]] || die "fraction option malformed: '$f'"
  done
  local g
  for g in $NUMT_GRID; do [[ "$g" =~ ^[0-9]+:(0|1)(\.[0-9]+)?$ ]] || die "NUMT_GRID entry malformed: '$g' (use LEN:ID e.g. 100:0.80)"; done
  for g in $D_GRID_ARMS; do [[ "$g" =~ ^[0-9]+:(0|1)(\.[0-9]+)?$ ]] || die "D_GRID_ARMS entry malformed: '$g' (use LEN:ID e.g. 100:0.80)"; done
  for g in $B_MAPQS; do [[ "$g" =~ ^[0-9]+$ ]] || die "B_MAPQS entry malformed: '$g'"; done
  [[ "$MT_CONTIG" =~ ^[A-Za-z0-9_.]+$ ]] || die "MT_CONTIG malformed"
}

valid_id() { [[ "$1" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$ ]]; }

need_tool() { command -v "$1" >/dev/null 2>&1 || die "required program not found on PATH: $1"; }

# safe_rm FILE... : only plain files strictly inside $ROOT
safe_rm() {
  local p
  for p in "$@"; do
    case "$p" in
      "${ROOT:?}"/*) [[ -L "$p" ]] && die "refusing to delete a symlink: $p"; rm -f -- "$p" ;;
      *) die "refusing to delete outside ROOT: $p" ;;
    esac
  done
}

validate_root() {
  [[ -n "${ROOT:-}" ]] || die "ROOT is not set in the config"
  case "$ROOT" in
    /|/bin*|/boot*|/dev*|/etc*|/lib*|/proc*|/run*|/sbin*|/sys*|/usr*|/var*|/root*|/home|/home/) die "ROOT points at a system location: $ROOT" ;;
  esac
  [[ -d "$(dirname -- "$ROOT")" ]] || die "parent directory of ROOT does not exist: $(dirname -- "$ROOT")"
  mkdir -p -- "$ROOT"/{.done,logs,00_inputs,01_numt,02_work,03_arms,04_compare,05_sweep,06_numtparser,99_report}
  chmod 750 -- "$ROOT"
}

mark_done() { : > "${ROOT}/.done/$1"; }
is_done()   { [[ -e "${ROOT}/.done/$1" ]]; }
