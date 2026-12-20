#!/usr/bin/env bash
# launch_results_items.sh CONFIG [remote|none|BLAST_DB_PATH]
# Starts run_results_items.sh in its own tmux session/window (bbg_results36) and logs to ~/results_items_20261220.log.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
CONFIG="${1:?usage: launch_results_items.sh CONFIG [remote|none|BLAST_DB]}"
MODE="${2:-none}"
[[ "$CONFIG" =~ ^/[A-Za-z0-9_./-]+$ && -r "$CONFIG" ]] || { echo "CONFIG must be a readable absolute path" >&2; exit 64; }
command -v tmux >/dev/null || { echo "tmux not found" >&2; exit 69; }
args=(--config "$CONFIG")
if command -v RNAfold >/dev/null 2>&1; then args+=(--rnafold "$(command -v RNAfold)"); else echo "note: RNAfold not found, tRNA folds will be NA" >&2; fi
case "$MODE" in
  none) ;;
  remote) command -v blastn >/dev/null || { echo "blastn not found (needed for remote)" >&2; exit 69; }; args+=(--blast-remote) ;;
  *) [[ "$MODE" =~ ^[A-Za-z0-9_./-]+$ ]] || { echo "BLAST db name has forbidden characters" >&2; exit 64; }; args+=(--blast-db "$MODE") ;;
esac
LOG="$HOME/results_items_20261220.log"
tmux has-session -t bbg_results36 2>/dev/null && { echo "tmux session bbg_results36 already exists" >&2; exit 73; }
tmux new-session -d -s bbg_results36 -n results_items "bash '$HERE/run_results_items.sh' ${args[*]@Q} 2>&1 | tee '$LOG'; echo finished; sleep 86400"
echo "started: tmux attach -t bbg_results36   (log: $LOG)"
