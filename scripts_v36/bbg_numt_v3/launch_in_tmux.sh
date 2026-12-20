#!/usr/bin/env bash
# launch_in_tmux.sh - start a long job in its OWN tmux session/window from the first command.
#
#   bash launch_in_tmux.sh discover                      -> tmux session "bbg_discover"  (read-only survey)
#   bash launch_in_tmux.sh pipeline /abs/path/config.env [--from S03 | --force S08_numtparser ...]
#                                                        -> tmux session "bbg_numt"      (the analysis workflow)
#   bash launch_in_tmux.sh followups /abs/path/config.env [--only V02 | --from V05 | --force V06_phylo]
#                                                        -> tmux session "bbg_v3"        (follow-up analyses after 'adopt D')
# Watch it:  tmux attach -t bbg_numt      detach: Ctrl-b then d      logs: ~/bbg_numt_logs/
# The window stays open when the job ends or stops at a gate, showing the exit status
# (0 = finished, 10 = stopped at a gate and needs a decision, anything else = error).
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
command -v tmux >/dev/null || { echo "tmux not found" >&2; exit 1; }
mode="${1:-}"; shift || true
LOGDIR="${HOME}/bbg_numt_logs"; mkdir -p -- "$LOGDIR"; chmod 750 -- "$LOGDIR"
stamp="$(date +%Y%m%d_%H%M%S)"
case "$mode" in
  discover) name="bbg_discover"; log="$LOGDIR/discover_$stamp.log"; cmd=(bash "$HERE/00_discover_data.sh") ;;
  pipeline)
    cfg="${1:?usage: launch_in_tmux.sh pipeline /absolute/path/config.env [options]}"; shift
    [[ "$cfg" == /* && -r "$cfg" ]] || { echo "config must be an absolute, readable path: $cfg" >&2; exit 1; }
    name="bbg_numt"; log="$LOGDIR/pipeline_$stamp.log"; cmd=(bash "$HERE/run_revision_pipeline.sh" --config "$cfg" "$@") ;;
  followups)
    cfg="${1:?usage: launch_in_tmux.sh followups /absolute/path/config.env [options]}"; shift
    [[ "$cfg" == /* && -r "$cfg" ]] || { echo "config must be an absolute, readable path: $cfg" >&2; exit 1; }
    name="bbg_v3"; log="$LOGDIR/followups_$stamp.log"; cmd=(bash "$HERE/run_v3_followups.sh" --config "$cfg" "$@") ;;
  *) sed -n '2,12p' "${BASH_SOURCE[0]}"; exit 1 ;;
esac
if tmux has-session -t "$name" 2>/dev/null; then
  echo "tmux session '$name' already exists (a run may be in progress). Attach with: tmux attach -t $name" >&2; exit 1
fi
run="$LOGDIR/$name.$stamp.run.sh"
{
  echo '#!/usr/bin/env bash'
  echo 'set -o pipefail'
  printf '%q ' "${cmd[@]}"; printf '2>&1 | tee -a %q\n' "$log"
  # shellcheck disable=SC2016
  echo 'rc=${PIPESTATUS[0]}'
  # shellcheck disable=SC2016
  echo 'echo; echo "[job exit status: $rc]   0 = finished, 10 = stopped at a gate (read the message above), other = error"'
  echo 'exec bash'
} > "$run"
chmod 700 -- "$run"
tmux new-session -d -s "$name" -n "$name" "bash $(printf '%q' "$run")"
echo "started in tmux session '$name'.  Attach:  tmux attach -t $name     Log: $log"
