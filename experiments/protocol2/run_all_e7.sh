#!/usr/bin/env bash
# Protocol 2 (internal label E7) simulation runs, in the order of the definitive runs, with timestamped logs.
# Usage: bash experiments/protocol2/run_all_e7.sh <workers>
# E7.9 (heart disease, cholesterol recorded as 0) runs separately: experiments/heart_disease/run_e7_heart_chol.py.
# E7.10 (PI-CAI operating points) needs patient-level predictions: experiments/picai/run_e7_picai_operating_points.py.
# E7.8 computes the PI-CAI federation only if the PI-CAI site-level statistics are available (docs/PICAI_INPUTS.md).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
PY="${PYTHON:-python3}"
W="${1:-10}"
RESULTS="${SITECAL_RESULTS:-$ROOT/results}"
mkdir -p "$RESULTS"
export SITECAL_RESULTS="$(cd "$RESULTS" && pwd)"
LOG="$SITECAL_RESULTS/protocol2/logs"
mkdir -p "$LOG"
cd "$HERE"
unset E7_SEED_ROOT E7_M E7_OUT E7_REPLAY_REF E7_CHUNK
stamp() { echo "$(date '+%Y-%m-%d %H:%M:%S %Z') $*" | tee -a "$LOG/e7_runs.log"; }
stamp "E7 start; workers $W; commit $(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)"
"$PY" -I calc_e7_1_table_diagnostics.py > "$LOG/e7_1_table_diagnostics.log" 2>&1; stamp "E7.1 table diagnostics done"
"$PY" -I calc_e7_11_translation.py > "$LOG/e7_11_translation.log" 2>&1; stamp "E7.11 done"
"$PY" -I run_e7_replay_e4.py "$W" replay > "$LOG/e7_6_replay.log" 2>&1; stamp "E7.6 replay done"
"$PY" -I run_e7_replay_e4.py 1 bootstrap > "$LOG/e7_6_bootstrap.log" 2>&1; stamp "E7.6 bootstrap done"
"$PY" -I run_e7_replay_e3.py "$W" > "$LOG/e7_7_replay.log" 2>&1; stamp "E7.7 replay done"
"$PY" -I run_e7_margins.py "$W" > "$LOG/e7_8_margins.log" 2>&1; stamp "E7.8 done"
"$PY" -I run_e7_scenarios.py "$W" > "$LOG/e7_5_scenarios.log" 2>&1; stamp "E7.5 done"
"$PY" -I run_e7_family.py "$W" > "$LOG/e7_family.log" 2>&1; stamp "E7.2b, E7.3b, E7.4b done"
"$PY" -I run_e7_component.py "$W" > "$LOG/e7_component.log" 2>&1; stamp "E7.1, E7.2a, E7.3a, E7.4a done"
stamp "E7 simulation runs complete"
