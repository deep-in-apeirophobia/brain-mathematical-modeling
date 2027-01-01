#!/usr/bin/env bash
# Every stage in dependency order, never more than 4 worker processes. LOG=dir keeps the printed output.
set -eu
cd "$(dirname "$0")/.."
LOG=${LOG:-$(mktemp -d)}
go() { ./run revised_branches/run_branches.py "$1" > "$LOG/$1" 2>&1 || { echo "stage $1 failed, see $LOG/$1" >&2; return 1; }; }
WORKERS=3 go slices
WORKERS=3 go gain
(export WORKERS=2; go cycle; go euler) & A=$!
(export WORKERS=1; go exist; go limit; go tau; go surface; go ramp) & B=$!
(export WORKERS=1; go lam; go fate; go random) & C=$!
wait $A; wait $B; wait $C
./run revised_branches/summarize.py
