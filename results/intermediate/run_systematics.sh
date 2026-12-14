#!/bin/bash
# From results/intermediate: ./run_systematics.sh [jobs] [--resume]
# Nominal first, then independent chains. Use --resume only with unchanged inputs.
set -euo pipefail
cd "$(dirname "$0")"
jobs=6
if [[ ${1:-} =~ ^[1-9][0-9]*$ ]]; then jobs=$1; shift; fi
resume=0
if [[ ${1:-} == --resume ]]; then resume=1; shift; fi
if (( $# )); then echo "Usage: ./run_systematics.sh [jobs] [--resume]" >&2; exit 2; fi
mkdir -p log_systematics
list=$(awk '
    /^[[:space:]]*(#|$)/ {next}
    NF!=3 || seen[$1]++ || $1=="nominal" || $1 !~ /^(@yield|@correction|[a-zA-Z0-9_]+)$/ {exit 2}
    $1 !~ /^@/ {print $1}
' variations.txt) || { echo "Invalid variations.txt" >&2; exit 2; }
[[ -n $list ]] || exit 2
: > log_systematics/failed.txt
run_chain() {
    local v=$1 log="log_systematics/$1.log"
    if (( resume )) && [[ -s output/$v/cross_section/cross_section.root && ! -e output/$v/.incomplete &&
          ( -s output/$v/pileup_uncertainty/pileup_uncertainty.root || $v == iter[234] || $v == ptshape_* ) ]]; then
        echo "Reusing $v"
        return
    fi
    echo "Running $v"
    if ! ./run.sh "$v" >"$log" 2>&1; then
        echo "$v" >> log_systematics/failed.txt
        echo "FAILED $v (see $log)" >&2
        return 1
    fi
}
run_chain nominal
export -f run_chain
export resume
if ! printf '%s\n' "$list" | xargs -P "$jobs" -n 1 /bin/bash -c 'run_chain "$1"' _ ; then
    echo "Incomplete batch. Check log_systematics/failed.txt and rerun with --resume." >&2
    exit 1
fi
root -l -b -q systematics.C >log_systematics/systematics.log 2>&1 || {
    tail -20 log_systematics/systematics.log >&2
    exit 1
}
cat output/systematics/systematics.txt
