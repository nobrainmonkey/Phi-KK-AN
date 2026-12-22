#!/bin/bash
# Refresh the compact STARlight input used by Figure 4, without keeping the event file.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
bin=${STARLIGHT:-"$here/../../../theory/build/SL/opt/starlight"}
if [[ ! -x "$bin" ]]; then
    echo "Set STARLIGHT to the absolute path of the STARlight executable." >&2
    exit 1
fi
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp starlight_impulse.in "$work/slight.in"
cd "$work"
"$bin" > run.log 2>&1 || { tail -30 run.log >&2; exit 1; }
# Use the production cross section before the decay branching fraction.
mb=$(awk '$1=="Total" && $2=="cross" && $3=="section:" && $5=="mb." {print $4}' run.log)
n=$(awk '$1=="N_EVENTS" {print $3}' slight.in)
[[ -n "$mb" && -n "$n" ]]
root -n -l -b -q "$here/count_impulse.C($mb,$n)"
mv starlight_impulse.txt "$here/"
