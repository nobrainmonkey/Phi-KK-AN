#!/bin/bash
# Rebuild Fig. 2 from unmodified Starlib, with the beam and decay settings of the IA card.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
lib=${STARLIGHT_BUILD:-"$here/../../../theory/build/SL/opt"}
src=${STARLIGHT_SOURCE:-"$HOME/dockerDev/work/starlight"}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
c++ -O3 -I"$src/include" -I"$lib" $(root-config --cflags) starlight_spectrum.cpp "$lib/libStarlib.a" $(root-config --libs) -o "$work/generate"
run() (
    mkdir "$work/$1"; cd "$work/$1"
    sed -e "s/^PROD_MODE = .*/PROD_MODE = $2/" -e "s/^BREAKUP_MODE = .*/BREAKUP_MODE = $3/" \
        -e "s/^INTERFERENCE = .*/INTERFERENCE = $4/" -e "s/^RND_SEED = .*/RND_SEED = $5/" \
        -e 's/^SELECT_IMPULSE_VM = .*/SELECT_IMPULSE_VM = 0/' -e 's/^N_EVENTS = .*/N_EVENTS = 10000000/' \
        -e 's/^INT_PT_MAX = .*/INT_PT_MAX = 0.96/' -e 's/^INT_PT_N_BINS = .*/INT_PT_N_BINS = 480/' \
        "$here/starlight_impulse.in" > slight.in
    echo "PhiBrKK = 1." >> slight.in
    "$work/generate" > log 2>&1 || { tail -30 log >&2; exit 1; }
    tail -1 log
)
run coherent 2 2 1 5574533
run mutual 4 2 0 5574534
run single 4 7 0 5574535
cd "$work"
echo '# pT^2 low high, coherent XnXn, incoherent XnXn, incoherent 1/2 (0nXn + Xn0n) [mb/(GeV/c)^2]' > starlight.txt
paste coherent/spectrum.txt mutual/spectrum.txt single/spectrum.txt |
    awk '{if(NF!=9 || $1!=$4 || $1!=$7 || $2!=$5 || $2!=$8) exit 1; printf "%s %s %s %s %.10g\n",$1,$2,$3,$6,$9/2}' >> starlight.txt
mv starlight.txt "$here/"
