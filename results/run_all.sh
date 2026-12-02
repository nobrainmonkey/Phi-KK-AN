#!/bin/bash
# Runs the coherent and the incoherent chain, data -> cross section, for one cut variation.
#
#     ./run_all.sh              nominal cuts
#     ./run_all.sh nhits25      a variation; it must be defined in BOTH coherent/cuts.h and incoherent/cuts.h
#
# The two folders are independent: each has its own cuts.h, its own macros and its own output/.
# To run one of them only:   coherent/run.sh [variation]   or   incoherent/run.sh [variation]

cd "$(dirname "$0")" || exit 1
VARIATION=${1:-nominal}

coherent/run.sh "$VARIATION" || exit 1
incoherent/run.sh "$VARIATION" || exit 1

echo ""
echo "results:"
echo "  coherent/output/$VARIATION/cross_section/"
echo "  incoherent/output/$VARIATION/cross_section/"
