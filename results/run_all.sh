#!/bin/bash
# Run one common selection through the cross-section and pileup steps.
# ./run_all.sh [nominal|nhits25|...]     one selection in each applicable region
# For a region-specific setting run <sample>/run.sh <variation> instead.
set -euo pipefail
cd "$(dirname "$0")"
variation=${1:-nominal}
if (( $# > 1 )) || [[ ! $variation =~ ^[a-zA-Z0-9_]+$ ]]; then
    echo "Usage: ./run_all.sh [variation]" >&2
    exit 2
fi
samples=(coherent intermediate incoherent)
# The inclusive two-bin measurement has no rapidity projection.
if [[ $variation == yshape_data ]]; then samples=(coherent incoherent); fi
for sample in "${samples[@]}"; do
    if ! grep -Eq "variation[[:space:]]*==[[:space:]]*\"$variation\"" "$sample/cuts.h"; then
        echo "$variation is not defined in $sample/cuts.h. Use the individual sample's run.sh." >&2
        exit 2
    fi
done
for sample in "${samples[@]}"; do
    "./$sample/run.sh" "$variation"
    echo "Wrote $sample/output/$variation/cross_section/"
done
