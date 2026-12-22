#!/bin/bash
# job.sh <hot|smooth> <n>: block n of 1000 gold nuclei.   job.sh proton 0: the proton tables Sartre needs for its corrections
set -euo pipefail
cd "$(dirname "$0")"; here=$PWD; d=build/$1/$2; [ ! -e $d/done ] || exit 0; mkdir -p $d; cd $d
export CUBACORES=0 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
if [ $1 = proton ]; then
    nice ../../ex/tableGeneratorUPCMain "$here/proton.card" 0 1182 > log 2>&1
else
    sed -e "s/^hasSubstructure = .*/hasSubstructure = $([ $1 = hot ] && echo true || echo false)/" -e "s/^seed = .*/seed = $((180532 + 104729 * $2))/" "$here/au.card" > card
    nice ../../block card > log 2>&1
fi
touch done
