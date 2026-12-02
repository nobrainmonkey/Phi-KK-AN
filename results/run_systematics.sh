#!/bin/bash
# Runs everything the systematic uncertainties need, for both chains:
#   1. the nominal chain of both samples (some variations read its outputs)
#   2. every variation, several chains at a time
#   3. the combined fit (R, b, bands, overlap of the two samples), the systematics of both samples, the final plots
#
#     ./run_systematics.sh        6 chains at a time (each takes about 3 to 5 minutes)
#     ./run_systematics.sh 2      2 at a time
#
# A variation is a name of setCuts in cuts.h; each one redoes the whole chain into
# <sample>/output/<variation>/. What every variation is for, and how its shift becomes an
# uncertainty: SYSTEMATICS.md.

cd "$(dirname "$0")" || exit 1
JOBS=${1:-6}

COMMON="no_nprim2 no_bbc_veto vz35 vz100 vr3 nhits15 nhits25 mass_narrow mass_wide fitmax115 fitmax110 bkg_power bkg_linear pileup_window15 pileup_window25 signal_template yshape_data"
COHERENT="$COMMON bbc_both_sides chi2kk10 chi2kk20 ptshape_phi"
INCOHERENT="$COMMON bbc_either_side chi2kk8 chi2kk15 chi2pipi10 chi2pipi20 bkg_sqrtlinear ptshape_low ptshape_high"

mkdir -p log_systematics
rm -f log_systematics/failed.txt
run_list() {
    xargs -P "$JOBS" -L 1 sh -c './$0/run.sh $1 > log_systematics/$0_$1.log 2>&1 || echo "$0 $1" >> log_systematics/failed.txt'
    if [ -s log_systematics/failed.txt ]; then
        echo "these chains FAILED (see log_systematics/):"
        cat log_systematics/failed.txt
        exit 1
    fi
}

echo "=== nominal"
printf '%s\n' "coherent nominal" "incoherent nominal" | run_list
echo "=== variations"
{
    for v in $COHERENT; do echo "coherent $v"; done
    for v in $INCOHERENT; do echo "incoherent $v"; done
} | run_list

echo "=== combined fit, systematics, final plots"
(cd combined && root -l -b -q joint_fit.C > ../log_systematics/joint_fit.log 2>&1) || exit 1
for sample in incoherent coherent; do
    (cd $sample && root -l -b -q systematics.C > ../log_systematics/${sample}_systematics.log 2>&1) || exit 1
    grep 'sigma =' log_systematics/${sample}_systematics.log
done
(cd combined && root -l -b -q final_plots.C > ../log_systematics/final_plots.log 2>&1) || exit 1
echo "tables:  coherent/output/systematics/systematics.txt, incoherent/output/systematics/systematics.txt"
echo "plots:   combined/output/final_*.pdf, <sample>/output/systematics/"
