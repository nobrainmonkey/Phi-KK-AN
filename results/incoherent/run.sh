#!/bin/bash
# Runs the whole INCOHERENT chain, data -> cross section, for one cut variation.
#
#     ./run.sh              nominal cuts
#     ./run.sh nhits25      a variation defined in cuts.h (function setCuts)
#
# Everything goes to output/<variation>/, one folder per step, with a log per step in
# output/<variation>/log/. The final result is output/<variation>/cross_section/.
#
# The reader library (lib/) and the MC minitree (output/mc_minitree/) do not depend on the
# cuts: they are made once (the minitree takes about 10 minutes) and reused by every variation.
# Delete them to force a rebuild.

cd "$(dirname "$0")" || exit 1
VARIATION=${1:-nominal}
LOG=output/$VARIATION/log
mkdir -p "$LOG"

# run_step <macro name> <file the step must produce>
run_step() {
    local macro=$1
    local product=$2
    echo "=== $macro ($VARIATION)"
    rm -f "$product"
    root -l -b -q "$macro.C(\"$VARIATION\")" >"$LOG/$macro.log" 2>&1
    if [ ! -s "$product" ]; then
        echo "FAILED: $macro did not write $product. Last lines of $LOG/$macro.log:"
        tail -20 "$LOG/$macro.log"
        exit 1
    fi
}

OUT=output/$VARIATION

# ------------------------------------------------------------------------------------------
# Once for all variations: reader library and MC minitree
# ------------------------------------------------------------------------------------------
if [ ! -s lib/libUPCDst.so ]; then
    echo "=== build_upcdst.sh"
    ./build_upcdst.sh >"$LOG/build_upcdst.log" 2>&1 || { echo "FAILED: build_upcdst.sh"; tail -20 "$LOG/build_upcdst.log"; exit 1; }
fi
if [ ! -s output/mc_minitree/minitree.root ]; then
    echo "=== step01_mc_minitree (about 10 minutes, once)"
    root -l -b -q step01_mc_minitree.C >"$LOG/step01_mc_minitree.log" 2>&1
    [ -s output/mc_minitree/minitree.root ] || { echo "FAILED: step01_mc_minitree"; tail -20 "$LOG/step01_mc_minitree.log"; exit 1; }
fi

# ------------------------------------------------------------------------------------------
# The chain for this variation
# ------------------------------------------------------------------------------------------
# calibrations and weights for the data
run_step step02_nsigma_kaon_shift "$OUT/nsigma_kaon_shift/nsigma_kaon_shift.root"
run_step step03_pileup_weight     "$OUT/pileup_weight/pileup_weight.root"
# data: skim and yields
run_step step04_data_skim         "$OUT/data_skim/skim.root"
run_step step05_yield_2d          "$OUT/yield_2d/yield_2d.root"
run_step step06_yield_1d          "$OUT/yield_1d/yield_1d.root"
# event-level efficiencies and luminosity
run_step step07_vz_efficiency     "$OUT/vz_efficiency/vz_efficiency.root"
run_step step08_bbc_efficiency    "$OUT/bbc_efficiency/bbc_efficiency.root"
# Step 09 uses both event-weight maps from step 11.
run_step step11_mc_event_weights  "$OUT/mc_event_weights/mc_event_weights.root"
run_step step09_nprim_factor      "$OUT/nprim_factor/nprim_factor.root"
run_step step10_luminosity        "$OUT/luminosity/luminosity.root"
# PID efficiency from data (TOF kaons), as a weight on every reconstructed MC pair
run_step step12_pid_map           "$OUT/pid_map/pid_map.root"
run_step step13_pid_mc_weight     "$OUT/pid_mc_weight/pid_friend.root"
# MC: pT shape (rho for reference, then the slope fitted to the phi data), efficiency
# step 14: slope of the incoherent rho. REFERENCE ONLY, not used by any later result (the rho slope is not valid for incoherent phi)
run_step step14_pt_shape_rho      "$OUT/pt_shape_rho/pt_shape_rho.root"
run_step step15_pt_shape          "$OUT/pt_shape/pt_shape.root"
run_step step16_mc_efficiency     "$OUT/mc_efficiency/mc_efficiency.root"
# unfolding, the alternative to the bin-by-bin correction
run_step step17_response          "$OUT/response/response.root"
run_step step18_unfolding         "$OUT/unfolding/unfolding.root"
# result
run_step step19_cross_section     "$OUT/cross_section/cross_section.root"
# uncertainty of the pileup weight: an input to the systematics, it does not change the result
run_step step20_pileup_uncertainty "$OUT/pileup_uncertainty/pileup_uncertainty.root"

echo ""
echo "done: $OUT/cross_section/"
cat "$OUT/cross_section/cross_section.txt"
