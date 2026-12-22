#!/bin/bash
# Intermediate steps 01-20. Run ./run.sh for nominal or ./run.sh equal_pt2.
# Both use mode 2. Run ./run.sh bbc_either_side for the mode 1 comparison.
# Each step uses a fresh ROOT process, as in the other two samples.
set -eu
cd "$(dirname "$0")"
variation=${1:-nominal}
if [[ ! "$variation" =~ ^[a-zA-Z0-9_]+$ ]]; then
    echo "Invalid variation name: $variation" >&2
    exit 1
fi
out=output/$variation
mkdir -p "$out/log"
# Prevent a second worker from writing the same variation while this one runs.
lock="$out/.running"
if ! mkdir "$lock" 2>/dev/null; then
    echo "Another run owns $lock. Check its PID before retrying." >&2
    exit 1
fi
trap 'rm -f "$lock/pid"; rmdir "$lock"' EXIT
echo "$$" > "$lock/pid"
touch "$out/.incomplete"

run_step() {
    local macro=$1 product=$2 log="$out/log/$1.log"
    echo "=== $macro ($variation)"
    if ! root -l -b -q "$macro.C(\"$variation\")" >"$log" 2>&1 || [[ ! -s "$out/$product" || "$out/$product" -ot "$out/.incomplete" ]]; then
        echo "Failed: $macro. See $log" >&2
        tail -20 "$log" >&2
        exit 1
    fi
}

# These checks use identical data and MC selections. Reuse the nominal inputs
# in separate files so rerunning a check can never change the nominal result.
case "$variation" in
    ptshape_flat|ptshape_best_b|ptshape_dipole|iter2|iter3|iter4)
        inputs="yield_2d yield_1d vz_efficiency bbc_efficiency nprim_factor luminosity"
        if [[ $variation == ptshape_dipole ]]; then
            # The reference exponential b scan still uses exactly the nominal data.
            inputs="$inputs mc_event_weights pid_mc_weight pt_shape"
        else
            inputs="$inputs mc_efficiency response"
        fi
        for dir in $inputs; do
            mkdir -p "$out/$dir"
            cp output/nominal/"$dir"/*.root "$out/$dir/"
        done
        if [[ $variation == ptshape_dipole ]]; then
            run_step step14_pt_shape_combined pt_shape_combined/pt_shape_combined.root
            run_step step16_mc_efficiency mc_efficiency/mc_efficiency.root
            run_step step17_response response/response.root
        fi
        if [[ $variation == iter* || $variation == ptshape_dipole ]]; then
            run_step step18_unfolding unfolding/unfolding.root
        else
            mkdir -p "$out/unfolding"
            cp output/nominal/unfolding/unfolding.root "$out/unfolding/"
        fi
        run_step step19_cross_section cross_section/cross_section.root
        rm "$out/.incomplete"
        exit 0
        ;;
esac

# As in the other channels, step 01 has no variation argument or analysis cuts.
# Build the local reader and minitree once, then reuse them across variations.
if [[ ! -s lib/libUPCDst.so ]]; then
    echo "=== build_upcdst.sh"
    ./build_upcdst.sh >"$out/log/build_upcdst.log" 2>&1 || {
        tail -20 "$out/log/build_upcdst.log" >&2
        exit 1
    }
fi
if [[ ! -s output/mc_minitree/minitree.root ]]; then
    echo "=== step01_mc_minitree (once for all variations)"
    log="$out/log/step01_mc_minitree.log"
    if ! root -l -b -q step01_mc_minitree.C >"$log" 2>&1 || [[ ! -s output/mc_minitree/minitree.root ]]; then
        echo "Failed: step01_mc_minitree. See $log" >&2
        tail -20 "$log" >&2
        exit 1
    fi
fi

run_step step02_nsigma_kaon_shift nsigma_kaon_shift/nsigma_kaon_shift.root
run_step step03_pileup_weight     pileup_weight/pileup_weight.root
run_step step04_data_skim         data_skim/skim.root
run_step step05_yield_2d          yield_2d/yield_2d.root
run_step step06_yield_1d          yield_1d/yield_1d.root
run_step step07_vz_efficiency     vz_efficiency/vz_efficiency.root
run_step step08_bbc_efficiency    bbc_efficiency/bbc_efficiency.root
# Step 09 uses both event-weight maps from step 11.
run_step step11_mc_event_weights  mc_event_weights/mc_event_weights.root
run_step step09_nprim_factor      nprim_factor/nprim_factor.root
run_step step10_luminosity        luminosity/luminosity.root
run_step step12_pid_map           pid_map/pid_map.root
run_step step13_pid_mc_weight     pid_mc_weight/pid_friend.root
run_step step14_pt_shape_combined pt_shape_combined/pt_shape_combined.root
run_step step15_pt_shape          pt_shape/pt_shape.root
run_step step16_mc_efficiency     mc_efficiency/mc_efficiency.root
run_step step17_response          response/response.root
run_step step18_unfolding         unfolding/unfolding.root
run_step step19_cross_section      cross_section/cross_section.root

# The pileup uncertainty uses only steps 03, 04, 05 and 07.
run_step step20_pileup_uncertainty pileup_uncertainty/pileup_uncertainty.root

rm "$out/.incomplete"
echo "Done: steps 01-20 in $out/ and output/mc_minitree/"
