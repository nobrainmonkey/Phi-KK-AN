#!/bin/bash
# From results/: ./run_systematics.sh [jobs] [--reuse]
# Default: run nominal for all three samples first, then the variations.
# --reuse requires finished cross sections with unchanged selections and inputs.
# Both modes rebuild the joint fit, assignments, result plots and note panels.
set -euo pipefail
cd "$(dirname "$0")"
jobs=6
if [[ ${1:-} =~ ^[1-9][0-9]*$ ]]; then jobs=$1; shift; fi
reuse=0
if [[ ${1:-} == --reuse ]]; then reuse=1; shift; fi
if (( $# )); then echo "Usage: ./run_systematics.sh [jobs] [--reuse]" >&2; exit 2; fi

samples=(coherent intermediate incoherent)
common="no_nprim2 no_bbc_veto vz35 vz100 vr3 nhits15 nhits25 mass_narrow mass_wide fitmax115 fitmax110 bkg_power bkg_linear pileup_window15 pileup_window25 signal_template yshape_data"
coherent="$common bbc_both_sides chi2kk10 chi2kk20 ptshape_phi"
incoherent="$common bbc_either_side chi2kk8 chi2kk15 chi2pipi10 chi2pipi20 bkg_sqrtlinear ptshape_low ptshape_high"
# The @method entries are read directly from the nominal cross-section file.
intermediate=$(awk '
    /^[[:space:]]*(#|$)/ {next}
    NF!=3 || seen[$1]++ || $1=="nominal" || $1 !~ /^(@yield|@correction|[a-zA-Z0-9_]+)$/ {exit 2}
    $1 !~ /^@/ {print $1}
' intermediate/variations.txt) || { echo "Invalid intermediate/variations.txt" >&2; exit 2; }
[[ -n $intermediate ]] || { echo "Empty intermediate variation list" >&2; exit 2; }

mkdir -p log_systematics
: > log_systematics/failed.txt
run_list() {
    if ! xargs -P "$jobs" -n 2 /bin/bash -c '
        sample=$1 v=$2
        log="log_systematics/${sample}_${v}.log"
        out="$sample/output/$v"
        if [[ $reuse == 0 ]]; then
            if ! "./$sample/run.sh" "$v" > "$log" 2>&1; then
                echo "$sample $v (see $log)" >>log_systematics/failed.txt
                exit 1
            fi
        fi
        if [[ ! -s $out/cross_section/cross_section.root || -e $out/.incomplete || -e $out/.running ||
             ( $v == nominal && ! -s $out/pileup_uncertainty/pileup_uncertainty.root ) ]]; then
            echo "$sample $v (missing or incomplete outputs)" >>log_systematics/failed.txt
            exit 1
        fi
    ' _; then
        echo "Incomplete batch. Check log_systematics/failed.txt." >&2
        cat log_systematics/failed.txt >&2
        return 1
    fi
}
export reuse
if (( reuse )); then echo "Checking saved outputs without rerunning the sample chains"; fi
echo "=== nominal"
printf '%s nominal\n' "${samples[@]}" | run_list
echo "=== variations"
{
    for v in $coherent; do echo "coherent $v"; done
    for v in $intermediate; do echo "intermediate $v"; done
    for v in $incoherent; do echo "incoherent $v"; done
} | run_list

# A successful ROOT process must also publish each requested file.
run_macro() {
    local dir=$1 macro=$2 log="log_systematics/$3.log" stamp="log_systematics/$3.start.log" product
    shift 3
    echo "=== $dir/$macro.C"
    : > "$stamp"
    if ! (cd "$dir" && root -l -b -q "$macro.C") > "$log" 2>&1; then
        tail -25 "$log" >&2
        return 1
    fi
    for product in "$@"; do
        if [[ ! -s $dir/$product || $dir/$product -ot $stamp ]]; then
            echo "Missing or stale $dir/$product after $macro.C (see $log)" >&2
            return 1
        fi
    done
}
run_macro combined joint_fit joint_fit output/joint_fit.{root,txt,pdf}
for sample in "${samples[@]}"; do
    run_macro "$sample" systematics "${sample}_systematics" output/systematics/{systematics.root,systematics.txt,pt_assignments.txt,pt_summary.tsv}
    grep 'sigma =' "log_systematics/${sample}_systematics.log"
done
# All three inherit one normalization. Compare the per-bin fractions at the
# precision of the summaries before publishing the combined spectra.
awk -F '\t' '
    FNR==1 {col=0; for(i=1;i<=NF;i++) if($i=="nprim_cut_up_pct") col=i; if(!col) exit 1; next}
    {if (!n++) scale=$col; if ($col-scale>0.00001 || scale-$col>0.00001) exit 1}
    END {if(n!=13) exit 1}' {coherent,intermediate,incoherent}/output/systematics/pt_summary.tsv ||
    { echo "Inconsistent N_prim scales. Check PtSystematics::nPrimScale against incoherent no_nprim2." >&2; exit 1; }
run_macro combined final_plots final_plots output/{final_results.txt,final_dpt.pdf,final_dy.pdf,final_dpt2_log.pdf,final_dpt2_linear.pdf,final_dpt2_log_theory.pdf,final_dpt2_linear_theory.pdf}
run_macro ../plots/systematics draw_systematics draw_systematics systematics_numbers.txt
run_macro ../plots/systematics draw_fit_variations draw_fit_variations fit_variations_numbers.txt
run_macro ../plots/intermediate draw_intermediate draw_intermediate intermediate_numbers.txt
echo "Results: combined/output/final_results.txt and <sample>/output/systematics/"
