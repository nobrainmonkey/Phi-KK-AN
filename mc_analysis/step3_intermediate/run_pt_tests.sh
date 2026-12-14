#!/bin/bash
# Reads step 4/5 data, the 11-point text reference, MC minitree and PID friend.
# Default reuses the existing full-sample MC histograms and responses.
# --rebuild also regenerates those upstream inputs using their original macros.
# --best-b runs just the additional variation using existing two-bin scans.
set -euo pipefail
cd "$(dirname "$0")"
if (( $# > 1 )) || [[ ${1:-} != "" && $1 != --rebuild && $1 != --best-b ]]; then
  echo "Usage: $0 [--rebuild|--best-b]" >&2
  exit 2
fi
require_input() {
  if [[ ! -s $1 ]]; then
    echo "Missing $1. ${2:-See README.md for the input chain.}" >&2
    exit 1
  fi
}
require_input ../../results/combined/reference_11pt/prior_parameters.txt
require_input ../efficiencies/minitree/minitree.root
require_input ../../data_analysis/PID/incoherent/pid_friend.root
for split in nominal equal_pt2; do
  input="../../results/intermediate/output/$split"
  require_input "$input/data_skim/skim.root"
  require_input "$input/yield_2d/yield_2d.root"
  if [[ -e "$input/.incomplete" || -d "$input/.running" ]]; then
    echo "Incomplete data chain: $input" >&2
    exit 1
  fi
  if [[ ${1:-} != --rebuild ]]; then
    subdir=""
    if [[ $split == equal_pt2 ]]; then subdir=equal_pt2/; fi
    for file in "${subdir}read_minitree.root" "${subdir}read_minitree_combined.root" "folding/${subdir}folding.root"; do
      require_input "$file" "Run $0 --rebuild."
    done
    if [[ ${1:-} == --best-b ]]; then
      require_input "${subdir}b_pt_weight_scan_analysis_bins.root" "Run $0 to generate the scans."
    fi
  fi
done
run_best_b() {
  # Rebuild with the saved minimum of each split, even when the reference MC is cached.
  for split in nominal equal_pt2; do
    root -l -b -q "read_minitree.C(\"best_b\",\"$split\")"
    (cd folding && root -l -b -q "folding.C(\"$split\",true)")
  done
  root -l -b -q 'compare_pt.C(true)'
  (
    cd folding
    root -l -b -q 'folding_samples.C(true)'
    root -l -b -q 'folding_checks.C(true)'
  )
  for split in nominal equal_pt2; do
    root -l -b -q "bin_by_bin.C(\"$split\",\"best_b\")"
    (cd unfolding && root -l -b -q "unfolding.C(\"$split\",true)")
  done
  root -l -b -q 'bin_by_bin_2d.C(true)'
  (
    cd unfolding
    root -l -b -q 'unfolding_pt.C(true)'
    root -l -b -q 'unfolding_closure.C(true)'
    root -l -b -q 'unfolding_toys.C(10000,Intermediate::iterations,42,true)'
    root -l -b -q compare_best_b.C
  )
}
case "${1:-}" in
  --best-b) run_best_b; exit 0 ;;
  --rebuild)
    for split in nominal equal_pt2; do
      for model in combined flat; do
        root -l -b -q "read_minitree.C(\"$model\",\"$split\")"
      done
      (cd folding && root -l -b -q "folding.C(\"$split\")")
    done ;;
  "") ;;
esac
root -l -b -q input_pt.C
root -l -b -q compare_pt.C
(
  cd folding
  root -l -b -q folding_samples.C
  root -l -b -q folding_checks.C
)
for split in nominal equal_pt2; do
  root -l -b -q "b_pt_weight_scan.C(0,\"$split\")"
  for model in combined flat; do
    root -l -b -q "bin_by_bin.C(\"$split\",\"$model\")"
  done
  (cd unfolding && root -l -b -q "unfolding.C(\"$split\")")
done
root -l -b -q bin_by_bin_2d.C
(
  cd unfolding
  root -l -b -q unfolding_pt.C
  root -l -b -q compare_results.C
  root -l -b -q unfolding_closure.C
  root -l -b -q unfolding_toys.C
)
run_best_b
