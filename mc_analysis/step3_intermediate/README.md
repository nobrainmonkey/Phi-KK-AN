# Intermediate pair pT tests

Run the ROOT checks from this directory. They regenerate local plots, tables and ROOT files from the following inputs.

- `../efficiencies/minitree/minitree.root`, produced by `make_minitree.C` in that directory after `mc_analysis/weights/write_friend.C`.
- `../../data_analysis/PID/incoherent/pid_friend.root`, produced by running `PIDPoss.C` followed by `PIDMCTree.C` in that directory on the same minitree.
- Step 4 and 5 data products under `../../results/intermediate/output/{nominal,equal_pt2}/`. Run `./run.sh nominal` and `./run.sh equal_pt2` from `results/intermediate/` to generate the two selections.
- The [frozen 11-point fit parameters](../../results/combined/reference_11pt/prior_parameters.txt), stored in the repository.

Use `./run_pt_tests.sh --rebuild` on a fresh checkout or whenever an input changes. With unchanged inputs, `./run_pt_tests.sh` reuses `read_minitree{,_combined}.root` and `folding/folding.root` for each split. The tests leave the production chains untouched.

## Nominal result

Both splits use BBC veto **mode 2**. Reject a pair only if East and West both fire. The MC selection in `Intermediate.h` is shared by the efficiency and folding loops. The corresponding data inputs are `results/intermediate/output/nominal` and `results/intermediate/output/equal_pt2`. The mode 1 control lives in `results/intermediate/output/bbc_either_side`. Rebuild all cached responses after changing the veto.

The input is step 5's pileup-weighted sideband yield. Use **one D’Agostini iteration** with the original combined response and matching generated prior. The default bins in pair pT are **(0.10, 0.20] and (0.20, 0.30] GeV/c**, integrated over |y| < 0.5. The result is `corrected_pt` in `unfolding/unfolding.root`. Only MC efficiency and migration corrections are applied. The conversion to pT squared belongs at the final cross-section stage.

The `equal_pt2/` subdirectory at each stage retains the split at sqrt(0.05) GeV/c as a comparison. The data and MC edges are defined in `../../results/intermediate/cuts.h` and `Intermediate.h`, respectively. The `folding*_y` plots check acceptance for a single reconstructed rapidity interval. All unfolding tests use pair pT.

These checks use the shared minitree and the PID friend. The analysis note uses the production minitree, PID weights and event normalization in `results/intermediate/`, where `systematics.C` evaluates the assignments. Use that chain for the final cross sections.

## Three MC spectra

- **Combined** uses the exponential solution from the four coherent and seven incoherent points. `CombinedPt.h` reads the six named coefficients from the frozen text file. It evaluates the sum of the interference-suppressed Woods–Saxon and exponential terms with the 2 pT Jacobian and one normalization over 0–1 GeV/c. Fitting the two intermediate points in the 13-point measurement cannot change the prior.
- **Flat** retains the generated distribution uniform in pair pT over 0–1 GeV/c.
- **Scan minimum** (`best_b`) changes only the incoherent slope of the combined spectrum, reading the full-precision minimum from each split's `b_pt_weight_scan_analysis_bins.root`. The MC response, initial truth spectrum, acceptance fraction and efficiencies all use this weight. All three cases keep the event weight and the reconstructed PID probability.

`input_pt.C` shows the original combined shape. `b_pt_weight_scan.C` compares normalized reconstructed spectra with data at fixed background ratio. Only the scan variant uses the fitted slope. With two bins, normalization and slope exhaust the degrees of freedom. Matching the bin ratio makes the scan-weighted prior reproduce the observed shape. Consequently the two correction methods can agree by construction. The quoted errors and toys hold the fitted slope fixed.

Run `./run_pt_tests.sh --best-b` to repeat only this variation after the reference runs and both scans. The normal runner includes it after the combined and flat tests. See `unfolding/compare_best_b.{root,pdf,png}` for all three results. Files with the `_best_b` suffix compare the scan minimum with the original combined model. The toy directory `toys/best_b_response/` uses the scan minimum for the response and tests combined and scan-weighted pseudodata.

## Reading the tests

| Files | What is compared |
|---|---|
| `compare_pt`, `bin_by_bin`, `bin_by_bin_2d` | Selected pairs binned by truth or reconstructed pT over generated pairs. The 2-D cell correction projected onto pT must agree with the 1-D result for one rapidity bin. |
| `folding/folding*_closure` | Full MC folded back onto itself. This tests normalization. |
| `folding/folding_samples*` | Even source entries (A) build the response. Odd entries (B) supply independent truth and reconstructed test samples. Check folded B against direct B with matched and different shapes. |
| `unfolding/unfolding_pt*`, `unfolding/unfolding_diagnostics` | One-iteration yields, correlation, refolding and statistical error scan. The two outer truth bins are updated with the inner bins. Two measured bins cannot constrain all four truth bins independently. |
| `unfolding/unfolding_slope_compare_pt`, `unfolding/unfolding_prior_compare_pt` | The first compares methods using each matched MC response and prior. The second changes only the starting prior at fixed response. |
| `unfolding/unfolding_closure` | Unfold B with A and compare to B truth. The text and ROOT files also record matched changes on data, prior-only swaps and the effect of omitting the truth-acceptance correction. |
| `unfolding/toys/unfolding_toys*` | Coherent-channel Poisson toy procedure with 10,000 draws per case. Default A uses the combined response. `toys/flat_response/` uses flat A. Each tests both B spectra with the same random draws across responses. |

## Limits

The response includes migration across 0.10 and 0.30 through the two outer pT bins. The additional reconstructed acceptance factor accounts for generated vertex and rapidity outside the truth cuts. Split-sample closure uses accepted pairs. Toys start with all selected B pairs and use A's acceptance factor.

The data unfolding propagates step 5's shared background-ratio uncertainty through the data Jacobian at fixed MC response. The response MC covariance remains available in `folding/folding.root` as `hResponseNormCov` and `hMigrationCov`. The toys hold the step 5 background ratio fixed. Negative inputs count as uncovered and are excluded from bias and spread. Check coverage, the negative count and the saved toy tree alongside the pull width.
