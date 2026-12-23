# Results for φ → K⁺K⁻

Three independent ROOT chains measure the pair pT spectrum at |y| < 0.5. Each
corrects the data in pT, then divides the corrected cross section in a bin by
ΔpT or Δ(pT²). The 13 bins cover the full interval up to 0.9 GeV/c.

| folder | pair pT [GeV/c] | pT bins | y bins | nominal correction |
|---|---|---|---|---|
| `coherent/` | pT ≤ 0.10 | 4 | 3 | unfolding, 3 iterations |
| [intermediate/](intermediate/README.md) | 0.10 < pT ≤ 0.30 | 2 | — | unfolding, 1 iteration |
| `incoherent/` | 0.30 < pT < 0.90 | 7 | 5 | bin by bin |

The two inclusive intermediate bins measure the sum of coherent and incoherent
production. The lower one includes 0.20 GeV/c. The two outer regions also
provide dσ/dy. The chains read the files in each `inputs.h` and the local
`lumi_by_run.txt`. They share analysis helpers and require no products from
`data_analysis/`, `mc_analysis/` or `plots/`.

## How to run

```bash
./run_all.sh                    # all three chains, nominal cuts
./run_all.sh nhits25            # all three chains, one variation
intermediate/run.sh             # one chain
incoherent/run.sh chi2pipi20    # one chain, one variation
```

Use the ROOT command for a single step from its sample directory.

```bash
root -l -b -q 'step05_yield_2d.C("nominal")'
```

- Everything goes to `<folder>/output/<variation>/<step>/`, with one log per step in
  `output/<variation>/log/`.
- The reader library (`lib/`) and the MC minitree (`output/mc_minitree/`) have no analysis cut.
  They are made once, about 10 minutes per folder, and reused by every variation.
- After that a full pass of one folder takes a few minutes.

## Where the cuts are

`cuts.h` in each folder defines the cut values, analysis bins and method choices.
The selection steps call `setCuts(variation)`.

Define a variation in `setCuts`, then run `./run.sh <name>`. Register it in
`run_systematics.sh` for the outer samples or `intermediate/variations.txt`
for the middle one. Select sample-specific settings with the individual
drivers. The common `yshape_data` run covers the two outer samples.

| group | names |
|---|---|
| event selection | `no_nprim2`, `no_bbc_veto`, `bbc_either_side`, `bbc_both_sides` |
| pileup weight | `pileup_window15`, `pileup_window25` |
| vertex and track | `vz35`, `vz100`, `vr3`, `nhits15`, `nhits25` |
| PID, coherent | `chi2kk10`, `chi2kk20` |
| PID, intermediate and incoherent | `chi2kk8`, `chi2kk15`, `chi2pipi10`, `chi2pipi20` |
| mass and background | `mass_narrow`, `mass_wide`, `fitmax115`, `fitmax110`, `bkg_sqrtlinear`, `bkg_power`, `bkg_linear` |
| methods, outer samples | `yield_binfit`, `unfolding`, `yield_binfit_unfolding` |
| signal shape | `signal_template` |
| generated shapes of the MC | `ptshape_phi` (coherent), `ptshape_low`, `ptshape_high` (incoherent), `yshape_data` (outer samples) |
| intermediate prior and stability tests | `ptshape_dipole`, `ptshape_flat`, `ptshape_best_b`, `iter2`–`iter4`, `massbins20`, `massbins30` |

## The steps

Steps 1–11 have the same purpose in all three chains. The intermediate yields use one rapidity interval.

| step | what it does | main output |
|---|---|---|
| `build_upcdst.sh` | reader library for the MC files | `lib/libUPCDst.so` |
| 01 `mc_minitree` | MC: one entry per generated φ, no cuts, zero-bias run from the scalers | `output/mc_minitree/minitree.root` |
| 02 `nsigma_kaon_shift` | nσ_K shift against momentum, from TOF kaons | `hMeanNSigmaKaon` |
| 03 `pileup_weight` | in-time fraction of same-half pairs against \|vz + 5\|, from ρ | `w_same_half` |
| 04 `data_skim` | φ candidates after all cuts, each with its pileup weight | `skim.root` (trees `uls`, `ls`) |
| 05 `yield_2d` | yields in (y, pT) cells with the sideband ratio R, and their projections; bootstrap uncertainty of R | `proj_pt_sub`, `proj_y_sub`, `R_sigma` |
| 06 `yield_1d` | yields from a mass fit in every 1-D bin | `yield_pt_fit`, `yield_y_fit` |
| 07 `vz_efficiency` | in-time luminous region and ε_Vz, from TOF-matched di-pions | `eps_vz`, `lum_*` |
| 08 `bbc_efficiency` | efficiency of the BBC veto chosen in `cuts.h`, from ρ in the pair pT region of the sample | `eps_bbc` |
| 11 `mc_event_weights` | MC event weights in (run, ZDC rate) and in true vz | `w_run_zdc`, `w_vz` |
| 09 `nprim_factor` | data/MC factor of the N_prim = 2 cut | `f_nprim` |
| 10 `luminosity` | integrated luminosity of the good runs | `lumi_nominal` |

Step 11 runs before step 09 and needs only steps 01, 04 and 07. In step 09 the
embedded pairs on a two-track vertex receive the same event weights as in
the MC efficiency and response. Both the passing and failing sums use
`w_run_zdc(run, zdc_rate) * w_vz(mc_vz)`. Unmatched runs have zero weight.
The statistical error on the embedding loss uses the two sums of squared
weights at fixed maps. The coherent dipion data counts retain unit weights
and like-sign subtraction. This factor uses no PID or momentum weights.

### Coherent steps 12–19

| step | what it does | main output |
|---|---|---|
| 12 `pt_shape_rho` | pT shape of the coherent peak from ρ: b, c, s. This is the generated shape of the MC | `rho_b`, `rho_c`, `rho_s` |
| 13 `pt_shape_check` | diagnostic: slope scan of the MC against the φ data, with the ρ shape marked | `best_b` |
| 14 `mc_efficiency` | bin-by-bin efficiency rc/mc in pT and y | `eff_pt`, `eff_y` |
| 15 `pid_efficiency` | PID efficiency counted in the φ sample (gap above the χ²_KK cut) | `eps_pid` |
| 16 `response` | response matrices for the unfolding | `response.root` |
| 17 `unfolding` | iterative unfolding of both yields | `corrected_pt_*`, `corrected_y_*` |
| 18 `cross_section` | dσ/dy, dσ/dpT, dσ/dpT² | `cross_section.root` |
| 19 `pileup_uncertainty` | uncertainty of the pileup weight on the yields (systematics input) | `rel_map_stat_*`, `rel_method_*` |

### Incoherent steps 12–20

| step | what it does | main output |
|---|---|---|
| 12 `pid_map` | probability that a kaon pair at (p1, p2) passes the PID cuts, from TOF kaons | `pid_map.root` |
| 13 `pid_mc_weight` | that probability for every reconstructed MC pair | `pid_friend.root` (`pid_p`) |
| 14 `pt_shape_rho` | ρ slope in the incoherent range, for reference only | `rho_b` |
| 15 `pt_shape` | slope b of pT·exp(−b pT²) fitted to the φ data. This is the generated shape of the MC | `best_b` |
| 16 `mc_efficiency` | bin-by-bin efficiency rc/mc, PID weight included | `eff_pt`, `eff_y`, `eff_pid_*` |
| 17 `response` | response matrices for the unfolding | `response.root` |
| 18 `unfolding` | iterative unfolding of both yields | `corrected_pt_*`, `corrected_y_*` |
| 19 `cross_section` | dσ/dy, dσ/dpT, dσ/dpT² | `cross_section.root` |
| 20 `pileup_uncertainty` | uncertainty of the pileup weight on the yields (systematics input) | `rel_map_stat_*`, `rel_method_*` |

### Intermediate steps 12–20

Steps 12–13 and 16–20 follow the incoherent sequence with the full rapidity
interval integrated. The pair PID probability weights the reconstructed MC.
Step 14 uses the [fixed 11-point fit](combined/reference_11pt/README.md)
to weight the flat generated pT distribution by 2pT dσ/d(pT²), normalized
to unit area. Its coherent term includes low-pT interference. The nominal
incoherent term is exponential with b = 3.3952 (GeV/c)⁻². The dipole is
the assigned alternative. Each shape supplies both the response and the
starting prior. The step 15 scan of b is a check. Step 18 applies one
D’Agostini iteration and step 19 saves both differential spectra and their
statistical covariance matrices. Step 20 evaluates the pileup uncertainty.

## Systematic uncertainties and final plots

```bash
./run_systematics.sh            # all three nominal runs, then variations and final outputs
./run_systematics.sh --reuse    # rebuild from existing nominal and varied cross sections
```

The driver accepts a job count before `--reuse` (default six). Use `--reuse`
only for completed chains with unchanged inputs and selections. Both modes
run the 13-point joint fit, the three systematic budgets, the final plots
and the ROOT panels in `../plots/systematics/` and `../plots/intermediate/`.
Check `log_systematics/` for failures.

| | σ(\|y\| < 0.5) | statistical | systematic |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c (unfolded, 3 iterations) | 1.0084 mb | ± 0.1680 | +0.0799 −0.0787 |
| intermediate, 0.1 < pT ≤ 0.3 GeV/c (unfolded, 1 iteration) | 0.1480 mb | ± 0.0475 | ± 0.0177 |
| incoherent, 0.3 < pT < 0.9 GeV/c (bin by bin) | 0.2637 mb | ± 0.0182 | ± 0.0202 |

The common 11.2% scale uncertainty combines 5% tracking efficiency per kaon pair and 10% luminosity in quadrature. It is quoted separately from the systematic boxes. The sample and combined ROOT files store the fractional uncertainties in `rel_tracking_pair`, `rel_luminosity`, and `rel_scale`.
The table gives the uncertainty on each integral. The same per-bin rules apply to pT and rapidity.
Use the same relative errors in the matching pT² bin.

- The shared helper `PtSystematics.h` evaluates nhits and PID cut variations
  with a Barlow test in each bin. Mass window, signal template, fit range,
  yield, correction and generated pT shape use the largest full shift per
  source and bin. Only the outer samples have a downward overlap term.
- The N_prim, vertex, BBC and pileup assignments are common within each
  sample. The +2% coherent PID count limit is separate from varying the cut.
- For the integral compare the sums of whole spectra. The joint fit uses
  full signed variations. It resolves the overlap in pT only, so the
  sample-wide downward fraction applies across rapidity.
- `pt_assignments.txt` and `y_assignments.txt` give the signed shifts and
  tests in `output/systematics/`. The y files apply only to the outer samples. The note reads
  `pt_summary.tsv` and `y_summary.tsv` for the differential and source tables. For the ROOT inputs, output keys and commands
  to rebuild the figures see [SYSTEMATICS.md](SYSTEMATICS.md).
- `<sample>/systematics.C` → `<sample>/output/systematics/`: the table, the bands, every source
  on its own, and one ROOT file per source in `sources/`.
- `combined/joint_fit.C` compares bin averages with the 13 points using diagonal
  statistical errors. The exponential fit gives χ²/ndf = 3.01/9,
  R = 6.98 ± 0.77 (stat) ± 0.79 (syst) ± 0.08 (c, s) fm and
  b = 3.33 ± 0.29 (stat) ± 0.24 (syst) ± 0.0006 (c, s) (GeV/c)⁻².
  The 13-point result leaves the step 14 reference fixed.
- `combined/final_plots.C` writes `combined/output/final_results.txt`,
  `final_results.root` and the linear and log plots. The `*_theory` plots
  add the bSat curves from `combined/theory/`. Their intermediate bin
  averages sum the coherent and incoherent contributions. For incoherent
  flux 5.83, the predicted sums are 2.9090 and 1.3232 mb/(GeV/c)².

## The result

Each chain writes to `<folder>/output/<variation>/cross_section/`.

- `cross_section.root` contains `dsigma_dpt`, `dsigma_dpt2` and the factors,
  yields and efficiencies. The two outer samples add `dsigma_dy`.
  The intermediate sample saves `cov_dsigma_dpt` and `cov_dsigma_dpt2`.
- `cross_section.txt` lists every bin and factor.
- `cross_section.pdf` shows the relevant spectra.

Each chain saves all four yield and correction combinations.

| | bin by bin | unfolding |
|---|---|---|
| 2-D sideband yield (step 5) | `*_sideband_binbybin` (nominal, INCOHERENT) | `*_sideband_unfolding` (nominal, COHERENT and INTERMEDIATE) |
| 1-D bin fits (step 6) | `*_binfit_binbybin` | `*_binfit_unfolding` |

The histograms without a suffix are the combination chosen by `yieldMethod` and
`correctionMethod` in `cuts.h`. Coherent and intermediate measurements use unfolding to correct migration. The wider incoherent bins use the bin-by-bin correction. `systematics.C` and `combined/joint_fit.C`
read the choice from the nominal `cross_section.root`.

In the two outer samples the `*_sideband_binbybin2d` variation divides each (y, pT) cell by its own
efficiency before projection. It probes the joint acceptance and enters the
correction-method envelope alongside the alternative 1-D correction.

For the outer samples the checks of the unfolding (same-slope closure, reweighted stress test, real-data prior check,
toys at the data statistics) are separate macros, `check_unfolding_*.C`, run for the nominal
settings only. They write to `output/nominal/unfolding_checks/`.

Units are mb, mb/(GeV/c) and mb/(GeV/c)². Errors at this step are statistical.
The sideband yields include the bootstrap uncertainty of R from step 5.
The zdcmb trigger selects mutual neutron emission.

## Formula

```
                          N_corrected (bin)
sigma (bin) = -------------------------------------------------
              eps_PID * eps_Vz * eps_BBC * f_Nprim * L * BR
```

- `N_corrected`: the yield of the bin corrected with the MC (bin by bin or unfolded). The yield
  already carries the pileup weight and the background subtraction.
- `eps_PID` is a separate data factor for coherent production. The intermediate and incoherent
  chains include it in `N_corrected` as the weight `pid_p` on every reconstructed MC pair.
- With `no_bbc_veto` the BBC veto is dropped in data and MC and `eps_BBC` is 1. With `no_nprim2`
  the N_prim cut is dropped in data and MC and `f_Nprim` is 1; the pileup weight is not changed.

## The BBC veto

The data selection, the zero-bias event in the embedding and the ρ calibration
samples use `cutBbcVeto`. The step 9 data control tuple has mode 1 built in.

| `cutBbcVeto` | an event is rejected if | nominal of |
|---|---|---|
| 1, "either side" | BBC East **or** BBC West fired | coherent |
| 2, "both sides" | BBC East **and** BBC West fired | intermediate, incoherent |
| 0 | never | |

Step 8 measures the efficiency of the chosen veto with ρ in the pair pT region of the sample
at |y| < 0.5. The loss grows with pair pT.
The either-side veto removes 17% of coherent ρ but 35% of incoherent ρ and φ. The both-sides veto
removes 2.5% in the intermediate region and 4.5% in the incoherent region.
The study behind this choice is in `data_analysis/incoherent_bbc_veto_study/`.

## Nominal results (statistical errors only)

Integrated over |y| < 0.5, 2-D sideband yield:

| | bin by bin | unfolding | 2-D bin by bin |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c | 1.000 ± 0.169 mb | **1.008 ± 0.168 mb** (nominal) | 1.005 ± 0.185 mb |
| intermediate, 0.1 < pT ≤ 0.3 GeV/c | 0.145 ± 0.046 mb | **0.148 ± 0.047 mb** (nominal) | — |
| incoherent, 0.3 < pT < 0.9 GeV/c | **0.264 ± 0.018 mb** (nominal) | 0.264 ± 0.020 mb | 0.264 ± 0.017 mb |

The table sums over pT. The nominal sums over y are 1.0178 mb (coherent) and 0.2645 mb (incoherent).

| factor | coherent | intermediate | incoherent |
|---|---|---|---|
| BBC veto | either side | both sides | both sides |
| ε_PID | 1.000 (separate) | 0.9874–0.9890 (MC) | 0.989–0.991 (MC) |
| ε_Vz | 0.9596 | 0.9591 | 0.9591 |
| ε_BBC | 0.8262 ± 0.0043 | 0.9749 ± 0.0270 | 0.9549 ± 0.0182 |
| f_Nprim | 0.9822 | 0.9854 | 0.9919 |
| L [μb⁻¹] | 12.6759 | 12.6759 | 12.6759 |
| BR | 0.491 | 0.491 | 0.491 |

The per-bin values are in `<folder>/output/nominal/cross_section/cross_section.txt`.

## Integrated variations

These cross sections for |y| < 0.5 use the sideband yield and the nominal
correction in each sample. Errors are statistical, including the common
sideband term. A signed change is the shift of the integral relative to its
sample nominal. The separate Barlow diagnostic uses the quadrature of bin
errors. The assignments are in [SYSTEMATICS.md](SYSTEMATICS.md).

| variation | coherent [mb] | change | intermediate [mb] | change | incoherent [mb] | change |
|---|---|---|---|---|---|---|
| `nominal` | 1.0084 ± 0.1680 | — | 0.1480 ± 0.0475 | — | 0.2637 ± 0.0182 | — |
| `no_nprim2` | 0.8580 ± 0.1471 | −14.91% | 0.1388 ± 0.0413 | −6.22% | 0.2510 ± 0.0167 | −4.84% |
| `no_bbc_veto` | 0.9841 ± 0.1575 | −2.41% | 0.1557 ± 0.0485 | +5.16% | 0.2576 ± 0.0177 | −2.32% |
| `bbc_both_sides` | 0.9912 ± 0.1586 | −1.71% | nominal | — | nominal | — |
| `pileup_window15` | 1.0082 ± 0.1679 | −0.02% | 0.1476 ± 0.0474 | −0.27% | 0.2636 ± 0.0182 | −0.05% |
| `pileup_window25` | 1.0107 ± 0.1685 | +0.23% | 0.1490 ± 0.0477 | +0.63% | 0.2652 ± 0.0183 | +0.55% |
| `vz35` | 0.9500 ± 0.1637 | −5.79% | 0.1455 ± 0.0493 | −1.75% | 0.2625 ± 0.0192 | −0.47% |
| `vz100` | 0.9917 ± 0.1629 | −1.66% | 0.1456 ± 0.0464 | −1.62% | 0.2588 ± 0.0176 | −1.87% |
| `vr3` | 1.0366 ± 0.1848 | +2.80% | 0.1414 ± 0.0530 | −4.49% | 0.2753 ± 0.0189 | +4.38% |
| `nhits15` | 1.0081 ± 0.1680 | −0.03% | 0.1480 ± 0.0475 | −0.03% | 0.2636 ± 0.0183 | −0.05% |
| `nhits25` | 1.1027 ± 0.2376 | +9.35% | 0.1653 ± 0.0623 | +11.65% | 0.2693 ± 0.0199 | +2.10% |
| `chi2kk10` | 1.0044 ± 0.1660 | −0.40% | — | — | — | — |
| `chi2kk20` | 1.0089 ± 0.1665 | +0.05% | — | — | — | — |
| `mass_narrow` | 1.0308 ± 0.1658 | +2.22% | 0.1364 ± 0.0439 | −7.88% | 0.2682 ± 0.0177 | +1.70% |
| `mass_wide` | 1.0049 ± 0.1734 | −0.34% | 0.1500 ± 0.0504 | +1.33% | 0.2608 ± 0.0189 | −1.13% |
| `fitmax115` | 1.0204 ± 0.1692 | +1.19% | 0.1513 ± 0.0485 | +2.22% | 0.2630 ± 0.0188 | −0.28% |
| `fitmax110` | 1.0249 ± 0.1845 | +1.64% | 0.1681 ± 0.0510 | +13.53% | 0.2634 ± 0.0191 | −0.11% |
| `bkg_sqrtlinear` | 0.9037 ± 0.1714 | −10.38% | 0.1380 ± 0.0496 | −6.76% | 0.2631 ± 0.0173 | −0.25% |
| `bkg_power` | 0.9571 ± 0.1645 | −5.09% | 0.1451 ± 0.0484 | −2.00% | 0.2628 ± 0.0176 | −0.36% |
| `bkg_linear` | 0.9907 ± 0.1787 | −1.76% | 0.1565 ± 0.0463 | +5.69% | 0.2641 ± 0.0177 | +0.13% |
| `signal_template` | 1.0212 ± 0.1654 | +1.26% | 0.1454 ± 0.0476 | −1.76% | 0.2617 ± 0.0180 | −0.78% |
| `ptshape_phi` | 1.0083 ± 0.1680 | −0.01% | — | — | — | — |
| `yshape_data` | 1.0084 ± 0.1685 | 0.00% | — | — | 0.2635 ± 0.0181 | −0.07% |
| `bbc_either_side` | nominal | — | 0.1449 ± 0.0516 | −2.10% | 0.2668 ± 0.0221 | +1.18% |
| `chi2kk8` | — | — | 0.1474 ± 0.0482 | −0.42% | 0.2571 ± 0.0178 | −2.51% |
| `chi2kk15` | — | — | 0.1492 ± 0.0476 | +0.80% | 0.2652 ± 0.0190 | +0.57% |
| `chi2pipi10` | — | — | 0.1480 ± 0.0475 | 0.00% | 0.2637 ± 0.0182 | −0.00% |
| `chi2pipi20` | — | — | 0.1480 ± 0.0475 | 0.00% | 0.2637 ± 0.0182 | 0.00% |
| `ptshape_low` | — | — | — | — | 0.2629 ± 0.0181 | −0.33% |
| `ptshape_high` | — | — | — | — | 0.2646 ± 0.0182 | +0.34% |
| `massbins20` | — | — | 0.1465 ± 0.0475 | −1.02% | — | — |
| `massbins30` | — | — | 0.1476 ± 0.0475 | −0.29% | — | — |
| `ptshape_dipole` | — | — | 0.1479 ± 0.0473 | −0.10% | — | — |
| `ptshape_flat` | — | — | 0.1477 ± 0.0471 | −0.20% | — | — |
| `ptshape_best_b` | — | — | 0.1601 ± 0.0508 | +8.16% | — | — |
| `iter2` | — | — | 0.1546 ± 0.0521 | +4.40% | — | — |
| `iter3` | — | — | 0.1556 ± 0.0528 | +5.13% | — | — |
| `iter4` | — | — | 0.1558 ± 0.0529 | +5.25% | — | — |

The method variations below use the same nominal cuts. For the yield
test change only the extraction. For the correction test keep the sideband
yield and compare the available alternative corrections with nominal.

| yield and correction | coherent [mb] | change | intermediate [mb] | change | incoherent [mb] | change |
|---|---|---|---|---|---|---|
| sideband, 1-D bin by bin | 0.9999 ± 0.1691 | −0.85% | 0.1454 ± 0.0457 | −1.80% | 0.2637 ± 0.0182 | 0.00% |
| sideband, unfolding | 1.0084 ± 0.1680 | 0.00% | 0.1480 ± 0.0475 | 0.00% | 0.2640 ± 0.0201 | +0.11% |
| sideband, 2-D bin by bin | 1.0050 ± 0.1849 | −0.34% | — | — | 0.2637 ± 0.0170 | −0.03% |
| bin fits, 1-D bin by bin | 0.9670 ± 0.1541 | −4.11% | 0.1374 ± 0.0396 | −7.16% | 0.2682 ± 0.0167 | +1.71% |
| bin fits, unfolding | 0.9754 ± 0.1522 | −3.27% | 0.1394 ± 0.0411 | −5.86% | 0.2685 ± 0.0186 | +1.80% |

- The intermediate uncertainty uses `fitmax115` and `ptshape_dipole`. The shorter
  `fitmax110` sideband, histogram binning, flat and best-scan priors and iterations
  2–4 are checks. See [the assignments](SYSTEMATICS.md).
- The BBC choice is tested with its matching efficiency. Assign the uncertainty of the fitted efficiency once per sample.
- `bkg_sqrtlinear` is excluded for coherent production because the efficiency turns on at threshold. The free threshold exponent describes the measured spectrum better.
- The nhits variations regenerate the pileup map and the embedding efficiency.
- `no_nprim2`, coherent: the data gain 2 pairs in the mass window (54 → 56) while the MC
  efficiency rises by 14% and f_Nprim goes from 0.982 to 1.
- `nhits25`, coherent: the yield drops from 38.7 to 23.1.
- Incoherent `chi2pipi10`, `chi2pipi20`: no unlike-sign pair has χ²_ππ between 10 and 20 after the χ²_KK
  cut, and the PID map moves by less than 10⁻⁴.

## Agreement with the step-by-step analysis

The coherent and incoherent chains were checked piece by piece against the outputs in `data_analysis/`, `mc_analysis/`
and `plots/`:

| piece | agreement |
|---|---|
| data skim, 2-D yields, 1-D bin fits (both samples) | identical |
| nσ_K shift, pileup weight, ε_Vz and luminous region, ε_BBC, ρ pT shapes, luminosity | identical |
| MC minitree (per event, every common branch) | identical |
| PID map and `pid_p` of every MC pair (incoherent), PID gap count (coherent) | identical |
| MC efficiency rc/mc, corrected yields, unfolded yields | within 4×10⁻⁴ |
| incoherent slope b | 3.42993 against 3.42986 |

The MC event weights use the sample-specific normalization of `w_run_zdc`
and the fitted luminous-region parameters. The validation above uses the
either-side BBC control selection. For the incoherent result the both-sides
veto and the corresponding measured efficiency enter together.

## Things to know

- The N_prim data control uses the input tuple
  `data/rho-pipi-mudst-pileup.root`, skimmed with the either-side veto already applied. In
  the intermediate and incoherent chains only the embedding side of f_Nprim uses the both-sides veto.
- ε_BBC of the incoherent chain: the nominal is the fit yield, as for coherent, 0.955 ± 0.018.
  The plain ULS − LS count gives 0.960 ± 0.002 and the φ sample itself 0.971 ± 0.011.
- The coherent PID efficiency subtracts the background expected in the gap above the cut. With
  the nominal cuts the gap is empty and ε_PID = 1.
- Unfolding errors come from the data only; the bin-by-bin errors also contain the MC statistics.
- The sideband ratio R is common to all bins in a sample. The coherent sum estimates its
  contribution using the bin-by-bin efficiency. The intermediate sum includes the full
  step 19 covariance, including the shared R term. The joint fit uses diagonal errors.
- The incoherent step 15 slope fit uses the analysis bins. `step15_pt_shape.C("nominal", 12)` gives the 12-bin scan.
- BR = 0.491 is set in `cuts.h`.
