# Results: data to cross section, in one pass

Two folders, each a complete and independent chain from the data tuples and the MC files to
dσ/dy, dσ/dpT and dσ/dpT²:

| folder | analysis |
|---|---|
| `coherent/` | coherent φ → K⁺K⁻, pair pT ≤ 0.1 GeV/c |
| `incoherent/` | incoherent φ → K⁺K⁻, 0.3 < pair pT < 0.9 GeV/c |

Nothing is shared between the two folders and nothing is read from `plots/`, `mc_analysis/`
or `data_analysis/`. The only outside inputs are the files listed in `inputs.h`: the tuples in
`data/`, the MC files and the UPCDst class sources in `mc/`, and the luminosity table
`lumi_by_run.txt` (a copy is in each folder).

## How to run

```bash
./run_all.sh                    # both chains, nominal cuts
./run_all.sh nhits25            # both chains, one variation
coherent/run.sh                 # one chain
incoherent/run.sh chi2pipi20    # one chain, one variation
```

A single step, from inside a folder:

```bash
root -l -b -q 'step05_yield_2d.C("nominal")'
```

- Everything goes to `<folder>/output/<variation>/<step>/`, with one log per step in
  `output/<variation>/log/`.
- The reader library (`lib/`) and the MC minitree (`output/mc_minitree/`) have no analysis cut.
  They are made once, about 10 minutes per folder, and reused by every variation.
- After that a full pass of one folder takes a few minutes.

## Where the cuts are

`cuts.h` in each folder is the only place with cut values, analysis bins and method choices.
Every step macro starts with `setCuts(variation)`.

To add a systematic variation: add one `else if` block to `setCuts` in `cuts.h`, then run
`./run.sh <name>`. The data skim, the yields, the event weights, every efficiency and the cross
section are redone with that value and written to `output/<name>/`.

Variations already defined (each has been run once, see the table further down):

| group | names |
|---|---|
| event selection | `no_nprim2`, `no_bbc_veto`, `bbc_either_side`, `bbc_both_sides` |
| pileup weight | `pileup_window15`, `pileup_window25` |
| vertex and track | `vz35`, `vz100`, `vr3`, `nhits15`, `nhits25` |
| PID, coherent | `chi2kk10`, `chi2kk20` |
| PID, incoherent | `chi2kk8`, `chi2kk15`, `chi2pipi10`, `chi2pipi20` |
| mass and background | `mass_narrow`, `mass_wide`, `fitmax115`, `fitmax110`, `bkg_sqrtlinear`, `bkg_power`, `bkg_linear` |
| methods | `yield_binfit`, `unfolding`, `yield_binfit_unfolding` |
| signal shape | `signal_template` |
| generated shapes of the MC | `ptshape_phi` (coherent), `ptshape_low`, `ptshape_high` (incoherent), `yshape_data` |

## The steps

Steps 1 to 11 are the same in both folders (the files differ only in their sample-specific cuts).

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
| 09 `nprim_factor` | data/MC factor of the N_prim = 2 cut | `f_nprim` |
| 10 `luminosity` | integrated luminosity of the good runs | `lumi_nominal` |
| 11 `mc_event_weights` | MC event weights in (run, ZDC rate) and in true vz | `w_run_zdc`, `w_vz` |

Coherent only:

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

Incoherent only:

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

## Systematic uncertainties and final plots

```bash
./run_systematics.sh            # nominal, every variation, combined fit, systematics, final plots
```

| | σ(|y| < 0.5) | statistical | systematic |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c (unfolded, 3 iterations) | 1.006 mb | ± 0.168 | +0.078 −0.077 |
| incoherent, 0.3 < pT < 0.9 GeV/c (bin by bin) | 0.263 mb | ± 0.018 | ± 0.020 |

Tracking efficiency and luminosity are global, assigned by hand, and not included.

- `SYSTEMATICS.md`: every source, its value and the decision behind it.
- `<sample>/systematics.C` → `<sample>/output/systematics/`: the table, the bands, every source
  on its own, and one ROOT file per source in `sources/`.
- `combined/joint_fit.C` → `combined/output/joint_fit.*`: the combined fit of dσ/dpT² of both
  samples (Woods-Saxon radius R and incoherent slope b with statistical and systematic errors,
  the 68% band of the curve, the refit of every variation) and the overlap of the two. This is the
  one place where the two chains are used together; it needs the variations of both chains.
- `combined/final_plots.C` → `combined/output/final_*.pdf` and `final_results.txt`: the final
  cross sections with both uncertainties, in linear and log scale. The `*_theory` versions add the
  bSat curves; the two theory files are copies kept in `combined/theory/`.

## The result

`<folder>/output/<variation>/cross_section/`:

- `cross_section.root`: `dsigma_dy`, `dsigma_dpt`, `dsigma_dpt2`, plus every factor as a
  `TParameter` and the yields and efficiencies that went in.
- `cross_section.txt`: every bin and every factor.
- `cross_section.pdf`: the three cross sections.

The cross section is made in four ways, and all four are always saved:

| | bin by bin | unfolding (3 iterations) |
|---|---|---|
| 2-D sideband yield (step 5) | `*_sideband_binbybin` (nominal, INCOHERENT) | `*_sideband_unfolding` (nominal, COHERENT) |
| 1-D bin fits (step 6) | `*_binfit_binbybin` | `*_binfit_unfolding` |

The histograms without a suffix are the combination chosen by `yieldMethod` and
`correctionMethod` in `cuts.h`. Since 2026-12-03 the nominal correction differs between the
samples: the coherent pT bins migrate, so the coherent result is unfolded; the incoherent bins
do not, so the incoherent result stays bin by bin. `systematics.C` and `combined/joint_fit.C`
read the choice from the nominal `cross_section.root`.

A fifth version, `*_sideband_binbybin2d`, is a cross-check only: every (y, pT) cell is divided
by its own efficiency and the cells are then added.

Checks of the unfolding (same-slope closure, reweighted stress test, real-data prior check,
toys at the data statistics) are separate macros, `check_unfolding_*.C`, run for the nominal
settings only; they write to `output/nominal/unfolding_checks/`.

Units are mb, mb/(GeV/c) and mb/(GeV/c)². Errors are statistical only; they include the
uncertainty of the sideband ratio R (bootstrap, step 5). How every uncertainty is obtained is
in `SYSTEMATICS.md`. The sample is the zdcmb
trigger, so these are cross sections with mutual neutron emission.

## Formula

```
                          N_corrected (bin)
sigma (bin) = -------------------------------------------------
              eps_PID * eps_Vz * eps_BBC * f_Nprim * L * BR
```

- `N_corrected`: the yield of the bin corrected with the MC (bin by bin or unfolded). The yield
  already carries the pileup weight and the background subtraction.
- `eps_PID`: coherent, from data, a separate factor; incoherent, inside `N_corrected` as the
  weight `pid_p` on every reconstructed MC pair.
- With `no_bbc_veto` the BBC veto is dropped in data and MC and `eps_BBC` is 1. With `no_nprim2`
  the N_prim cut is dropped in data and MC and `f_Nprim` is 1; the pileup weight is not changed.

## The BBC veto

`cutBbcVeto` in `cuts.h` chooses the veto, and the same veto is applied to the data, the MC and
the ρ samples of the calibration steps (pileup weight, ε_Vz, N_prim factor, ρ pT shape):

| `cutBbcVeto` | an event is rejected if | nominal of |
|---|---|---|
| 1, "either side" | BBC East **or** BBC West fired | coherent |
| 2, "both sides" | BBC East **and** BBC West fired | incoherent |
| 0 | never | |

Step 8 measures the efficiency of the chosen veto with ρ in the pair pT region of the sample
(coherent: pT < 0.1; incoherent: 0.3 < pT < 0.9, |y| < 0.5), because the loss grows with pair pT:
the either-side veto removes 17% of coherent ρ but 35% of incoherent ρ and φ. The both-sides veto
removes about 4% in the incoherent region and still rejects events with activity on both sides.
The study behind this choice is in `data_analysis/incoherent_bbc_veto_study/`.

## Nominal results (statistical errors only)

Integrated over |y| < 0.5, 2-D sideband yield:

| | bin by bin | unfolding | 2-D bin by bin |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c | 0.998 ± 0.169 mb | **1.006 ± 0.168 mb** (nominal) | 1.003 ± 0.185 mb |
| incoherent, 0.3 < pT < 0.9 GeV/c | **0.263 ± 0.018 mb** (nominal) | 0.263 ± 0.019 mb | 0.263 mb |

These are the sums of the pT bins; the sums of the y bins agree within 0.005 mb.

Factors:

| | coherent | incoherent |
|---|---|---|
| BBC veto | either side | both sides |
| ε_PID | 1.000 (separate factor) | 0.989–0.991 (inside the MC correction) |
| ε_Vz | 0.9596 | 0.9591 |
| ε_BBC | 0.8262 ± 0.0043 | 0.9549 ± 0.0181 |
| f_Nprim | 0.9841 | 0.9948 |
| L [μb⁻¹] | 12.6759 | 12.6759 |
| BR | 0.491 | 0.491 |

The per-bin values are in `<folder>/output/nominal/cross_section/cross_section.txt`.

## Variations run so far

Every predefined variation, full chain, rerun on 2026-12-01 after the bootstrap uncertainty of
R went into the statistical error. Sum of the pT bins, |y| < 0.5, 2-D sideband yield with the
bin-by-bin correction, statistical errors only. Since 2026-12-03 the nominal coherent correction
is the 1-D unfolding (3 iterations); the coherent shifts with the nominal correction, which the
note quotes, are in `coherent/output/systematics/systematics.txt`. The change is relative to the
nominal of the sample. The samples overlap almost fully with nominal, so the statistical errors do not tell
how significant a change is. How these become uncertainties is in `SYSTEMATICS.md`.

| variation | coherent [mb] | change | incoherent [mb] | change |
|---|---|---|---|---|
| `nominal` | 0.998 ± 0.169 | | 0.2630 ± 0.0181 | |
| `no_nprim2` | 0.853 ± 0.148 | −14.6% | 0.2510 ± 0.0167 | −4.6% |
| `no_bbc_veto` | 0.972 ± 0.157 | −2.6% | 0.2569 ± 0.0176 | −2.3% |
| `bbc_either_side` | nominal | | 0.2661 ± 0.0220 | +1.2% |
| `bbc_both_sides` | 0.979 ± 0.158 | −1.9% | nominal | |
| `pileup_window15` | 0.997 ± 0.169 | −0.1% | 0.2628 ± 0.0181 | −0.1% |
| `pileup_window25` | 1.000 ± 0.169 | +0.2% | 0.2644 ± 0.0182 | +0.5% |
| `vz35` | 0.941 ± 0.165 | −5.7% | 0.2617 ± 0.0191 | −0.5% |
| `vz100` | 0.981 ± 0.164 | −1.7% | 0.2579 ± 0.0176 | −1.9% |
| `vr3` | 1.034 ± 0.183 | +3.6% | 0.2745 ± 0.0188 | +4.4% |
| `nhits15` | 0.998 ± 0.169 | 0.0% | 0.2628 ± 0.0182 | −0.1% |
| `nhits25` | 1.104 ± 0.246 | +10.6% | 0.2685 ± 0.0199 | +2.1% |
| `chi2kk10` | 0.994 ± 0.167 | −0.4% | — | |
| `chi2kk20` | 0.999 ± 0.167 | +0.1% | — | |
| `chi2kk8` | — | | 0.2564 ± 0.0177 | −2.5% |
| `chi2kk15` | — | | 0.2644 ± 0.0190 | +0.5% |
| `chi2pipi10` | — | | 0.2630 ± 0.0181 | 0.0% |
| `chi2pipi20` | — | | 0.2630 ± 0.0181 | 0.0% |
| `mass_narrow` | 1.018 ± 0.166 | +2.0% | 0.2674 ± 0.0177 | +1.7% |
| `mass_wide` | 0.999 ± 0.175 | +0.1% | 0.2600 ± 0.0188 | −1.1% |
| `fitmax115` | 1.008 ± 0.170 | +1.0% | 0.2622 ± 0.0187 | −0.3% |
| `fitmax110` | 1.011 ± 0.185 | +1.4% | 0.2627 ± 0.0191 | −0.1% |
| `bkg_sqrtlinear` | 0.896 ± 0.172 (not used) | −10.3% | 0.2623 ± 0.0173 | −0.3% |
| `bkg_power` | 0.948 ± 0.165 | −5.0% | 0.2620 ± 0.0175 | −0.4% |
| `bkg_linear` | 0.981 ± 0.179 | −1.7% | 0.2633 ± 0.0176 | +0.1% |
| `signal_template` | 1.010 ± 0.166 | +1.2% | 0.2609 ± 0.0180 | −0.8% |
| `ptshape_phi` | 1.000 ± 0.169 | +0.2% | — | |
| `ptshape_low` | — | | 0.2621 ± 0.0180 | −0.3% |
| `ptshape_high` | — | | 0.2638 ± 0.0182 | +0.3% |
| `yshape_data` | 1.037 ± 0.176 | +4.0% | 0.2628 ± 0.0181 | −0.1% |

Methods, nominal cuts (these are the other three results of the nominal run; the variations
`yield_binfit`, `unfolding` and `yield_binfit_unfolding` only change which one is written
without a suffix):

| yield, correction | coherent [mb] | change | incoherent [mb] | change |
|---|---|---|---|---|
| sideband, unfolding | 1.006 ± 0.162 | +0.9% | 0.2633 ± 0.0191 | +0.1% |
| bin fits, bin by bin | 0.965 ± 0.154 | −3.3% | 0.2674 ± 0.0166 | +1.7% |
| bin fits, unfolding | 0.974 ± 0.152 | −2.4% | 0.2677 ± 0.0186 | +1.8% |

- The three BBC treatments agree. Incoherent: both sides 0.263, either side with its own
  efficiency (0.653 from incoherent ρ) 0.266, no veto 0.257. Coherent: either side 0.998, both
  sides 0.979, no veto 0.972.
- `bkg_sqrtlinear` is not used for coherent: the √q rise at threshold is not expected after the
  efficiency turn-on and its fit is worse (`SYSTEMATICS.md`, section 2).
- The nhits variations regenerate the pileup weight since 2026-12-01 (before, step 3 had the
  cut fixed at 20).
- `no_nprim2`, coherent: the data gain 2 pairs in the mass window (54 → 56) while the MC
  efficiency rises by 14% and f_Nprim goes from 0.984 to 1.
- `nhits25`, coherent: the yield drops from 38.7 to 23.1.
- `chi2pipi10`, `chi2pipi20`: no unlike-sign pair has χ²_ππ between 10 and 20 after the χ²_KK
  cut, and the PID map moves by less than 10⁻⁴.

## Agreement with the step-by-step analysis

The chain was checked piece by piece against the outputs in `data_analysis/`, `mc_analysis/`
and `plots/`:

| piece | agreement |
|---|---|
| data skim, 2-D yields, 1-D bin fits (both samples) | identical |
| nσ_K shift, pileup weight, ε_Vz and luminous region, ε_BBC, ρ pT shapes, luminosity | identical |
| MC minitree (per event, every common branch) | identical |
| PID map and `pid_p` of every MC pair (incoherent), PID gap count (coherent) | identical |
| MC efficiency rc/mc, corrected yields, unfolded yields | within 4×10⁻⁴ |
| incoherent slope b | 3.42993 against 3.42986 |

The 4×10⁻⁴ comes from the MC event weights: each folder now normalises `w_run_zdc` with its own
MC sample (before: coherent and incoherent MC together), and the luminous region enters with
the fitted values, not the rounded ones.

This agreement was established with the either-side BBC veto and ε_BBC = 0.826 in both folders.
The coherent nominal still is that analysis (rerun after the BBC change: identical). The
incoherent nominal was then changed on purpose to the both-sides veto: 0.210 ± 0.016 mb before,
0.263 ± 0.017 mb now. The outputs of the earlier incoherent runs are kept in
`incoherent/output_either_side_veto_eps0826/`.

## Things to know

- The N_prim factor (step 9) counts every embedded event, also those outside the good-run data,
  as the original did. Using only good-run events would give 0.981 for coherent, not 0.984.
- The data side of the N_prim factor cannot follow the BBC veto: its input tuple
  (`data/rho-pipi-mudst-pileup.root`) was skimmed with the either-side veto already applied. In
  the incoherent chain only the embedding side of f_Nprim uses the both-sides veto.
- ε_BBC of the incoherent chain: the nominal is the fit yield, as for coherent, 0.955 ± 0.018.
  The plain ULS − LS count gives 0.960 ± 0.002 and the φ sample itself 0.971 ± 0.011.
- The coherent PID efficiency subtracts the background expected in the gap above the cut. With
  the nominal cuts the gap is empty and ε_PID = 1.
- Unfolding errors come from the data only; the bin-by-bin errors also contain the MC statistics.
- The uncertainty of R is common to all bins. The sum over the bins adds it linearly for the
  sideband yield with the bin-by-bin correction; the unfolded sums keep the bins independent.
- The slope fit of the incoherent MC (step 15) uses the analysis bins by default; that is the
  slope the analysis used. `step15_pt_shape.C("nominal", 12)` gives the 12-bin scan.
- Steps 7, 8 and the response steps keep the structure of the macros they were copied from
  (helper headers `VzFit.h`, `DiPion.h`, `PlotStyle.h`), so that their numbers are reproduced.
- BR = 0.491 is set in `cuts.h`.
