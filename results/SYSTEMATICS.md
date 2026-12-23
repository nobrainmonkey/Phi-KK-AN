# Systematic uncertainties of φ → K⁺K⁻ cross sections

Each sample's `systematics.C` writes its signed tests, assignments and
spectra. The differential rules are shared in `PtSystematics.h`.
`combined/joint_fit.C` fits all 13 pair pT² points and refits complete
varied spectra to determine the uncertainties on R and b.

## Result

| | σ(\|y\| < 0.5) | statistical | systematic |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c | 1.0084 mb | ± 0.1680 (16.7%) | +0.0799 −0.0787 (+7.9 −7.8%) |
| intermediate, 0.1 < pT ≤ 0.3 GeV/c | 0.1480 mb | ± 0.0475 (32.1%) | ± 0.0177 (12.0%) |
| incoherent, 0.3 < pT < 0.9 GeV/c | 0.2637 mb | ± 0.0182 (6.9%) | ± 0.0202 (7.7%) |

All samples use sideband yields and correct in pT. For coherent production 46–72% of selected
pairs stay in their generated bin, so the correction uses three iterations of
1-D unfolding. The inclusive intermediate spectrum uses one iteration
with a matched response and prior. For incoherent production the fraction is 87–99% and the
correction uses 1-D bin by bin. Each `cuts.h` specifies `correctionMethod`.
The systematics and joint fit macros use the nominal `cross_section.root`.

A separate 11.2% normalization uncertainty is common to every bin and region. The table gives integrated
uncertainties. See `combined/output/final_results.txt` for all 13 pT and pT²
points and the two outer rapidity spectra.

### Intermediate differential result

| pT [GeV/c] | pT² [(GeV/c)²] | dσ/dpT² [mb/(GeV/c)²] | stat | syst |
|---|---|---|---|---|
| (0.10, 0.20] | (0.01, 0.04] | 3.4467 | ±1.4084 | ±0.6385 (18.52%) |
| (0.20, 0.30] | (0.04, 0.09] | 0.8928 | ±0.2826 | ±0.1080 (12.10%) |

## How to run

From `results/` use `./run_systematics.sh` for all three nominal chains and
their variations, or use the following commands with completed outputs
from unchanged selections and inputs.

```bash
set -e
./run_systematics.sh --reuse
(cd ../analysis_note && typst compile --root .. main.typ && python3 make_manifest.py)
```

Both production modes run the 13-point joint fit first, then the three
`systematics.C` macros, `combined/final_plots.C` and the ROOT figure
producers under `plots/systematics/` and `plots/intermediate/`. The joint
fit supplies the overlap terms for the outer samples. The [11-point
reference](combined/reference_11pt/README.md) stays fixed.

## Where the numbers are stored

Rapidity files and y keys apply only to the coherent and incoherent samples.

| file | content |
|---|---|
| `<sample>/output/systematics/systematics.txt` | integrated tests and decisions, totals, differential cross sections and the pT and y rules for each source |
| `pt_assignments.txt`, `y_assignments.txt` in each sample's `output/systematics/` | signed variation, uncertainty of the difference and contribution in percent for each bin, with the Barlow ratio for cut tests |
| `pt_summary.tsv`, `y_summary.tsv` in the same directory | input to `analysis_note/sections/pt_tables.typ`. pT edges in GeV/c and y edges dimensionless. Densities and absolute errors in mb/(GeV/c), mb/(GeV/c)² or mb for dσ/dy. Columns ending in `_pct` are percentages. |
| `<sample>/output/systematics/systematics.root` | `dsigma_dpt`, `dsigma_dpt2`, `dsigma_dy` (TH1D, statistical errors) and `<name>_syst` (TGraphAsymmErrors, systematic). For every source: `rel_up_<tag>_pt`, `rel_down_<tag>_pt`, `rel_up_<tag>_y`, `rel_down_<tag>_y`; totals `rel_up_total_*`, `rel_down_total_*` |
| `<sample>/output/systematics/sources/<tag>.root` | **one file per source**: `rel_up_pt`, `rel_down_pt`, `rel_up_y`, `rel_down_y` (relative uncertainty per bin), `up`, `down`, `treatment` (TParameter), `decision`, `source`, `pt_rule`, `y_rule` (TNamed), and the cross sections of nominal and of every variation of that source (`dsigma_dpt_<variation>` and so on) |
| `<sample>/output/systematics/systematics_bands.pdf` | cross sections with statistical bars and the systematic band; dσ/dpT² in linear and log scale |
| `<sample>/output/systematics/systematics_sources.pdf` | every source on its own |
| `combined/output/joint_fit.*`, `joint_fit_variations.tsv` | the combined fit: R and b with statistical and systematic errors, the 68% bands of the curve (`band_*`), the fit of every variation (`variation_R`, `variation_slope`), and the overlap assignments for the outer samples |
| `combined/output/final_*.pdf` | final plots: dσ/dpT² (log, with the fit; linear), dσ/dpT, dσ/dy; `final_dpt2_*_theory.pdf` the same with the bSat curves of `combined/theory/` |

The source tags include `nprim_cut`, `vertex_r`, `vertex_z`, `nhits`, `chi2_kk`, `chi2_pipi` (intermediate and incoherent),
`bbc_veto`, `mass_window`, `signal_shape`, `fit_range`, `yield_method`, `correction_method`,
`background_shape`, `pileup_weight`, `generated_pt_shape`, `generated_y_shape` (outer samples),
`incoherent_overlap` (coherent) or `coherent_overlap` (incoherent), `eps_bbc`, `eps_vz`,
`kaon_pid` (coherent), `branching_ratio` and `total`. Intermediate also records `pileup_window`,
`mass_binning` and `iterations` as checks. Its `variation_shifts.txt`
lists the signed changes and accepted step 5 bootstrap fits.

## 1. Statistical uncertainty

It has three parts, all inside the errors of the cross-section histograms.

1. **Pair counts.** The yield of a bin is S = W_win − R·W_out (sums of the pileup weights
   inside and outside the mass window); its error from the counts is
   √(Σw²(win) + R²·Σw²(out)). Step 5.
2. **The sideband ratio R.** R comes from one fit of all pairs with the nominal background
   shape. Its statistical uncertainty σ_R is obtained by bootstrap: the pairs are resampled
   1000 times (each pair enters a resample a Poisson(1) number of times), the fit is repeated,
   and σ_R is half of the interval holding the central 68% of the R values. (W_out·σ_R)² is
   added to the variance of every bin. R is the same for all bins, so this part is common to
   them. For the outer samples the sum adds this contribution linearly.
   The coherent sum estimates it with the bin-by-bin efficiency and
   neglects migration covariances. Intermediate step 18 propagates the
   full data covariance with the Jacobian at fixed response. Step 19
   sums the resulting covariance matrix, including the off-diagonal
   terms (bin correlation +0.226). The joint fit uses diagonal errors.

   | | R | 68% interval | σ_R | W_out·σ_R |
   |---|---|---|---|---|
   | coherent | 0.0870 | 0.052 – 0.117 | 0.033 | 2.0 pairs of 38.7 |
   | intermediate | 0.0742 | 0.0526 – 0.0911 | 0.0193 | 1.31 pairs of 16.96 |
   | incoherent | 0.1364 | 0.103 – 0.157 | 0.027 | 8.3 pairs of 319.9 |

3. **MC statistics**, in the bin-by-bin correction. The unfolded results carry the data errors
   only.

## 2. The rule for a variation

A variation is a named setting in `cuts.h`; `./run.sh <name>` recomputes the affected
steps, including calibrations that depend on the varied cut (section 5).

For a source with several variations, first evaluate each variation on the
observable of interest. Then choose the largest eligible magnitude for that
source. The same variation may dominate several bins, or different variations
may set the envelope in different bins.

| Observable | Assignment |
|---|---|
| Integrated cross section | Sum each varied spectrum with its bin widths, then compare with the nominal integral. For integrated cut tests use diagonal errors in quadrature. The quoted statistical error includes the common sideband contribution. |
| dσ/dpT and dσ/dpT² | Evaluate the signed fractional change of each pT bin using `PtSystematics.h`. Changing from ΔpT to Δ(pT²) cancels in this ratio. The overlap comes directly from the joint fit. |
| dσ/dy | Apply the same rules per y bin as for pT. The fit gives no rapidity decomposition, so each y bin takes the sample-wide downward overlap. |
| Woods–Saxon radius and incoherent slope | Refit each full signed variation. Apply the test to the parameter shift itself. The envelope of point errors does not supply a covariance matrix. |

### Differential assignments

| Sources | What enters each bin | Reason |
|---|---|---|
| nhits, χ²_KK and applicable χ²_ππ | Barlow test in that bin | Track acceptance and PID separation vary with kaon momentum. |
| Mass window | Larger absolute change from the two windows | Pairs move between window and sideband. The resolution and background fraction can vary across the spectrum. |
| Signal shape, fit range, yield method | Full difference per source and bin | A shift in the common background ratio changes the subtracted yield by −W_out,i ΔR. The sideband count and signal yield differ by bin. |
| Correction method | Switch 1-D correction. In each outer sample also test 2-D bin by bin and take the larger change | Migration and the distribution in rapidity inside a pT bin affect the two methods differently. |
| Generated pT spectrum | Full difference in each bin | Reweighting changes the efficiency and response within the bin. |
| Overlap | Outer samples only, downward by the larger prediction in each bin | The other production process can add counts. No subtraction is made. |
| N_prim, vertex selections, pileup map, BBC veto and efficiencies | One relative assignment within each sample | These terms describe the collision environment, vertex distribution and event selection. The veto test adds no uncertainty beyond ε_BBC. |
| Coherent PID efficiency and branching ratio | +2% one-sided count limit and ±1.0% decay normalization | These are sample-wide factors. The χ² cut tests are separate. |

The figures show marginal errors. Retain the individual varied spectra in
`sources/` for signed comparisons. The method tags `@yield`, `@correction` and
`@correction2d` select spectra in the nominal file. They change the yield
extraction, switch the one-dimensional correction, or project the corrected
two-dimensional cells, respectively. Only the outer samples use `@correction2d`.

**Cut variations (the sample changes): Barlow test.**
For the observable x and statistical errors e, Δ = x_var − x_nom, σ_Δ² = |e_var² − e_nom²| and the ratio is |Δ|/σ_Δ.

| ratio | meaning | assigned |
|---|---|---|
| ≤ 1 | pass | nothing |
| > 2 | fail | √(Δ² − σ_Δ²) |
| 1 < ratio ≤ 2 | grey | zero for the track and PID tests. Any independent assignment for an event selection is specified in the source table |

A zero σ_Δ gives no defined ratio and no Barlow contribution. When the
subset assumption is inadequate, use the decision for that source. The
coherent N_prim check uses the observed and expected failing counts. For
the coherent vertex-z check nearly equal statistical errors make the ratio
unstable. The mass window uses the full shift.

**Same events analysed another way** (fit range, bin fits against sideband, unfolding against
bin by bin, signal template, generated shapes): the **full difference** |Δ|, with no test and
nothing subtracted, because there is no changed sample whose fluctuation could be compared.

A source with several variations takes the largest one. Sources are added in quadrature,
separately upwards and downwards.

## 3. Every source

Values are relative uncertainties of the integrated cross section.

| source | coherent | intermediate | incoherent | treatment |
|---|---|---|---|---|
| N_prim cut | 4.38% | 4.38% | 4.38% | common scale from incoherent |
| vertex r | 2.8% | 0 | 3.9% | full / check / Barlow |
| vertex z | 0 | 0 | 0 | check |
| nhits | 0 | 0 | 0 | Barlow |
| χ²_KK | 0 | 0 | 2.4% | Barlow |
| χ²_ππ | — | 0 | 0 | Barlow |
| BBC veto | 0 | 0 | 0 | check |
| mass window | 2.2% | 7.9% | 1.7% | full |
| signal shape | 1.3% | 1.8% | 0.8% | full |
| fit range | 1.6% | 2.2% | 0.3% | full |
| yield method | 3.3% | 5.9% | 1.7% | full |
| correction method | 0.8% | 1.8% | 0.1% | full |
| background shape | 0 | 0 | 0 | within the statistical uncertainty |
| pileup weight | 3.1% | 2.7% | 2.7% | map and closure |
| generated pT shape | 0.0% | 0.1% | 0.3% | full |
| generated rapidity shape | 0 | — | 0 | check |
| overlap | −1.45% | — | −0.225% | joint fit, downward only |
| ε_BBC | 0.5% | 2.8% | 1.9% | step 8 |
| ε_Vz | 0.1% | 0.1% | 0.1% | step 7 |
| kaon PID | +2.0% | — | — | coherent count limit |
| branching ratio | 1.0% | 1.0% | 1.0% | PDG |
| **total** | **+7.9 −7.8%** | **±12.0%** | **±7.7%** | in quadrature |

### N_prim cut (exactly two primary tracks in the event)

Variation `no_nprim2`: the cut is dropped in data and MC and f_Nprim = 1.

| | shift | ratio |
|---|---|---|
| coherent | −14.9% | 1.89 (grey) |
| intermediate | −6.2% | 0.42 (pass) |
| incoherent | −4.84% | 2.36 (fail) |

The cut loses good events to extra tracks from other collisions (pileup). The correction
(MC efficiency times f_Nprim) expects that loss to be about 14 to 15% in the outer samples. The φ
data lose less: about 11% in the incoherent sample, and 2 of 56 pairs (3.6%) in the coherent
mass window, where 7.7 are expected.

**Decision.** We model the random pileup mismatch as common to all three samples. The incoherent sample measures it with
eight times the pairs: √(4.838² − 2.053²) = **4.38%**. The coherent shift is compatible with that value
(with a 4-point mismatch about 5 failing pairs are expected, 2 are seen: 1.3σ). The same 4.38%
is used for all three samples. The central values are not changed. The Barlow formula is not
trusted for the coherent case, because the events barely change and only the correction does.
Step 09 weights both pass and fail by the step 11 run/ZDC and generated vertex maps. The stored 0.015 on f_Nprim is not added to the cut uncertainty. The common Barlow result is recorded in PtSystematics.h and checked against the incoherent result by run_systematics.sh. The common-scale assumption
refers to random extra tracks on other vertices. With a fixed coherent ρ⁰
data efficiency, evaluating the embedding factor in separate incoherent pT
bins changes each cross section by at most 0.41%. This checks the embedding
contribution only. The control is implemented in `incoherent/check_nprim_pt.C`.

### Vertex r

For `vr3` (vr ≤ 3 cm in place of 5) the coherent shift is +2.8%
(full difference) and the incoherent shift is +4.4% (ratio 2.17, fail).
Intermediate gives −4.47% (ratio 0.30, pass). It is a check with zero
assignment for that cross section. The common fit refits all three
varied spectra together.

The vr distributions of data and embedding agree
(`plots/mc/vr_data_<sample>.pdf`): the pairs with 3 < vr ≤ 5 cm are 17 ± 6% (data) against 15.9%
(embedding) for coherent, and 6.1 ± 1.3% against 5.3% for incoherent. The yield shift also includes the changes in the calibration.

Where the shift comes from (yields recomputed step by step, divided by the loss of the embedding):

| contribution | coherent | incoherent |
|---|---|---|
| pairs removed, data against embedding (nominal map and R) | −1.5% | −0.8% |
| pileup map rebuilt with ρ⁰ at vr ≤ 3 cm (in-time fraction higher by 1.4–3.9 points) | +2.8% | +1.8% |
| R refitted (coherent 0.087 → 0.068, incoherent 0.136 → 0.107) | +3.3% | +2.9% |
| other recalibrations | −1.8% | +0.5% |
| variation | +2.8% | +4.4% |

**Assignment.** Incoherent √(4.4² − 2.0²) = **3.9%**; coherent full
difference **2.8%**. The larger part of the shift is the movement of R between two overlapping
samples, which is statistical and which the Barlow formula does not account for, so the value
partly counts σ_R twice. This is accepted: R stays refitted in every variation (it belongs to
the sample it is fitted on), and the analysis is not limited by systematics. Holding R at its
nominal value for the vertex and nhits variations was considered and not done; it would give
about +1.5% (incoherent vr3) and −0.4% (coherent vr3), but about −8.8% for coherent vz35.
In all cut variations the refitted R is within about 1 σ_R of the nominal one.

### Vertex z

Variations `vz35` (|vz + 5| ≤ 35 cm) and `vz100` (|vz| ≤ 100 cm).

| | vz35 | ratio | vz100 | ratio |
|---|---|---|---|---|
| coherent | −5.8% | 1.89 | −1.7% | 0.45 |
| intermediate | −1.75% | 0.21 | −1.62% | 0.25 |
| incoherent | −0.5% | 0.26 | −1.9% | 1.18 (grey) |

**Decision: nothing assigned.** Coherent `vz35` is close to 2, but the formula is unreliable
for it: its error shrinks together with its value, which makes σ_Δ too small. Counting the pairs it removes directly: 3.7
(weighted, background subtracted) where the luminous region predicts 2.2, a 1σ change.
Incoherent `vz100` is grey with nothing independent supporting it; `vz35` passes.

### nhits

The nominal selection requires at least 20 hits. The integrated tests of
`nhits15` and `nhits25` pass for all three samples. Coherent shifts are 0.0%
and +9.4% (ratios 0.07 and 0.59), incoherent shifts are −0.05% and +2.1%
(0.18 and 0.73). Intermediate shifts are −0.03% and +11.67%
(0.04 and 0.45). No hit-count error enters any integral or rapidity bin.

Only the last incoherent pT bin (0.825–0.900 GeV/c) receives a contribution.
For `nhits25`, Δ = −10.07%, σ_Δ = 3.85% and the ratio is 2.61, giving 9.31%.
The coherent second-bin shift of +34.01% has σ_Δ = 29.87% and ratio 1.14.
It receives zero.

### χ²_KK and χ²_ππ (kaon PID cuts)

Coherent `chi2kk10` −0.4% (0.19), `chi2kk20` 0.0% (0.03): pass, **0**.
Intermediate `chi2kk8` and `chi2kk15` shift the integral by −0.42% and
+0.80% (0.09 and 0.58). The pion cuts leave both points unchanged.
Incoherent `chi2kk8` −2.5% (2.92, fail), `chi2kk15` +0.6% (0.54): **2.4%**.
Incoherent `chi2pipi10`, `chi2pipi20`: no pair has χ²_ππ between 10 and 20, **0**.

The 2.4% applies to the incoherent integral.
For pT, `chi2kk8` contributes 3.98% in bin 1 and 2.03% in bin 3
(ratios 2.04 and 3.95). All other PID cut assignments are zero.
The intermediate and incoherent PID maps use TOF kaons from the same runs and are rebuilt with
the cut. There is no independent map uncertainty. The coherent efficiency
limit uses 54 passing pairs and zero in the gap. It gives a common +2%
on the cross section separately from the cut test.

### BBC veto

Coherent (nominal: either side): `no_bbc_veto` −2.4% (0.42), `bbc_both_sides` −1.7% (0.31).
Intermediate uses both sides. `no_bbc_veto` gives +5.16% (0.87), `bbc_either_side` −2.10% (0.17).
Incoherent (nominal: both sides): `no_bbc_veto` −2.3% (1.67, grey), `bbc_either_side` +1.2% (0.26).

**Decision: nothing assigned.** The three treatments agree, and what is left of the choice of
veto is the uncertainty of the veto efficiency, which enters as ε_BBC (0.5%, 2.8% and 1.9%).
Assigning both would count it twice.

### Mass window

Variations `mass_narrow` (1.005–1.035) and `mass_wide` (0.995–1.045); nominal 1.00–1.04 GeV/c².
Coherent +2.2%, −0.3%. Intermediate −7.9%, +1.3%. Incoherent +1.7%, −1.1%.

The MC applies the same window to the reconstructed φ, so the window efficiency is corrected;
the variation tests whether the simulation has the right peak shape. It is not a subset (a pair
that leaves the window becomes a sideband pair), so no Barlow test: **full difference**.
The wide window sets the second coherent bin at 8.05%. The intermediate
assignments are 13.87% and 6.00%.

### Signal shape

Variation `signal_template`: the reconstructed mass distribution of the simulation (`rc_mass`
of the MC efficiency step of the nominal run) replaces the Voigtian in the fit that gives R and
in the 1-D bin fits. Only the peak position is free.

| | shift | χ²/ndf template | χ²/ndf Voigtian |
|---|---|---|---|
| coherent | +1.3% | 34.9/35 | 39.7/34 |
| intermediate | −1.8% | 23.8/35 | 23.7/34 |
| incoherent | −0.8% | 119.0/135 | 118.7/134 |

The full differences test the peak model. The window variation tests the efficiency of the simulated mass selection.

Related check: signal outside the mass window but inside the fit range is subtracted with
weight R in the sideband yield, and the efficiency does not do the same. In the simulation that
tail is 0.26% (coherent) and 1.8% (incoherent) of the signal in the window, so the effect is
R times that: 0.02% and 0.24%. Not corrected, and well below the entries above.

### Fit range

Variations `fitmax115`, `fitmax110` (nominal 1.2 GeV/c²): the same events, R refitted in a
shorter range. The full differences are 1.6% (coherent) and 0.3% (incoherent).
Intermediate uses only `fitmax115` (2.2%, 985/1000 bootstrap fits accepted).
The 1.10 endpoint leaves a short sideband (707/1000 accepted). It and the
20- and 30-bin mass histograms serve as stability checks.

### Yield method and correction method

The same events with another method, all taken from the nominal run.

**Yield method:** 1-D bin fits against the sideband yield, with the nominal correction of the
sample. The full shifts are −3.3% (coherent), −5.9% (intermediate) and +1.7% (incoherent).

**Correction method.** Use the largest absolute shift among the available alternatives.

| | coherent | intermediate | incoherent |
|---|---|---|---|
| nominal | 1-D unfolding, 3 iterations | 1-D unfolding, 1 iteration | 1-D bin by bin |
| 1-D bin by bin | −0.8% | −1.8% | nominal |
| 1-D unfolding | nominal | nominal | +0.1% |
| 2-D bin by bin (cells S/[rc/mc](pT, y), projected) | −0.3% | — | 0.0% |
| **assigned** | **0.8%** | **1.8%** | **0.1%** |

The outer samples store their corrected 2-D projections as `dsigma_*_sideband_binbybin2d`.
In the 30–50 MeV/c coherent bin, the 1-D and 2-D alternatives give −6.32%
and −16.16% relative to unfolding. The assignment is 16.16%. The neighbouring
2-D shifts are +8.90% and +10.55%. These signed shifts largely cancel in the
integral. In the last incoherent rapidity bin (0.3–0.5), the 2-D variation
gives −10.46% and the 1-D unfolding gives +0.04%, setting a 10.46% contribution.
Correcting each (pT,y) cell allows the efficiency to follow the
joint distribution. The shift also includes the change in migration treatment.

The closure, stress, prior and toy tests of the unfolding are check steps of the chains
(`check_unfolding_*.C` for the outer samples, R held fixed). The intermediate iteration checks (2–4) also carry no assignment.

### Background shape

The shape only enters through R, and the uncertainty of R is statistical (section 1). The
alternative shapes are compared with σ_R:

| shape | coherent, R | distance | incoherent, R | distance |
|---|---|---|---|---|
| q^a·e^(−bq), nominal | 0.0870 | | 0.1364 | |
| B₀(1 + aq) | 0.0976 | +0.3 σ_R | 0.1350 | −0.1 σ_R |
| q^a | 0.1178 | +0.9 σ_R | 0.1403 | +0.1 σ_R |
| √q·(1 + aq) | 0.1498 | +1.9 σ_R, **not used** | 0.1392 | +0.1 σ_R |

The intermediate nominal R is 0.0742. Linear, power and square-root-linear
backgrounds give 0.0614, 0.0787 and 0.0895 (−0.7, +0.2 and +0.8 σ_R).
The shapes in use are within σ_R and carry no additional assignment.

**√q·(1 + aq) is not used for coherent.** It fixes the rise at threshold to √q, the two-kaon
phase space. For coherent pairs the kaons near threshold are too soft to be reconstructed, so
the efficiency turns on at threshold and the measured background rises more slowly. The data
agree: with the exponent free (nominal shape) the fit gives a = 1.9, 68% range 1.4 to 2.9,
never below 0.5 in 2000 bootstrap resamples, and the √q fit is worse (χ² 42.8/35 against
39.7/34). For incoherent the shape stays in use: there a = 0.56 (0.28 to 1.07) and the √q fit
is as good as the nominal (χ² 118.7/135 against 118.7/134). The switch is `useSqrtTurnOnShape`
in each `cuts.h`.

### Pileup weight

The weight is the in-time fraction of same-half pairs in bins of |vz + 5|, measured with ρ⁰
(step 3). 91% of the coherent and 77% of the incoherent pairs in the mass window carry it, with
a mean weight of 0.80 and 0.84. Intermediate has 18 of 25 pairs (72%)
with mean weight 0.835. Its uncertainty comes from the last step of each chain
(`step19_pileup_uncertainty.C`, `step20_pileup_uncertainty.C`):

| part | how | coherent | intermediate | incoherent |
|---|---|---|---|---|
| statistics of the map | 500 toy maps, every vz bin moved independently within its error; RMS of the yield | 1.25% | 1.16% | 0.99% |
| bias of the method | pairs that must be in time (membrane-crossing or opposite-half) should give 1; the method gives c. The yield is recomputed with w/c; the change is the uncertainty | 2.9% | 2.49% | 2.5% |
| total | in quadrature | **3.1%** | **2.7%** | **2.7%** |

- Closure c = 0.969 ± 0.012 and 0.968 ± 0.012, 2.5σ below 1. Quoted as an uncertainty, not
  applied as a correction.
- The closure does not depend on the matching window of the method: 0.971, 0.969, 0.966 for
  1.5, 2 (nominal) and 2.5σ (`pileup_window15`, `pileup_window25`); the cross section moves by
  at most 0.55% in the outer samples and 0.63% in the intermediate sample.
- Check, not a number: the vz distribution of the weighted, sideband-subtracted φ candidates
  against the in-time luminous region. χ²/ndf = 12.3/8 with the weight and 15.4/8 without
  (coherent), 25.1/8 and 23.9/8 (intermediate), 6.3/8 and 6.6/8 (incoherent).
  Both intermediate distributions show tension with the luminous region.

### Generated pT shape of the MC

Coherent, `ptshape_phi`: the slope fitted to the φ data (385, step 13) in place of the ρ⁰ slope
(411); c and s unchanged.
Incoherent, `ptshape_low`, `ptshape_high`: the bounds of the slope fitted to the φ data itself
(3.08 and 3.71 around 3.39, step 15).

**Intermediate prior.** Step 14 takes the [11-point fit](combined/reference_11pt/README.md)
to the two outer samples. It retains the coherent interference term and
uses the exponential incoherent shape (b = 3.3952 (GeV/c)⁻²).
`ptshape_dipole` changes both the response and initial prior to the 11-point
dipole fit (Q₀² = 0.7912 (GeV/c)²). The shifts are −0.81% and +1.55%
(−0.10% integrated). Flat pT and the step 15 scan minimum are checks.
That scan fits the same two bins with zero degrees of freedom. Its slope
uncertainty is excluded from the check. The 13-point fit feeds neither prior.

**Incoherent prior.** In incoherent
production the photon interacts with a single nucleon, and the slope depends on the vector
meson (HERA); the ρ⁰ cannot stand in for the φ. For coherent production the nucleus sets the
shape, so the ρ⁰ shape is valid there. The incoherent ρ⁰ slope (3.84, step 14) is a reference only. The alternative
unfolding prior uses the upper bound of the φ slope.

The prior uncertainty spans 0.09–0.49% in coherent pT bins and 0.13–0.47%
in incoherent pT bins. The corresponding ranges in y are 0.49–0.76% and
2.77–2.97%. Each rapidity bin integrates over a broad range of efficiencies.

### Generated rapidity shape of the MC

The outer samples use `yshape_data` to check a reweighting from flat
rapidity to 1 + a·y². Fits to dσ/dy give a = −1.24 ± 2.30 (coherent)
and 0.74 ± 0.98 (incoherent). Both are compatible with flat. The check
carries no assignment. The intermediate sample has one rapidity interval.

### Joint fit and overlap

`combined/joint_fit.C` compares the 13 values of dσ/dpT² with bin averages
of the sum of coherent and incoherent production. The fit uses the diagonal
statistical errors of 4 coherent, 2 inclusive intermediate and 7 incoherent
points. The rapidity spectra do not enter.

    A_coh · |F_WS(R, a = 0.535 fm)|² · [1 − c·exp(−pT²/2s²)] + incoherent

R is the Woods–Saxon half-density radius. The suppression accounts for
destructive interference at low pT. Coherent ρ⁰ step 12 supplies the fixed
c = 0.9137 and s = 20.53 MeV/c. The nominal incoherent term is A_inc·exp(−b·pT²).
The alternative is A_inc/(1 + pT²/Q₀²)⁴. The photon pT is not folded in.

| 13-point fit | exponential | dipole |
|---|---|---|
| R [fm] | 6.980 ± 0.770 | 7.025 ± 0.736 |
| incoherent parameter | b = 3.327 ± 0.292 (GeV/c)⁻² | Q₀² = 0.841 ± 0.098 (GeV/c)² |
| χ²/ndf | 3.01/9 | 4.81/9 |

The nominal predictions in the intermediate bins are 2.5015 and 1.1011
mb/(GeV/c)², with pulls of +0.67 and −0.74. Omitting low-pT suppression
in a comparison fit gives χ²/ndf = 5.55/9 and R = 6.03 ± 0.57 fm.
For comparison, the frozen 11-point exponential fit used for the intermediate
response gives R = 7.204 ± 0.803 fm, b = 3.395 ± 0.314 (GeV/c)⁻² and
χ²/ndf = 1.87/7.

| Fraction of the other process | exponential | dipole |
|---|---|---|
| integrated coherent sample | 1.22% | 1.45% |
| coherent pT bins, in order | 0.81, 0.58, 0.84, 2.60% | 0.95, 0.69, 1.00, 3.11% |
| integrated incoherent sample | 0.220% | 0.225% |
| first incoherent bin | 0.668% | 0.667% |

The pT intervals are disjoint. Overlap here means the contribution of
the other production process in a component measurement. Take the larger
prediction in each outer bin as a downward uncertainty and leave its
central value unchanged. Apply the integrated downward fractions, 1.45%
and 0.225%, to the outer rapidity spectra. The two intermediate points
measure both processes together and carry no overlap uncertainty.

### Fit band and uncertainties on R and b

    R = 6.98 ± 0.77 (stat) ± 0.79 (syst) ± 0.08 (c, s) fm
    b = 3.33 ± 0.29 (stat) ± 0.24 (syst) ± 0.0006 (c, s) (GeV/c)⁻²

**Statistical band.** Factor the covariance of the four fit parameters
(A_coh, R, A_inc, b) as V = L·Lᵀ. Draw 1000 sets p + L·z for independent
standard normal z with a fixed seed, evaluating the same draws at every
pT². The correlations of A_coh with R and A_inc with b are +0.787 and
+0.891. The 16th and 84th percentiles define the pointwise band. The fit
report gives bands with and without the c and s errors. The plotted band
includes c and s. The systematic errors from variations are quoted separately.

**Interference.** Refit at c ± 0.0072 and s ± 1 MeV/c. The shifts in R
are 0.010 and 0.077 fm. In quadrature these give 0.077 fm and the
corresponding b uncertainty is 0.0006 (GeV/c)⁻². For the band, vary c and s
in each draw with the corresponding shifts of the fitted parameters.

**Systematic refits.** Use full signed variation spectra, keeping common
variations together across the three regions. The fit tests the shifts
of R and b themselves. Take the largest eligible contribution per source
for each parameter and combine sources in quadrature. The complete set of
refits is in `combined/output/joint_fit_variations.tsv` and `joint_fit.txt`.

| source | R [fm] | b [(GeV/c)⁻²] | treatment |
|---|---|---|---|
| N_prim cut | 0 | 0 | diagnostic refit, shared normalization |
| vertex r | 0.722 | 0.073 | full common `vr3` shift |
| vertex z | 0 | 0 | check |
| nhits | 0 | 0.208 | Barlow |
| χ²_KK | 0 | 0.069 | Barlow |
| χ²_ππ | 0 | 0 | Barlow |
| BBC veto | 0 | 0 | check |
| mass window | 0.217 | 0.053 | full |
| signal shape | 0.005 | 0.004 | full |
| fit range | 0.117 | 0.012 | 1.15 in all three, 1.10 in outer samples only |
| yield method | 0.068 | 0.049 | full |
| correction method | 0.167 | 0.025 | switch 1-D correction in all three or 2-D in both outer samples |
| background shape | 0 | 0 | check |
| pileup window | 0.017 | 0.003 | full, 1.5σ and 2.5σ |
| generated pT shape | 0.005 | 0.006 | largest of separate φ, dipole and slope-bound tests |
| generated y shape | 0 | 0 | check |
| incoherent form | 0.045 | — | dipole versus exponential in the fit |
| **total** | **0.786** | **0.243** | in quadrature |

- The diagnostic `no_nprim2` refit shifts R by +0.034 fm and b by +0.094
  (GeV/c)⁻² (ratios 0.17 and 2.74). The assigned N_prim uncertainty is a
  common 4.38% scale. Both free amplitudes absorb it, so it contributes
  zero to R and b. The parameter budget also excludes the normalization
  assignments from ε_BBC, ε_Vz, the coherent PID count and the branching ratio.
- `vr3` moves all three input spectra in the common refit. Its full shift
  sets the largest contribution to R. It remains a check for the
  intermediate cross section itself.
- For `nhits25` the R shift is +1.07 fm (ratio 1.25, grey). The b shift
  is +0.23 (GeV/c)⁻² (ratio 2.28, fail). The tight χ²_KK test also fails
  for b (ratio 2.26). Both b contributions use the Barlow subtraction.

### ε_BBC, ε_Vz, kaon PID, branching ratio

| source | value | where |
|---|---|---|
| ε_BBC | coherent 0.826 ± 0.004 (0.5%), intermediate 0.975 ± 0.027 (2.8%), incoherent 0.955 ± 0.018 (1.9%) | step 8: Söding fit of the ρ⁰ pairs passing and rejected by the veto, in the pT range of the sample |
| ε_Vz | coherent 0.9596 ± 0.0010, intermediate and incoherent 0.9591 ± 0.0014 | Step 7 measures the fraction of the in-time luminous region inside the vz window. The uncertainty is the largest difference among the four fits. |
| kaon PID, coherent | 1.00 −0.02, so +2.0% on the cross section | step 15: count of pairs above the χ²_KK cut |
| kaon PID, intermediate and incoherent | no entry | the PID map is taken as correct |
| branching ratio | 0.491 ± 0.005 (1.0%) | PDG |

## 4. Common normalization and fixed inputs

- **Tracking efficiency and luminosity** contribute 5% per reconstructed kaon pair and 10%, respectively. These independent contributions combine in quadrature. The common scale is fully correlated across bins and samples, with covariance (0.05² + 0.10²) × σᵢ × σⱼ. The systematic totals and boxes exclude this term. See `CrossSectionScale.h`.
- **MC run and ZDC-rate event weight:** taken as the best description, not varied.
- **Intermediate and incoherent PID maps** are taken as correct (TOF kaons of the same runs).
- **zdcmb trigger:** assumed 100% efficient.
- **Decay-angle distribution of the MC:** set aside for now. The coherent efficiency falls to zero above |cos θ| = 0.6 (`plots/mc/decay_angle_efficiency_coherent.pdf`), so the coherent cross section is proportional to the fraction of decays that the assumed sin²θ distribution puts across the beam.

## 5. What a variation regenerates

| cut | where it is applied |
|---|---|
| vertex z | data skim; MC; the pileup map is rebuilt over the new window; ε_Vz for the new window; N_prim factor; MC vz weight |
| vertex r | data skim; MC (reconstructed vertex); pileup map (ρ⁰ reselected); N_prim factor; ρ⁰ pT shape. Not in ε_Vz (its own vr < 3 variant is inside the error of ε_Vz) |
| nhits | data skim; MC (nHitsFit ≥ cut + 1); pileup map (ρ⁰ reselected); N_prim factor; PID map donors |
| χ²_KK, χ²_ππ | Data skim. The intermediate and incoherent chains rebuild the PID map, the pass probability of every MC pair and the efficiency. The coherent chain recounts the PID efficiency |
| mass window, fit range | yields (R refitted and re-bootstrapped); MC window |
| BBC veto | data skim; MC; ρ⁰ samples of the calibration steps; ε_BBC of the chosen veto |
| N_prim cut | data skim; MC; f_Nprim = 1. The pileup weight is taken as independent of it |
| signal template, rapidity shape | read the template and dσ/dy of the **nominal** run, so nominal must exist first |

## 6. Scope and limitations

- **N_prim factor with the both-sides veto:** its data tuple (`data/rho-pipi-mudst-pileup.root`)
  was skimmed with the either-side veto. In the intermediate and incoherent chains only the embedding side of
  f_Nprim follows the veto.
- **Coherent rapidity shape:** not assigned, because the data cannot measure the slope
  (a = −1.24 ± 2.30). If a prediction for dσ/dy becomes available, the MC can be reweighted to
  it with the same variation.
- **The incoherent result includes φ production with nucleon dissociation** (the both-sides
  veto keeps one-sided forward activity); it is not separated.
- **Unfolded coherent result:** the bins are correlated through the migration (neighbours +0.2
  to +0.3, bins further apart −0.3 to −0.1). The quoted errors are the diagonal ones and the
  bins are treated as independent in the sum and in the combined fit; in the sum the
  correlations nearly cancel. The common R part is added linearly in the sums. The statistics
  of the response matrix are not in the errors (below 1%).
