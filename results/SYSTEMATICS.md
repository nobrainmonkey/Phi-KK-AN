# Uncertainties: every source, its value, and the decision behind it

This file is the record of how every uncertainty of the φ → K⁺K⁻ cross sections is obtained.
The numbers are produced by `coherent/systematics.C` and `incoherent/systematics.C`; the same
decisions are written, source by source, in the table at the top of those macros.
State: 2026-12-03.

## Result

| | σ(|y| < 0.5) | statistical | systematic |
|---|---|---|---|
| coherent, pT ≤ 0.1 GeV/c | 1.006 mb | ± 0.168 (16.7%) | +0.078 −0.077 (+7.8 −7.7%) |
| incoherent, 0.3 < pT < 0.9 GeV/c | 0.263 mb | ± 0.018 (6.9%) | ± 0.020 (7.5%) |

**Nominal method per sample (decision of 2026-12-03).** Coherent: sideband yield, 1-D unfolding
with 3 iterations, bins treated as independent (the coherent pT bins migrate: 46 to 72% of the
selected pairs stay in their generated bin). Incoherent: sideband yield, 1-D bin by bin (87 to
99% stay; no migration to unfold). The choice is `correctionMethod` in each `cuts.h`;
`systematics.C` and `combined/joint_fit.C` read it from the nominal `cross_section.root`.

Not in these numbers: tracking efficiency and luminosity. They are global uncertainties that
are assigned by hand (`globalTracking`, `globalLuminosity` at the top of `systematics.C`,
currently 0).

Every bin of dσ/dpT, dσ/dpT² and dσ/dy with both uncertainties:
`combined/output/final_results.txt`.

## How to run

```bash
./run_systematics.sh
```

It runs the nominal chain of both samples, every variation, `combined/joint_fit.C`,
`<sample>/systematics.C` and `combined/final_plots.C`. Single pieces, after the variations exist:

```bash
cd combined && root -l -b -q joint_fit.C
cd ../incoherent && root -l -b -q systematics.C
cd ../coherent && root -l -b -q systematics.C
cd ../combined && root -l -b -q final_plots.C
```

## Where the numbers are stored

| file | content |
|---|---|
| `<sample>/output/systematics/systematics.txt` | part 1: every variation with its test; part 2: every source with its value and decision; part 3: totals and every bin |
| `<sample>/output/systematics/systematics.root` | `dsigma_dpt`, `dsigma_dpt2`, `dsigma_dy` (TH1D, statistical errors) and `<name>_syst` (TGraphAsymmErrors, systematic). For every source: `rel_up_<tag>_pt`, `rel_down_<tag>_pt`, `rel_up_<tag>_y`, `rel_down_<tag>_y`; totals `rel_up_total_*`, `rel_down_total_*` |
| `<sample>/output/systematics/sources/<tag>.root` | **one file per source**: `rel_up_pt`, `rel_down_pt`, `rel_up_y`, `rel_down_y` (relative uncertainty per bin), `up`, `down`, `treatment` (TParameter), `decision`, `source` (TNamed, the text of the decision), and the cross sections of nominal and of every variation of that source (`dsigma_dpt_<variation>` and so on) |
| `<sample>/output/systematics/systematics_bands.pdf` | cross sections with statistical bars and the systematic band; dσ/dpT² in linear and log scale |
| `<sample>/output/systematics/systematics_sources.pdf` | every source on its own |
| `combined/output/joint_fit.*` | the combined fit: R and b with statistical and systematic errors, the 68% bands of the curve (`band_*`), the fit of every variation (`variation_R`, `variation_slope`), and the overlap of the two samples |
| `combined/output/final_*.pdf` | final plots: dσ/dpT² (log, with the fit; linear), dσ/dpT, dσ/dy; `final_dpt2_*_theory.pdf` the same with the bSat curves of `combined/theory/` |

Tags: `nprim_cut`, `vertex_r`, `vertex_z`, `nhits`, `chi2_kk`, `chi2_pipi` (incoherent),
`bbc_veto`, `mass_window`, `signal_shape`, `fit_range`, `yield_method`, `correction_method`,
`background_shape`, `pileup_weight`, `generated_pt_shape`, `generated_y_shape`,
`incoherent_overlap` (coherent) or `coherent_overlap` (incoherent), `eps_bbc`, `eps_vz`,
`kaon_pid` (coherent), `branching_ratio`, `total`.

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
   them: in the sum over the bins it is added linearly (cross-section step), for the sideband
   yield with the bin-by-bin correction. The fit covariance is not used: for the coherent sample
   it gives 0.087 ± 0.226. Step 5.

   | | R | 68% interval | σ_R | W_out·σ_R |
   |---|---|---|---|---|
   | coherent | 0.0870 | 0.052 – 0.117 | 0.033 | 2.0 pairs of 38.7 |
   | incoherent | 0.1364 | 0.103 – 0.157 | 0.027 | 8.3 pairs of 319.9 |

3. **MC statistics**, in the bin-by-bin correction. The unfolded results carry the data errors
   only.

## 2. The rule for a variation

A variation is a named setting in `cuts.h`; `./run.sh <name>` redoes the whole chain with it,
including every calibration that depends on the varied cut (section 5).

Everything is evaluated on the **integrated cross section** (sum of the pT bins, sideband yield,
nominal correction of the sample: unfolding for coherent, bin by bin for incoherent) and applied as the **same relative uncertainty to every bin**. Per-bin
tests are too noisy to decide anything bin by bin (in the incoherent sample they gave 9% to 18%
per pT bin where the integral gives 7%). Two exceptions: the overlap with the other sample, which
the combined fit gives per pT bin, and the generated pT shape, which is evaluated separately for
the pT and the y projection (see that source).

**Cut variations (the sample changes): Barlow test.**
Δ = σ_var − σ_nom, σ_Δ² = |σ²_var − σ²_nom|, ratio = |Δ|/σ_Δ.

| ratio | meaning | assigned |
|---|---|---|
| ≤ 1 | pass | nothing |
| > 2 | fail | √(Δ² − σ_Δ²) |
| 1 to 2 | grey | only if something independent supports it: the other sample moves the same way, or the mechanism is seen directly. Decided by hand, written in the table |

**Where the formula does not apply**, the shift is judged directly: when the events stay the
same and only the correction changes (N_prim cut), when the varied sample is not a subset (mass
window), or when the two errors are nearly equal so that σ_Δ is a difference of two almost equal
numbers.

**Same events analysed another way** (fit range, bin fits against sideband, unfolding against
bin by bin, signal template, generated shapes): the **full difference** |Δ|, with no test and
nothing subtracted, because there is no changed sample whose fluctuation could be compared.

A source with several variations takes the largest one. Sources are added in quadrature,
separately upwards and downwards.

## 3. Every source

Values are relative uncertainties of the integrated cross section.

| source | coherent | incoherent | treatment |
|---|---|---|---|
| N_prim cut | 4.1% | 4.1% | fixed / Barlow |
| vertex r | 2.8% | 3.9% | full / Barlow |
| vertex z | 0 | 0 | none, by decision |
| nhits | 0 | 0 | Barlow |
| χ²_KK | 0 | 2.4% | Barlow |
| χ²_ππ | | 0 | Barlow |
| BBC veto | 0 | 0 | none, by decision |
| mass window | 2.2% | 1.7% | full |
| signal shape | 1.3% | 0.8% | full |
| fit range | 1.6% | 0.3% | full |
| yield method | 3.3% | 1.7% | full |
| correction method | 0.8% | 0.1% | full, larger of two alternatives |
| background shape | 0 | 0 | none: inside the statistical error |
| pileup weight | 3.1% | 2.7% | its own step |
| generated pT shape | 0.0% (0.6% in dσ/dy) | 0.3% (2.8% in dσ/dy) | full, per projection |
| generated rapidity shape | 0 | 0 | dropped, by decision |
| overlap with the other sample | −1.6% | −0.24% | combined fit, one-sided |
| ε_BBC | 0.5% | 1.9% | error from step 8 |
| ε_Vz | 0.1% | 0.1% | error from step 7 |
| kaon PID | +2.0% | (taken as correct) | fixed, one-sided |
| branching ratio | 1.0% | 1.0% | PDG |
| **total** | **+7.8 −7.7%** | **±7.5%** | |

### N_prim cut (exactly two primary tracks in the event)

Variation `no_nprim2`: the cut is dropped in data and MC and f_Nprim = 1.

| | shift | ratio |
|---|---|---|
| coherent | −14.7% | 1.88 (grey) |
| incoherent | −4.6% | 2.28 (fail) |

The cut loses good events to extra tracks from other collisions (pileup). The correction
(MC efficiency times f_Nprim) expects that loss to be about 14 to 15% in both samples. The φ
data lose less: about 11% in the incoherent sample, and 2 of 56 pairs (3.6%) in the coherent
mass window, where 7.7 are expected.

**Decision.** Pileup tracks cannot depend on whether the event was coherent or incoherent, so
the data-MC mismatch must be the same in both samples. The incoherent sample measures it with
eight times the pairs: √(4.6² − 2.0²) = **4.1%**. The coherent shift is compatible with that value
(with a 4-point mismatch about 5 failing pairs are expected, 2 are seen: 1.3σ). The same 4.1%
is used for both samples. The central values are not changed. The Barlow formula is not
trusted for the coherent case, because the events barely change and only the correction does.
This replaces the 1.5% that was assigned to f_Nprim before.

### Vertex r

Variation `vr3` (vr ≤ 3 cm in place of 5): coherent +2.8% (full difference), incoherent +4.4%
(ratio 2.17, fail).

**Correction of 2026-12-03.** The earlier explanation ("the vertex is wider in r in the
simulation than in data") is wrong. The vr distributions of data and embedding agree
(`plots/mc/vr_data_<sample>.pdf`): the pairs with 3 < vr ≤ 5 cm are 17 ± 6% (data) against 15.9%
(embedding) for coherent, and 6.1 ± 1.3% against 5.3% for incoherent. The "pairs lost in data"
quoted before (12%, 1.6%) were ratios of the YIELDS of the two chain runs, which also contain
the recalibrations of the variation.

Where the shift comes from (yields recomputed step by step, divided by the loss of the embedding):

| contribution | coherent | incoherent |
|---|---|---|
| pairs removed, data against embedding (nominal map and R) | −1.5% | −0.8% |
| pileup map rebuilt with ρ⁰ at vr ≤ 3 cm (in-time fraction higher by 1.4–3.9 points) | +2.8% | +1.8% |
| R refitted (coherent 0.087 → 0.068, incoherent 0.136 → 0.107) | +3.3% | +2.9% |
| other recalibrations | −1.8% | +0.5% |
| variation | +2.8% | +4.4% |

**Decision (2026-12-03): keep.** Incoherent √(4.4² − 2.0²) = **3.9%**; coherent full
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
| coherent | −5.8% | 1.90 | −1.7% | 0.46 |
| incoherent | −0.5% | 0.25 | −1.9% | 1.20 (grey) |

**Decision: nothing assigned.** Coherent `vz35` is close to 2, but the formula is unreliable
for it: its error shrinks together with its value, which makes σ_Δ too small. Counting the pairs it removes directly: 3.7
(weighted, background subtracted) where the luminous region predicts 2.2, a 1σ change.
Incoherent `vz100` is grey with nothing independent supporting it; `vz35` passes.

### nhits

Variations `nhits15`, `nhits25` (nominal 20). Coherent: 0.0% (0.07), +9.4% (0.59). Incoherent:
−0.1% (0.18), +2.1% (0.73). All pass: **nothing assigned**. The +9.4% of coherent `nhits25` is
a subsample of 23.1 of the 38.7 pairs.

### χ²_KK and χ²_ππ (kaon PID cuts)

Coherent `chi2kk10` −0.4% (0.19), `chi2kk20` 0.0% (0.03): pass, **0**.
Incoherent `chi2kk8` −2.5% (2.92, fail), `chi2kk15` +0.6% (0.54): **2.4%**.
Incoherent `chi2pipi10`, `chi2pipi20`: no pair has χ²_ππ between 10 and 20, **0**.

The incoherent PID map (TOF kaons of the same runs) is taken as correct; the 2.4% is what the
tighter cut shows.

### BBC veto

Coherent (nominal: either side): `no_bbc_veto` −2.4% (0.42), `bbc_both_sides` −1.7% (0.31).
Incoherent (nominal: both sides): `no_bbc_veto` −2.3% (1.67, grey), `bbc_either_side` +1.2% (0.26).

**Decision: nothing assigned.** The three treatments agree, and what is left of the choice of
veto is the uncertainty of the veto efficiency, which enters as ε_BBC (0.5% and 1.9%).
Assigning both would count it twice.

### Mass window

Variations `mass_narrow` (1.005–1.035) and `mass_wide` (0.995–1.045); nominal 1.00–1.04 GeV/c².
Coherent +2.2%, −0.3%. Incoherent +1.7%, −1.1%.

The MC applies the same window to the reconstructed φ, so the window efficiency is corrected;
the variation tests whether the simulation has the right peak shape. It is not a subset (a pair
that leaves the window becomes a sideband pair), so no Barlow test: **full difference**, 2.2%
and 1.7%.

### Signal shape

Variation `signal_template`: the reconstructed mass distribution of the simulation (`rc_mass`
of the MC efficiency step of the nominal run) replaces the Voigtian in the fit that gives R and
in the 1-D bin fits. Only the peak position is free.

| | shift | χ²/ndf template | χ²/ndf Voigtian |
|---|---|---|---|
| coherent | +1.3% | 34.9/35 | 39.7/34 |
| incoherent | −0.8% | | |

**Full difference**: 1.3% and 0.8%. Kept next to the mass-window source: that one tests the
window efficiency of the simulation, this one the model of the peak in the fit.

Related check: signal outside the mass window but inside the fit range is subtracted with
weight R in the sideband yield, and the efficiency does not do the same. In the simulation that
tail is 0.26% (coherent) and 1.8% (incoherent) of the signal in the window, so the effect is
R times that: 0.02% and 0.24%. Not corrected, and well below the entries above.

### Fit range

Variations `fitmax115`, `fitmax110` (nominal 1.2 GeV/c²): the same events, R refitted in a
shorter range. **Full difference**: coherent 1.6%, incoherent 0.3%.

### Yield method and correction method

The same events with another method, all taken from the nominal run.

**Yield method:** 1-D bin fits against the sideband yield, with the nominal correction of the
sample: coherent −3.3%, incoherent +1.7%. **Full difference.**

**Correction method:** the nominal correction of the sample against the two alternatives; the
larger difference is assigned.

| | coherent | incoherent |
|---|---|---|
| nominal | 1-D unfolding, 3 iterations | 1-D bin by bin |
| 1-D bin by bin | −0.8% | |
| 1-D unfolding, 3 iterations | | +0.1% |
| 2-D bin by bin (cells S/[rc/mc](pT, y), projected) | −0.3% | 0.0% |
| **assigned** | **0.8%** | **0.1%** |

The 2-D bin by bin is written by the cross-section step as `dsigma_*_sideband_binbybin2d`.
The closure, stress, prior and toy tests of the unfolding are check steps of the chains
(`check_unfolding_*.C`, R held fixed); they are tests of the method and assign nothing.

### Background shape

The shape only enters through R, and the uncertainty of R is statistical (section 1). The
alternative shapes are compared with σ_R:

| shape | coherent, R | distance | incoherent, R | distance |
|---|---|---|---|---|
| q^a·e^(−bq), nominal | 0.0870 | | 0.1364 | |
| B₀(1 + aq) | 0.0976 | +0.3 σ_R | 0.1350 | −0.1 σ_R |
| q^a | 0.1178 | +0.9 σ_R | 0.1403 | +0.1 σ_R |
| √q·(1 + aq) | 0.1498 | +1.9 σ_R, **not used** | 0.1392 | +0.1 σ_R |

**Decision: nothing assigned**, the shapes in use are inside σ_R.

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
a mean weight of 0.80 and 0.84. Its uncertainty comes from the last step of each chain
(`step19_pileup_uncertainty.C`, `step20_pileup_uncertainty.C`):

| part | how | coherent | incoherent |
|---|---|---|---|
| statistics of the map | 500 toy maps, every vz bin moved independently within its error; RMS of the yield | 1.25% | 0.99% |
| bias of the method | pairs that must be in time (membrane-crossing or opposite-half) should give 1; the method gives c. The yield is recomputed with w/c; the change is the uncertainty | 2.9% | 2.5% |
| total | in quadrature | **3.1%** | **2.7%** |

- Closure c = 0.969 ± 0.012 and 0.968 ± 0.012, 2.5σ below 1. Quoted as an uncertainty, not
  applied as a correction.
- The closure does not depend on the matching window of the method: 0.971, 0.969, 0.966 for
  1.5, 2 (nominal) and 2.5σ (`pileup_window15`, `pileup_window25`); the cross section moves by
  at most 0.5%.
- Check, not a number: the vz distribution of the weighted, sideband-subtracted φ candidates
  against the in-time luminous region. χ²/ndf = 12.3/8 with the weight and 15.4/8 without
  (coherent); 6.3/8 and 6.6/8 (incoherent). It supports using a map measured with pions for
  kaons, with little power.

### Generated pT shape of the MC

Coherent, `ptshape_phi`: the slope fitted to the φ data (385, step 13) in place of the ρ⁰ slope
(411); c and s unchanged.
Incoherent, `ptshape_low`, `ptshape_high`: the bounds of the slope fitted to the φ data itself
(3.08 and 3.71 around 3.39, step 15).

**The ρ⁰ slope is not used for incoherent production (decision of 2026-12-02).** In incoherent
production the photon interacts with a single nucleon, and the slope depends on the vector
meson (HERA); the ρ⁰ cannot stand in for the φ. For coherent production the nucleus sets the
shape, so the ρ⁰ shape is valid there. The incoherent ρ⁰ slope (3.84, step 14) is fitted for
reference only and enters nothing: not the nominal result, not a variation, and since
2026-12-02 not the alternative prior of the unfolding either (that is now the upper bound of
the φ slope, folder `alt_response`).

**Evaluated per projection (decision of 2026-12-02).** A y bin integrates over the whole pT
range, across which the efficiency changes strongly, so it is more sensitive to the slope than a
pT bin. The source is the full difference, taken twice:

| | sum of the pT bins | sum of the y bins |
|---|---|---|
| coherent, `ptshape_phi` | 0.0% | +0.6% |
| incoherent, `ptshape_low` | −0.3% | −2.8% |
| incoherent, `ptshape_high` | +0.3% | +2.8% |
| **assigned, coherent** | **0.0%** (σ and pT bins) | **0.6%** (dσ/dy bins) |
| **assigned, incoherent** | **0.3%** (σ and pT bins) | **2.8%** (dσ/dy bins) |

The total systematic uncertainty of the incoherent dσ/dy bins becomes 8.0% (7.5% for σ and the
pT bins). `systematics.C` reads `sigma_from_y_sideband_binbybin` of the cross-section step for
the second column.

### Generated rapidity shape of the MC

**Dropped for both samples (decisions of 2026-12-01 and 2026-12-03).** The variation
`yshape_data` reweights the MC, generated flat in y, to 1 + a·y² with a fitted to the measured
dσ/dy: a = −1.24 ± 2.30 (coherent), 0.74 ± 0.98 (incoherent). Both are compatible with flat, so
the variation is what the central value of an unmeasured number does, not a known difference
between data and simulation. It stays defined in `cuts.h` (it shifted the coherent bin-by-bin
result by +4.0% and the incoherent one by −0.1%), but it is no longer a source.

### Overlap of the coherent and the incoherent sample

From the combined fit of dσ/dpT² of both samples (`combined/joint_fit.C`):

    A_coh · |F_WS(R, a = 0.535 fm)|² · [1 − c·exp(−pT²/2s²)] + incoherent

- |F_WS|²: Woods-Saxon form factor, R free.
- [1 − c·exp(−pT²/2s²)]: the suppression of coherent production at very low pT (the two nuclei
  interfere destructively). c = 0.914 and s = 20.5 MeV/c are fixed to the values measured with
  coherent ρ⁰ (step 12 of the coherent chain), the same the coherent MC is generated with; four
  coherent bins cannot determine them.
- incoherent: exponential A·exp(−b·pT²) or dipole A/(1 + pT²/Q₀²)⁴.

| | exponential | dipole |
|---|---|---|
| R [fm] | 7.20 ± 0.80 | 7.20 ± 0.80 |
| incoherent slope | b = 3.40 ± 0.31 (GeV/c)⁻² | Q₀² = 0.79 ± 0.10 (GeV/c)² |
| χ²/ndf | 1.9/7 | 3.0/7 |

Without the low-pT suppression the form factor alone is too high in the first coherent bin
(pT < 30 MeV/c) and too low in the next two: χ²/ndf = 4.7/7 and R = 5.97 ± 0.84 fm. That fit is
printed in `joint_fit.txt` for comparison only.

| | exponential | dipole | used |
|---|---|---|---|
| incoherent part in the coherent bins | 1.29% | 1.60% | −1.6% |
| per coherent pT bin | 0.8, 0.6, 0.9, 3.0% | 1.0, 0.7, 1.1, 3.7% | the larger |
| coherent part in the incoherent bins | 0.24% | 0.24% | −0.24% |
| in the first incoherent bin | 0.76% | 0.71% | the larger |

**Decision.** The larger of the two shapes, as a one-sided uncertainty (the measured cross
section can only be too high by it), per pT bin. No correction is applied.

Limits of this fit: c and s are taken from ρ⁰, not measured with φ; the transverse momentum of
the photon is not folded in; the range between the two samples (0.01 < pT² < 0.09) has no data,
so the curve there is the model, not a measurement.

### Combined fit: the band of the curve, and the uncertainties of R and b

All in `combined/joint_fit.C`; numbers in `combined/output/joint_fit.txt`. Nominal incoherent
shape: exponential.

    R_WS = 7.20 ± 0.80 (stat) ± 0.64 (syst) ± 0.08 (c, s) fm
    b    = 3.40 ± 0.31 (stat) ± 0.23 (syst) (GeV/c)⁻²

The fit uses the nominal spectra of the two samples (coherent unfolded, incoherent bin by bin)
with the points treated as independent.

R is the Woods-Saxon half-density radius (a = 0.535 fm fixed), not an rms radius.

**Statistical band of the curve.** The covariance matrix V of the four free parameters
(A_coh, R, A_inc, b) is factored, V = L·Lᵀ, and 1000 parameter sets p + L·z are drawn (z standard
normal, fixed seed). The same sets are used at every pT², so every sampled curve is a curve of
the model and the bands of the total, the coherent part and the incoherent part keep all
correlations (A_coh–R: +0.77; A_inc–b: +0.91; the two samples are uncorrelated). At each pT² the
band runs from the 16% to the 84% quantile, so it can be asymmetric. Size at the data points:
−19 to −23% and +13 to +22% in the first three coherent bins, −44% and +39% in the last one, 5–13% in the incoherent bins.
This follows the old fit (`~/phi-kk-results/combined_t_sys`, Cholesky sampling) with two changes:
quantiles in place of a symmetric half-width, and the same parameter sets at every pT².

**c and s.** Fixed in the fit, but uncertain: σ_c = 0.007 (error of the ρ⁰ fit), σ_s = 1 MeV/c
(how much s moves with the range of the ρ⁰ fit). The fit is repeated at c ± σ_c and s ± σ_s. This
moves R by 0.01 fm (c) and 0.08 fm (s), and b not at all. In the band every sampled set also gets
a random shift of c and s with the matching move of the fitted parameters; the band grows by
less than 1% of the curve. The ±0.08 fm on R is quoted separately.

**Systematic uncertainty of R and b.** The fit is repeated for every variation of the chains,
with that variation's cross sections (a cut that exists in both chains is varied in both). The
bins are **not** shifted independently (the old fit did that with 200 toys); a systematic effect
moves the whole spectrum of a variation together, and the refit keeps that.

**Decision (2026-12-02): every source is treated as it is for the cross sections**, so R and b
are consistent with them. Barlow test where the cross sections use it, full difference for
same-event variations and for vertex r, nothing where nothing is assigned to the cross sections
(vertex z, BBC veto, background shape). The largest variation of a source, sources in quadrature.
Uncertainties that only scale a whole sample (ε_BBC, ε_Vz, PID, branching ratio, luminosity,
tracking, and the N_prim 4.1%) change the amplitudes and not R or b, so they do not enter.

| source | on R [fm] | on b [(GeV/c)⁻²] | treatment |
|---|---|---|---|
| N_prim cut | 0 | 0 | Barlow, passes (for the cross sections it is a scale) |
| vertex r | 0.57 | 0.05 | full difference of vr3, as for the coherent cross section |
| vertex z | 0 | 0 | none, as for the cross sections |
| nhits | 0 | 0.19 | Barlow: nhits25 fails for b (Δ = +0.21, ratio 2.1); for R it is grey (Δ = +0.88, ratio 1.6) |
| χ²_KK | 0 | 0.10 | Barlow: the tight cut fails for b (Δ = −0.10), as it does for the incoherent cross section |
| χ²_ππ | 0 | 0 | Barlow, no pair affected |
| BBC veto | 0 | 0 | none, as for the cross sections |
| mass window | 0.22 | 0.05 | full difference |
| signal shape | 0.02 | 0.01 | full difference |
| fit range | 0.13 | 0.01 | full difference |
| yield method | 0.03 | 0.05 | full difference |
| correction method | 0.14 | 0.00 | full difference, larger of the two alternatives |
| background shape | 0 | 0 | none, as for the cross sections (inside the statistical errors through R of the sideband) |
| pileup window | 0.02 | 0.00 | full difference (1.5σ and 2.5σ windows) |
| generated pT shape | 0.00 | 0.01 | full difference |
| generated y shape | 0 | 0 | dropped, as for the cross sections |
| incoherent form of the fit | 0.00 | – | dipole against exponential |
| **total** | **0.64** | **0.23** | in quadrature |

Notes on this table:

- Sources with "none" are still refitted and printed in `joint_fit.txt`. What the formula alone
  would give for them: vertex z 0.11 on b, BBC veto 0.08 on b, background shape 0.09 on R (full
  difference). They are not assigned because nothing is assigned to these sources for the cross
  sections, not because of their size; with them b would have 0.27 in place of 0.23, and R 0.65
  in place of 0.64.
- nhits is the one source where R and b differ from the cross sections in outcome: the same
  Barlow test passes for both cross sections but fails for b with nhits25 (ratio 2.1, just over
  the line), so 0.19 is assigned to b. It is the largest term of b.
- nhits25 on R (Δ = +0.88 fm, ratio 1.6) is in the grey zone and not assigned. It is the largest
  shift of all and comes from the coherent sample losing pairs (the cross section moves by +9.4%
  with a ratio of 0.6).
- The band drawn on the plots is statistical (with c and s). The systematic uncertainty is quoted
  on R and b, not drawn as a band.
- `variation_R` and `variation_slope` in `joint_fit.root` hold the fitted value and error of
  every variation (one labelled bin each), so the table can be rebuilt.

### ε_BBC, ε_Vz, kaon PID, branching ratio

| source | value | where |
|---|---|---|
| ε_BBC | coherent 0.826 ± 0.004 (0.5%); incoherent 0.955 ± 0.018 (1.9%) | step 8: Söding fit of the ρ⁰ pairs passing and rejected by the veto, in the pT range of the sample |
| ε_Vz | 0.960 ± 0.001 | step 7: fraction of the in-time luminous region inside the vz window; largest difference among the four fits |
| kaon PID, coherent | 1.00 −0.02, so +2.0% on the cross section | step 15: count of pairs above the χ²_KK cut |
| kaon PID, incoherent | no entry | the PID map is taken as correct |
| branching ratio | 0.491 ± 0.005 (1.0%) | PDG |

## 4. Fixed by decision, and not varied

- **Tracking efficiency, luminosity:** global, assigned by hand.
- **MC run and ZDC-rate event weight:** taken as the best description, not varied.
- **Incoherent PID map:** taken as correct (TOF kaons of the same runs).
- **zdcmb trigger:** assumed 100% efficient.
- **Decay-angle distribution of the MC:** set aside for now. Note (2026-12-03): the coherent efficiency falls to zero above |cos θ| = 0.6 (`plots/mc/decay_angle_efficiency_coherent.pdf`), so the coherent cross section is proportional to the fraction of decays that the assumed sin²θ distribution puts across the beam.

## 5. What a variation regenerates

| cut | where it is applied |
|---|---|
| vertex z | data skim; MC; the pileup map is rebuilt over the new window; ε_Vz for the new window; N_prim factor; MC vz weight |
| vertex r | data skim; MC (reconstructed vertex); pileup map (ρ⁰ reselected); N_prim factor; ρ⁰ pT shape. Not in ε_Vz (its own vr < 3 variant is inside the error of ε_Vz) |
| nhits | data skim; MC (nHitsFit ≥ cut + 1); pileup map (ρ⁰ reselected); N_prim factor; PID map donors |
| χ²_KK, χ²_ππ | data skim; incoherent: the PID map, the pass probability of every MC pair and the efficiency are rebuilt; coherent: the PID efficiency is recounted |
| mass window, fit range | yields (R refitted and re-bootstrapped); MC window |
| BBC veto | data skim; MC; ρ⁰ samples of the calibration steps; ε_BBC of the chosen veto |
| N_prim cut | data skim; MC; f_Nprim = 1. The pileup weight is taken as independent of it |
| signal template, rapidity shape | read the template and dσ/dy of the **nominal** run, so nominal must exist first |

## 6. Open points

- **Tracking efficiency and luminosity** are to be set by hand.
- **N_prim factor with the both-sides veto:** its data tuple (`data/rho-pipi-mudst-pileup.root`)
  was skimmed with the either-side veto, so in the incoherent chain only the embedding side of
  f_Nprim follows the veto.
- **Coherent rapidity shape:** not assigned, because the data cannot measure the slope
  (a = −1.24 ± 2.30). If a prediction for dσ/dy becomes available, the MC can be reweighted to
  it with the same variation.
- **The incoherent result includes φ production with nucleon dissociation** (the both-sides
  veto keeps one-sided forward activity); it is not separated.
- **Combined fit, R and b:** nhits25 fails the Barlow test for b only just (ratio 2.1, 0.19
  assigned) and is in the grey zone for R (+0.88 fm, not assigned).
- **Unfolded coherent result:** the bins are correlated through the migration (neighbours +0.2
  to +0.3, bins further apart −0.3 to −0.1). The quoted errors are the diagonal ones and the
  bins are treated as independent in the sum and in the combined fit; in the sum the
  correlations nearly cancel. The common R part is added linearly in the sums. The statistics
  of the response matrix are not in the errors (below 1%).
