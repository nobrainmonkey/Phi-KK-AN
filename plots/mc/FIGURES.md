# Figures of the Monte Carlo section (plots/mc)

All figures use `../NoteStyle.h`, one panel per PDF. Run from this folder:

```bash
root -l -b -q 'fill_mc_histograms.C("coherent")'     # about 1 minute each; writes mc_histograms_<sample>.root/.txt
root -l -b -q 'fill_mc_histograms.C("incoherent")'
root -l -b -q draw_event_weights.C
root -l -b -q draw_validation.C
root -l -b -q draw_shapes.C
root -l -b -q draw_efficiency.C
root -l -b -q draw_unfolding.C
root -l -b -q draw_unfolding_checks.C                # needs the check steps of both chains, see section 6
root -l -b -q 'fill_mc_checks.C("coherent")'         # about 1 minute each; writes mc_checks_<sample>.root/.txt
root -l -b -q 'fill_mc_checks.C("incoherent")'
root -l -b -q draw_mc_checks.C
root -l -b -q 'vr_data.C("coherent")'                # after fill_mc_checks.C; writes vr_data_<sample>.pdf/.txt
root -l -b -q 'vr_data.C("incoherent")'
```

Style (2026-12-03): data are black filled circles, the fit, model or embedding is red, a second set is blue
with open markers, grey is for references. Nominal correction: coherent = 1-D unfolding with 3 iterations,
incoherent = 1-D bin by bin.

`fill_mc_histograms.C` loops once over the MC minitree and the data skim of `results/<sample>/` with the
nominal cuts and weights of the chain and fills what the chain does not save. Its sum of selected weights
agrees with the chain (`rc_pt`) to 1.00000 for both samples. The other macros only read ROOT files of the
chain and `mc_histograms_<sample>.root`. `<s>` below is `coherent` or `incoherent`. "Embedding, weighted" means:
event weight w_run,ZDC × w_Vz, generated-pT weight, and for incoherent the PID pass probability on selected pairs.
Numbers files: `mc_histograms_<s>.txt`, `validation_numbers.txt`, `shape_numbers.txt`, `efficiency_numbers.txt`, `unfolding_numbers.txt`, `vr_data_<s>.txt`.

## 1. Event weights (draw_event_weights.C)

| file | description | numbers |
|---|---|---|
| `run_zdc_weight_<s>.pdf` | Event weight w_run,ZDC of the embedded sample set in bins of run (one column per run, in time order) and ZDC coincidence rate (100 Hz). White: no embedded event. | 35 runs in 6 fills; 5.05% (coh) / 5.11% (inc) of the embedded events are not in the good-run data and get w = 0; 0.009% of the data are in bins without embedding |
| `weight_closure_rate.pdf` | Embedding over data against the ZDC coincidence rate, both sample sets, without (open) and with (filled) w_run,ZDC. Data: all good-run zdcmb events. Distributions normalized to unit area. | misplaced fraction ½Σ\|MC − data\|: rate 10.7% → 0.01% (coh), 10.3% → 0.01% (inc) |
| `weight_closure_fill.pdf` | Same against the fill (6 fills, in time order). | 6.8% → 0.00% (coh), 6.2% → 0.00% (inc) |
| `weight_closure_run.pdf` | Same against the run (35 runs, in time order). | 11.8% → 0.01% (coh), 11.3% → 0.01% (inc); n_eff/N = 0.842 (coh), 0.845 (inc) |
| `vz_generated_<s>.pdf` | Generated vertex z of the sample set: events generated with σ_z = 18.6 cm and 40 cm, their sum, the in-time luminous region (double Gaussian of the di-pion fit), and the embedding weighted with w_Vz. Dashed lines: the vertex window. Log scale. | fraction generated with 18.6 cm: 0.455 (coh), 0.454 (inc); luminous region μ1 = −5.45, σ1 = 18.5, μ2 = −2.9, σ2 = 32.4 cm, w2 = 0.169 |
| `vz_weight.pdf` | w_Vz = luminous region / generated mixture against generated vertex z, both sample sets (the curves coincide). | 1.32 at −5 cm, 0.49 / 0.52 at the window edges −50 / +40 cm |
| `vz_closure.pdf` | Weighted embedding over the luminous region against generated vertex z (5 cm bins), both sample sets. | inside the window max \|ratio − 1\| = 0.008 (coh), 0.005 (inc) in 1 cm bins; n_eff/N = 0.965 inside the window |

Further numbers: effective sample size with the full weight (event × pT), generated inside the vertex window: n_eff/N = 0.417 (coh), 0.698 (inc).
Selected pairs: 137 021 MC events (n_eff = 76 366) coherent; 3 635 230 (n_eff = 2 691 095) incoherent.

## 2. Validation against data (draw_validation.C)

Data = unlike-sign pairs of the data skim in the mass window with their pileup weight (44.1 weighted pairs coherent, 362.1 incoherent); they contain the background under the peak and the PID cuts. Embedding scaled to the data. χ² uses the data errors only (√Σw² of the bin), so bins with one or two pairs can dominate it; it is a guide, not a test.

| file | description | numbers |
|---|---|---|
| `mass_generated_<s>.pdf` | Generated mass of all generated pairs and of the selected pairs (unit area). | mean: all 1019.17 MeV; selected 1023.45 (coh), 1019.42 (inc). Coherent selection prefers the upper side of the Breit–Wigner |
| `mass_reconstructed_<s>.pdf` | Selected pairs before the mass-window cut: generated and reconstructed mass (unit area); dashed lines: the mass window. | reconstructed mean 1018.14 (coh), 1019.09 MeV (inc) |
| `mass_shift_<s>.pdf` | Reconstructed minus generated mass of the selected pairs. | coh: mean −5.4, RMS 4.1 MeV; inc: mean −0.1, RMS 2.2 MeV |
| `mass_template_fit_<s>.pdf` | Pileup-weighted data mass spectrum (bins of the chain: 5.3 MeV coh, 1.5 MeV inc) with two fits: Voigtian (PDG width) + q^a e^(−bq), and the reconstructed embedded mass shape as a fixed template (free yield and mass shift) + the same background. The fits are step 5 of the chain repeated; the fit functions are drawn as bin integrals. | S_win: coh 37.5 ± 12.5 (Voigtian, M = 1018.1, σ = 4.4 MeV) against 39.3 ± 10.2 (template, shift +0.8 MeV); inc 324.2 ± 19.0 (σ = 1.8 MeV) against 322.2 ± 18.6 (shift +0.2 MeV). Same as the chain (nominal and `signal_template`) within rounding; the incoherent Voigtian error is 18.98 here against 18.92 in the chain |
| `mass_smearing_scan_<s>.pdf` | Change of −2 ln L of the template fit when the embedded mass shape is convolved with an additional Gaussian of width σ_extra (yield, mass shift and background refitted at every step). Dotted line: +1. | minimum at σ_extra = 0 for both samples; +1 is reached at about 2.6 MeV (coh) and 0.9 MeV (inc): the data want no extra smearing |
| `kaon_nhits_fit_<s>.pdf` | N_fit of the two kaons (includes the vertex point). | coh: χ²/ndf 9.2/18, mean data 33.1 ± 0.9, MC 31.6; inc: 30.7/27, data 50.4 ± 0.5, MC 51.9 |
| `kaon_nhits_dedx_<s>.pdf` | dE/dx hits of the two kaons. | coh: 31.6/22, data 27.0 ± 1.0, MC 23.2; inc: 26.8/30, data 46.2 ± 0.5, MC 47.5 |
| `kaon_pt_<s>.pdf` | Kaon pT. | coh 8.5/9; inc 24.0/17 |
| `kaon_eta_<s>.pdf` | Kaon η. | coh 27.5/18 (data mean η +0.24 ± 0.09, MC +0.09: the data have more pairs at positive rapidity); inc 7.2/18 |
| `zdc_rate_<s>.pdf` | ZDC coincidence rate of the selected pairs. | coh 13.0/7; inc 33.1/8, of which 26 come from one bin (4.0–4.4 kHz: 1 pair observed, 5.5 expected; the χ² with √Σw² errors overstates such bins) and 5 from 2.4–2.8 kHz (+2.2σ); means agree: 3.07 ± 0.03 against 3.09 kHz (inc), 3.24 ± 0.08 against 3.09 kHz (coh) |
| `zdc_east_<s>.pdf`, `zdc_west_<s>.pdf` | ZDC East and West singles rates of the selected pairs. | coh 8.3/9, 5.2/6; inc 8.8/10, 2.5/8 |
| `vz_selected_<s>.pdf` | Reconstructed vertex z of the selected pairs (data pileup weighted). | coh 24.6/17; inc 19.2/17 |

## 3. Generated shapes (draw_shapes.C)

| file | description | numbers |
|---|---|---|
| `pt_shape_rho_coherent.pdf` | Pair pT of coherent ρ⁰ → π⁺π⁻ (TOF-matched, \|y\| < 0.5, 0.60 < M < 0.95, ULS − LS, 2.5 MeV/c bins) with the fit A pT exp(−b pT²)[1 − c exp(−pT²/2s²)] + incoherent part (fixed from 0.25–0.60 GeV/c), fitted on 0–0.10 GeV/c; dotted: the same without the low-pT suppression. | b = 410.6 ± 4.6 (GeV/c)⁻², c = 0.914 ± 0.007, s = 20.5 ± 0.5 MeV/c, χ²/ndf = 47.9/36; 44 547 pairs at pT < 0.1; incoherent share 2.9%. Range dependence: b 399–430, s 19.7–21.8 MeV/c for 0–0.12 / 0–0.08 |
| `pt_shape_check_coherent.pdf` | Coherent φ data (sideband subtracted, 10 bins of 10 MeV/c) against the reconstructed embedding with four generated shapes: ρ⁰ shape (nominal), best b of the scan, STARlight pT, no pT weight. Embedding normalized to the data. | χ² (10 bins): ρ shape 7.14, best b 7.07, STARlight 8.57, no weight 21.3; weighting with the measured ρ⁰ pT histogram (not drawn) 7.51 (chain output `pt_shape_check.txt`) |
| `pt_shape_chi2_coherent.pdf` | χ² of the φ data against the embedding as a function of the slope b (c, s fixed to the ρ⁰ values); band: χ²_min + 1. | minimum b = 385, interval 299–481; ρ⁰ b = 411 is inside |
| `pt_shape_rho_incoherent.pdf` | ρ⁰ pair pT up to 1 GeV/c (log scale) with pT exp(−b pT²) fitted on 0.30–0.90 GeV/c. Reference only. | b = 3.84 ± 0.05, χ²/ndf = 291/118 (not a good description; b = 3.49–4.49 for other ranges) |
| `pt_shape_incoherent.pdf` | Incoherent φ data (sideband subtracted, 7 analysis bins, pairs per bin) against the reconstructed embedding with b fitted to the φ data (nominal, b = 3.39) and with no pT weight. The ρ⁰ slope is not drawn: it is not used for incoherent production. | best b: χ²/ndf = 1.64/5; no weight 49.4/6 |
| `pt_shape_chi2_incoherent.pdf` | χ² (7 bins) against b for the incoherent φ, with the minimum marked; band: χ²_min + 1. No ρ⁰ line. | b = 3.39, interval 3.08–3.71 (the variations `ptshape_low`, `ptshape_high`) |
| `generated_pt_<s>.pdf` | Generated pair pT (generated \|y\| < 0.5, vertex window) as generated (flat) and with the pT weight; dashed lines: the measured range. | generated range 0–0.15 (coh), 0–1.0 GeV/c (inc) |
| `y_shape_<s>.pdf` | Measured dσ/dy (nominal, statistical errors) with a flat fit and N(1 + a y²), both compared with the bin integrals. | coh: a = −1.24 ± 2.30 (χ²/ndf 2.07/1), flat 2.28/2; inc: a = 0.74 ± 0.98 (0.01/3), flat 0.65/4 |

## 4. Efficiency (draw_efficiency.C)

| file | description | numbers |
|---|---|---|
| `efficiency_pt_<s>.pdf` | rc/mc in the analysis bins of pair pT (points) and selected/generated against generated pT in fine bins (line; the selection includes the reconstructed-pT range). Incoherent: also without the PID weight (open). | coh: 1.080, 0.793, 0.736, 0.694 %; inc: 9.4, 17.4, 24.3, 29.1, 32.7, 35.7, 38.2 % |
| `efficiency_y_<s>.pdf` | Same against pair rapidity. | coh: 0.992, 0.510, 1.220 % (the fine curve falls to ≈ 0 at y = 0); inc: 21.3, 21.6, 21.0, 21.6, 21.6 % |
| `efficiency_2d_<s>.pdf` | rc/mc in (pT, y) cells, in percent. | coh 0.44–1.56 %; inc 8.9–38.7 % |
| `efficiency_vz_<s>.pdf` | Efficiency against generated vertex z (pairs generated in the fiducial region). | coh: 0.52 % at −47 cm, 0.87 % at 0, 0.55 % at +37 cm; inc: flat within ≈ 10% (19–21.4 %) |
| `efficiency_rate_<s>.pdf` | Efficiency against the ZDC coincidence rate. | relative change over 1.2–5.2 kHz: −11% (coh), −9% (inc) |
| `efficiency_pid_pt_incoherent.pdf`, `efficiency_pid_y_incoherent.pdf` | PID efficiency alone: selected pairs with over without the pass probability. | 0.9911–0.9886 falling with pT; 0.990–0.991 in y; overall 0.9906 |
| `closure_pt_<s>.pdf`, `closure_y_<s>.pdf` | Sideband-subtracted data yields per unit pT (y) in the analysis bins against the weighted reconstructed embedding, normalized to the data. | χ²/ndf: coh pT 1.0/3, y 2.4/2; inc pT 1.6/6, y 0.7/4 |
| `resolution_pt_<s>.pdf`, `resolution_y_<s>.pdf` | Reconstructed minus generated pair pT and y of the selected pairs. | pT: coh mean −0.2, RMS 11.6 MeV/c; inc mean −6.2, RMS 9.8 MeV/c. y: coh RMS 0.026 with two peaks at about ±0.02; inc RMS 0.006 |

MC cut flow (weighted pairs generated in the vertex window, \|y\| < 0.5 and the pT range; fraction of the previous step), from `mc_histograms_<s>.txt`:

| cut | coherent | incoherent |
|---|---|---|
| both kaons reconstructed | 0.0100 | 0.2735 |
| on one vertex | 0.9966 | 0.9997 |
| vertex has 2 primaries | 0.9542 | 0.9533 |
| N_prim = 2 in the event | 0.8746 | 0.8660 |
| BBC veto (zero-bias event) | 0.9974 (either side) | 0.9994 (both sides) |
| N_hits ≥ 20 | 0.9990 | 0.9994 |
| vertex window (reconstructed) | 0.9978 | 0.9988 |
| V_r ≤ 5 cm | 0.9702 | 0.9779 |
| pair y, pT (reconstructed) | 0.9894 | 0.9857 |
| mass window | 0.9972 | 0.9822 |
| kaon PID | – (data, step 15) | 0.9906 |
| all | 0.00795 | 0.2112 |

## 5. Response, unfolding and the comparison of the corrections (draw_unfolding.C)

Nominal correction: coherent = 1-D unfolding, 3 iterations; incoherent = 1-D bin by bin. The corrected yields are
`corrected_<x>_sideband_<binbybin|binbybin2d|unfolding>` of the cross-section step (sideband yield).

| file | description | numbers |
|---|---|---|
| `migration_pt_<s>.pdf`, `migration_y_<s>.pdf` | Migration matrix: for the selected pairs of a truth bin (rows; analysis bins plus outer bins), the fraction reconstructed in each analysis bin (columns). | fraction staying in its bin: coh pT 0.66, 0.58, 0.46, 0.72; coh y 0.88, 1.00, 0.89; inc pT 0.87–0.99; inc y 0.98–0.99. Purity (fraction of a reco bin generated in it): coh pT 0.62, 0.62, 0.45, 0.65; coh y 0.99, 0.72, 0.99; inc pT 0.88–0.91; inc y 0.97–0.98 |
| `unfolding_pt_<s>.pdf`, `unfolding_y_<s>.pdf` | Corrected spectrum dN/dpT (dN/dy) from the three corrections: 1-D bin by bin, 2-D bin by bin (cells corrected, then projected) and unfolding with 3 iterations, and the unfolding with the alternative prior (coh: φ slope b = 385; inc: upper bound of the φ slope, b = 3.71). The nominal correction of the sample is black with filled circles; the cross-checks are red and blue with open markers, shifted in x. Statistical errors. | coh pT, corrected yields: unfolding 708 ± 281, 1638 ± 399, 1399 ± 370, 1142 ± 490; 1-D bin by bin 766 ± 261, 1535 ± 438, 1462 ± 425, 1083 ± 428; 2-D 771 ± 284, 1374 ± 458, 1546 ± 490, 1180 ± 522. coh y: unfolding 819 ± 281, 2678 ± 1063, 1436 ± 321; 1-D 816 ± 283, 2574 ± 777, 1434 ± 324; 2-D 809 ± 282, 2616 ± 785, 1446 ± 328 |
| `unfolding_ratio_pt_<s>.pdf`, `unfolding_ratio_y_<s>.pdf` | The two cross-check corrections and the alternative prior divided by the nominal correction of the sample. | coh (÷ unfolding): 1-D bin by bin pT 1.08, 0.94, 1.05, 0.95, y 1.00, 0.96, 1.00; 2-D pT 1.09, 0.84, 1.11, 1.03, y 0.99, 0.98, 1.01; alternative prior within 0.5% (pT), +0.5 to +0.8% (y). inc (÷ 1-D bin by bin): unfolding pT 0.98–1.01, y 1.00; 2-D pT 1.00, y 1.01, 1.02, 1.04, 1.03, **0.90**; upper-bound prior pT ≤ 0.3%, y +2.8 to +3.0% |
| `correction_errors_pt_<s>.pdf`, `correction_errors_y_<s>.pdf` | Relative statistical error of every bin for the three corrections. | coh pT: unfolding 39.7, 24.3, 26.4, 42.9%; 1-D 34.1, 28.5, 29.1, 39.5%; 2-D 36.8, 33.3, 31.7, 44.2%. coh y: unfolding 34.3, **39.7**, 22.4%; 1-D 34.7, **30.2**, 22.6%; 2-D 34.9, 30.0, 22.7%. inc pT: 1-D 13–19%, unfolding 14–20%; inc y: 1-D 12.2–13.5%, unfolding 12.3–13.9%, 2-D 13.6–15.2% |
| `unfolding_refolding_pt_<s>.pdf`, `..._y_<s>.pdf` | The unfolded result folded back with the response, against the data yields (after the feed-in factor). | χ²: coh pT 0.51 (4 bins), y 0.0002; inc pT 0.0005, y 0.0000 |
| `unfolding_iterations_pt_<s>.pdf`, `..._y_<s>.pdf` | Relative statistical error of every unfolded bin against the number of iterations; dashed line: 3 iterations. | coh pT keeps growing with the iterations (18–28% at 1, 24–43% at 3, 42–63% at 10); the others are flat from 3 on |
| `unfolding_correlation_pt_<s>.pdf`, `..._y_<s>.pdf` | Correlation matrix of the unfolded bins. | coh pT neighbours +0.17, +0.33, +0.21, non-neighbours −0.30, −0.26, −0.06; inc pT neighbours −0.09 to −0.10; y ≤ 0.10 in size |

Feed-in (selected pairs generated outside the truth acceptance): coh pT 1.0–1.1% per bin, y 0.8–1.1%; inc pT 0.4–1.2%, y 0.6–0.7%.

## 6. Checks of the unfolding (draw_unfolding_checks.C)

Made by two new CHECK steps in each chain (nominal run only; they change no result):

```bash
cd results/<sample>
root -l -b -q 'check_unfolding_closure.C("nominal")'   # about 2 minutes; output/nominal/unfolding_checks/unfolding_closure.root/.txt
root -l -b -q 'check_unfolding_toys.C("nominal")'      # seconds;         output/nominal/unfolding_checks/unfolding_toys.root/.txt
```

The MC is split by the parity of the source entry: half A (even) gives the response and the prior, half B (odd)
plays the data. R (the sideband ratio) is fixed in all of these checks. Alternative slopes: coherent, the slope
fitted to the φ data (385 against the ρ⁰ 411). Incoherent, the bounds of the slope fitted to the φ data (3.08, 3.71
around 3.39), and the ρ⁰ slope 3.84 as a **deliberate sabotage** (labelled so on the plot).
In all panels the black filled circles are 3 iterations, with the statistical error of half B.

| file | description | numbers |
|---|---|---|
| `closure_3A_pt_<s>.pdf`, `closure_3A_y_<s>.pdf` | 3A, same-slope closure: half A unfolds half B, both with the nominal shape; unfolded / generated − 1 for 1, 2, 3, 5 iterations. | coh, 3 iterations: pT −1.5 ± 1.1, −0.3 ± 0.8, +0.1 ± 1.0, −0.8 ± 1.1%; y −1.4 ± 0.9, −0.9 ± 1.2, +0.5 ± 0.8%. inc: pT +0.1, −1.1, −0.9, −0.7, −0.8, −0.1, −0.6% (± 0.2–0.3); y −0.4 to −1.0% (± 0.2). The incoherent offset of about −0.7% is the same at every iteration and in every bin: it is an efficiency difference between the two halves (see below), not an unfolding bias |
| `stress_3B_pt_coherent.pdf`, `stress_3B_y_coherent.pdf` | 3B, reweighted stress test: A (ρ⁰ shape) unfolds B generated with the φ slope. | pT: 1 iteration +0.7, +0.2, −0.3, **−3.9**%; 3 iterations −1.7, −0.6, +0.7, −0.7% (± 0.8–1.1); y: −2.3, −1.7, −0.3% at every iteration |
| `stress_3B_<x>_incoherent_low.pdf`, `..._high.pdf` | 3B with B at the lower / upper bound of the φ slope. | pT: within 0.4% of the same-slope closure at 3 iterations; y: **+2.2% (low), −3.4% (high) in every bin and at every iteration**, i.e. ±2.8% around the closure offset: the pT-slope sensitivity of a y bin, which no iteration removes |
| `stress_3B_<x>_incoherent_rho.pdf` | 3B with B at the ρ⁰ slope: deliberate sabotage, expected not to close in y. | pT within 0.5% of the closure; y −4.1 to −4.6% at every iteration |
| `prior_3C_pt_coherent.pdf`, `prior_3C_y_coherent.pdf` | 3C, prior check on the data: data unfolded with the φ-slope response and prior over the nominal result − 1. | pT last bin: **+3.5% (1 iteration), +1.1% (2), +0.1% (3)**, −0.7% (5); other bins ≤ 0.5% at 3; y +0.5 to +0.8% at every iteration |
| `prior_3C_<x>_incoherent_low.pdf`, `..._high.pdf`, `..._rho.pdf` | 3C for the bounds of the φ slope and for the sabotage. | pT ≤ 0.3% at 3 iterations for all; y: −2.7 to −2.9% (low), +2.8 to +3.0% (high), +3.9 to +4.2% (ρ⁰ sabotage), independent of the iterations |
| `toys_bias_<x>_<s>.pdf` | Toys at the data statistics (10000, A unfolds B, 3 iterations): mean of (unfolded − truth) in percent of the truth, for the nominal truth and the reweighted truths. | coh pT −0.5, −0.6, −0.2, −0.7% (nominal), −0.3, −1.1, +0.1, 0.0% (φ slope); coh y −1.8, −0.2, +0.3%; errors of the mean 0.2–0.4% |
| `toys_bias_iterations_<x>_<s>.pdf` | The same against the number of iterations (1, 2, 3, 5, 10) for the reweighted truth (coh: φ slope; inc: upper bound). | coh pT last bin −3.7% (1), −0.0% (3), −1.0% (10); second bin drifts to −2.1% at 10 |
| `toys_error_<x>_<s>.pdf` | Reported error over the spread of the toys, per bin. | 0.99–1.01 for all bins of both samples |
| `toys_pull_<x>_<s>.pdf` | Width of (unfolded − truth)/error with each toy's own error and with one fixed error per bin (nominal truth). | coh pT own 1.21, 1.05, 1.10, 1.24, fixed 1.01, 0.99, 1.00, 0.99; coh y own 1.09, 1.38, 1.06, fixed 1.00, 0.99, 1.01. The excess with the own error comes from the correlation between a toy's value and its error (+0.94 to +0.99) |
| `toys_coverage_<x>_<s>.pdf` | Fraction of toys with the truth inside ± the reported error. | coh 66.6–67.9%; expected 68.3% |

Toy details (`unfolding_toys.txt`): spread of the unfolded value at 3 iterations, coh pT 35.5, 22.8, 28.2, 43.5% (1 iteration:
22.9, 17.4, 19.2, 29.2%; 10 iterations: 50.5, 34.7, 49.4, 52.9%); skewness +0.2 to +0.4; 24 of 10000 coherent pT toys have a
negative yield in some bin and are not unfolded (0 for y).

The two halves are not perfectly equivalent: in the two RCF-produced incoherent files the odd source entries have a
0.8% lower pair efficiency than the even ones (0.2421 against 0.2401, unweighted; the OSC files show no difference),
which with the weights gives B/A − 1 = −0.66 ± 0.12% for incoherent (−0.6 ± 0.7% for coherent). This is the constant offset of 3A.
Per file with the nominal weights (without the PID weight; one-off read-only check of 2026-12-02, not made by these macros):
odd/even − 1 = −2.7% and −2.5% in the two RCF files (−1.2% and −0.8% unweighted), between −0.6% and +0.1% in the eight
OSC files, −0.67% for all ten. The cause is not known; the note says so.

## 7. Checks of the embedding named in the text (fill_mc_checks.C, draw_mc_checks.C)

| file | description | numbers |
|---|---|---|
| `weights_misplaced_<s>.pdf` | Misplaced fraction ½Σ\|MC − data\| of the embedding against all good-run zdcmb events in ZDC coincidence rate, fill, run and the ZDC East and West singles rates, for the five weightings that were tried: none, w(R), w(fill, R), w(run), w(run, R) (the one used). All with the vertex and generated-pT weights. Log scale. | coh: none 10.8 / 6.9 / 12.2 / 9.7 / 8.0%; w(R) 0.4 / 2.0 / 5.2 / 2.3 / 2.2; w(fill, R) 0.4 / 0.2 / 3.4 / 1.7 / 1.9; w(run) 3.4 / 0.2 / 0.4 / 2.1 / 2.4; w(run, R) 0.3 / 0.2 / 0.5 / 1.4 / 1.4. inc the same within 0.5 |
| `weights_closure_east_<s>.pdf`, `weights_closure_west_<s>.pdf` | Embedding over data against the ZDC East (West) singles rate, without a weight and with w(run, R). The weight is not defined in these variables. | misplaced 9.7% → 1.4% (East), 8.0% → 1.4% (West), coherent |
| `decay_angle_<s>.pdf` | Generated cos θ of the K⁺ against the beam axis in the pair rest frame: all pairs, lower and upper half of the pT range, and 3/4 (1 − cos²θ). | χ²/ndf against the curve: coh 12.5/19 (all), 12.4, 22.2 (pT halves), 16.0, 8.5 (\|y\| < 0.25, ≥ 0.25); inc 29.4, 26.9, 16.3, 37.5, 21.4 for 14 M pairs |
| `decay_angle_efficiency_<s>.pdf` | Efficiency of the full selection against the generated \|cos θ\| (weighted embedding). | coh: 1.9% at \|cos θ\| < 0.1, falling to 0.03% at 0.5–0.6 and to zero above 0.6: only kaons emitted across the beam are reconstructed; inc: flat, 20.6% rising to 24% at 1 |
| `vr_data_<s>.pdf` (vr_data.C; used in the note) | V_r of the φ candidates selected with all cuts except V_r: data (unlike-sign pairs, pileup weighted, sideband subtracted in every V_r bin with R fixed to its nominal value, 0.0870 coh, 0.1364 inc) against the weighted embedding, scaled to the data at V_r ≤ 5 cm; 0.5 cm bins up to 10 cm; lines at 3 and 5 cm. | coh: data 38.72 pairs at V_r ≤ 5 cm, 6.64 at 3–5 cm, 1.67 at 5–10 cm; fraction with 3 < V_r ≤ 5 cm among V_r ≤ 5 cm: data 17.1 ± 6.0%, embedding 15.9%. inc: 319.92, 19.48, 7.23 pairs; data 6.1 ± 1.3%, embedding 5.3%. Above 5 cm: data 1.67/40.39 = 4.1% (coh), 7.23/327.15 = 2.2% (inc); the V_r requirement removes 3.0% and 2.2% of the embedded pairs (cut flow) |
| `vr_selected_<s>.pdf` | **Superseded by `vr_data_<s>.pdf`; not used in the note.** V_r of the selected embedded pairs without the V_r requirement, normalized to the pairs with V_r ≤ 5 cm; lines at 3 and 5 cm. | fraction with 3 < V_r ≤ 5 cm: embedding 15.9% (coh), 5.3% (inc) |
| `vr_lost_fraction.pdf` | **Superseded by `vr_data_<s>.pdf`; not used in the note.** Fraction of the selected pairs with 3 < V_r ≤ 5 cm in data (from the sideband yields of the chain runs nominal and vr3, which also differ in R and in the pileup map) and in the embedding, both samples. | data 12.0 ± 6.0% (coh; 38.7 → 34.1 pairs), 1.6 ± 1.1% (inc; 319.9 → 314.8); embedding 15.9%, 5.3% |
| `min_hits_<s>.pdf` | Smaller N_hits of the two kaons: data from the chain run nhits15 (pairs in the mass window, pileup weighted) and the embedding without a hit requirement, scaled to the data above 20. | no data pair has a kaon with 15–19 hits (0 of 44.1 coh, 0 of 362 inc weighted pairs); embedding 0.03% (0.10% and 0.05% below 20 in all): the vertex finder already requires 20 fit points |

Efficiency of simple selections under the five weightings (`mc_checks_<s>.txt`; pairs generated in the fiducial region, in percent,
and the change relative to the weight used):

| weighting | coh: two-track vertex | coh: full selection | inc: two-track vertex | inc: full selection |
|---|---|---|---|---|
| none | 0.9600 (+0.56%) | 0.8006 (+0.76%) | 26.185 (+0.46%) | 21.238 (+0.57%) |
| w(R) | 0.9565 (+0.20%) | 0.7972 (+0.33%) | 26.114 (+0.19%) | 21.166 (+0.23%) |
| w(fill, R) | 0.9562 (+0.17%) | 0.7962 (+0.21%) | 26.096 (+0.12%) | 21.137 (+0.09%) |
| w(run) | 0.9560 (+0.14%) | 0.7964 (+0.23%) | 26.101 (+0.14%) | 21.152 (+0.16%) |
| w(run, R), used | 0.9546 | 0.7946 | 26.065 | 21.118 |

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
