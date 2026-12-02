# Candidate-selection figures (plots/signal)

Regenerated 2026-12-02 with the selection of the `results/` chain:

- coherent: BBC veto "either side" (East = West = 0), N_prim = 2, |Vz + 5| <= 45 cm, Vr <= 5 cm, both tracks nHits >= 20,
  pair pT <= 0.1 GeV/c, |y| < 0.5, chi2_KK <= 15. **No track pT requirement** (it is only shown as a study).
- incoherent: BBC veto **"both sides"** (reject only if East AND West fired), N_prim = 2, same vertex and nHits cuts,
  0.3 < pair pT < 0.9 GeV/c, |y| < 0.5, chi2_KK <= 10, chi2_pipi >= 15, no electron or proton rejection.

All counts are raw, unweighted ULS pairs (no pileup weight). The mass window is 1.00 < M_KK < 1.04 GeV/c^2.
They agree with the chain's data skim (`results/<sample>/output/nominal/data_skim/skim.txt`): 126 / 54 coherent, 754 / 412 incoherent
pairs in the fit range / in the window.

How to rerun (each from the folder named):

```bash
cd plots/signal            && root -l -b -q coherent_yield.C
cd plots/signal            && root -l -b -q coherent_rap_range.C
cd plots/signal/coherent   && root -l -b -q raw_yield_2d.C
cd plots/signal/incoherent && root -l -b -q incoherent_yield.C
cd plots/signal/incoherent && root -l -b -q raw_yield_2d.C
cd plots/signal/incoherent/pid_study && root -l -b -q pid_plots.C && root -l -b -q tof_pool.C
```

Not regenerated, superseded by the chain: `coherent/differential/`, `incoherent/differential/`, `differential_yields/` (old
unweighted bin fits) and the `sub_yield_2d_*` files of the two `raw_yield_2d.C` macros (that part is switched off in the macros).

## Coherent — `coherent_yield.C` (outputs in `coherent/`)

| file | macro | what it shows | numbers |
|---|---|---|---|
| `coherent/cutflow.typ` | coherent_yield.C | Cumulative ULS pair counts of the coherent selection, all masses and mass window (Typst table, 8 rows, no track pT row). | last row: 126 pairs, 54 in the window |
| `coherent/nm1_vz.pdf` | coherent_yield.C | V_z of coherent candidates with all other nominal cuts and no mass cut; dashed lines at −50 and 40 cm. | 146 entries |
| `coherent/nm1_vr.pdf` | coherent_yield.C | V_r with all other nominal cuts, no mass cut; dashed line at 5 cm. | 136 entries |
| `coherent/nm1_pair_pt.pdf` | coherent_yield.C | Pair pT (0–0.3 GeV/c) with all other nominal cuts, no mass cut; dashed line at 0.1 GeV/c. | 852 entries |
| `coherent/nm1_pair_y.pdf` | coherent_yield.C | Pair rapidity with all other nominal cuts, no mass cut; dashed lines at ±0.5. | 685 entries |
| `coherent/nm1_pid.pdf` | coherent_yield.C | Corrected chi2_KK with all other nominal cuts, no mass cut, log y; dashed line at 15. | 403 entries |
| `coherent/mass.pdf` | coherent_yield.C | M_KK after the nominal coherent selection, 0.98–1.20 GeV/c^2 in 4 MeV bins; dashed lines mark the mass window. | 126 pairs, 54 in the window |
| `coherent/pair_pt.pdf`, `pair_rapidity.pdf`, `pair_phi.pdf` | coherent_yield.C | Pair pT, rapidity and azimuth of the 54 mass-window pairs. | 54 pairs |
| `coherent/nm1_track_pt_max.pdf` | coherent_yield.C | STUDY, cut not adopted: the larger of the two track pT for pairs passing the nominal selection (no mass cut); dashed line at the considered value 0.20 GeV/c. | 126 pairs; 61 have both tracks <= 0.20 |
| `coherent/mass_track_pt_selection.pdf` | coherent_yield.C | STUDY, cut not adopted: nominal mass spectrum, and the same with both tracks pT <= 0.20 GeV/c. | nominal 126 (54 window); with the requirement 61 (54 window): it removes 65 of the 72 pairs outside the window and none inside |
| `coherent/track_pt.pdf`, `track_p.pdf`, `track_eta.pdf`, `track_phi.pdf`, `track_nhits.pdf`, `track_nhitsdedx.pdf`, `track_dca.pdf`, `track_nsigma_pion.pdf`, `track_nsigma_kaon.pdf`, `track_nsigma_kaon_corrected.pdf`, `track_nsigma_electron.pdf`, `track_nsigma_proton.pdf`, `track_p_dedx.pdf` | coherent_yield.C | Appendix A: track distributions of the 108 tracks of the 54 mass-window pairs. `track_pt` now spans 0–0.3 GeV/c (all tracks are below 0.20). | 108 tracks |
| `coherent/raw_yield_2d.pdf` | coherent/raw_yield_2d.C | Raw coherent yield (ULS pairs in the mass window) per (y, pT) cell; pT edges 0, 0.03, 0.05, 0.065, 0.10 GeV/c, y edges −0.5, −0.25, 0.25, 0.5. Drawn with plots/NoteStyle.h. | per pT bin: 11, 17, 15, 11; per y bin: 12, 19, 23; total 54 |

## Coherent rapidity range — `coherent_rap_range.C` (outputs in `coherent_rap_range/`)

Selection unchanged (it never had the track pT requirement); only the labels were updated ("no final track-pT cut" removed).

| file | macro | what it shows | numbers |
|---|---|---|---|
| `coherent_rap_range/pair_rapidity.pdf` | coherent_rap_range.C | Pair rapidity inside and outside the mass window, all nominal cuts except the rapidity cut; dashed lines at ±0.5. | 54 in the window, 631 outside; no window pair at \|y\| > 0.5 |
| `coherent_rap_range/mass_rapidity_bin0.pdf` … `bin3.pdf` | coherent_rap_range.C | M_KK in the signed-rapidity intervals [−0.5, −0.25), [−0.25, 0.25], (0.25, 0.5], (0.5, 1]. | window / outside: 12 / 17, 19 / 39, 23 / 16, 0 / 252 |

## Incoherent — `incoherent/incoherent_yield.C` (outputs in `incoherent/`)

| file | macro | what it shows | numbers |
|---|---|---|---|
| `incoherent/cutflow.typ` | incoherent_yield.C | Cumulative ULS pair counts of the incoherent selection (Typst table, 9 rows, second row "BBC veto (both sides)"). | last row: 754 pairs, 412 in the window |
| `incoherent/nm1_vz.pdf`, `nm1_vr.pdf` | incoherent_yield.C | V_z and V_r with all other nominal cuts, no mass cut. | 854 and 769 entries |
| `incoherent/nm1_pair_pt.pdf` | incoherent_yield.C | Pair pT (0–1 GeV/c) with all other nominal cuts, no mass cut; dashed lines at 0.3 and 0.9 GeV/c. | about 1150 entries |
| `incoherent/nm1_pair_y.pdf` | incoherent_yield.C | Pair rapidity with all other nominal cuts, no mass cut; dashed lines at ±0.5. | about 1660 entries |
| `incoherent/nm1_pid.pdf` | incoherent_yield.C | Corrected chi2_KK with all other nominal cuts (pion rejection applied), no mass cut; dashed line at 10. | about 2560 entries |
| `incoherent/mass.pdf` | incoherent_yield.C | M_KK after the nominal incoherent selection; dashed lines mark the mass window. | 754 pairs, 412 in the window |
| `incoherent/pair_pt.pdf`, `pair_rapidity.pdf`, `pair_phi.pdf` | incoherent_yield.C | Pair pT, rapidity and azimuth of the 412 mass-window pairs. | 412 pairs |
| `incoherent/track_*.pdf` (same 13 names as coherent) | incoherent_yield.C | Appendix A: track distributions of the 824 tracks of the 412 mass-window pairs. | 824 tracks |
| `incoherent/raw_yield_2d.pdf` | incoherent/raw_yield_2d.C | Raw incoherent yield per (y, pT) cell; 7 pT bins (0.3 … 0.9), 5 y bins of 0.2. Drawn with plots/NoteStyle.h. | per pT bin: 53, 66, 71, 73, 59, 45, 45; per y bin: 90, 77, 74, 79, 92; total 412 |

## Incoherent PID study — `incoherent/pid_study/pid_plots.C` and `tof_pool.C` (outputs in `incoherent/pid_study/figures/`)

All distributions are for ULS pairs in the mass window that pass every nominal requirement except the PID (1039 pairs before PID).

| file | macro | what it shows | numbers |
|---|---|---|---|
| `nsigma_kaon.pdf`, `nsigma_electron.pdf`, `nsigma_pion.pdf`, `nsigma_proton.pdf` | pid_plots.C | Single-track n-sigma (corrected for kaons) before and after the nominal PID (chi2_KK <= 10, chi2_pipi >= 15); two entries per pair, errors account for the pair correlation. | 1039 pairs before, 412 after |
| `chi2_kk_full.pdf`, `chi2_ee_full.pdf`, `chi2_pipi_full.pdf`, `chi2_pp_full.pdf` | pid_plots.C | Pair chi2 for the kaon, electron, pion and proton hypotheses, before and after the nominal PID. | same samples |
| `nsigma_kaon_pair.pdf` | pid_plots.C | Corrected n-sigma_K of track 1 against track 2 before PID, with circles at chi2_KK = 10 (solid) and 15 (dashed); full range and zoom. | chi2_KK <= 8 / 10 / 15, kaon cut only: 714 / 757 / 837 pairs at all masses, 402 / 412 / 421 in the window |
| `kk_vs_ee.pdf` | pid_plots.C | chi2_KK against chi2_ee in the mass window before PID, with the kaon requirement and the two electron requirements (chi2_ee >= 10, chi2_ee >= 2 chi2_KK); full range and zoom. | – |
| `mass_electron_cuts.pdf` | pid_plots.C | Incoherent mass spectrum with and without the two electron requirements. | window: 412 → 394 |
| `mass_rejected_electron.pdf` | pid_plots.C | Mass spectrum of the pairs removed by the electron requirements. | 18 pairs in the window, (4.4 ± 1.0)% |
| `mass_pion_cut.pdf` (not in the old note) | pid_plots.C | Mass spectrum with and without chi2_pipi >= 15 at the nominal kaon requirement. | window 412 → 412; above the window 331 → 328 |
| `tof_electron_loss.pdf` | tof_pool.C | Fraction of pairs rejected by the electron requirements against pair pT (0.3–0.5, 0.5–0.7, 0.7–0.9 GeV/c): data, the prediction from TOF-identified kaons at the measured daughter momenta, and generated phi decays. | covered 375 / 412; observed 18, predicted 19.9; per bin see `tof_pool.txt` |
| `tof_ee_response.pdf` | tof_pool.C | chi2_ee of the 375 covered mass-window pairs, data against the TOF-kaon prediction. | 375 pairs |

Text files with the numbers: `incoherent/pid_study/window_yields.txt`, `incoherent/pid_study/tof_pool.txt`.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
