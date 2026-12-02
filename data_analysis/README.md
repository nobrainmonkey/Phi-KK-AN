# In-time weighted data

Phi → K⁺K⁻ candidates that pass the analysis cuts, each with its pileup (in-time) weight.
Coherent and incoherent are separate files. No mass fit is done here.

## How to make it

Run from `data_analysis/`:

```bash
root -l -b -q skim_intime.C
root -l -b -q 'fill_histograms.C(0)'
root -l -b -q 'fill_histograms.C(1)'
```

| step | reads | writes |
|---|---|---|
| `skim_intime.C` | `../data/phi-kk-mudst.root`, `../plots/events/pile_up/weights/pileup_weight_vz45.root`, `../plots/track/PID/nsigmakaon_mean_vs_p.root` | `intime_coherent.root`, `intime_incoherent.root` |
| `fill_histograms.C(0)` | `intime_coherent.root` | `hist_coherent.root`, `mass_coherent.pdf/.png`, `check_coherent.pdf/.png` |
| `fill_histograms.C(1)` | `intime_incoherent.root` | `hist_incoherent.root`, `mass_incoherent.pdf/.png`, `check_incoherent.pdf/.png` |

If the pileup weight changes, rerun `skim_intime.C` and then `fill_histograms.C`.

## Cuts

Applied to unlike-sign and like-sign pairs alike (the nominal selection of the analysis note):

| cut | coherent | incoherent |
|---|---|---|
| BBC veto | East and West | same |
| primary tracks in the event | exactly 2 | same |
| vertex | \|vz + 5\| ≤ 45 cm, vr ≤ 5 cm | same |
| track hits | `nhits` ≥ 20 on both tracks | same |
| pair rapidity | \|y\| < 0.5 | same |
| mass (fit range) | 2 m_K < M < 1.2 GeV/c² | same |
| pair pT | ≤ 0.1 GeV/c | 0.3 – 0.9 GeV/c |
| kaon PID | χ²_KK ≤ 15 | χ²_KK ≤ 10 |
| pion rejection | none | χ²_ππ ≥ 15 |

- χ²_KK is the sum over the two tracks of (nσ_K − shift(p))², with the shift from `plots/track/PID`.
- The coherent track-pT cut (both tracks pT ≤ 0.2 GeV/c) is **not** applied. It is stored as
  the flag `pass_track_pt`, because the nominal coherent yields come from fits without it.

## Pileup weight

```cpp
same_half = !(n_cross_cm > 0 || (n_tpc_west_only > 0 && n_tpc_east_only > 0));
w = same_half ? w_same_half(|vz + 5|) : 1;
```

`w` is the probability that the pair is in time. Fill everything with `w`, including
sideband and like-sign pairs. Histograms need `Sumw2()` before the first `Fill`.
The MC is in time by construction and does not get this weight.

## Skim files: `intime_coherent.root`, `intime_incoherent.root`

| tree | content |
|---|---|
| `uls` | unlike-sign pairs |
| `ls` | like-sign pairs |
| `zdc_rate_table` | copy of the all-event scaler table (run, fill, ZDC rates, `n_events`): the target of the MC event weight |

Branches of `uls` and `ls`:

| branch | type | meaning |
|---|---|---|
| `mass`, `pair_pt`, `pair_y`, `pair_phi` | Double_t | pair mass [GeV/c²], pT [GeV/c], rapidity, azimuth |
| `w` | Double_t | pileup weight |
| `same_half` | Int_t | 1 if both tracks are in one TPC half (the pairs with w < 1) |
| `vz` | Double_t | vertex z [cm]; kept so the weight can be recomputed for systematics |
| `in_window` | Int_t | 1 if 1.00 < M < 1.04 GeV/c² |
| `chi2_kk`, `chi2_pipi` | Double_t | PID χ² values used in the cuts |
| `pass_track_pt` | Int_t | 1 if both tracks have pT ≤ 0.2 GeV/c |
| `kaon1_pt`, `kaon1_eta`, `kaon1_phi` (and `kaon2_…`) | Double_t | track kinematics |
| `kaon1_charge` (and `kaon2_…`) | Int_t | track charge |
| `kaon1_nhits` (and `kaon2_…`) | Int_t | the hit count of the analysis cut; equals `nhits_fit − 1` |
| `kaon1_nhits_fit` (and `kaon2_…`) | Int_t | raw nHitsFit; compare with `StUPCTrack::getNhitsFit()` in the MC |
| `kaon1_nhits_dedx`, `kaon1_nhits_poss` (and `kaon2_…`) | Int_t | dE/dx hits, possible hits |
| `run`, `fill` | Int_t | run and RHIC fill of the event |
| `zdc_rate`, `zdc_east_rate`, `zdc_west_rate`, `bbc_rate` | Double_t | scalers of the event [Hz] |

Pairs in the mass window (no background subtraction):

| | ULS pairs | ULS Σw | LS pairs | LS Σw |
|---|---|---|---|---|
| coherent | 54 | 44.1 | 0 | 0 |
| incoherent | 278 | 241.3 | 8 | 6.7 |

## Histogram files: `hist_coherent.root`, `hist_incoherent.root`

Every histogram exists four times: `uls_<name>` and `ls_<name>` are weighted with `w`;
`uls_<name>_raw` and `ls_<name>_raw` are unweighted.

| name | pairs used | content |
|---|---|---|
| `mass_all` | all pairs of the skim | mass spectrum, binning of the note (coherent 40 bins, incoherent 140 bins over 2 m_K – 1.2) |
| `mass_y<k>` | all pairs of the skim | mass spectrum in rapidity bin k |
| `mass_pt<k>` | all pairs of the skim | mass spectrum in pair-pT bin k |
| `pair_y`, `pair_pt` | mass window | pairs per analysis bin |
| `kaon_pt`, `kaon_eta` | mass window | both tracks |
| `kaon_nhits_fit`, `kaon_nhits_dedx` | mass window | both tracks |
| `zdc_rate`, `zdc_east_rate`, `zdc_west_rate` | mass window | scalers of the event |
| `run` | mass window | one bin per run, in run order |

Analysis bins:

| | rapidity edges | pair pT edges [GeV/c] |
|---|---|---|
| coherent | −0.5, −0.25, 0.25, 0.5 | 0, 0.03, 0.05, 0.065, 0.10 |
| incoherent | −0.5, −0.3, −0.1, 0.1, 0.3, 0.5 | 0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9 |

## Getting a weighted yield

For a bin in y or pT:

1. Take the weighted mass spectrum of the bin, `uls_mass_y<k>` or `uls_mass_pt<k>`.
2. Subtract the background: a weighted fit (option `"WL"`), or the weighted sideband or
   like-sign spectrum. This step is not done here yet.
3. The result is the in-time yield of the bin. Divide by the MC efficiency.

`uls_pair_y` and `uls_pair_pt` give the weighted pairs in the mass window, before any
background subtraction.

## Comparing with the MC

- **Track hits:** compare `uls_kaon_nhits_fit` with `getNhitsFit()` of the matched kaons in
  the MC, filled with the MC event weight. The data cut `nhits ≥ 20` is `getNhitsFit() ≥ 21`.
- **Scalers:** the weighted MC must follow `zdc_rate_table` (all events) before any cut.
  After the analysis cuts, compare the reconstructed MC with `uls_zdc_rate`, `uls_run` and
  the East and West rates.
- **MC event weight:** `mc_analysis/weights/friend/<MC file name>`, branch `w`.

## Not included

- Mass fits and background subtraction.
- The uncertainty of the pileup weight (±0.03 per bin, common to all pairs). To evaluate
  it, shift `w_same_half` up and down and recompute `w` from `vz` and `same_half`.
- `vz` and `vr` distributions; those cuts are only applied.
