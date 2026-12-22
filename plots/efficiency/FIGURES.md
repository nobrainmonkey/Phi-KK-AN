# Figures: data-driven efficiencies (BBC veto, kaon PID, N_prim)

Five macros, run from this folder, note style of `../NoteStyle.h` (first data set: black filled
circles; second: blue open circles; model or expectation: red; reference lines and bands: grey):

```bash
root -l -b -q bbc_study_figures.C
root -l -b -q pid_figures.C
root -l -b -q pid_tof_samples.C      # NEW; fills pid_tof_samples.root once (reads the 3.8 GB kaon file)
root -l -b -q pid_donor_figures.C    # NEW; fills pid_donor_figures.root once
root -l -b -q nprim_figures.C
```

Each writes a `.txt` with the numbers of its plots. The $\varepsilon_{V_z}$ and the coherent
$\varepsilon_\text{BBC}$ figures stay in `../events/` (already in the note look).

## (a) BBC veto of the incoherent sample

The Söding fits that give $\varepsilon_\text{BBC}$ of the incoherent chain are drawn by chain step 8
already in the note look (it uses `PlotStyle.h`). Use them as they are:

| file | producer | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| `../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_post.pdf` | `results/incoherent/step08_bbc_efficiency.C` | Modified Söding fit to the ULS $-$ LS $\pi^+\pi^-$ spectrum of the events passing the both-sides BBC veto, $0.3<p_T^{\pi\pi}<0.9$ GeV/$c$, $\lvert y\rvert<0.5$, at least one TOF-matched track. | yield (all $-f_p$) $11942\pm1290$, $\chi^2$/ndf 77.3/86 |
| `.../BBC_veto_rejected.pdf` | same | The same for the events rejected by the veto (both sides fired). | yield $564\pm230$, $\chi^2$/ndf 102.8/86 |
| `.../BBC_veto_pre.pdf` | same | The same for all events (no veto). | yield $12880\pm1539$, 78.5/86 |
| `.../BBC_veto_compare.pdf` | same | ULS $-$ LS spectra with and without the veto, with the three efficiencies. | $\varepsilon_\text{BBC}=0.955\pm0.018$ (fit, nominal), $0.946\pm0.021$ ($\rho^0$ BW), $0.960\pm0.002$ (count) |
| `.../BBC_veto_eff_mass.pdf`, `.../BBC_veto_eff_rapidity.pdf` | same | Efficiency from ULS $-$ LS counts in bins of $M_{\pi\pi}$ and of pair rapidity. | – |

Figures of the study (`data_analysis/incoherent_bbc_veto_study/`), made here by `bbc_study_figures.C`
(it repeats the counting of `bbc_rho.C` and `bbc_rho_background.C`; the numbers agree with their text
outputs). $\rho^0$ selection: 2 primary tracks, $\lvert V_z+5\rvert\le45$ cm, $V_r\le5$ cm,
$\lvert n\sigma_\pi\rvert<3$, at least one TOF-matched track, $\lvert y\rvert<0.5$; ULS $-$ LS counts in
$0.60<M_{\pi\pi}<0.95$ GeV/$c^2$. ZDC class of a side from its ADC sum: "1n" $<200$, "few" 200–700, "many" $\ge700$.

Story order: pass fraction against $p_T$ → against rate → the ZDC classes → BBC against ZDC class → both
sides against the product → $\phi$ against $\rho$ (incoherent, coherent) → (background check) mass spectra
→ LS fraction.

| file | macro | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| `bbc_rho_pass_vs_pt.pdf` | `bbc_study_figures.C` | Fraction of $\rho^0$ passing the veto against pair $p_T$, for a veto when either side fired and for a veto only when both sides fired. | either side: 0.826 (0–50 MeV/$c$) falling to 0.520 (0.825–0.9 GeV/$c$); both sides: 0.991 to 0.950 |
| `bbc_rho_pass_vs_rate.pdf` | same | The same fractions against the ZDC coincidence rate, for the coherent range with the either-side veto and the incoherent range with both vetoes. A veto from unrelated collisions would fall with the rate. | either side: coherent 0.823, 0.820, 0.816, 0.819; incoherent 0.633, 0.619, 0.629, 0.623; both sides, incoherent 0.969, 0.962, 0.963, 0.958 (four rate bins, 1–5 kHz) |
| `bbc_zdc_adc.pdf` (NEW) | same | ZDC ADC sum of the East and of the West side for incoherent $\rho^0$ (no BBC veto), with the boundaries of the three neutron classes used in the next figures (dashed, at 200 and 700): the single-neutron peak, two to a few neutrons, many. | share of the classes 1n / few / many: East 0.160 / 0.229 / 0.611, West 0.156 / 0.216 / 0.628 |
| `bbc_fired_vs_zdc_coherent.pdf`, `bbc_fired_vs_zdc_incoherent.pdf` | same | Fraction of events with BBC East (West) fired against the neutron class of the ZDC on the same side (full markers, solid) and on the other side (open, dashed). The BBC follows the ZDC of its own side and is flat against the other. | incoherent: BBC East 0.038 / 0.075 / 0.226 for ZDC East 1n / few / many, and 0.175 / 0.162 / 0.157 against ZDC West; coherent: 0.016 / 0.034 / 0.117 and 0.063 / 0.069 / 0.069 |
| `bbc_both_vs_product.pdf` | same | Fraction of events with both BBC sides fired in the nine classes (ZDC East / ZDC West), compared with the product $P(\text{East fired})\times P(\text{West fired})$ of the same class (crosses). A hadronic collision would fire both sides together and show as an excess. | all classes: coherent observed 0.0097, product 0.0086; incoherent 0.0376 against 0.0388 |
| `bbc_phi_pass_vs_pt.pdf` | same | Incoherent $\phi$: sideband-subtracted yield with a veto over the yield without, per pair-$p_T$ bin, from the chain runs `nominal` (both sides), `bbc_either_side` and `no_bbc_veto`; the bands are $\rho^0$ in the same bins. | $\phi$, all bins: both sides $0.983\pm0.011$, either side $0.663\pm0.028$; $\rho^0$ (fit) 0.955 and 0.653 |
| `bbc_phi_pass_vs_pt_coherent.pdf` (NEW) | same | The same for the coherent $\phi$, from the coherent chain runs `nominal` (either side), `bbc_both_sides` and `no_bbc_veto`; bands: coherent $\rho^0$. The $\phi$ sample itself confirms the $\rho^0$ efficiency of the either-side veto. | $\phi$, all bins: both sides $0.999\pm0.008$, either side $0.843\pm0.063$ (bins 0.78, 0.89, 0.89, 0.79, errors 0.10–0.16); $\rho^0$: 0.826 |
| `bbc_rho_mass_coherent.pdf`, `bbc_rho_mass_incoherent.pdf` | same | $\pi^+\pi^-$ mass without a BBC veto: ULS, LS and ULS $-$ LS, for the coherent and the incoherent $p_T$ range. | LS/ULS in the window: 0.006 coherent, 0.218 incoherent |
| `bbc_rho_ls_fraction_vs_pt.pdf` | same | Against pair $p_T$, without a BBC veto: LS/ULS in the $\rho^0$ window, and the ULS $-$ LS count in $0.50<M<0.60$ over that in $0.70<M<0.85$ GeV/$c^2$ (low-mass plateau over peak). Both rise between 0.1 and 0.2 GeV/$c$ and stay: the incoherent $\pi\pi$ sample has a large remnant background, the reason for the large fit error of $\varepsilon_\text{BBC}$. | plateau/peak 0.21 below 0.1 GeV/$c$, 0.5 above; LS/ULS 0.003 to 0.25 |

## (b) Kaon PID efficiency

`pid_figures.C` only draws histograms saved by the chain and by `data_analysis/PID/coherent`;
`pid_tof_samples.C` and `pid_donor_figures.C` read the TOF kaon trees in `data/`.

Story order. Coherent: $\chi^2_{KK}$ of the candidates and the gap count (nominal) → the two cross-checks
($\chi^2$ fit, TOF map on the MC pairs). Incoherent: the two TOF kaon samples respond alike → the donor
candidates and what is removed → donors per momentum box → the map → the efficiency.

| file | macro | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| `pid_coherent_chi2.pdf` | `pid_figures.C` | Coherent candidates with all cuts except the PID: corrected $\chi^2_{KK}$ of the pairs in the mass window (points) and of the pairs above it, $1.04<M<1.20$ GeV/$c^2$ (line). Dashed line: the cut at 15; band: the gap $15<\chi^2_{KK}\le60$ where kaon pairs lost by the cut would be. The last bin holds everything above 102.5. | window: 54 pairs $\le15$, 0 in the gap, 6 above 60; above the window: 72, 38, 233; background expected in the gap of the window 0.98 pairs; $\varepsilon_\text{PID}=1.00$, lower limit 0.979 (68% CL), 0.946 (95% CL) |
| `pid_coherent_chi2_fit.pdf` (NEW) | same | Cross-check 1 (`data_analysis/PID/coherent/Chi2Fit.C`): $\chi^2_{KK}$ of the pairs in the mass window up to 60, fitted with a kaon shape (a $\chi^2$ distribution with 2 degrees of freedom and a free scale $s$) plus a rising background; the efficiency is the fraction of the kaon shape below the cut. | $s=1.09\pm0.16$, background 0.0 pairs, $\varepsilon=0.9990\pm0.0010$ |
| `pid_coherent_pool_pt.pdf`, `pid_coherent_pool_y.pdf` (NEW) | same | Cross-check 2 (`PoolMap.C`, `PoolEff.C`): efficiency of $\chi^2_{KK}\le15$ when each kaon of the coherent MC pairs takes the dE/dx response of a TOF-identified kaon of its momentum ($K^+$ and $K^-$ together), against pair $p_T$ and pair rapidity; dashed: all bins. | all bins 0.990; $p_T$ bins 0.989, 0.990, 0.990, 0.990; $y$ bins 0.993, 0.983, 0.993. The three numbers (1.00 count, 0.999 fit, 0.990 pool) span the quoted $1.00\,_{-0.02}$ |
| `pid_tof_samples_mean.pdf`, `pid_tof_samples_width.pdf` (NEW) | `pid_tof_samples.C` | Fitted mean and Gaussian width of $n\sigma_K$ of TOF-identified kaons ($0.22<m^2<0.27$ GeV$^2/c^4$) against momentum, for the 70–80% sample of the $n\sigma_K$ calibration (step 2) and the 60–80% sample of the PID map (step 12). The calibration of one sample is valid for the other. | means agree within 0.003 for $p>0.2$ GeV/$c$ (0.3–0.4: $0.9533\pm0.0014$ against $0.9538\pm0.0008$; widths 0.989, 0.992); first bin 0.1–0.2: $-0.11\pm0.07$ (283 and 1015 tracks) |
| `pid_tof_samples_shape.pdf` (NEW) | same | $n\sigma_K$ of the two samples for $0.3<p<0.4$ GeV/$c$, unit area, log scale: the same shape including the tails. | – |
| `pid_donor_nsigma_pion.pdf`, `pid_donor_nsigma_kaon.pdf` (NEW) | `pid_donor_figures.C` | $n\sigma_\pi$ and corrected $n\sigma_K$ against momentum of all donor candidates before the removal of non-kaons; red boxes: the removed regions ($\lvert n\sigma_\pi\rvert<3$ at $p<0.50$ GeV/$c$, where a kaon is far above the pion band; $n\sigma_K^\text{corr}<-6$ at $p<0.35$ GeV/$c$). | 17,442,125 candidates; 35,436 removed by the pion cut, 452 more by the kaon cut (0.2%) |
| `pid_incoherent_donors.pdf` | `pid_figures.C` | TOF-identified kaons used as donors per 10 MeV/$c$ box of momentum, and the tracks removed from them as non-kaons. Donors: peripheral hadronic Au+Au of the same runs, $0.22<m^2<0.28$ GeV$^2/c^4$, $N_\text{hits}\ge20$, $p<1$ GeV/$c$. | 17.4 M donors, 35882 removed; boxes below 0.17 GeV/$c$ have fewer than 30 donors and are not used |
| `pid_incoherent_map.pdf` | same | Probability $P(p_1,p_2)$ that a kaon pair with momenta $p_1$, $p_2$ passes $\chi^2_{KK}\le10$ and $\chi^2_{\pi\pi}\ge15$, from 10000 donor draws per box pair. | $P(0.35,0.35)=0.9919\pm0.0009$ |
| `pid_incoherent_map_zoom.pdf` | same | The same with the colour scale from 0.95 to 1. | – |
| `pid_incoherent_eff_pt.pdf`, `pid_incoherent_eff_y.pdf` | same | PID efficiency of the selected embedded pairs (mean of $P$ over the reconstructed pairs, with the event and kinematic weights) against pair $p_T$ and pair rapidity; dashed: all bins. | all bins 0.991; $p_T$ bins 0.991, 0.991, 0.991, 0.991, 0.990, 0.989, 0.989; $y$ bins 0.990, 0.991, 0.991, 0.991, 0.990 |

## (c) N_prim = 2 factor

Made by `nprim_figures.C` (it repeats the counting of `../events/n_prim_cut/extra_vertex.C` and of chain
step 9). $\rho^0$ selection: BBC veto (neither side), $V_r\le5$ cm, $\lvert V_z+5\rvert\le45$ cm,
$N_\text{hits}\ge20$, $\lvert n\sigma_\pi\rvert<3$, $0.6<M<0.95$ GeV/$c^2$, $\lvert y\rvert<1$, pair at a
2-track vertex, at least one TOF-matched pion; ULS $-$ LS. Coherent $\rho^0$ (the sample of step 9):
$p_T^{\pi\pi}<0.1$ GeV/$c$, files without suffix. Incoherent $\rho^0$: $0.3<p_T^{\pi\pi}<0.9$ GeV/$c$, files
with `_incoherent`. Embedding: the selection of step 9 (analysis cuts without $N_\text{prim}=2$ and
without PID, both kaons on one stored vertex with exactly 2 primaries). The embedding panel reads the weighted mc_extra_primaries histogram from step 09. Its uncertainties use the sum of squared event weights per class.

Story order: extra primaries of coherent $\rho^0$ → they are out of time (vertex distance, TOF hits) →
the embedding has the same loss (data against embedding) → incoherent $\rho^0$ loses more, and that part
is in time (the `_incoherent` figures and the profile): not an inefficiency, not corrected.

| file | macro | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| `nprim_extra_primaries.pdf` | `nprim_figures.C` | Number of primary tracks in the event beyond the two of the pair, for all selected $\rho^0$ pairs (the last bin holds everything above 40). | $N_\text{prim}=2$: 85.9%; 1–5 extra 7.0%, 6–20 extra 4.3%, more than 20: 2.7%; loss$_\text{data}=0.1408\pm0.0012$ |
| `nprim_vertex_dz.pdf` | same | Pairs failing $N_\text{prim}=2$ whose vertex is not the highest-ranked one: $z$ of the highest-ranked vertex minus $z$ of the pair vertex, compared with the expectation for a second collision in the same bunch crossing ($z_2-z_1$, both from the in-time $V_z$ distribution; same area). The extra vertices are spread over the whole TPC: they are out of time. | 6460 pairs, RMS 112 cm against 28 cm expected |
| `nprim_extra_tof.pdf` | same | Extra in-time TOF hits (trigger TofMult minus the TOF-matched pions) for the pairs passing and failing $N_\text{prim}=2$. The failing events have almost as few as the passing ones: the extra primaries are not in time. | at most one extra hit: 94.0% (pass), 89.8% (fail) |
| `nprim_data_vs_embedding.pdf` (NEW) | same | Fraction of pairs with 0, 1–4 and 5 or more extra primary tracks: coherent $\rho^0$ data, embedded coherent $\phi$, embedded incoherent $\phi$ (the UPCDst of the embedding does not store vertices with more than 4 tracks, so the pairs are sorted in these three classes). The zero-bias events of the embedding carry the same extra vertices as the data. | data 0.859 / 0.061 / 0.080; coherent embedding 0.875 / 0.055 / 0.070; incoherent embedding 0.866 / 0.055 / 0.078 |
| `nprim_extra_primaries_incoherent.pdf` (NEW) | same | As `nprim_extra_primaries.pdf` for incoherent $\rho^0$. | 1–5 extra 10.5%, 6–20: 6.2%, more than 20: 3.9%; loss $0.2054\pm0.0022$, that is 0.065 more than coherent $\rho^0$ |
| `nprim_vertex_dz_incoherent.pdf` (NEW) | same | As `nprim_vertex_dz.pdf` for incoherent $\rho^0$: the pairs with another, higher-ranked vertex are out-of-time pileup as in the coherent sample. | 3526 pairs, RMS 100 cm against 28 cm expected |
| `nprim_extra_tof_incoherent.pdf` (NEW) | same | As `nprim_extra_tof.pdf` for incoherent $\rho^0$: here the failing events do have extra in-time TOF hits. | at most one extra hit: 87.6% (pass), 64.2% (fail); five or more: 0.7%, 13.6% (coherent: 0.3%, 1.3%) |
| `nprim_tof_profile.pdf` (NEW) | same | Mean number of extra in-time TOF hits against the number of extra primaries, for coherent and incoherent $\rho^0$; line: the expectation if every extra primary were in time (TOF matching efficiency per track times the number of extra tracks). Coherent stays flat (out of time); incoherent rises with the number of extra tracks (in-time particles of the same collision). | coherent 0.26 to 0.5 in all bins; incoherent 0.49, 0.92, 1.39, 1.72, 2.26, 4.6, 7.3; TOF efficiency per pion 0.49 (coherent), 0.42 (incoherent) |

Factors of the chain (`results/<sample>/output/nominal/nprim_factor/`): loss$_\text{data}=0.1408$ (both
chains, coherent $\rho^0$); loss$_\text{embedding}=0.1252$ (coherent $\phi$), 0.1337 (incoherent $\phi$);
$f_{N_\text{prim}}=0.9822$ (coherent), 0.9919 (incoherent). The intermediate chain gives 0.9854 for a weighted embedding loss of 0.1280. The final uncertainty uses the common cut-removal test.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
