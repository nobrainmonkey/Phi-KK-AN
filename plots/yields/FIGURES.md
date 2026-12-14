# Figures: yield extraction

Run `yield_figures.C` once for each outer sample from this folder.

```bash
root -l -b -q 'yield_figures.C("coherent")'
root -l -b -q 'yield_figures.C("incoherent")'
```

Note style of `../NoteStyle.h` (data: black filled circles; fit: red; signal part: blue dashed;
background part: green long-dashed; second data set: blue open circles). `<s>` is `coherent` or
`incoherent`. The macro draws the outputs of chain steps 4 (`data_skim`), 5 (`yield_2d`) and 6
(`yield_1d`). The chain saves histograms but not fitted functions, so the fits are repeated on the saved
histograms with the same model and options. The starting signal yield is 50 for coherent and
200 for incoherent fits, including the bootstrap. The macro checks the fit results against the
chain and records them in `yield_figures_<s>.txt`. The file `yield_bootstrap_values_<s>.txt`
stores $R$, $W_\text{win}$ and $W_\text{out}$ of each accepted resample. The macro compares
the number of retained fits and both ends of the central 68% interval to step 5. Move the cache
aside before rerunning if the inputs or fit settings change. The intermediate panels are
documented in [the intermediate figure guide](../intermediate/FIGURES.md).

Story order: like-sign pairs (is there combinatorial background?) → mass fit → background shapes →
bootstrap of R → bootstrap of the yield → cells → projections → bin fits (appendix or a few examples) →
signal template.

| file | macro | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| `yield_mass_ls_<s>.pdf` (NEW) | `yield_figures.C` | Pileup-weighted mass spectrum of the selected unlike-sign pairs and of the like-sign pairs with the same selection (trees `uls`, `ls` of the data skim), with the mass window (dashed). The like-sign pairs are not used in the yield; the figure shows how small the combinatorial part is. | coherent: 2 LS pairs in the fit range (126 ULS), 0 in the window (54 ULS); incoherent: 68 (754 ULS), 9 in the window (412 ULS), sum of weights 7.63 against 362.07 = 2.2% |
| `yield_mass_fit_<s>.pdf` | same | Pileup-weighted mass spectrum of all selected ULS pairs with the nominal fit (Voigtian with the PDG width plus $q^a e^{-bq}$, binned weighted likelihood, function integrated over each bin), its signal and background parts, and the mass window (dashed). The background of this fit gives $R=B_\text{win}/B_\text{out}$. | coherent: $\chi^2$/ndf 39.7/34, $M=1018.1$ MeV, $\sigma=4.4$ MeV, $R=0.087\pm0.033$; incoherent: 118.7/134, $M=1019.56$ MeV, $\sigma=1.83$ MeV, $R=0.136\pm0.027$ |
| `yield_mass_shapes_<s>.pdf` | same | The same spectrum outside the mass window (the pairs that constrain the background), with the background part of the fits with the four shapes; the grey band is the mass window, where $R$ needs the background. | R: coherent 0.087 (nominal), 0.150 ($\sqrt q$, not used), 0.118 ($q^a$), 0.098 (linear); incoherent 0.136, 0.139, 0.140, 0.135. $\chi^2$/ndf coherent 39.7/34, 42.8/35, 43.3/35, 46.1/35; incoherent 118.7/134, 118.7/135, 119.0/135, 121.7/135 |
| `yield_bootstrap_R_<s>.pdf` | same | $R$ of the nominal fit repeated on 1000 bootstrap resamples of the pairs (each pair enters a Poisson(1) number of times), with the central 68% interval (band), the nominal $R$ and the $R$ of the three other shapes. | coherent: 993 fits converged, interval 0.052–0.117, $\sigma_R=0.033$; incoherent: 999, 0.103–0.157, $\sigma_R=0.027$ |
| `yield_bootstrap_S_<s>.pdf` | same | Each retained resample gives $S=W_\text{win}-R\,W_\text{out}$ using its own $R$ and weight sums. A Gaussian with the measured mean and RMS is shown for comparison. The vertical line marks the nominal yield. This spread checks the propagated statistical error. | Coherent mean 39.1, RMS 6.40, central 68% half-width 6.47, skewness $+0.10$, excess kurtosis $+0.06$ (nominal 38.72, propagated error 6.45). Incoherent mean 321.52, RMS 20.53, half-width 21.16, skewness $+0.03$, excess kurtosis $-0.16$ (nominal 319.92, propagated error 19.93). |
| `yield_cells_<s>.pdf` | same | Yield $S=W_\text{win}-R\,W_\text{out}$ in the cells of pair rapidity and pair $p_T$, pairs per cell. | coherent total $S=38.7\pm6.5$ ($N_\text{win}=54$, $W_\text{win}=44.1$, $W_\text{out}=61.4$); incoherent $S=319.9\pm19.9$ ($N_\text{win}=412$, $W_\text{win}=362.1$, $W_\text{out}=308.9$) |
| `yield_pt_<s>.pdf`, `yield_y_<s>.pdf` | same | Pairs per bin against pair $p_T$ (pair rapidity): the weighted pairs in the window $W_\text{win}$, the nominal sideband yield $S$ (horizontal bars: bin width) and the yield $S_\text{win}$ of the 1-D bin fits. The three sets are shifted horizontally. | sums: coherent $S$ 38.7, bin fits 37.5 ($p_T$) / 37.4 ($y$); incoherent $S$ 319.9, bin fits 324.8 / 324.6 |
| `yield_binfit_<s>_pt<k>.pdf`, `yield_binfit_<s>_y<k>.pdf` (k from 0; coherent 4 + 3, incoherent 7 + 5) | same | 1-D fit of one bin (chain step 6): mass, resolution and background shape fixed to the fit of all pairs; free are the signal yield and the background normalisation. The text gives the fitted signal inside the window. | per bin in `yield_figures_<s>.txt` |
| `yield_template_fit_<s>.pdf` | same | Peak region of the mass spectrum with two fits, drawn as the expected pairs per mass bin: the Voigtian, and the reconstructed mass distribution of the simulation (`rc_mass` of the MC efficiency step, shifted in mass, yield free) in its place. This is the variation `signal_template`. | coherent: template $\chi^2$/ndf 34.9/35 (Voigtian 39.7/34), shift $+0.8$ MeV, $S_\text{win}$ 39.3 against 37.5, $R$ 0.079; incoherent: 119.0/135 (118.7/134), shift $+0.2$ MeV, $S_\text{win}$ 322.2 against 324.3, $R$ 0.145 |

Notes

- Coherent mass bins are 5.3 MeV/$c^2$ (40 bins), incoherent 1.5 MeV/$c^2$ (140 bins), fit range $2m_K$ to 1.2 GeV/$c^2$.
- Why the error of $R$ is a bootstrap: the linear propagation of the fit covariance gives $R=0.087\pm0.19$
  (coherent, $a=1.9\pm5.4$, $b=15\pm47$, correlation 0.998) and $0.136\pm0.020$ (incoherent, $a=0.56\pm0.21$,
  $b=1.9\pm2.2$, correlation 0.85). With 126 pairs the two shape parameters of the coherent fit are almost
  degenerate and the linear propagation is not valid; the bootstrap gives $\pm0.033$ and $\pm0.027$.
- The fits of the incoherent bootstrap print GSL integration messages (a background integral near
  threshold); the results agree with the chain to the printed digits.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
