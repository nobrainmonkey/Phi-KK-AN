# BBC and ZDC checks

`bbc_zdc_check.pdf` is the write-up (`typst compile bbc_zdc_check.typ`). The figures are in `fig/`, the macros in `macros/`.

```
cd macros
./run_all.sh           # everything, from data/ and results/
./run_all.sh figures   # only draw the figures again
```

The macros read the tuples in `data/` and the outputs of `results/coherent` and `results/incoherent`. Neither the tuples nor any ROOT file is in git, so run them in a folder that has both. Outputs go to `macros/work/`; only the text files are tracked.

| Figure | Drawn by | Inputs made by |
|---|---|---|
| 1, 2 | `figures_all.C` | `rhofit.C`, `g_phi.C` |
| 3 | `figures_all.C` | `g_phi.C` |
| 4 | `figures_all.C` | `rhopt.C`, `line_fit.C`, `phibins.C` |
| 5 | `figures_all.C` | `g_zdc.C` |
| 6 | `figures_all.C` | `g_y.C` |
| 7 | `figures_all.C` | `side.C`, `rhoside.C` |
| 8 | `figures_all.C` | `hadronic2.C`, `g_map.C` |
| 9 | `figures_all.C` | `rhofit.C`, `g_phi.C` |
| 10 | `figures_all.C` | `target.C`, `g_vz.C` |
| 11 | `a2_fig17.C` | `a2_zdc.C`, `a2_btoy2.C` (model values are typed in) |
| 12 | `a2_coh.C` | `a2_rho.C`, `a2_coh_mc.C` |
| 13 | `a2_fig.C` | `a2_slim.C`, `a2_mc.C`, `a2_tof.C` |
| 14 | `a2_fig13.C` | `a2_both.C`, `a2_mix0.C`, `a2_mixtof.C` |

The file names in `fig/` keep the numbers used while the checks were made, so Figures 11, 12 and 14 are `fig17`, `fig15` and `fig13`; Figure 13 is `fig11`.

Cuts and event reading are in `common.h` (BBC, rho0 and coherent phi) and `a2_common.h` (incoherent phi).

Text numbers that are not on a figure come from `rhoshare.C` (background share of the rho0 sample), `a2_corr.C`, `a2_tof59.C`, `a2_coh_n.C`, `a2_coh_bins.C` and `a2_pile2.C`. The cross sections in Figure 2 are copied from the `results/incoherent` outputs. Not included: the fits with other background models and mass ranges (significance ranges in Section 1) and the one-off check of the ZDC signal on the struck side (72%, 54% and 47% in Section 2).
