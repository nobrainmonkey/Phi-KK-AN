# Figures of the systematics section (plots/systematics)

All figures use `../NoteStyle.h`, one panel per PDF. Run from this folder, after `results/<sample>/systematics.C`
and `results/combined/joint_fit.C`:

```bash
root -l -b -q draw_systematics.C
root -l -b -q draw_fit_variations.C
```

Both macros only draw what the chain wrote; the rules and decisions are in `results/SYSTEMATICS.md`.
`<s>` is `coherent` or `incoherent`. Numbers files: `systematics_numbers.txt`, `fit_variations_numbers.txt`.
The summary figures have a wide left margin for the row names and the sample name above the frame
(not the standard label block). The final result plots of `results/combined/` are not redrawn here.

| file | macro | description | numbers |
|---|---|---|---|
| `sources_<s>.pdf` | draw_systematics.C | Relative uncertainty assigned to every source (bar from −down to +up), the total systematic uncertainty (sources in quadrature) and the statistical error of the integrated cross section. Sources with nothing assigned have no bar. Tracking and luminosity are not included. Nominal: coherent = sideband yield + unfolding; incoherent = sideband yield + bin by bin. | coh: stat 16.7%, syst +7.8 −7.7%; N_prim 4.1, yield method 3.3, pileup 3.1, vertex r 2.8, mass window 2.2, kaon PID +2.0, fit range 1.6, overlap −1.6, signal shape 1.3, BR 1.0, correction method 0.8, ε_BBC 0.5; generated pT shape 0.0 (0.6 in dσ/dy). inc: stat 6.9%, syst ±7.5%; N_prim 4.1, vertex r 3.9, pileup 2.7, χ²_KK 2.4, ε_BBC 1.9, yield method 1.7, mass window 1.7, signal shape 0.8, generated pT shape 0.3 (2.8 in dσ/dy), fit range 0.3, correction method 0.1. Generated y shape: dropped for both |
| `variations_<s>.pdf` | draw_systematics.C | Shift of the integrated cross section for every variation of the chain, in percent of the nominal. Cut variations: bar = σ_Δ with σ_Δ² = \|σ_var² − σ_nom²\|, marker by the Barlow ratio \|Δ\|/σ_Δ (≤ 1 green circle, 1–2 orange square, > 2 red triangle). Same-event variations (open black circles): no bar, the full difference is used. | coh: no_nprim2 −14.7 ± 7.8 (1.88), vz35 −5.8 ± 3.0 (1.90), vr3 +2.8 (full), nhits25 +9.4 ± 16.0 (0.59), bkg_power −5.1 ± 1.3 (3.91), bin fits −3.3, 1-D bin by bin −0.8, 2-D bin by bin −0.3. inc: no_nprim2 −4.6 ± 2.0 (2.28), vr3 +4.4 ± 2.0 (2.17), chi2kk8 −2.5 ± 0.9 (2.92), unfolding +0.1, 2-D bin by bin −0.0 |
| `uncertainty_pt_<s>.pdf`, `uncertainty_y_<s>.pdf` | draw_systematics.C | Relative statistical error and total systematic uncertainty (upward, downward) of every bin of dσ/dpT and dσ/dy. | coh pT: stat 39.7, 24.3, 26.4, 42.9%; syst +7.8, −7.6 (−8.4 in the last bin, from the overlap). coh y: stat 34.3, 39.7, 22.4%; syst +7.8 −7.7. inc pT: stat 13–19%, syst 7.5%. inc y: stat 12–14%, syst 8.0% |
| `fit_variations_R.pdf` | draw_fit_variations.C | Woods-Saxon radius R of the combined dσ/dpT² fit repeated for every variation (name: coherent / incoherent variation, written once when equal), with its fit error; line and band: nominal ± statistical error. | nominal 7.20 ± 0.80 fm, syst 0.64; largest shifts: nhits25 +0.88 (grey zone, not assigned), vr3 +0.57, mass_wide +0.22, mass_narrow −0.17, chi2kk10 −0.15, 2-D bin by bin −0.14, 1-D bin by bin +0.13 |
| `fit_variations_b.pdf` | draw_fit_variations.C | Same for the incoherent slope b. | nominal 3.40 ± 0.31 (GeV/c)⁻², syst 0.23; largest shifts: nhits25 +0.21, vz100 −0.12, chi2kk8 −0.10, no_bbc_veto +0.09 |

Style (2026-12-03): sources blue, total red, statistical grey; nominal fit band grey with a red line; points black.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
