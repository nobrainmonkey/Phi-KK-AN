# Figures of the systematics section (plots/systematics)

All figures use `../NoteStyle.h`, one panel per PDF. Run from this folder, after `results/<sample>/systematics.C`
and `results/combined/joint_fit.C`:

```bash
root -l -b -q draw_systematics.C
root -l -b -q draw_fit_variations.C
```

Both macros only draw what the chain wrote; the rules and decisions are in `results/SYSTEMATICS.md`.
`<s>` is `coherent` or `incoherent`. Numbers files: `systematics_numbers.txt`, `fit_variations_numbers.txt`.
The source and variation panels describe the integrated measurements. The pT panels read the individual bins of `rel_up_total_pt` and `rel_down_total_pt`. The same fractional errors apply to pT². The y panels use the same rule with `rel_up_total_y` and `rel_down_total_y`. The summary figures have a wide left margin for the row names and the sample name above the frame
(not the standard label block). The final result plots of `results/combined/` are not redrawn here.

| file | macro | description | numbers |
|---|---|---|---|
| `sources_<s>.pdf` | draw_systematics.C | Relative uncertainty assigned to every source (bar from −down to +up), the total systematic uncertainty (sources in quadrature) and the statistical error of the integrated cross section. Sources with nothing assigned have no bar. Tracking and luminosity are not included. Nominal: coherent = sideband yield + unfolding; incoherent = sideband yield + bin by bin. | coh: stat 16.7%, syst +7.92 −7.80%; N_prim 4.38, yield method 3.3, pileup 3.1, vertex r 2.8, mass window 2.2, kaon PID +2.0, fit range 1.6, overlap −1.45, signal shape 1.3, BR 1.0, correction method 0.8, ε_BBC 0.5; generated pT shape 0.0. inc: stat 6.9%, syst ±7.65%; N_prim 4.38, vertex r 3.9, pileup 2.7, χ²_KK 2.4, ε_BBC 1.9, yield method 1.7, mass window 1.7, signal shape 0.8, generated pT shape 0.3, fit range 0.3, correction method 0.1. Generated y shape: dropped for both |
| `variations_<s>.pdf` | draw_systematics.C | Shift of the integrated cross section for every variation of the chain, in percent of the nominal. Cut variations: bar = σ_Δ with σ_Δ² = \|σ_var² − σ_nom²\|, marker by the Barlow ratio \|Δ\|/σ_Δ (≤ 1 green circle, 1–2 orange square, > 2 red triangle). Open circles have no subset test. The marker is a diagnostic. The source decision is in systematics.txt. | coh: nhits25 +9.4% (0.59), bin fits −3.3%, 1-D bin by bin −0.8%, 2-D bin by bin −0.3%. inc: no_nprim2 −4.8% (2.36), vr3 +4.4% (2.17), chi2kk8 −2.5% (2.92) |
| `uncertainty_pt_<s>.pdf`, `uncertainty_y_<s>.pdf` | draw_systematics.C | Relative statistical error and total systematic uncertainty (upward, downward) of every bin of dσ/dpT and dσ/dy. | coh pT syst (+/−) [%] 12.9/12.8, 20.0/19.9, 14.4/14.3, 15.6/15.8. inc pT syst [%] 9.7, 9.0, 9.9, 7.4, 7.3, 9.6, 13.4. coh y (+/−) [%] 10.4/10.3, 12.8/12.8, 8.4/8.3. inc y [%] 8.5, 8.0, 8.9/9.0, 10.6, 14.0. |
| `fit_variations_R.pdf` | draw_fit_variations.C | Radius from 31 refits of the 13-bin spectrum. Names follow coherent / intermediate / incoherent order. A single name applies to all three. A dash keeps that region at nominal. | R = 6.980 ± 0.770 (stat) ± 0.786 (syst) fm. Shifts include nhits25 +1.069 (unassigned), vr3 +0.722, mass wide +0.217 and 2-D bin by bin −0.167 fm. |
| `fit_variations_b.pdf` | draw_fit_variations.C | Exponential slope from the same refits. | b = 3.327 ± 0.292 (stat) ± 0.243 (syst) (GeV/c)⁻². Shifts include nhits25 +0.231, vz100 −0.097 and no nprim2 +0.094 (normalization diagnostic). |

Style (2026-12-03): sources blue, total red, statistical grey; nominal fit band grey with a red line; points black.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
