# Intermediate pair-pT panels

Run in `plots/intermediate/` after the nominal intermediate analysis.

```sh
root -l -b -q draw_intermediate.C
```

The macro reads `results/intermediate/output/nominal/`. The BBC veto rejects
events with activity on both sides. The measurement covers |y| < 0.5 in
(0.10, 0.20] and (0.20, 0.30] GeV/c. Each PDF contains one ROOT canvas in
`plots/NoteStyle.h` style. The canvases are also saved in `intermediate.root`.
The numerical checks are in `intermediate_numbers.txt`.

| file | macro | content |
|---|---|---|
| `mass_all.pdf` | draw_intermediate.C | Step 5 weighted unlike-sign kaon pairs. The Voigtian and threshold background use the fit in `../yields/yield_figures.C`. The window-to-sideband background ratio agrees with the stored R = 0.074216. |
| `mass_low.pdf` | draw_intermediate.C | Step 6 mass fit for (0.10, 0.20] GeV/c. Only the two normalizations float. The fitted signal in the window is 6.76 pairs. |
| `mass_high.pdf` | draw_intermediate.C | Step 6 mass fit for (0.20, 0.30] GeV/c. The fitted signal in the window is 10.06 pairs. |
| `bbc_pass.pdf` | draw_intermediate.C | Step 8 accepted pion pairs. ULS minus LS density, modified Söding fit and linear remnant background over 0.6–1.2 GeV/c². |
| `bbc_fail.pdf` | draw_intermediate.C | Step 8 rejected pion pairs with the same model. The fitted yields excluding the remnant give a pass fraction of 0.974906. |
| `prior_pt.pdf` | draw_intermediate.C | Step 14 combined input density and components in the measured interval. The common normalization fixes the integral of the sum to one over 0–1 GeV/c. The 11-point reference fit supplies both amplitudes, the Woods–Saxon radius, low-pT suppression and exponential slope. |
| `response_pt.pdf` | draw_intermediate.C | Step 17 response including efficiency in percent. Columns index reconstructed bins and rows index generated bins, including the two outer bins. Row sums reproduce the generated-bin selection efficiencies. |
| `efficiency_pt.pdf` | draw_intermediate.C | Step 17 selected/generated in generated bins and step 16 reconstructed/generated in analysis bins. Both include the pair PID weight in the numerator. |
| `unfolding_pt.pdf` | draw_intermediate.C | Step 18 sideband dN/dpT after the MC correction. The one-iteration result uses the combined response and prior. The alternative divides by reconstructed/generated. Errors are statistical. |

The mass-window fit yields check the extraction. The nominal sideband yields
are 7.54 and 9.43 weighted pairs. The pion fit parameters are taken directly
from the step 8 fit results and evaluated with the production `DiPion.h`
functions. The efficiency and unfolding markers are displaced by ±3 MeV/c
for display. The recorded dN/dpT values use (GeV/c)⁻¹, with a factor of
10³ on the plotted vertical scale.
