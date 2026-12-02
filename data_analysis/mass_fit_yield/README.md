# In-time yields from the mass fit

Pileup-weighted yields, with and without background subtraction. Pairs per bin, not divided
by the bin width, not corrected for efficiency. Input: `../intime_coherent.root`,
`../intime_incoherent.root` (from `../skim_intime.C`).

Two macros, two output folders:

| macro | what it does | output |
|---|---|---|
| `yield_2d.C` | 2-D (y, pT) cells, background subtracted with one ratio R from the integrated fit; also the projections onto pT and y | `output_2d/<sample>/` |
| `yield_1d.C` | 1-D pT bins and 1-D y bins, a mass fit in every bin | `output_1d/<sample>/` |

Run from this folder, the 2-D macro first (the 1-D macro overlays its projection):

```bash
root -l -b -q 'yield_2d.C(0)'
root -l -b -q 'yield_2d.C(1)'
root -l -b -q 'yield_1d.C(0)'
root -l -b -q 'yield_1d.C(1)'
```

`0` is coherent, `1` is incoherent.

## Common to both

- Every pair is filled with its pileup weight `w`; fits are weighted-likelihood fits.
- Signal: Voigtian, Γ fixed to the PDG width. Background: four shapes in q = M − 2 m_K;
  q^a e^(−bq) is nominal, the other three give the background-shape spread.
- Mass window 1.00 < M < 1.04 GeV/c²; fit range 2 m_K < M < 1.2 GeV/c².
- "Without subtraction" is always W_win, the sum of `w` in the mass window.
- Coherent: the track-pT cut is not applied, as in the note's nominal yields.
- The uncertainty of the pileup weight is not included.

## `yield_2d.C`: one R for every cell

1. Fit the weighted mass spectrum of all pairs.
2. R = B_win / B_out from the fitted background: B_win inside the mass window, B_out outside
   it but inside the fit range.
3. In every (y, pT) cell: S = W_win − R·W_out ± √(Σw²_win + R²·Σw²_out), where W_out is the
   sum of `w` outside the window.
4. Projections: add the cells over y (for pT) or over pT (for y).

Files in `output_2d/<sample>/` (`<s>` is the sample):

| file | content |
|---|---|
| `mass_fit_<s>_<shape>.pdf` | the integrated fit for each background shape |
| `yield_2d_<s>.txt` | R of every shape, every cell, the projections, the total |
| `yield_2d_<s>.root` | `yield_2d_nosub`, `yield_2d_sub` (x = y, y = pT); `proj_pt_nosub`, `proj_pt_sub`, `proj_y_nosub`, `proj_y_sub`; `mass_all`; `R_<shape>` |
| `yield_2d_<s>.pdf` | the two 2-D maps |
| `yield_2d_proj_<s>.pdf` | the projections |

## `yield_1d.C`: a fit in every bin

1. Fit the weighted mass spectrum of all pairs.
2. Fix the mass, the resolution and the background shape to that fit.
3. Fit the mass spectrum of every pT bin and every y bin; only the signal yield and the
   background normalization are free.
4. Yield of the bin: S_win, the fitted signal inside the mass window.

Files in `output_1d/<sample>/`:

| file | content |
|---|---|
| `fits_1d_<s>.pdf/.png` | the nominal fit of all pairs and of every bin |
| `yield_1d_<s>.txt` | every fit for the four shapes; summary with the spread over shapes and the 2-D projection |
| `yield_1d_<s>.root` | `yield_pt_nosub`, `yield_pt_fit`, `yield_y_nosub`, `yield_y_fit` (nominal); `yield_pt_fit_<shape>`, `yield_y_fit_<shape>`; the mass spectra |
| `yield_1d_<s>.pdf` | yields without subtraction, from the bin fits, and the 2-D projection |

## Results

Totals:

| | W_win, no subtraction | 2-D cells, S | sum of the 1-D bin fits | fit of all pairs |
|---|---|---|---|---|
| coherent | 44.1 ± 6.1 | 38.7 ± 6.1 ± 1.5 | 37.4 | 37.5 ± 12.5 |
| incoherent | 241.3 ± 14.6 | 215.9 ± 14.7 ± 0.8 | 219.8 | 219.5 ± 19.6 |

The second error on S is the background-shape spread, RMS(R) × W_out. Nominal R: 0.0870
(coherent), 0.1372 (incoherent).

The 1-D bin fits and the projection of the 2-D cells agree in every bin: the largest
difference is 2.6 pairs (incoherent, 0.525 < pT < 0.600 GeV/c), against a statistical error
of about 6. The two use the same pairs, so their difference is not a statistical fluctuation;
it reflects the two background treatments.
