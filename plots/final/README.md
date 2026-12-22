# Final figures

Coherent and incoherent φ photoproduction in Au+Au at √s_NN = 200 GeV, |y| < 0.5, neutrons in both ZDCs (XnXn). The analysis note shows them in the section "Final Figures".

## Drawing and changing them

```bash
./build.sh                       # all four figures, 10 s
./build.sh fig2_spectrum         # one of them
root -l -b -q fig2_spectrum.C    # quick look, fonts not embedded; run build.sh afterwards
```

Each macro reads our results from `results/` and everything else from `theory.root`, and draws them together.

| To change | Edit |
|---|---|
| text, colours, axes of one figure | `fig1_mass.C`, `fig2_spectrum.C`, `fig3_incoherent.C`, `fig4_suppression.C` |
| fonts, sizes, colours of all four | `Style.h` |
| a theory curve or a published point | `make_theory/make_theory.C`; the content of `theory.root` is listed at its top |
| the Sartre curves | `cd make_theory/sartre && JOBS=10 ./run.sh`, 12 minutes, writes `make_theory/sartre.txt` |
| our own points | nothing here, rerun `results/` |

`build.sh` always remakes `theory.root` first, because the fit in figure 3(a) uses our points. Root files are not in git. Needs ROOT, Ghostscript and Poppler; Sartre also needs GSL, Boost and cmake. Figures 1 and 2 are one column wide (86 mm), figures 3 and 4 two columns (178 mm).

## Story

1. φ → K⁺K⁻ is seen where the whole nucleus scatters (pT ≤ 0.10 GeV/c) and where a single nucleon does (0.30 < pT < 0.90 GeV/c).
2. One spectrum over three decades in pT² contains both: a steep fall that gives the radius of the nucleus, R_WS = 7.0 fm, and a slow one, b = 3.3 (GeV/c)⁻², from scattering on a single nucleon.
3. Above 0.3 GeV/c the data favour breakup of the struck nucleon. Sartre agrees with them if the nucleons fluctuate. Smooth nucleons are disfavoured.
4. Coherent φ is 31% of the impulse approximation. After division by quantum Glauber multiple scattering, φ and J/ψ are compatible with one trend.

## What XnXn means here

The trigger requires a signal in both ZDCs, so every event has at least one neutron on each side. This says nothing about where the neutrons come from, and the origin differs between the two processes.

- Coherent: φ production leaves both nuclei in their ground state. The neutrons come from further photons that excite both nuclei in the same encounter (Coulomb XnXn).
- Incoherent: the struck nucleus breaks up and emits neutrons itself. Only the photon emitter has to be excited by a further photon.

In classes of Coulomb excitation, the measured incoherent cross section is therefore XnXn + ½(0nXn + Xn0n). The half selects the events in which the excited nucleus is the photon emitter. The struck nucleus is taken to emit a neutron always.

| Process | Coulomb classes | Photon flux n(k₊) + n(k₋), average over \|y\| < 0.5 |
|---|---|---|
| Coherent | XnXn | 5.83 |
| Incoherent | XnXn + ½(0nXn + Xn0n) | 14.45 |

The cross sections are quoted for the trigger condition. Their ratio is not the ratio of the two photonuclear cross sections, because the fluxes differ by a factor 2.5. STAR makes the same distinction for J/ψ [1,2].

## Captions

**Figure 1.** Mass of K⁺K⁻ pairs with (a) pT ≤ 0.10 GeV/c and (b) 0.30 < pT < 0.90 GeV/c. Pairs are weighted for out-of-time pileup. Empty bins in (a) have no point. Lines: fit of a φ peak on a smooth background (dashed). N_φ is the yield in 1.00 < M < 1.04 GeV/c² after sideband subtraction, with its statistical uncertainty.

**Figure 2.** Cross section against pT². Vertical bars are statistical, boxes systematic; tracking efficiency and luminosity are not included. Black line: fit to all 13 points, χ²/ndf = 3.0/9, with its 68% band. It is the sum of a Woods-Saxon form factor squared times a low-pT interference factor (blue) and an exponential (orange). The interference factor is fixed from coherent ρ⁰ in the same data. The minima belong to the fit function and are not resolved by the data.

**Figure 3.** Incoherent cross section. (a) Fit with two shapes measured on free protons, χ²/ndf = 6.4/13: γp → φp from E401 [3] and γp → φY, where the proton breaks up, from ZEUS [4]. The proton data are drawn with the fitted scales. Breakup supplies 0.69 ± 0.22 of the yield. Without it χ²/ndf is 40.0/14. The orange line is dotted where ZEUS has no data. (b) Sartre [5] with smooth (dashed) and fluctuating (solid) nucleons, not scaled to the data. Thin lines: XnXn from Coulomb excitation alone, 0.068 and 0.102 mb for 0.30 < pT < 0.90 GeV/c. Thick lines: with ½(0nXn + Xn0n) added, 0.169 and 0.253 mb. The measured value is 0.264 ± 0.018 ± 0.020 mb. χ² of the thick lines for the seven points is 43.0 and 6.0.

**Figure 4.** Suppression of coherent φ and J/ψ. (a) S_coh, the coherent cross section divided by the impulse approximation. This work gives 0.312 ± 0.053 (stat) ± 0.025 (syst) +0.066 −0.035 (reference). CMS [6], STAR [2] and ALICE [7]; ALICE publishes √S_coh, squared here. Bars are statistical; for ALICE they include the uncorrelated systematic part, for STAR all of it except the luminosity. Boxes are the remaining systematic uncertainties, with those of the impulse approximation where quoted. Bands: Glauber multiple scattering as in STARlight [8], quantum (solid) and classical (dashed), for Pb. (b) S_coh divided by the quantum Glauber value. The line and pointwise 68% band come from a power law fitted to the ten J/ψ points only. The fit treats the points as independent and uses the bar and box errors added in quadrature. In log space each point is weighted by the inverse square of its relative uncertainty.

## STARlight reference for Figure 4

For Au+Au at 200 GeV, XnXn and |y| < 0.5, [the input card](make_theory/starlight_impulse.in) selects coherent φ production in impulse mode with interference off. STARlight gives 3.593 mb before decay. Of 1,000,000 generated K⁺K⁻ pairs, 888,451 have pair pT ≤ 0.10 GeV/c. Their fraction is 0.888451 ± 0.000315 (MC statistics), giving 3.1922 mb in the measured window. The 3% reference uncertainty for the pT cut is retained. The ratio uses the measured cross section after subtracting the fitted incoherent contribution.

The plot build reads [the production rate and counts](make_theory/starlight_impulse.txt). To regenerate them after changing the card, run the following from `plots/final/` with the project STARlight executable or set `STARLIGHT` to its absolute path.

```bash
./make_theory/run_impulse.sh
./build.sh fig4_suppression
```

## bSat and Sartre

bSat describes the photon as a quark-antiquark pair that scatters off the gluons at its impact parameter, with saturation where they are dense. Sartre 2.20.1 is used as published, with its built-in KMW parameters [9] and, for fluctuating nucleons, its three hot spots per nucleon. The only change is the strange-quark mass. The built-in 0.14 GeV gives four times the φ rate measured on free protons. The value used, 0.314 GeV, was fitted to φ photoproduction at HERA [10]. `wave.C` computes the φ wave function for this mass. The other lines of `sartre.diff` are technical (grid option, fixed random seed, two memory errors).

## Open before submission

- Uncertainties of tracking efficiency and luminosity are not assigned.
- The impulse approximation uses the forward γp → φp rate of STARlight. With the lower E401 rate S_coh is 0.37. The box covers this.
- Ref. [10] is a preprint and gives no uncertainty for 0.314 GeV.
- STAR has shown coherent K⁺K⁻ photoproduction in proceedings (J. Subatomic Part. Cosmol. 6, 100561). Check them before calling anything a first measurement.

## References

[1] STAR, Phys. Rev. C 110, 014911 (2024), arXiv:2311.13632.
[2] STAR, Phys. Rev. Lett. 133, 052301 (2024), arXiv:2311.13637.
[3] J. Busenitz et al., Phys. Rev. D 40, 1 (1989). HEPData ins285137, table 6.
[4] ZEUS, Eur. Phys. J. C 14, 213 (2000), hep-ex/9910038. HEPData ins508770, table 6.
[5] T. Toll and T. Ullrich, Phys. Rev. C 87, 024913 (2013) and Comput. Phys. Commun. 185, 1835 (2014).
[6] CMS, Phys. Rev. Lett. 135, 262301 (2025), arXiv:2504.05193.
[7] ALICE, JHEP 10 (2023) 119, arXiv:2305.19060.
[8] S. R. Klein et al., Comput. Phys. Commun. 212, 258 (2017), arXiv:1607.03838.
[9] H. Kowalski, L. Motyka and G. Watt, Phys. Rev. D 74, 074016 (2006), hep-ph/0606272.
[10] T. Toll and V. Nattoja, arXiv:2612.29013.
