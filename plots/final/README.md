# Final figures

Coherent and incoherent φ photoproduction in Au+Au at √s_NN = 200 GeV, |y| < 0.5, neutrons in both ZDCs (XnXn). The analysis note shows Figures 1–4 in "Final Figures". The Letter’s End Matter shows the rapidity spectra (Fig. 5) and the pileup control sample (Fig. 6).

## Drawing and changing them

```bash
./build.sh                       # all six figures
./build.sh fig2_spectrum         # one of them
./build.sh fig5_rapidity         # End Matter rapidity spectra
./build.sh fig6_pileup           # End Matter pileup figure
root -l -b -q fig2_spectrum.C    # quick look, fonts not embedded; run build.sh afterwards
```

The macros read our measurements from `results/`. Figures 2–4 also use `theory.root`.

| To change | Edit |
|---|---|
| text, colours, axes of one figure | `fig1_mass.C`, `fig2_spectrum.C`, `fig3_incoherent.C`, `fig4_suppression.C`, `fig5_rapidity.C`, `fig6_pileup.C` |
| fonts, sizes, colours of all figures | `Style.h` |
| a theory curve or a published point | `make_theory/make_theory.C`; the content of `theory.root` is listed at its top |
| the Sartre curves | `cd make_theory/sartre && ./run.sh` for Figures 2 and 3, or `./run.sh fig2` for Figure 2 alone |
| STARlight in Figures 2 and 3(b) | `./make_theory/run_starlight.sh` |
| our own points | nothing here, rerun `results/` |

`build.sh` remakes `theory.root` only when drawing Figures 2, 3 or 4. ROOT files are not in git. The build needs ROOT, Ghostscript and Poppler. Sartre also needs GSL, Boost and CMake. Figures 1, 2, 5 and 6 are one column wide (86 mm). Figures 3 and 4 span two columns (178 mm).

## Inputs to Figure 1

Run Steps 04 and 05 for the nominal selections in all three regions. Panel (c) reads `pair_pt`, `in_window` and the pileup weight `w` from the `uls` tree in each `data_skim/skim.root`. The points sum the weights in the mass window. Each sideband pair contributes `w × R_nominal` using that region’s `yield_2d/yield_2d.root`. The vertical lines mark the upper edges of the low and intermediate pT intervals, inclusive at 0.10 and 0.30 GeV/c. The BBC veto and PID cuts change above 0.10 GeV/c. Use Figure 2 for the corrected spectrum.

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

**Figure 1.** Pileup-weighted K⁺K⁻ pairs. The mass spectra cover (a) pT ≤ 0.10 GeV/c and (b) 0.30 < pT < 0.90 GeV/c, where coherent and incoherent production dominate, respectively. Solid curves show the fits and dashed curves the background. The uncertainty on each sideband-subtracted yield includes the shared uncertainty on R once. Panel (c) shows reconstructed pair pT for 1.00 < M < 1.04 GeV/c² in 25 MeV/c bins before background subtraction or efficiency corrections. The gray histogram shows scaled sidebands.

**Figure 2.** Cross section against pT². Vertical bars are statistical and boxes systematic. The black curve and 68% band show the joint fit to all 13 points, χ²/ndf = 3.0/9. The fit adds an exponential to the squared Woods-Saxon form factor with interference fixed from coherent ρ⁰ in the same data. The blue Sartre bSat and dashed orange STARlight curves each sum coherent and incoherent production. The Sartre coherent term includes the FFT normalization correction described below. Neither model is scaled to the data. The purple curve is the flux-converted mVMD-GGM coherent contribution alone, without two-source interference.

**Figure 3.** Incoherent cross section. (a) Fit with two shapes measured on free protons, χ²/ndf = 6.4/13: γp → φp from E401 [3] and γp → φY, where the proton breaks up, from ZEUS [4]. The proton data are drawn with the fitted scales. Breakup supplies 0.69 ± 0.22 of the yield. Without it χ²/ndf is 40.0/14. The orange line is dotted where ZEUS has no data. (b) The orange dashed line is the incoherent component of the STARlight prediction in Figure 2. The purple dash-dotted line is the mVMD-GGM XnXn estimate. Neither includes nucleon dissociation. Their respective cross sections for 0.30 < pT < 0.90 GeV/c are 0.429 and 0.230 mb. The remaining curves are Sartre [5] with smooth (gray dotted) and fluctuating (blue solid) nucleons, not scaled to the data. Thin lines: XnXn from Coulomb excitation alone, 0.068 and 0.102 mb for 0.30 < pT < 0.90 GeV/c. Thick lines: with ½(0nXn + Xn0n) added, 0.169 and 0.253 mb. The measured value is 0.264 ± 0.018 ± 0.020 mb. χ² of the thick lines for the seven points is 43.0 and 6.0.

**Figure 4.** Suppression of coherent φ and J/ψ. (a) S_coh, the coherent cross section divided by the impulse approximation. This work gives 0.312 ± 0.053 (stat) ± 0.025 (syst) +0.066 −0.035 (reference). CMS [6], STAR [2] and ALICE [7]; ALICE publishes √S_coh, squared here. Bars are statistical; for ALICE they include the uncorrelated systematic part, for STAR all of it except the luminosity. Boxes are the remaining systematic uncertainties, with those of the impulse approximation where quoted. Bands: Glauber multiple scattering as in STARlight [8], quantum (solid) and classical (dashed), for Pb. (b) S_coh divided by the quantum Glauber value. The line and pointwise 68% band come from a power law fitted to the ten J/ψ points only. The fit treats the points as independent and uses the bar and box errors added in quadrature. In log space each point is weighted by the inverse square of its relative uncertainty.

**Figure 5.** The rapidity spectra use `dsigma_dy` and `dsigma_dy_syst` from the `coherent` and `incoherent` directories of `results/combined/output/final_results.root`. Panel (a) has three bins for pT ≤ 0.10 GeV/c and panel (b) five for 0.30 < pT < 0.90 GeV/c. Horizontal bars span each rapidity bin. Vertical bars show statistical uncertainties and boxes show systematic uncertainties. The boxes omit the common 11.2% scale uncertainty (5% tracking per kaon pair and 10% luminosity). The intermediate region contributes only to the pT spectrum.

## Predictions for Figure 2

The drawing reads the totals from `theory.root`. For each model, `sartre` and `starlight`, the keys end in `_pt2_coherent`, `_pt2_incoherent` and `_pt2_total`. The tables [sartre_spectrum.txt](make_theory/sartre_spectrum.txt) and [starlight.txt](make_theory/starlight.txt) give pT² edges and three contributions in mb/(GeV/c)². The last column already includes the factor ½ for single-sided excitation.

**Sartre.** The same 10,000 fluctuating Au configurations give the mean amplitude and the variance for Figures 2 and 3(b). The block driver evaluates the full transfer grid at each x. To regenerate from scratch, use a clean `make_theory/sartre/build/` directory. The default is six workers, adjustable via `JOBS`. The calculation calls Sartre's differential cross sections directly. The coherent 512 × 512 FFT includes both photon sources. [coherent.sh](make_theory/sartre/coherent.sh) replaces the hard impact-parameter cut in a build copy by the probability of mutual excitation and hadronic survival, applied once to the interfered density. The photon field is Sartre's. We correct the coherent FFT normalization as described below. The coherent integral uses 20 rapidity midpoints. The incoherent part uses the same 100-point [photon flux](make_theory/sartre/photon_flux.txt) as Figure 3(b).

[breakup_mode2.txt](make_theory/sartre/breakup_mode2.txt) contains the 845 points of `breakupmode=2` from `Table_noHadronicCollisions_RHIC_BreakUpMode.root` (SHA-256 `7c8c9ce086d115637da4f16ead49948158db3077fe8099d8a1ae8783e7984a51`). It tabulates a probability against B in fm. The IA table uses γ = 108.4. Its B labels are one multiplicative grid step above the STARlight evaluation points. At the unrounded nodes, entry i has the weight evaluated at 6.38 × 1.007ⁱ fm and is labeled with the next B. The Sartre calculation preserves the tabulated coordinates.

**STARlight.** Set `STARLIGHT_SOURCE` to the source tree and `STARLIGHT_BUILD` to the directory containing `libStarlib.a` if they differ from the paths in the script. The script generates 10 million pairs in each of three independent runs with the beam settings of the IA card, γ = 106.579, classical Glauber scattering and impulse mode off. For coherent production it enables interference and uses breakup mode 2. For incoherent production it adds mode 2 and half of mode 7. Each run uses its own generator cross section before decay and its own generated count including pT overflow. The neutron selection follows the same prescription as Sartre. STARlight uses its internal flux and breakup lookup.

### Coherent FFT normalization

[coherent_normalization.diff](make_theory/sartre/coherent_normalization.diff) applies a local correction to the [Sartre 2.20.1 kernel](https://github.com/tobiastoll/sartre/blob/a3044707c73664950e71b9138c211824f9d562d9/src/CrossSection.cpp#L1127-L1132). Each run patches a fresh build copy before inserting the neutron weight. The original `build/upstream/src/CrossSection.cpp` stays unchanged. [coherent.sh](make_theory/sartre/coherent.sh) builds `build/CrossSectionNormalized.cpp` for the normalization check and `build/CrossSectionXnXn.cpp` for the tagged calculation. The latter is linked directly into `build/coherent` alongside [coherent.cpp](make_theory/sartre/coherent.cpp). All `build/` paths here are relative to `make_theory/sartre/`. The stored coherent column already contains the correction. The plot adds the incoherent column without any further factor.

The tables use the full photonuclear amplitude built from 2N, with dσ/dt = |A|²/(16π). For each transverse polarization the kernel evaluates |M₁ + M₂|², where the two amplitudes correspond to photon emission from opposite beams. This includes the interference term and requires no further factor of two for the emitters. The FFT includes the momentum-space integration measure. In the final sum over ion separation B, each squared amplitude carries the weight (ΔB)²/(16π), where ΔB = 2π/L and L = 2√|t|max. Relative to the released kernel's numerical weight 2/(4π), this changes the coherent term by (ΔB)²/8 in GeV units. For |t|max = 0.90 GeV² the factor is 1.370778. It follows from the grid, independently of the measured yield. For pT ≤ 0.10 GeV/c the coherent and incoherent contributions are 0.66263 and 0.01135 mb.

After the Sartre build, run `cd make_theory/sartre && ./coherent.sh check`. [check_normalization.cpp](make_theory/sartre/check_normalization.cpp) compares the patched FFT with independent quadrature for A(q) = exp(−150 q²) GeV⁻² with q in GeV at y = 0. Both use the sharp B > 2R cut before the XnXn substitution. At pT = 0.020, 0.050 and 0.085 GeV/c the differences are below 0.1% at the production grid extent. The test also varies the extent to 0.625 and 1.60 GeV². This checks the numerical convention for the public FFT implementation. The coordinate-space calculation in Sec. 2.8 of Ref. [10] uses a different integration method. Figure 4 uses STARlight IA independently.

## mVMD-GGM estimates for Figures 2 and 3(b)

The purple curves use V. Guzey, *Predictions for φ photoproduction in Au-Au UPCs at RHIC*, 14 March 2024 (supplied PDF `mVMDGGM_phi_xsec.pdf`, SHA-256 `b5c2a5521dacf0268c80bd3fd0bce7d693a2e57f9a1ccc972eaf85c6ad2c9050`). The neutron selection is our approximation. We hold the photonuclear spectra fixed at W = 14.3 GeV across |y| < 0.5. `writeGuzey()` in [make_theory.C](make_theory/make_theory.C) replaces the two-direction flux 2 × 23.9 in Eqs. (13) and (16) by the integrals of the same tagged flux table used in Fig. 3(b). This gives factors 0.121887 and 0.302341. No data enter them.

- **Coherent.** [guzey_coherent.txt](make_theory/guzey_coherent.txt) contains the visible segments of the central red curve in the PDF's Fig. 2. The vector path on page 3 was read using `pdftocairo -svg -f 3 -l 3`, mapping x = 67.800592 to 434.412032 linearly onto |t| = 0 to 0.05 GeV² and y = 57.347890 to 282.373963 onto log₁₀(rate) = 0 to 3 in the path's local coordinates. The two segments stop at the source frame limit of 1 mb/GeV². Eq. (2) gives pT² = |t| − x²mN². No extrapolation through the minimum, photon momentum smearing or two-source interference is added. The untagged 8.40 mb per unit rapidity in Eq. (17) implies 1.024 mb after the flux replacement over all pT.
- **Incoherent.** Eqs. (11) and (17) give 1.44 × 7 exp(−7 pT²) before the flux replacement. Here the exponential is normalized over physical pT², so the constant from |t|min cancels. The source graph stops at |t| = 0.05 GeV². Panel (b) evaluates the formula beyond that range. It neglects cross-section fluctuations and nucleon dissociation. The tagged integral from 0.30 to 0.90 GeV/c is 0.2304 mb.

## STARlight reference for Figure 4

For Au+Au at 200 GeV, XnXn and |y| < 0.5, [the input card](make_theory/starlight_impulse.in) selects coherent φ production in impulse mode with interference off. STARlight gives 3.593 mb before decay. Of 1,000,000 generated K⁺K⁻ pairs, 888,451 have pair pT ≤ 0.10 GeV/c. Their fraction is 0.888451 ± 0.000315 (MC statistics), giving 3.1922 mb in the measured window. The 3% reference uncertainty for the pT cut is retained. The ratio uses the measured cross section after subtracting the fitted incoherent contribution.

The plot build reads [the production rate and counts](make_theory/starlight_impulse.txt). To regenerate them after changing the card, run the following from `plots/final/` with the project STARlight executable or set `STARLIGHT` to its absolute path.

```bash
./make_theory/run_impulse.sh
./build.sh fig4_suppression
```

## bSat and Sartre

bSat describes the photon as a quark-antiquark pair that scatters off the gluons at its impact parameter, with saturation where they are dense. We use the KMW parameters [9] in Sartre 2.20.1 and, for fluctuating nucleons, its three hot spots per nucleon. The only model parameter we change is the strange-quark mass. The built-in 0.14 GeV gives four times the φ rate measured on free protons. The value used, 0.314 GeV, was fitted to φ photoproduction at HERA [10]. `wave.C` computes the φ wave function for this mass. The other lines of `sartre.diff` are technical (grid option, fixed random seed, two memory errors).

Figure 2 follows the rapidity convention of the public Sartre 2.20.1 kernel. It uses the target momentum fraction in the photon propagator. Eqs. (16) and (20) of [Toll and Nattoja](https://arxiv.org/pdf/2612.29013#page=6) use the photon momentum fraction with the opposite rapidity exponent. These choices agree at y = 0, where the Gaussian normalization check is performed.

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
