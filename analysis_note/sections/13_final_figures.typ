= Final Figures <sec:final_figures>

The four figures of this section are intended for the publication.
The macros in `plots/final/` read our points from `results/` and every model curve and published point from `plots/final/theory.root`.

== Meaning of $X n X n$ <sec:final_xnxn>

The trigger requires at least one neutron in each ZDC, whatever the origin of the neutrons.
Coherent $phi.alt$ production leaves both nuclei in their ground state, so the neutrons come from additional photons that excite both nuclei (Coulomb $X n X n$).
In incoherent production the struck nucleus breaks up and is taken to always emit neutrons, so only the photon emitter has to be excited by an additional photon.
In terms of Coulomb excitation, the measured incoherent cross section therefore contains $X n X n + 1/2 (0 n X n + X n 0 n)$, where the factor $1/2$ selects the events in which the excited nucleus is the photon emitter.
The photon flux of this sum is $14.45$, compared with $5.83$ for the coherent cross section (averages over $abs(y) < 0.5$), so the ratio of the two measured cross sections is not the ratio of the photonuclear ones.

== bSat Model <sec:final_bsat>

In the bSat dipole model the photon splits into a quark--antiquark pair, which scatters off the gluons at its impact parameter, with saturation where they are dense.
The mean amplitude over $10^4$ gold configurations determines coherent production and its variance determines incoherent production. We vary the nucleon positions and, for fluctuating nucleons, the three hot spots inside each nucleon.
We use Sartre 2.20.1 (Phys. Rev. C *87*, 024913 (2013)) with KMW parameters (Phys. Rev. D *74*, 074016 (2006)).
We set the strange-quark mass to $0.314 thin "GeV"$ from the HERA fit (arXiv:2612.29013). The default $0.14 thin "GeV"$ gives four times the measured free-proton rate.

For the coherent Sartre prediction in @fig:final_spectrum, we use STARlight’s $X n X n$ breakup probability with hadronic survival and correct the numerical integration over the ion separation. The separate STARlight prediction uses classical Glauber scattering with coherent interference.

For the mVMD-GGM midrapidity spectra (V. Guzey, 14 March 2024), we replace the untagged flux $2 times 23.9$ by 5.83 (coherent) and 14.45 (incoherent). The former omits interference, the latter nucleon dissociation ($B_phi.alt = 7 thin "GeV"^(-2)$).

== Physics Message

- *The signal (@fig:final_mass).* The $phi.alt$ is seen where the whole nucleus scatters and where a single nucleon does.
- *Two processes in one spectrum (@fig:final_spectrum).* The steep and slow falls probe the nucleus and the nucleon, respectively. We fix the low-$p_T$ interference in the fit from $rho^0$.
- *The data favour breakup of the struck nucleon (@fig:final_incoherent).* The incoherent spectrum falls more slowly than production on a proton that stays intact. It is described once the shape measured for protons that break up is added. bSat agrees with the data if the nucleons fluctuate, and smooth nucleons are disfavoured.
- *Coherent $phi.alt$ is suppressed (@fig:final_suppression).* Of $10^6$ STARlight IA pairs generated with interference off, $888451$ pass $p_T <= 0.10 thin "GeV"\/c$. This gives $3.593 times 0.888451 = 3.192$ mb and a measured-to-IA ratio of 0.31. After the quantum Glauber correction, $phi.alt$ and $J\/psi$ are compatible with one trend.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  inset: 0pt,
  column-gutter: 1.2em,
  [#figure(image("../../plots/final/fig1_mass.pdf", width: 100%), caption: [Pileup-weighted $K^+ K^-$ pairs. Coherent production dominates in (a) and incoherent production in (b). The curves show the mass fits (solid) and background (dashed). $N_phi.alt$ is the sideband-subtracted yield. (c) Reconstructed pair $p_T$ in $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ before efficiency corrections. The gray histogram shows sidebands scaled by the respective $R$ in each of the three regions marked by vertical lines.]) <fig:final_mass>],
  [#figure(image("../../plots/final/fig2_spectrum.pdf", width: 100%), caption: [Cross section in all 13 $p_T^2$ bins with the fit of @sec:joint_fit (black line with 68% band). Sartre (blue) and STARlight (orange) include both processes. Purple shows the coherent mVMD-GGM estimate. Vertical bars are statistical, boxes systematic.]) <fig:final_spectrum>],
)

*IA uncertainty from the forward $gamma p -> phi.alt p$ cross section (@fig:final_suppression).* At midrapidity, $W_(gamma p) = 14.28 thin "GeV"$ corresponds to $E_gamma^"lab" = 108.2 thin "GeV"$ on a stationary proton.
E401 measured $sigma_"el" = 0.608 plus.minus 0.116 thin upright(mu)"b"$ in the $105$--$125 thin "GeV"$ bin (Busenitz et al., Phys. Rev. D *40*, 1 (1989), #link("https://doi.org/10.17182/hepdata.23148.v1/t4")[Table VII]).
We fit $F exp(-b abs(t))$ to the seven E401 hydrogen bins in #link("https://doi.org/10.17182/hepdata.23148.v1/t6")[Table~IX] alone, averaging over each bin. We assume that the slope $b = 5.91 plus.minus 0.27 thin "GeV"^(-2)$ from the full $35$--$165 thin "GeV"$ sample applies in this energy bin. This gives $F approx b sigma_"el" approx 3.6 thin upright(mu)"b"\/"GeV"^2$. E401's own fit over the full energy range includes a quadratic term in the exponent and gives $F = 3.11 plus.minus 0.33 thin upright(mu)"b"\/"GeV"^2$ (Table~XI).
Since the IA reference scales with $F$, replacing the nominal STARlight value of $4.27 thin upright(mu)"b"\/"GeV"^2$ by this estimate raises $S_"coh"$ from $0.312$ to $0.370$. We include the shift $4.27\/3.6-1 approx 18.6%$ in the upward reference uncertainty.

#figure(image("../../plots/final/fig3_incoherent.pdf", width: 92%), caption: [Incoherent cross section. (a) Fit with two shapes measured on free protons ($chi^2\/"ndf" = 6.4\/13$): $gamma p -> phi.alt p$ from E401 (Phys. Rev. D *40*, 1 (1989)) and $gamma p -> phi.alt Y$, where the proton breaks up, from ZEUS (Eur. Phys. J. C *14*, 213 (2000)). The proton data use the fitted scales. Dots mark the ZEUS extrapolation. Breakup supplies $0.69 plus.minus 0.22$ of the yield; without it $chi^2\/"ndf" = 40.0\/14$. (b) STARlight (orange) and mVMD-GGM (purple) omit nucleon dissociation. The latter neglects cross-section fluctuations. Thin Sartre curves require Coulomb $X n X n$. Thick curves add $1/2 (0 n X n + X n 0 n)$. Their $chi^2$ for the seven points is $43.0$ (smooth) and $6.0$ (fluctuating).]) <fig:final_incoherent>

#figure(image("../../plots/final/fig4_suppression.pdf", width: 92%), caption: [Suppression of coherent $phi.alt$ and $J\/psi$. (a) $S_"coh"$, the coherent cross section relative to the impulse approximation (IA), from this work, CMS (Phys. Rev. Lett. *135*, 262301 (2025)), STAR (Phys. Rev. Lett. *133*, 052301 (2024)) and ALICE (JHEP *10* (2023) 119, published as $sqrt(S_"coh")$). Bands span quantum (solid) and classical (dashed) STARlight predictions for Pb. (b) $S_"coh"$ divided by the quantum Glauber value. The power-law fit (68% band) treats the ten $J\/psi$ points as independent and combines bar and box errors in quadrature. For this work $S_"coh" = 0.312 plus.minus 0.053 "(stat)" plus.minus 0.025 "(syst)" thin ""^(+0.066)_(-0.035) "(reference)"$, using STARlight IA. Bars show statistical and, for ALICE and STAR, uncorrelated systematic errors. Boxes show the remaining errors. The common 11.2% scale uncertainty of this measurement is omitted.]) <fig:final_suppression>
