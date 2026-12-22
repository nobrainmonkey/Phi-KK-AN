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
The incoherent cross section then measures how much the target changes from event to event. Smooth nucleons only change their positions in the nucleus; fluctuating nucleons, made of three hot spots, also change their shape.
We run the Sartre generator (version 2.20.1, Phys. Rev. C *87*, 024913 (2013)) with its built-in KMW parameters (Phys. Rev. D *74*, 074016 (2006)).
The only parameter we change is the strange-quark mass, $m_s = 0.314 thin "GeV"$ instead of $0.14 thin "GeV"$, a value fitted to $phi.alt$ photoproduction at HERA (arXiv:2612.29013). With the built-in mass the model gives four times the $phi.alt$ rate measured on free protons.
The curves include the photon flux and are not scaled to our data.

== Physics Message

- *The signal (@fig:final_mass).* The $phi.alt$ is seen where the whole nucleus scatters and where a single nucleon does.
- *Two processes in one spectrum (@fig:final_spectrum).* The steep fall at low $p_T^2$ reflects the radius of the gold nucleus, and the slow fall at high $p_T^2$ scattering on a single nucleon. The drop of the fit at the lowest $p_T^2$ is the interference of the two nuclei, fixed from $rho^0$.
- *The data favour breakup of the struck nucleon (@fig:final_incoherent).* The incoherent spectrum falls more slowly than production on a proton that stays intact. It is described once the shape measured for protons that break up is added. bSat agrees with the data if the nucleons fluctuate, and smooth nucleons are disfavoured.
- *Coherent $phi.alt$ is suppressed (@fig:final_suppression).* The cross section is 31% of the impulse approximation. For $X n X n$ and $abs(y)<0.5$, STARlight with interference off gives $3.593$ mb before decay. Of $10^6$ generated pairs, $888451$ have $p_T <= 0.10 thin "GeV"\/c$, giving an IA reference of $3.192$ mb. After division by the quantum value, $phi.alt$ and $J\/psi$ are compatible with one trend.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  inset: 0pt,
  column-gutter: 1.2em,
  [#figure(image("../../plots/final/fig1_mass.pdf", width: 100%), caption: [Mass of $K^+ K^-$ pairs in (a) the coherent and (b) the incoherent $p_T$ range, weighted for out-of-time pileup. Lines: nominal fit and its background (dashed). $N_phi.alt$ is the yield in $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ after sideband subtraction, with its statistical uncertainty.]) <fig:final_mass>],
  [#figure(image("../../plots/final/fig2_spectrum.pdf", width: 100%), caption: [Cross section in all 13 $p_T^2$ bins with the combined fit of @sec:joint_fit (black line with 68% band), the sum of a coherent (blue) and an incoherent (orange) term. Vertical bars are statistical, boxes systematic. The minima belong to the fit function and are not resolved by the data.]) <fig:final_spectrum>],
)

#figure(image("../../plots/final/fig3_incoherent.pdf", width: 92%), caption: [Incoherent cross section. (a) Fit with two shapes measured on free protons ($chi^2\/"ndf" = 6.4\/13$): $gamma p -> phi.alt p$ from E401 (Phys. Rev. D *40*, 1 (1989)) and $gamma p -> phi.alt Y$, where the proton breaks up, from ZEUS (Eur. Phys. J. C *14*, 213 (2000)). The proton data are drawn with the fitted scales. The orange line is dotted where ZEUS has no data. Breakup supplies $0.69 plus.minus 0.22$ of the yield; without it $chi^2\/"ndf" = 40.0\/14$. (b) bSat from Sartre with smooth and with fluctuating nucleons. Thin lines: Coulomb $X n X n$ only. Thick lines: with $1/2 (0 n X n + X n 0 n)$ added, the ones to compare with the data. Their $chi^2$ for the seven points is $43.0$ (smooth) and $6.0$ (fluctuating).]) <fig:final_incoherent>

#figure(image("../../plots/final/fig4_suppression.pdf", width: 92%), caption: [Suppression of coherent $phi.alt$ and $J\/psi$. (a) $S_"coh"$, the coherent cross section relative to the impulse approximation (IA), from this work, CMS (Phys. Rev. Lett. *135*, 262301 (2025)), STAR (Phys. Rev. Lett. *133*, 052301 (2024)) and ALICE (JHEP *10* (2023) 119, published as $sqrt(S_"coh")$). Bands span quantum (solid) and classical (dashed) STARlight predictions for Pb. (b) $S_"coh"$ divided by the quantum Glauber value. The power-law fit (68% band) treats the ten $J\/psi$ points as independent and combines bar and box errors in quadrature. For this work $S_"coh" = 0.312 plus.minus 0.053 "(stat)" plus.minus 0.025 "(syst)" thin ""^(+0.066)_(-0.035) "(reference)"$, using STARlight IA. Bars show statistical and, for ALICE and STAR, uncorrelated systematic errors. Boxes show the remaining errors.]) <fig:final_suppression>
