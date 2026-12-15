= Invariant-Mass Fits in Differential Analysis Bins <sec:app_fits>

This appendix collects the 1-D pileup-weighted ULS invariant-mass fits across all 13 differential $p_T$ bins and 8 differential $y$ bins used for the alternative yield-extraction cross-check of @sec:yield_binfit (@fig:app_binfit_coh_pt to @fig:app_binfit_incoh_y).
In every bin fit, the Voigtian peak mass $M_(phi.alt)$, Gaussian resolution $sigma$, and background shape exponents $(a, b)$ are fixed to the corresponding region-integrated fit (@fig:yield_fit_coh, @fig:yield_fit_intermediate, @fig:yield_fit_incoh), leaving only the signal yield $N_"sig"$ and background scale $B_0$ free.
Integrated background-shape comparisons in the coherent and incoherent regions appear in @fig:yield_shapes_coh and @fig:yield_shapes_incoh.

== Coherent Bins <sec:app_coh_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/yields/yield_binfit_coherent_pt0.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_coherent_pt1.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_coherent_pt2.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_coherent_pt3.pdf", width: 100%),
  ),
  caption: [1-D invariant-mass fits across the four coherent $p_T$ bins: $[0, 30)$, $[30, 50)$, $[50, 65)$, and $[65, 100) thin "MeV"\/c$.],
) <fig:app_binfit_coh_pt>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/yields/yield_binfit_coherent_y0.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_coherent_y1.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_coherent_y2.pdf", width: 100%),
  ),
  caption: [1-D invariant-mass fits across the three coherent rapidity $y$ bins: $(-0.50, -0.25)$, $[-0.25, 0.25)$, and $[0.25, 0.50)$.],
) <fig:app_binfit_coh_y>

== Intermediate Bins <sec:app_intermediate_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/intermediate/mass_low.pdf", width: 100%),
    image("../../plots/intermediate/mass_high.pdf", width: 100%),
  ),
  caption: [1-D invariant-mass fits in the two intermediate $p_T$ bins, $(0.10, 0.20]$ (left) and $(0.20, 0.30] thin "GeV"\/c$ (right), integrated over $abs(y) < 0.5$ (yields listed in @tab:yield_intermediate).],
) <fig:app_binfit_intermediate_pt>

== Incoherent Bins <sec:app_incoh_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/yields/yield_binfit_incoherent_pt0.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt1.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt2.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt3.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt4.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt5.pdf", width: 95%),
    image("../../plots/yields/yield_binfit_incoherent_pt6.pdf", width: 95%),
  ),
  caption: [1-D invariant-mass fits across the seven incoherent $p_T$ bins: $(0.300, 0.425)$, $[0.425, 0.525)$, $[0.525, 0.600)$, $[0.600, 0.675)$, $[0.675, 0.750)$, $[0.750, 0.825)$, and $[0.825, 0.900) thin "GeV"\/c$.],
) <fig:app_binfit_incoh_pt>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/yields/yield_binfit_incoherent_y0.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_incoherent_y1.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_incoherent_y2.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_incoherent_y3.pdf", width: 100%),
    image("../../plots/yields/yield_binfit_incoherent_y4.pdf", width: 100%),
  ),
  caption: [1-D invariant-mass fits across the five incoherent rapidity $y$ bins: $(-0.5, -0.3)$, $[-0.3, -0.1)$, $[-0.1, 0.1)$, $[0.1, 0.3)$, and $[0.3, 0.5)$.],
) <fig:app_binfit_incoh_y>
