= Mass Fits in Bins <sec:app_fits>

This appendix shows the fit of every analysis bin used for the alternative yields of @sec:yield_binfit (@fig:app_binfit_coh_pt, @fig:app_binfit_coh_y, @fig:app_binfit_intermediate_pt, @fig:app_binfit_incoh_pt, @fig:app_binfit_incoh_y).
In each fit the peak position, the resolution, and the shape of the background are fixed to the fit of all pairs of the sample (@fig:yield_fit_coh, @fig:yield_fit_intermediate, @fig:yield_fit_incoh); the signal yield and the background normalization are free.
The alternative background shapes in the two outer regions are shown in @fig:yield_shapes_coh and @fig:yield_shapes_incoh.

== Coherent Candidates <sec:app_coh_fits>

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
  caption: [Fits of the coherent $p_T$ bins, in the order $[0, 30)$, $[30, 50)$, $[50, 65)$, $[65, 100) thin "MeV"\/c$.],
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
  caption: [Fits of the coherent $y$ bins, in the order $(-0.5, -0.25)$, $[-0.25, 0.25)$, $[0.25, 0.5)$.],
) <fig:app_binfit_coh_y>

== Intermediate Candidates <sec:app_intermediate_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/intermediate/mass_low.pdf", width: 100%),
    image("../../plots/intermediate/mass_high.pdf", width: 100%),
  ),
  caption: [Fits to the intermediate mass spectra in $(0.10,0.20]$ (left) and $(0.20,0.30] thin "GeV"\/c$ (right), integrated over $abs(y)<0.5$. The yields are listed in @tab:yield_intermediate.],
) <fig:app_binfit_intermediate_pt>

== Incoherent Candidates <sec:app_incoh_fits>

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
  caption: [Fits of the incoherent $p_T$ bins, in the order $(0.300, 0.425)$, $[0.425, 0.525)$, $[0.525, 0.600)$, $[0.600, 0.675)$, $[0.675, 0.750)$, $[0.750, 0.825)$, $[0.825, 0.900) thin "GeV"\/c$.],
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
  caption: [Fits of the incoherent $y$ bins, in the order $(-0.5, -0.3)$, $[-0.3, -0.1)$, $[-0.1, 0.1)$, $[0.1, 0.3)$, $[0.3, 0.5)$.],
) <fig:app_binfit_incoh_y>
