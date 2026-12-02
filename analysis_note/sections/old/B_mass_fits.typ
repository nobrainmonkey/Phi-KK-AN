= Mass Fits with Alternative Background Shapes <sec:app_diff_fits>
This appendix shows the fits of @sec:coh_diff_fit and @sec:incoh_diff_fit with the three alternative background shapes, which enter the mean and RMS of @tab:coh_diff_yields and @tab:incoh_diff_yields.

== Coherent Candidates <sec:app_coh_diff_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 1pt,
    table.header(text(8pt)[$sqrt(q)(1 + a q)$], text(8pt)[$q^a$], text(8pt)[$B_0 (1 + a q)$]),
    image("../../plots/signal/coherent/differential/mass_all_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_all_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_all_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt0_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt0_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt0_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt1_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt1_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt1_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt2_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt2_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt2_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt3_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt3_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt3_notrackpt_linear.pdf", width: 100%),
  ),
  caption: [Coherent fits with the alternative background shapes (columns). Rows: all candidates; $p_T^(K K)$ in $[0, 30)$, $[30, 50)$, $[50, 70)$, $[70, 100) thin "MeV"\/c$.],
) <fig:coh_diff_alt_pt>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 1pt,
    table.header(text(8pt)[$sqrt(q)(1 + a q)$], text(8pt)[$q^a$], text(8pt)[$B_0 (1 + a q)$]),
    image("../../plots/signal/coherent/differential/mass_y0_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y0_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y0_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y1_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y1_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y1_notrackpt_linear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y2_notrackpt_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y2_notrackpt_power.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y2_notrackpt_linear.pdf", width: 100%),
  ),
  caption: [Same as @fig:coh_diff_alt_pt for $y_(K K)$ in $[-0.5, -0.25)$, $[-0.25, 0.25)$, $[0.25, 0.5)$ (rows).],
) <fig:coh_diff_alt_y>

== Incoherent Candidates <sec:app_incoh_diff_fits>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 1pt,
    table.header(text(8pt)[$sqrt(q)(1 + a q)$], text(8pt)[$q^a$], text(8pt)[$B_0 (1 + a q)$]),
    image("../../plots/signal/incoherent/differential/mass_all_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_all_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_all_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt0_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt0_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt0_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt1_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt1_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt1_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt2_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt2_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt2_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt3_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt3_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt3_linear.pdf", width: 100%),
  ),
  caption: [Incoherent fits with the alternative background shapes (columns). Rows: all candidates; $p_T^(K K)$ in $[0.300, 0.425)$, $[0.425, 0.525)$, $[0.525, 0.600)$, $[0.600, 0.675) thin "GeV"\/c$.],
) <fig:incoh_diff_alt_pt1>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 1pt,
    table.header(text(8pt)[$sqrt(q)(1 + a q)$], text(8pt)[$q^a$], text(8pt)[$B_0 (1 + a q)$]),
    image("../../plots/signal/incoherent/differential/mass_pt4_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt4_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt4_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt5_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt5_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt5_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt6_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt6_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt6_linear.pdf", width: 100%),
  ),
  caption: [Same as @fig:incoh_diff_alt_pt1 for $p_T^(K K)$ in $[0.675, 0.750)$, $[0.750, 0.825)$, $[0.825, 0.900) thin "GeV"\/c$ (rows).],
) <fig:incoh_diff_alt_pt2>

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 1pt,
    table.header(text(8pt)[$sqrt(q)(1 + a q)$], text(8pt)[$q^a$], text(8pt)[$B_0 (1 + a q)$]),
    image("../../plots/signal/incoherent/differential/mass_y0_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y0_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y0_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y1_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y1_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y1_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y2_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y2_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y2_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y3_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y3_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y3_linear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y4_sqrtlinear.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y4_power.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y4_linear.pdf", width: 100%),
  ),
  caption: [Same as @fig:incoh_diff_alt_pt1 for $y_(K K)$ in $[-0.5, -0.3)$, $[-0.3, -0.1)$, $[-0.1, 0.1)$, $[0.1, 0.3)$, $[0.3, 0.5)$ (rows).],
) <fig:incoh_diff_alt_y>
