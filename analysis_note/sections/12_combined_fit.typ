= Combined Fit of $dif sigma \/ dif p_T^2$ <sec:joint_fit>

The $p_T^2$ spectra of the coherent and the incoherent samples are fitted together.
The fit gives the size of the coherent source and the slope of the incoherent spectrum, and it gives the contamination of each sample by the other process, which is used as a systematic uncertainty (@sec:syst_overlap).

== Model <sec:joint_model>

With $t = p_T^2$, the fitted function is
$ (dif sigma) / (dif t) = A_"coh" thin abs(F_"WS" (t; R_"WS", a))^2 thin [1 - c thin e^(-t \/ (2 s^2))] + (dif sigma_"incoh") / (dif t). $ <eq:joint_model>

*Coherent part.*
$F_"WS"$ is the form factor of a Woods-Saxon density,
$ rho(r) = rho_0 / (1 + e^((r - R_"WS") \/ a)), wide F_"WS" (t) = (integral r thin rho(r) thin sin(q r) dif r) / (q integral r^2 rho(r) dif r), wide q = sqrt(t) \/ planck c, $ <eq:ws>
normalized to $F_"WS" (0) = 1$ and evaluated numerically.
The half-density radius $R_"WS"$ is free and the diffuseness is fixed, $a = 0.535 thin "fm"$.
$R_"WS"$ is the Woods-Saxon parameter and not an rms radius.

The factor $1 - c thin e^(-t\/(2 s^2))$ describes the suppression of coherent production at very low $p_T$: either nucleus can be the photon source, and the two amplitudes interfere destructively.
The four coherent bins cannot determine $c$ and $s$.
They are fixed to the values measured with coherent $rho^0$ in the same data, $c = 0.914 plus.minus 0.007$ and $s = 20.5 thin "MeV"\/c$ (@sec:mc_shapes), which are also the values with which the coherent embedding is generated.
Without this factor the form factor alone is too high in the first coherent bin ($p_T < 30 thin "MeV"\/c$) and too low in the next two; that fit gives $R_"WS" = 5.97 plus.minus 0.84 thin "fm"$ with $chi^2\/"ndf" = 4.7\/7$ and is not used.

*Incoherent part.*
Two shapes are fitted,
$ (dif sigma_"incoh") / (dif t) = A_"inc" thin e^(-b t) wide "(nominal)", wide (dif sigma_"incoh") / (dif t) = A_"inc" / (1 + t \/ Q_0^2)^4 wide "(dipole)". $ <eq:joint_incoh>

*Fit.*
The data are the eleven $dif sigma \/ dif p_T^2$ points of @tab:xsec_coh and @tab:xsec_incoh, the unfolded coherent and the bin-by-bin corrected incoherent spectrum, with their statistical uncertainties. The points are treated as independent: neither the correlations between the unfolded coherent bins (@sec:mc_unfolding) nor the part of the statistical uncertainty that is common to all bins of a sample through the sideband ratio (@sec:yield_sideband) is used.
The common part is 5% of the coherent and 2.6% of the incoherent yield, small against the uncertainties of the bins.
The bins are wide compared with the variation of the function, so the $chi^2$ compares each point with the integral of the function over the bin divided by the bin width.
The range between the two samples, $0.01 < p_T^2 < 0.09 thin ("GeV"\/c)^2$, has no data; the curve there is the model.
The free parameters are $A_"coh"$, $R_"WS"$, $A_"inc"$, and $b$ (or $Q_0^2$).

== Results <sec:joint_results>

#figure(
  kind: table,
  table(columns: (1.4fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Exponential (nominal)], [Dipole]),
    table.hline(),
    [$R_"WS"$ [fm]], [$7.20 plus.minus 0.80$], [$7.20 plus.minus 0.80$],
    [Incoherent slope], [$b = 3.40 plus.minus 0.31 thin ("GeV"\/c)^(-2)$], [$Q_0^2 = 0.79 plus.minus 0.10 thin ("GeV"\/c)^2$],
    [$A_"coh"$ [mb/(GeV/$c$)$""^2$]], [$437 plus.minus 106$], [$435 plus.minus 100$],
    [$A_"inc"$ [mb/(GeV/$c$)$""^2$]], [$1.32 plus.minus 0.18$], [$1.66 plus.minus 0.28$],
    [$chi^2\/"ndf"$], [$1.9\/7$], [$3.0\/7$],
    table.hline(),
  ),
  caption: [Results of the combined fit for the two incoherent shapes. Uncertainties are statistical.],
) <tab:joint_fit>

@tab:joint_fit lists the fitted parameters for the two incoherent shapes; @fig:joint_fit shows the fits and @fig:joint_fit_lin the nominal fit on linear scales.
With the exponential incoherent shape,
$ R_"WS" &= 7.20 plus.minus 0.80 "(stat)" plus.minus 0.64 "(syst)" plus.minus 0.08 thin (c, s) thin "fm", \
  b &= 3.40 plus.minus 0.31 "(stat)" plus.minus 0.23 "(syst)" thin ("GeV"\/c)^(-2). $ <eq:joint_result>
The coherent and incoherent parameters are almost uncorrelated; within each part the correlations are large ($A_"coh"$--$R_"WS"$: $+0.77$, $A_"inc"$--$b$: $+0.91$).

#figure(image("../../results/combined/output/joint_fit.pdf", width: 100%), caption: [Combined fit of $dif sigma \/ dif p_T^2$ with the exponential (left) and dipole (right) incoherent shape. The bands are the 68% intervals of the fit and of its coherent and incoherent parts (@sec:joint_band).]) <fig:joint_fit>

#figure(image("../../results/combined/output/joint_fit_linear.pdf", width: 100%), caption: [Nominal combined fit on linear scales in the coherent (left) and incoherent (right) range, with the contribution of the other process.]) <fig:joint_fit_lin>

== Uncertainty Band of the Curve <sec:joint_band>

*Statistical band.*
The covariance matrix $V$ of the four free parameters is factored, $V = L L^T$ (Cholesky), and 1000 parameter sets $bold(p) + L bold(z)$ are drawn, with $bold(z)$ a vector of independent standard normal numbers.
The same parameter sets are used at every $p_T^2$.
Every sampled curve is therefore a curve of the model, and the bands of the total, the coherent part, and the incoherent part keep all correlations.
At each $p_T^2$ the band extends from the 16% to the 84% quantile of the sampled curves, so it can be asymmetric.
At the data points the band is $-19$ to $-23%$ and $+13$ to $+22%$ in the first three coherent bins, $-44%$ and $+39%$ in the last one, and 5 to 13% in the incoherent bins.

*Uncertainty of $c$ and $s$.*
The two parameters are fixed in the fit but have their own uncertainty: $sigma_c = 0.007$ from the $rho^0$ fit and $sigma_s = 1 thin "MeV"\/c$, the amount by which $s$ moves with the range of the $rho^0$ fit.
The fit is repeated at $c plus.minus sigma_c$ and $s plus.minus sigma_s$, which gives the dependence of every fitted parameter on $c$ and $s$.
$R_"WS"$ moves by $0.01 thin "fm"$ with $c$ and by $0.08 thin "fm"$ with $s$; $b$ does not move.
In the band every sampled parameter set also receives a random shift of $c$ and $s$ with the corresponding shift of the fitted parameters; this widens the band by less than 1% of the curve.
The $plus.minus 0.08 thin "fm"$ on $R_"WS"$ is quoted separately in @eq:joint_result.

The band drawn in the figures is statistical, including $c$ and $s$.
The systematic uncertainty is quoted on $R_"WS"$ and $b$ and is not drawn.

== Systematic Uncertainty of $R_"WS"$ and $b$ <sec:joint_syst>

The fit is repeated for every variation of @sec:systematics with the cross sections of that variation; a quantity that is varied in both analyses is varied in both spectra together.
The points are not shifted independently of each other: a systematic effect moves the whole spectrum of a variation, and the refit keeps this.

Every source except the pileup weight is treated as for the cross sections (@sec:syst_sources), so that $R_"WS"$ and $b$ are consistent with them: the Barlow test where the cross sections use it, the full difference for the same-event variations and for $V_r$, and nothing for the sources to which nothing is assigned there ($V_z$, BBC veto, background shape).
Uncertainties that scale a whole sample ($epsilon_"BBC"$, $epsilon_(V_z)$, kaon identification, branching ratio, luminosity, tracking, and the 4.1% of the $N_"prim"$ requirement) change the amplitudes but not $R_"WS"$ or $b$, and do not enter.
The pileup weight enters through the variations of its matching window: its closure, a division of all weights by one number, is close to a common scale, and the statistics of the map are not propagated to the fit.
The result is in @tab:joint_syst, and @fig:joint_variations and @fig:joint_variations_b show the fitted values of every variation.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.7fr, 0.9fr, 2.2fr), align: (left, right, right, left), stroke: none,
    table.hline(),
    table.header([Source], [$R_"WS"$ [fm]], [$b$ [(GeV/$c$)$""^(-2)$]], [Treatment]),
    table.hline(),
    [$N_"prim" = 2$ requirement], [0], [0], [Barlow, passes],
    [Vertex $V_r$], [0.57], [0.05], [full difference],
    [Vertex $V_z$], [0], [0], [none, as for the cross sections],
    [$N_"hits"$], [0], [0.19], [Barlow: $N_"hits" >= 25$ fails for $b$ (ratio 2.1)],
    [$chi^2_(K K)$], [0], [0.10], [Barlow: the tighter requirement fails for $b$],
    [$chi^2_(pi pi)$], [0], [0], [Barlow, passes],
    [BBC veto], [0], [0], [none, as for the cross sections],
    [Mass window], [0.22], [0.05], [full difference],
    [Signal shape], [0.02], [0.01], [full difference],
    [Fit range], [0.13], [0.01], [full difference],
    [Yield method], [0.03], [0.05], [full difference],
    [Correction method], [0.14], [0.00], [full difference, larger of 1-D and 2-D bin by bin (coherent)],
    [Background shape], [0], [0], [none, as for the cross sections],
    [Pileup window], [0.02], [0.00], [full difference ($1.5 sigma$, $2.5 sigma$)],
    [Generated $p_T$ shape], [0.00], [0.01], [full difference],
    [Generated $y$ shape], [0], [0], [dropped, as for the cross sections],
    [Incoherent shape of the fit], [0.00], [--], [dipole against exponential],
    table.hline(stroke: 0.5pt),
    [*Total*], [*0.64*], [*0.23*], [in quadrature],
    table.hline(),
  )),
  caption: [Systematic uncertainties of $R_"WS"$ and $b$ from refits of every variation.],
) <tab:joint_syst>

Remarks on @tab:joint_syst.
- The systematic uncertainty of $R_"WS"$ is dominated by $V_r <= 3 thin "cm"$ (0.57 of $0.64 thin "fm"$). The shift of this variation comes mostly from the refitted sideband ratio and the rebuilt pileup map and not from the vertex resolution (@sec:syst_vr), so it partly counts a statistical effect; it is kept, as for the cross sections. The test would fail for $R_"WS"$ as well (ratio 3.9); for $b$ the shift is 0.05 with a ratio of 1.9 and is also assigned in full.
- For the sources with no assignment ($V_z$, BBC veto, background shape) the refits are still made. They are not assigned because nothing is assigned to these sources for the cross sections, not because of their size: the test formula would give 0.11 on $b$ for $V_z$ and 0.08 on $b$ for the BBC veto, and the full difference of the background shapes 0.09 on $R_"WS"$; with them $b$ would have 0.27 in place of 0.23 and $R_"WS"$ 0.65 in place of 0.64.
- The tighter kaon requirement of the incoherent sample, $chi^2_(K K) <= 8$, moves $b$ by $-0.10$ with an almost unchanged fit uncertainty, which fails the test (ratio 8.2); it is assigned, as for the incoherent cross section. The coherent $chi^2_(K K) <= 10$ moves $R_"WS"$ by $-0.15 thin "fm"$ with a ratio of 1.2, between 1 and 2, and is not assigned, as for the coherent cross section, where it passes.
- $N_"hits"$ is the one source whose outcome differs from the cross sections: the test passes for both cross sections but fails for $b$ with $N_"hits" >= 25$, just above the threshold, so 0.19 is assigned to $b$. It is the largest term of $b$.
- The variation $N_"hits" >= 25$ moves $R_"WS"$ by $+0.88 thin "fm"$ with a ratio of 1.6, between 1 and 2, and is not assigned. It is the largest shift of all and comes from the coherent sample losing 40% of its pairs.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/systematics/fit_variations_R.pdf", width: 100%), caption: [$R_"WS"$ of the combined fit repeated for every variation, with its fit uncertainty; the line and the band are the nominal value and its statistical uncertainty.]) <fig:joint_variations>],
  [#figure(image("../../plots/systematics/fit_variations_b.pdf", width: 100%), caption: [Same as @fig:joint_variations for the incoherent slope $b$.]) <fig:joint_variations_b>],
)

== Overlap of the Two Samples <sec:joint_overlap>

The fitted components give the fraction of each sample that belongs to the other process: in a coherent bin the integral of the incoherent part over the integral of the total, and in an incoherent bin the integral of the coherent part over the total (@tab:overlap).

#figure(
  kind: table,
  table(columns: (2fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Exponential], [Dipole]),
    table.hline(),
    [Incoherent part in the coherent sample], [1.29%], [1.60%],
    [#h(1em) per coherent $p_T$ bin], [0.8, 0.6, 0.9, 3.0%], [1.0, 0.7, 1.1, 3.7%],
    [Coherent part in the incoherent sample], [0.24%], [0.24%],
    [#h(1em) first incoherent $p_T$ bin], [0.76%], [0.71%],
    table.hline(),
  ),
  caption: [Contribution of the other process to each sample, from the combined fit.],
) <tab:overlap>

The larger of the two shapes is used as a one-sided systematic uncertainty per $p_T$ bin (@sec:syst_overlap).

== Limits of the Fit

- $c$ and $s$ are taken from $rho^0$ and are not measured with $phi.alt$.
- The transverse momentum of the photon is not folded into the coherent shape, so $R_"WS"$ is an effective size of the source and not a direct measurement of the nuclear radius.
- The diffuseness $a$ is fixed.
- The region between the two samples is not measured.
