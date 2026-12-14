#import "pt_tables.typ": coh-pt, mid-pt, inc-pt, coh-y, inc-y, breakdown

= Systematic Uncertainties <sec:systematics>

Most systematic uncertainties are obtained by repeating the complete analysis chain with one setting changed; the others are the uncertainties of measured factors (@sec:syst_eff), of the pileup weight (@sec:syst_pileup), and of the admixture of the two production mechanisms (@sec:syst_overlap).
A variation redoes the data selection, the pileup weight, the yields, the embedding selection, the event weights, every efficiency, and the cross section, including every calibration that depends on the varied quantity (@tab:syst_regen).
This section gives the rule applied to a variation (@sec:syst_rule), the result and the decision for each source (@sec:syst_sources), and the quantities that are fixed by decision (@sec:syst_fixed).
The shifts of the integrated cross sections are listed in @sec:app_variations. @tab:syst_pt gives the differential contributions.

== Statistical Uncertainty <sec:syst_stat>

Three contributions enter the statistical uncertainty.
- the pair counts, $sqrt(sum w^2 ("window") + R^2 sum w^2 ("outside"))$ for the yield $S = W_"win" - R W_"out"$;
- the statistical uncertainty $sigma_R$ of the sideband ratio, from the bootstrap of @sec:yield_sideband, which adds $(W_"out" sigma_R)^2$ to the variance of every bin. $R$ is common to all bins, so this part is added linearly in the sum over the bins;
- the statistics of the embedding in the bin-by-bin efficiency of the incoherent sample, which is negligible. The coherent and intermediate unfolded spectra propagate the data errors at fixed response. The intermediate integral uses the full two-bin covariance including the shared sideband ratio.
For the coherent unfolded sum the common contribution is estimated with the bin-by-bin efficiency. The background-shape checks are compared with $sigma_R$ in @sec:syst_bkg.

== Rule for a Variation <sec:syst_rule>

We evaluate a source on the observable that it can change. The separation matters when events migrate between bins. A shift of opposite sign in neighbouring bins can largely cancel in the integrated cross section.

*Transverse momentum.* For each variation $v$ we use the nominal and varied cross sections $x_i$ and $x_(i,v)$ in the same $p_T$ bin. We evaluate the track-quality and PID cuts, mass window, signal shape, fit range, yield method, correction method and generated $p_T$ shape separately in each bin. The kaon momenta, signal-to-background ratio and migration probabilities vary across the spectrum. Even a single change in the sideband ratio affects the bins differently because the subtracted yield changes by $-W_("out",i) Delta R$.
The relative shifts are identical for $dif sigma \/ dif p_T$ and $dif sigma \/ dif p_T^2$ since the change of bin width cancels in the ratio.

*Common factors.* We apply a single relative uncertainty within each sample for the event-level requirements, the vertex and BBC efficiencies, the pileup weight and the branching ratio. These assignments describe the event selection and normalization. A common assignment within a sample need not have the same size in the other sample. The coherent PID efficiency limit is also common, distinct from varying the PID cuts. The overlap contributes only downwards.

*Rapidity.* We use the same rule as for $p_T$. The joint fit resolves overlap only in $p_T$, so each $y$ bin uses the overlap fraction of its sample.

*Integrated cross section.* We first sum the cross sections of each variation over the $p_T$ bins, with bin widths included, then evaluate the shift of the sum. The integrated cut tests use the bin errors in quadrature. The statistical error quoted on the cross section includes the common $R$ contribution.

*Cut variations.*
When a cut is varied the sample changes, and part of the shift is statistical.
With $Delta = sigma_"var" - sigma_"nom"$ and the uncertainty of the difference for a sample that is a subset of the other,
$ sigma_Delta^2 = abs(sigma_"stat,var"^2 - sigma_"stat,nom"^2), $
we use the Barlow ratio $abs(Delta) \/ sigma_Delta$ as follows.
- ratio $<= 1$: the variation passes and nothing is assigned;
- ratio $> 2$: the variation fails and $sqrt(Delta^2 - sigma_Delta^2)$ is assigned;
- between 1 and 2: an uncertainty is assigned only when something independent supports it, namely the other sample moving in the same way or a mechanism that is seen directly. These cases are decided individually and the decision is stated.

For the track-quality and PID tests, $Delta=x_(i,v)-x_i$ and the two statistical errors are those of bin $i$. No grey-zone track variation receives an assignment. A vanishing $sigma_Delta$ gives no ratio. The event-level exceptions for $N_"prim"$ and $V_z$ are discussed in @sec:syst_nprim and @sec:syst_vz.

*Full differences.* We use $abs(Delta)$ for the signal shape, fit range, yield method, correction method and generated $p_T$ shape. The mass-window variation also takes the full difference because a pair can move between the signal and the sideband.

For each source $s$, let $a_(i,v)$ denote the assigned absolute shift after the test. For the two-sided sources with variations we use
$ u_(i,s) = max_(v in s) a_(i,v) / x_i . $
We add distinct sources in quadrature, separately upwards and downwards. The envelope can select different variations in different bins. It describes the uncertainty of each point without specifying a covariance matrix. For the combined fit we keep the signed shifts of each complete spectrum together (@sec:joint_syst).

== Sources <sec:syst_sources>

@tab:syst_summary lists the integrated assignments. @tab:syst_pt shows how the individual contributions enter the $p_T$, $p_T^2$ and $y$ bins.
For the outer samples, @fig:syst_sources_coh and @fig:syst_sources_incoh show the integrated budgets, @fig:syst_variations and @fig:syst_variations_incoh the shift of every variation with its $sigma_Delta$, and @fig:syst_unc_pt_coh to @fig:syst_unc_y_incoh the total against the statistical uncertainty in every bin.

#figure(
  kind: table,
  text(9pt, table(columns: (1.6fr, .88fr, 1.13fr, 1fr, 1.55fr), align: (left, right, right, right, left), stroke: none,
    table.hline(),
    table.header([Source], [Coherent], [Intermediate], [Incoherent], [Treatment]),
    table.hline(),
    [$N_"prim"=2$], [4.1%], [4.1%], [4.1%], [common scale],
    [Vertex $V_r$], [2.8%], [0], [3.9%], [@sec:syst_vr],
    [Vertex $V_z$], [0], [0], [0], [@sec:syst_vz],
    [$N_"hits"$], [0], [0], [0], [Barlow],
    [$chi^2_(K K)$], [0], [0], [2.4%], [Barlow],
    [$chi^2_(pi pi)$], [--], [0], [0], [unchanged],
    [BBC veto], [0], [0], [0], [covered by $epsilon_"BBC"$],
    [Mass window], [2.2%], [7.9%], [1.7%], [full difference],
    [Signal shape], [1.3%], [1.8%], [0.8%], [full difference],
    [Fit range], [1.6%], [2.2%], [0.3%], [full difference],
    [Yield method], [3.3%], [5.9%], [1.7%], [full difference],
    [Correction method], [0.8%], [1.8%], [0.1%], [full difference],
    [Background shape], [0], [0], [0], [covered by $sigma_R$],
    [Pileup weight], [3.1%], [2.7%], [2.7%], [map and closure],
    [Generated $p_T$], [0.0%], [0.1%], [0.3%], [full difference],
    [Generated $y$], [0], [--], [0], [unassigned],
    [Overlap], [$-1.45%$], [--], [$-0.23%$], [one-sided],
    [$epsilon_"BBC"$], [0.5%], [2.8%], [1.9%], [efficiency fit],
    [$epsilon_(V_z)$], [0.1%], [0.1%], [0.1%], [vertex fits],
    [Kaon efficiency], [$+2.0%$], [--], [--], [one-sided limit],
    [Branching ratio], [1.0%], [1.0%], [1.0%], [PDG],
    table.hline(stroke: 0.5pt),
    [*Total*], [$""^(+7.8)_(-7.7)$%], [11.9%], [7.5%], [in quadrature],
    [Statistical], [16.7%], [32.1%], [6.9%], [],
    table.hline(),
  )),
  caption: [Systematic uncertainties of the integrated cross sections. The global uncertainties of the tracking efficiency and of the luminosity are not included.],
) <tab:syst_summary>

#figure(
  kind: table,
  text(9.3pt, table(
    columns: 12, align: (left,) + (right,) * 11, stroke: none,
    inset: (x: 3.2pt, y: 3.5pt),
    table.hline(),
    table.header([Bin], [Hits], [PID], [Window], [Signal], [Range], [Yield], [Corr.], [Prior], [Overlap], [Up], [Down]),
    table.hline(),
    table.cell(colspan: 12, align: left)[*Coherent*  $p_T$ [MeV/$c$]],
    ..breakdown(coh-pt, "incoherent"),
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 12, align: left)[*Intermediate*  $p_T$ [MeV/$c$]],
    ..breakdown(mid-pt, none),
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 12, align: left)[*Incoherent*  $p_T$ [MeV/$c$]],
    ..breakdown(inc-pt, "coherent"),
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 12, align: left)[*Coherent*  $y$],
    ..breakdown(coh-y, "incoherent"),
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 12, align: left)[*Incoherent*  $y$],
    ..breakdown(inc-y, "coherent"),
    table.hline(),
  )),
  caption: [Differential systematic uncertainties in percent. Hits and PID are cut tests. Window, Signal and Range refer to the mass window, signal shape and fit range. Yield and Corr. compare methods. Prior is the generated $p_T$ shape. Overlap contributes downwards. Up and Down include the common terms in @tab:syst_summary.],
) <tab:syst_pt>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/systematics/sources_coherent.pdf", width: 100%), caption: [Coherent sample: relative uncertainty assigned to every source, the total systematic uncertainty, and the statistical uncertainty of the integrated cross section.]) <fig:syst_sources_coh>],
  [#figure(image("../../plots/systematics/sources_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_sources_coh for the incoherent sample.]) <fig:syst_sources_incoh>],
  [#figure(image("../../plots/systematics/variations_coherent.pdf", width: 100%), caption: [Coherent sample: shift of the integrated cross section for every variation. Bars show $sigma_Delta$ and markers indicate the ratio where available. Open circles have no subset test. The decisions are given in the text.]) <fig:syst_variations>],
  [#figure(image("../../plots/systematics/variations_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_variations for the incoherent sample.]) <fig:syst_variations_incoh>],
  [#figure(image("../../plots/systematics/uncertainty_pt_coherent.pdf", width: 100%), caption: [Coherent sample: relative statistical and total systematic uncertainty in every bin of $dif sigma \/ dif p_T$.]) <fig:syst_unc_pt_coh>],
  [#figure(image("../../plots/systematics/uncertainty_y_coherent.pdf", width: 100%), caption: [Same as @fig:syst_unc_pt_coh for $dif sigma \/ dif y$.]) <fig:syst_unc_y_coh>],
  [#figure(image("../../plots/systematics/uncertainty_pt_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_unc_pt_coh for the incoherent sample.]) <fig:syst_unc_pt_incoh>],
  [#figure(image("../../plots/systematics/uncertainty_y_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_unc_y_coh for the incoherent sample.]) <fig:syst_unc_y_incoh>],
)

=== Intermediate Range <sec:syst_mid>

We use the same source definitions and tests as in the two outer ranges. The dominant shifts come from the mass window and the yield method. The narrow window moves the two points by $-13.87%$ and $+6.00%$, and replacing the sideband yield by the bin fits gives $-10.26%$ and $+4.33%$. Their partial cancellation in the integral explains why the lower bin has a larger relative uncertainty than the integrated result. The one-dimensional bin-by-bin correction shifts the points by $+0.43%$ and $-6.95%$ relative to unfolding. No two-dimensional correction is used in this region.

We use the $1.15 thin "GeV"\/c^2$ upper endpoint for the fit-range uncertainty. At $1.10 thin "GeV"\/c^2$ the shorter sideband leaves only 707 successful bootstrap fits out of 1000, compared with 985 at 1.15. The shorter range is a stability check. For the generated spectrum we use the matched dipole response and initial prior (@sec:mc_shape_intermediate). The flat spectrum, the slope scan and iterations two through four are checks only (@tab:var_mid).

The vertex and BBC selection tests pass. The BBC efficiency uncertainty is 2.76% and the pileup map and closure together give 2.74%. All three alternative background ratios lie within one bootstrap standard deviation of $R$. The intermediate result includes both production mechanisms, so no overlap term applies.

=== $N_"prim" = 2$ Requirement <sec:syst_nprim>

The requirement is dropped in data and in the embedding, and $f_(N_"prim")$ is set to one.
The cross section changes by $-14.7%$ in the coherent sample (ratio 1.88) and by $-4.6%$ in the incoherent sample (ratio 2.28).

The requirement loses good events to additional tracks from other collisions.
The correction, the embedding efficiency times $f_(N_"prim")$, expects this loss to be 14 to 15% in both samples.
The $phi.alt$ data lose less: about 11% in the incoherent sample, and 2 of 56 pairs in the coherent mass window where 7.7 are expected.

*Decision.*
We treat the mismatch from random tracks as a common scale. The incoherent sample has eight times as many pairs and gives $sqrt(4.6^2 - 2.0^2) = 4.1%$.
The coherent shift is compatible with this value: with a mismatch of four percentage points about five failing pairs are expected and two are seen, a $1.3 sigma$ difference.
The coherent ratio is diagnostic only. Removing the cut adds just two pairs in the window while increasing the embedding efficiency by about 14%.
We assign 4.1% as a common normalization uncertainty across all three spectra, with no additional uncertainty on $f_(N_"prim")$. Random tracks on other vertices have no expected correlation with the pair momentum. Splitting the incoherent embedding efficiency by $p_T$ while keeping the coherent $rho^0$ control efficiency common changes the corrected cross section by at most 0.36% in any bin. This tests the embedding dependence only.

=== Vertex $V_r$ <sec:syst_vr>

$V_r <= 3 thin "cm"$ replaces $V_r <= 5 thin "cm"$, in data, in the embedding, and in the $rho^0$ samples of the pileup map, the $N_"prim"$ factor, and the $p_T$ shape.
The coherent cross section moves by $+2.8%$ and the incoherent by $+4.4%$ (ratio 2.17).

*Where the shift comes from.*
The $V_r$ distributions of data and embedding agree (@fig:mc_vr_coh, @fig:mc_vr_incoh): the tighter requirement removes $(17 plus.minus 6)%$ of the coherent and $(6.1 plus.minus 1.3)%$ of the incoherent pairs in data, and 15.9% and 5.3% in the embedding.
The shift of the variation is therefore not a difference in the vertex resolution.
It arises in the two calibrations that are redone for the varied selection (@tab:syst_vr):
- the sideband ratio $R$ is refitted on the reduced sample and comes out lower (incoherent: 0.107 in place of 0.136, a change of one $sigma_R$), which raises the yield;
- the pileup map is rebuilt with $rho^0$ pairs at $V_r <= 3 thin "cm"$, whose in-time fraction is higher by 1.4 to 3.9 percentage points in every bin, because out-of-time vertices are reconstructed with a wider $V_r$.

#figure(
  kind: table,
  table(columns: (2.4fr, 1fr, 1fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Contribution to the shift of the cross section], [Coherent], [Incoherent]),
    table.hline(),
    [Pairs removed in data against the embedding, weights and $R$ unchanged], [$-1.5%$], [$-0.8%$],
    [Pileup map rebuilt for $V_r <= 3 thin "cm"$], [$+2.8%$], [$+1.8%$],
    [$R$ refitted], [$+3.3%$], [$+2.9%$],
    [Other recalibrations ($N_"prim"$ factor, efficiency, shapes)], [$-1.8%$], [$+0.5%$],
    table.hline(stroke: 0.5pt),
    [Variation], [$+2.8%$], [$+4.4%$],
    table.hline(),
  ),
  caption: [Decomposition of the shift of the cross section under $V_r <= 3 thin "cm"$: the yields recomputed with the nominal pileup map and $R$, then with the rebuilt map, then with the refitted $R$, each divided by the loss of the embedding; the fourth row is the remainder to the full variation, which is given in the last row.],
) <tab:syst_vr>

*Decision.*
The incoherent variation fails the test and $sqrt(4.4^2 - 2.0^2) = 3.9%$ is assigned.
For the coherent sample the test passes ($sigma_Delta = 7.7%$, ratio 0.4), and by the rule nothing would be assigned.
The full difference of 2.8% is nevertheless assigned, by decision: the shift has the same origin in both samples (@tab:syst_vr), and an effect that is established in the larger sample is not dropped in the smaller one because its statistics cannot resolve it.
The interpretation is not a mismodelled vertex: the larger part is the movement of $R$ between two overlapping samples, which is statistical in nature and which the test formula does not account for, so the assigned values partly count the uncertainty of $R$ a second time.
This is accepted.
In every variation $R$ is refitted on the varied sample, because $R$ belongs to the sample it is fitted on; holding it at its nominal value was considered and would lower the incoherent shift to about 1.5%, but it would be a second rule to justify variation by variation (it is not appropriate where a cut changes the composition of the background, as for $N_"prim"$, the BBC veto, and the identification).
We assign the effect of the radial vertex selection as a common relative uncertainty within each sample.
In all cut variations the refitted $R$ stays within about one $sigma_R$ of the nominal value.

=== Vertex $V_z$ <sec:syst_vz>

The window is varied to $abs(V_z + 5 thin "cm") <= 35 thin "cm"$ and to $abs(V_z) <= 100 thin "cm"$.
The pileup map, $epsilon_(V_z)$, the $N_"prim"$ factor, and the vertex weight of the embedding are rebuilt for each window.
The shifts are $-5.8%$ (ratio 1.90) and $-1.7%$ (0.46) for the coherent sample, and $-0.5%$ (0.25) and $-1.9%$ (1.20) for the incoherent sample.

*Decision: nothing is assigned.*
The coherent $35 thin "cm"$ variation has a ratio close to 2, but the formula is not reliable for it: the absolute statistical uncertainties of the two results are almost equal (0.163 and $0.168 thin "mb"$), so $sigma_Delta$ is the difference of two nearly equal numbers (third case of @sec:syst_rule).
Counted directly, the tighter window removes 3.7 pairs (weighted, background subtracted) where the luminous region predicts 2.2, a $1 sigma$ change.
The incoherent $100 thin "cm"$ variation lies between 1 and 2 with nothing independent supporting it, and the $35 thin "cm"$ variation passes.

=== Number of Hits <sec:syst_nhits>

$N_"hits" >= 15$ and $>= 25$ replace $>= 20$, in data, in the embedding, in the $rho^0$ samples of the pileup map and of the $N_"prim"$ factor, and in the kaon sample of the identification map.
All four integrated tests in the outer regions pass. The shifts and ratios are $0.0%$ (0.07) and $+9.4%$ (0.59) for coherent production, and $0.0%$ (0.18) and $+2.1%$ (0.73) for incoherent production.
The 25-hit cut in the last incoherent bin, $0.825$--$0.900 thin "GeV"\/c$, shifts the result by $-10.07%$ with $sigma_Delta = 3.85%$ of nominal. Its ratio of 2.62 gives a 9.31% contribution. No other differential hit-count test exceeds 2. In particular, the $+34.08%$ shift in the second coherent bin has a ratio of only 1.14.
The $+9.4%$ of the coherent sample with 25 hits is a subsample of 23.1 of the 38.7 pairs.
This variation also covers the difference in the number of hits between data and embedding seen in both samples (@sec:mc_validation).

=== Kaon Identification Requirements <sec:syst_pid>

Coherent (nominal $chi^2_(K K) <= 15$): $chi^2_(K K) <= 10$ and $<= 20$ give $-0.4%$ (0.19) and $0.0%$ (0.03); both pass.
Incoherent (nominal $chi^2_(K K) <= 10$, $chi^2_(pi pi) >= 15$): $chi^2_(K K) <= 8$ gives $-2.5%$ (2.92) and $<= 15$ gives $+0.6%$ (0.54); the tighter requirement gives 2.4% on the integrated cross section.
The pion rejection $chi^2_(pi pi) >= 10$ or $>= 20$ changes nothing, because no pair has $chi^2_(pi pi)$ between 10 and 20.
For each incoherent variation we rebuild the identification map, the pass probability of every embedded pair and the efficiency.
The tighter kaon cut contributes 3.98% in the first incoherent $p_T$ bin and 2.03% in the third (ratios 2.04 and 3.95). The other bins and all coherent bins receive zero from the PID cut tests.

The intermediate and incoherent identification maps are taken as correct: each is measured with TOF-identified kaons of the same runs (@sec:pid_incoh).
For the coherent sample the identification efficiency is $1.00$ with a one-sided 68% lower limit of 0.98 from the count of pairs above the requirement (@sec:pid_coh), which gives $+2.0%$ on the cross section. The 54 passing pairs and zero pairs in the gap constrain the efficiency of the full coherent sample. The bound is common to all four bins.

=== BBC Veto <sec:syst_bbc>

Each sample is analysed with the other veto and without a veto, with the veto efficiency measured for that choice.
Coherent (nominal: either side): no veto $-2.4%$ (0.42), both sides $-1.7%$ (0.31).
Incoherent (nominal: both sides): no veto $-2.3%$ (1.67), either side $+1.2%$ (0.26).

*Decision: nothing is assigned.*
The integrated results agree within the cut tests. We use the BBC efficiency uncertainty as a common scale within each sample.
Only the measured efficiency uncertainty enters (@tab:syst_summary).

=== Mass Window <sec:syst_mass>

The window $1.00$--$1.04 thin "GeV"\/c^2$ is varied to $1.005$--$1.035$ and to $0.995$--$1.045 thin "GeV"\/c^2$.
In the outer samples the shifts are $+2.2%$ and $-0.3%$ (coherent) and $+1.7%$ and $-1.1%$ (incoherent).
The embedding applies the same window to the reconstructed $phi.alt$, so the window efficiency is corrected; the variation tests whether the simulated peak shape is right.
The varied sample is not a subset, so the full difference is assigned: 2.2% and 1.7%.
The wide window reaches $4.3 thin "MeV"\/c^2$ beyond the generated line shape (@sec:mc_generation). That interval contains an estimated 0.6% of the line shape. We retain both windows in the envelope. The narrow window gives both integrated assignments. In the second coherent bin the wide window gives $+8.05%$ and the narrow window gives $-3.00%$, so the assignment is 8.05%.

=== Signal Shape <sec:syst_signal>

The reconstructed mass distribution of the embedding replaces the Voigtian in the fit that gives $R$ and in the bin fits, with its yield and a common shift in mass as the only free signal parameters; the background is fitted as before.
The cross section changes by $+1.3%$ (coherent) and $-0.8%$ (incoherent), and the full difference is assigned.
For the coherent sample the template describes the spectrum at least as well as the Voigtian ($chi^2\/"ndf" = 34.9\/35$ against $39.7\/34$).
This source is kept next to the mass window: that one tests the window efficiency of the simulation, this one the model of the peak in the fit.

A related effect is not corrected: signal outside the window but inside the fit range is subtracted with weight $R$ in the sideband yield, while the efficiency does not do the same.
In the embedding this tail amounts to 0.26%, 1.14% and 1.76% of the signal in the window in order of increasing pair $p_T$. Multiplication by the corresponding $R$ gives losses of 0.023%, 0.085% and 0.240%.

=== Fit Range <sec:syst_fitrange>

The upper end of the mass fit is lowered from $1.2$ to $1.15$ and $1.10 thin "GeV"\/c^2$; $R$ is refitted and its bootstrap repeated.
The larger absolute shift gives 1.6% (coherent) and 0.3% (incoherent) on the integrals. Both endpoints enter the envelope for the two outer regions. The intermediate choice is given in @sec:syst_mid.

=== Yield Method and Correction Method <sec:syst_method>

Both sources compare analyses of the same events, and all alternatives are available from the nominal run.

*Yield method.*
The fits in bins replace the sideband yield, with the nominal correction of the sample: $-3.3%$ (coherent) and $+1.7%$ (incoherent).

*Correction method.*
For the outer regions the nominal correction is compared with the two alternatives (@sec:mc_correction), and the larger difference is taken (@tab:syst_method).
#figure(
  kind: table,
  table(columns: (1.6fr, 1.2fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Coherent], [Incoherent]),
    table.hline(),
    [Nominal], [unfolding, 3 iterations], [1-D bin by bin],
    [1-D bin by bin], [$-0.8%$], [--],
    [1-D unfolding, 3 iterations], [--], [$+0.1%$],
    [2-D bin by bin], [$-0.3%$], [$0.0%$],
    table.hline(stroke: 0.5pt),
    [Assigned], [0.8%], [0.1%],
    table.hline(),
  ),
  caption: [Shift of the integrated cross section when the nominal correction of the sample is replaced by an alternative.],
) <tab:syst_method>

The two-dimensional correction divides the yield in each $(p_T,y)$ cell by its own efficiency before projection. It tests the dependence on the rapidity distribution within each $p_T$ bin. Since it also treats migration differently from unfolding, its full shift measures both effects.

In the coherent $30$--$50 thin "MeV"\/c$ bin, the one-dimensional and two-dimensional bin-by-bin corrections shift the unfolded result by $-6.32%$ and $-16.16%$. We assign 16.16% for this source. The two-dimensional shifts in the adjacent bins are $+8.90%$ and $+10.55%$, so much of the change cancels in the integral. The correction method and the mass window dominate the total of $""^(+19.9)_(-19.8)%$ in this bin.

=== Background Shape <sec:syst_bkg>

The background shape enters the yield only through $R$, and the uncertainty of $R$ is statistical (@sec:syst_stat).
The outer samples are shown in @tab:syst_bkg. In the intermediate region the nominal $R=0.0742 plus.minus 0.0193$ brackets the alternative values 0.0614, 0.0787 and 0.0895 within one standard deviation.

#figure(
  kind: table,
  table(columns: (1.3fr, 0.8fr, 1fr, 0.8fr, 1fr), align: (left, right, right, right, right), stroke: none,
    table.hline(),
    table.header([Shape], [$R$, coherent], [Distance], [$R$, incoherent], [Distance]),
    table.hline(),
    [$q^a e^(-b q)$ (nominal)], [0.0870], [], [0.1364], [],
    [$B_0 (1 + a q)$], [0.0976], [$+0.3 sigma_R$], [0.1350], [$-0.1 sigma_R$],
    [$q^a$], [0.1178], [$+0.9 sigma_R$], [0.1403], [$+0.1 sigma_R$],
    [$sqrt(q) thin (1 + a q)$], [0.1498], [$+1.9 sigma_R$ (not used)], [0.1392], [$+0.1 sigma_R$],
    table.hline(),
  ),
  caption: [Sideband ratio $R$ for the four background shapes, with the distance from the nominal value in units of the bootstrap uncertainty ($sigma_R = 0.033$ coherent, $0.027$ incoherent).],
) <tab:syst_bkg>

*Decision: nothing is assigned.*
The shapes in use are inside $sigma_R$, which is already in the statistical uncertainty.

The shape $sqrt(q) thin (1 + a q)$ is not used for the coherent sample.
It fixes the rise at threshold to $sqrt(q)$, the two-kaon phase space.
For coherent pairs the kaons near threshold are too soft to be reconstructed, so the efficiency turns on at threshold and the measured background rises more slowly.
The data agree: with the exponent free, the nominal shape gives $a = 1.9$ with a 68% range of 1.4 to 2.9 and never below 0.5 in 2000 bootstrap resamples, and the $sqrt(q)$ fit is worse ($chi^2\/"ndf" = 42.8\/35$ against $39.7\/34$).
For the incoherent sample the shape stays in use: there $a = 0.56$ (0.28 to 1.07) and the two fits are equally good.

=== Pileup Weight <sec:syst_pileup>

The uncertainty of the pileup weight (@sec:pileup) has two parts.
- *Statistics of the map.* 500 toy maps are generated with every $V_z$ bin moved independently within its error, and the yields are recomputed; the RMS is 1.25% (coherent) and 0.99% (incoherent).
- *Closure of the method.* Pairs that must be in time give an in-time fraction of $c = 0.969 plus.minus 0.012$ in place of 1 (@sec:pileup_closure). The yields are recomputed with the weights divided by $c$; the change is 2.9% and 2.5%.
In quadrature the two contributions give 3.1% and 2.7% in the outer samples. In the intermediate sample 1.15% and 2.49% give 2.74%. We use the sample-wide values in every bin because the weights describe the bunch crossing and vertex topology. The binwise closure plots in @sec:pileup are diagnostics of the same map.
The closure is quoted as an uncertainty and is not applied as a correction.
It does not depend on the matching window of the method (0.971, 0.969, 0.966 for 1.5, 2, and $2.5 sigma$), and the cross section moves by at most 0.63% between these windows (@tab:var_coh, @tab:var_mid, @tab:var_incoh), so the window is not a separate source.

=== Generated Spectra of the Embedding <sec:syst_generated>

*Transverse momentum.*
Coherent: the slope fitted to the $phi.alt$ data replaces the $rho^0$ slope in the weight of the embedding (@sec:mc_shape_coh), with the interference parameters unchanged.
Incoherent: the slope is moved to the lower and upper bound of its own fit to the $phi.alt$ data, 3.08 and $3.71 thin ("GeV"\/c)^(-2)$ (@sec:mc_shape_incoh).
The $rho^0$ slope is not used for the incoherent sample in any form.

@tab:syst_pt gives the binwise contributions of the generated $p_T$ spectrum in both projections.

*Generated rapidity shape.*
The embedding is flat in $y$.
A variation was built in which it is reweighted to $1 + a y^2$ with $a$ fitted to the measured $dif sigma \/ dif y$: $a = -1.24 plus.minus 2.30$ for the coherent and $0.74 plus.minus 0.98$ for the incoherent sample.
Both slopes are compatible with zero, so the variation does not represent a known difference between data and simulation: it moves the result by whatever the central value of an unmeasured number happens to be ($+4.0%$ for the coherent cross section with the bin-by-bin correction, $-0.1%$ for the incoherent one).
We assign no uncertainty for the generated rapidity shape in either sample.
For the coherent $dif sigma \/ dif y$ the unfolding removes the dependence on how the embedding distributes the pairs between the rapidity bins.
The $p_T$ spectrum is integrated over rapidity and keeps the dependence; the variation was not propagated to the response matrix of the unfolding, so its size for the nominal coherent result is not evaluated, and the 4.0% of the bin-by-bin correction indicates it.
If a prediction for $dif sigma \/ dif y$ is adopted, the embedding can be reweighted to it with the same variation.

=== Overlap of the Coherent and Incoherent Samples <sec:syst_overlap>

The combined fit of @sec:joint_fit gives the incoherent contribution inside the coherent bins and the coherent contribution inside the incoherent bins (@tab:overlap).
The larger of the two incoherent shapes of the fit is taken, per $p_T$ bin, as a one-sided uncertainty: the measured cross section can only be too high by it.
No correction is applied.
The values are $-1.45%$ for the coherent and $-0.23%$ for the incoherent integrated cross section.

=== Measured Efficiencies and Branching Ratio <sec:syst_eff>

- $epsilon_"BBC"$: $0.826 plus.minus 0.004$ (coherent, 0.5%) and $0.955 plus.minus 0.018$ (incoherent, 1.9%), the uncertainties of the fits of @sec:bbc_coh and @sec:bbc_incoh. In the intermediate range we obtain $0.975 plus.minus 0.027$ (@sec:bbc_intermediate).
- $epsilon_(V_z)$: $0.960 plus.minus 0.001$, the largest difference among the four fits of @sec:vz_pion. The incoherent chain repeats the measurement with its own event selection and finds 0.959.
- Branching ratio: $0.491 plus.minus 0.005$ (PDG), 1.0%.

== Quantities Fixed by Decision <sec:syst_fixed>

The following are not varied.
- *Tracking efficiency and luminosity.* They are global uncertainties to be assigned from the standard STAR values; they are not included in @tab:syst_summary.
- *Event weight of the embedding in run and ZDC rate.* It is the only weighting that reproduces the rate, fill, and run distributions of the data together (@sec:mc_event_weight); the alternatives fail the closure test and are not a meaningful variation.
- *Intermediate and incoherent identification maps.* Taken as correct (TOF-identified kaons of the same runs).
- *zdcmb trigger.* Assumed fully efficient for events with neutrons in both ZDCs (@sec:dataset); no uncertainty is assigned.
- *Decay-angle distribution of the embedding.* Generated as $sin^2 theta$ about the beam axis; the alternative quantization axis is not evaluated here.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1fr, 3.4fr), align: (left, left), stroke: none,
    table.hline(),
    table.header([Varied quantity], [What is redone with it]),
    table.hline(),
    [$V_z$ window], [data selection; embedding; pileup map over the new window; $epsilon_(V_z)$; $N_"prim"$ factor; vertex weight of the embedding],
    [$V_r$], [data selection; embedding (reconstructed vertex); pileup map and $rho^0$ shape ($rho^0$ reselected); $N_"prim"$ factor],
    [$N_"hits"$], [data selection; embedding; pileup map; $N_"prim"$ factor; kaon sample of the identification map],
    [$chi^2_(K K)$, $chi^2_(pi pi)$], [data selection; intermediate and incoherent: identification map, pass probability of every embedded pair, efficiency; coherent: identification efficiency recounted],
    [Mass window, fit range], [yields ($R$ refitted and its bootstrap repeated); window in the embedding],
    [BBC veto], [data selection; embedding; $rho^0$ samples of the calibrations; $epsilon_"BBC"$ of the chosen veto],
    [$N_"prim"$ requirement], [data selection; embedding; $f_(N_"prim") = 1$],
    table.hline(),
  )),
  caption: [Parts of the analysis that are redone for each variation.],
) <tab:syst_regen>
