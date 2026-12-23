#import "pt_tables.typ": coh-pt, mid-pt, inc-pt, coh-y, inc-y, breakdown

= Systematic Uncertainties <sec:systematics>

Most systematic uncertainties are evaluated end to end by changing one cut, model choice, or parameter in `cuts.h` and rerunning the entire analysis pipeline—regenerating the data skim, $dif E slash dif x$ or PID maps, pileup weights, mass fits and bootstrap $sigma_R$, MC event/kinematic weights, efficiencies, and unfolding (@tab:syst_regen).
These end-to-end variations are supplemented by the calibration uncertainties of the data-driven factors ($epsilon_"BBC"$, $epsilon_(V_z)$, $epsilon_"PID"^"coh"$, and $cal(B)$; @sec:syst_eff), the pileup-map statistical and closure terms (@sec:syst_pileup), and cross-region coherent/incoherent admixture from the 13-point fit (@sec:syst_overlap).

This section summarizes the statistical error decomposition (@sec:syst_stat), states the decision rules governing cut tests versus model variations across integrated and differential observables (@sec:syst_rule), documents each systematic source (@sec:syst_sources), and lists external or fixed inputs (@sec:syst_fixed).
Complete variation shifts are tabulated in @sec:app_variations.

== Decomposition of the Statistical Uncertainty <sec:syst_stat>

Before assigning systematic errors, we summarize the three statistical error terms already included inside the statistical uncertainties of @sec:xsec (preventing double-counting):
- *Weighted candidate counts:* In each bin $i$, Poisson fluctuations of window and sideband candidates contribute $sum_(k in "win",i) w_k^2 + R^2 sum_(k in "out",i) w_k^2$ to the yield variance $sigma_(S,i)^2$ (@eq:S_err).
- *Bootstrap uncertainty $sigma_R$ of the global background ratio:* Adding $(W_("out",i) sigma_R)^2$ to every bin's variance accounts for the statistical uncertainty of the fitted continuum shape (@sec:yield_sideband). Because all bins in a region share the *same* $R$, when summing bins to form $sigma_"coh"$ or $sigma_"incoh"$, the quadrature sum of per-bin $R$-errors is replaced by their linear sum:
  $ sigma_"stat,int"^2 = sum_i sigma_("stat",i)^2 - sum_i delta_(R,i)^2 + (sum_i delta_(R,i))^2, $
  where $delta_(R,i)$ is bin $i$'s cross-section error due to $sigma_R$ (evaluated via $epsilon_("bin",i)$ in both coherent and incoherent sums, raising the coherent error from $0.162 thin "mb"$ in quadrature to $0.168 thin "mb"$; in the two-bin intermediate region, the full $2 times 2$ data covariance including $W_("out",1) W_("out",2) sigma_R^2$ is propagated analytically through the 1-iteration unfolding Jacobian).
- *MC embedding statistics:* Propagated directly into the 1-D and 2-D bin-by-bin errors ($< 1%$ relative), while unfolded coherent and intermediate errors propagate data variances at fixed MC response.

== Evaluation Rules for Variations <sec:syst_rule>

Every variation is evaluated directly on the observable of interest—separately in each differential $p_T$ or $y$ bin, on each region's integrated cross section (formed by summing the varied $p_T$ spectrum with bin widths first, so opposite-sign migration shifts between neighbors cancel properly in the integral rather than being inflated by summing local envelopes), and on the 13-point fit parameters (@sec:joint_syst):

- *Bin-by-bin differential sources:* Track quality ($N_"hits"$), PID cuts ($chi^2_(K K)$, $chi^2_(pi pi)$), mass window, signal template, mass fit range, yield method, correction method, and generated $p_T$ prior are evaluated separately in every $p_T$ and $y$ bin (relative shifts in $dif sigma \/ dif p_T$ and $dif sigma \/ dif p_T^2$ are identical because bin widths cancel in the ratio $x_(i,v) \/ x_i$). Even a global change $Delta R$ shifts bins differentially by $-W_("out",i) Delta R \/ S_i$.
- *Sample-wide normalization sources:* Event-level environment and normalization terms—$N_"prim" = 2$, $V_r$, $V_z$, BBC veto choice, $epsilon_"BBC"$, $epsilon_(V_z)$, pileup weight, coherent PID gap limit ($+2.0%$), and $cal(B)$ ($1.0%$)—apply as a uniform relative uncertainty across all bins within a given region. Cross-region coherent/incoherent overlap applies bin by bin downward in $p_T$, and at its sample-integrated value downward across $y$ bins.
- *Barlow subset test for cut variations:* Changing a selection cut alters the candidate sample, mixing any true systematic effect with statistical subset fluctuations. Defining the shift $Delta = x_"var" - x_"nom"$ and the subset difference uncertainty
  $ sigma_Delta = sqrt(abs(sigma_"stat,var"^2 - sigma_"stat,nom"^2)) $
  (evaluated with per-bin errors in differential tests and quadrature bin errors in integrated tests), we classify the Barlow ratio $abs(Delta) \/ sigma_Delta$ into three regimes:
  + $abs(Delta) \/ sigma_Delta <= 1$ (*pass*): consistent with statistical fluctuation; *0* assigned.
  + $abs(Delta) \/ sigma_Delta > 2$ (*fail*): statistically significant shift; we assign the noise-subtracted magnitude $sqrt(Delta^2 - sigma_Delta^2)$ (zero if $sigma_Delta = 0$).
  + $1 < abs(Delta) \/ sigma_Delta <= 2$ (*grey zone*): *0* assigned for per-bin track/PID tests; for event-level cuts, an uncertainty is assigned only if corroborated by an independent sample or physical mechanism, documented case by case below.
  *When the subset formula breaks down:* The approximation $sigma_Delta^2 = abs(sigma_"stat,var"^2 - sigma_"stat,nom"^2)$ fails in two known edge cases: (a) when relaxing a cut barely changes the sparse data count while shifting the MC efficiency by $approx 14%$ (coherent `no_nprim2`, @sec:syst_nprim), and (b) when a downward fluctuation shrinks the varied cross section and its absolute statistical error in lockstep so $sigma_"stat,var" approx sigma_"stat,nom"$, artificially collapsing $sigma_Delta$ (coherent `vz35`, @sec:syst_vz). Both cases are checked directly via raw pair counts.
- *Full-difference sources (same events or non-subsets):* Variations that re-analyze the identical candidate sample (signal template, fit range, yield method, correction method, generated $p_T$ prior) or move pairs between signal window and sideband (mass-window width) take the full shift $abs(Delta)$ with no Barlow subtraction.
- *Envelope and quadrature combination:* For a multi-variation source $s$, each bin $i$ takes the maximum eligible relative shift $u_(i,s) = max_(v in s) a_(i,v) \/ x_i$, and distinct sources are combined in quadrature separately for upward and downward uncertainties.

== Systematic Sources and Decisions <sec:syst_sources>

@tab:syst_summary presents the integrated systematic uncertainty budget across all three $p_T$ regions, and @tab:syst_pt tabulates the bin-by-bin differential contributions.
Visual summaries of the coherent and incoherent budgets, variation Barlow tests, and differential error comparisons are shown in @fig:syst_sources_coh through @fig:syst_unc_y_incoh.

#figure(
  kind: table,
  text(9pt, table(columns: (1.6fr, .88fr, 1.13fr, 1fr, 1.55fr), align: (left, right, right, right, left), stroke: none,
    table.hline(),
    table.header([Source], [Coherent], [Intermediate], [Incoherent], [Treatment]),
    table.hline(),
    [$N_"prim" = 2$ exclusivity], [4.38%], [4.38%], [4.38%], [common scale (@sec:syst_nprim)],
    [Radial vertex $V_r$], [2.8%], [0], [3.9%], [@sec:syst_vr],
    [Longitudinal vertex $V_z$], [0], [0], [0], [check (@sec:syst_vz)],
    [Track hits $N_"hits"$], [0], [0], [0], [Barlow (per-bin in @tab:syst_pt)],
    [Kaon PID $chi^2_(K K)$], [0], [0], [2.4%], [Barlow],
    [Pion rejection $chi^2_(pi pi)$], [--], [0], [0], [unchanged],
    [BBC veto mode], [0], [0], [0], [covered by $epsilon_"BBC"$],
    [Signal mass window], [2.2%], [7.9%], [1.7%], [full difference],
    [Signal line shape], [1.3%], [1.8%], [0.8%], [full difference],
    [Mass fit range], [1.6%], [2.2%], [0.3%], [full difference],
    [Yield extraction method], [3.3%], [5.9%], [1.7%], [full difference],
    [Migration/efficiency method], [0.8%], [1.8%], [0.1%], [full difference],
    [Background functional form], [0], [0], [0], [within statistical $sigma_R$],
    [Out-of-time pileup weight], [3.1%], [2.7%], [2.7%], [map stats + closure],
    [Generated $p_T$ shape], [0.0%], [0.1%], [0.3%], [full difference],
    [Generated $y$ shape], [0], [--], [0], [compatible with flat],
    [Process overlap], [$-1.45%$], [--], [$-0.23%$], [one-sided downward],
    [BBC veto efficiency $epsilon_"BBC"$], [0.5%], [2.8%], [1.9%], [Söding fit error],
    [Vertex efficiency $epsilon_(V_z)$], [0.1%], [0.1%], [0.1%], [luminous-region fits],
    [Coherent PID bound $epsilon_"PID"^"coh"$], [$+2.0%$], [--], [--], [one-sided gap limit],
    [Branching ratio $cal(B)$], [1.0%], [1.0%], [1.0%], [PDG ($0.491 plus.minus 0.005$)],
    table.hline(stroke: 0.5pt),
    [*Total systematic*], [$""^(+7.9)_(-7.8)$%], [12.0%], [7.7%], [in quadrature],
    [Statistical uncertainty], [16.7%], [32.1%], [6.9%], [],
    table.hline(),
  )),
  caption: [Relative systematic and statistical uncertainties on the integrated cross sections $sigma_"coh"$, $sigma_"int"$, and $sigma_"incoh"$ (global tracking-efficiency and luminosity uncertainties are excluded).],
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
  caption: [Differential systematic uncertainties (in percent) across all $p_T$ ($p_T^2$) and $y$ bins. Columns list per-bin sources: $N_"hits"$ and PID (Barlow tests); mass window, signal template, fit range, yield method, correction method, and generated-$p_T$ prior (full differences); and downward cross-process overlap. Total `Up` and `Down` include the region's sample-wide terms from @tab:syst_summary in quadrature.],
) <tab:syst_pt>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/systematics/sources_coherent.pdf", width: 100%), caption: [Coherent integrated cross section: relative uncertainty by source compared with total systematic and statistical errors.]) <fig:syst_sources_coh>],
  [#figure(image("../../plots/systematics/sources_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_sources_coh for the incoherent integrated cross section.]) <fig:syst_sources_incoh>],
  [#figure(image("../../plots/systematics/variations_coherent.pdf", width: 100%), caption: [Coherent integrated cross-section shifts across individual variations (error bars show $sigma_Delta$ where subset tests apply; open circles have no subset test).]) <fig:syst_variations>],
  [#figure(image("../../plots/systematics/variations_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_variations for the incoherent sample.]) <fig:syst_variations_incoh>],
  [#figure(image("../../plots/systematics/uncertainty_pt_coherent.pdf", width: 100%), caption: [Coherent $dif sigma \/ dif p_T$: relative statistical versus total systematic uncertainty per bin.]) <fig:syst_unc_pt_coh>],
  [#figure(image("../../plots/systematics/uncertainty_y_coherent.pdf", width: 100%), caption: [Same as @fig:syst_unc_pt_coh for coherent $dif sigma \/ dif y$.]) <fig:syst_unc_y_coh>],
  [#figure(image("../../plots/systematics/uncertainty_pt_incoherent.pdf", width: 100%), caption: [Incoherent $dif sigma \/ dif p_T$: relative statistical versus total systematic uncertainty per bin.]) <fig:syst_unc_pt_incoh>],
  [#figure(image("../../plots/systematics/uncertainty_y_incoherent.pdf", width: 100%), caption: [Same as @fig:syst_unc_pt_incoh for incoherent $dif sigma \/ dif y$.]) <fig:syst_unc_y_incoh>],
)

=== Overview of the Intermediate Region <sec:syst_mid>

In the two-bin intermediate region ($0.10 < p_T <= 0.30 thin "GeV"\/c$), systematic uncertainties are dominated by the narrow mass window ($-13.87%$ and $+6.00%$ in the low and high bins) and 1-D bin-fit yield extraction ($-10.26%$ and $+4.33%$), together with switching from 1-iteration unfolding to 1-D bin-by-bin ($+0.43%$ and $-6.95%$; no 2-D cell correction is used with 25 pairs).
Because the leading variations shift the two bins in opposite directions and partially cancel in the sum, the lower bin's differential systematic ($18.5%$) exceeds the integrated systematic ($12.0%$).

Two intermediate-specific range/prior settings apply (@tab:var_mid):
- *Fit range:* We evaluate the fit-range systematic at the $1.15 thin "GeV"\/c^2$ upper endpoint ($+2.2%$, 985/1,000 bootstrap fits converging), treating the severely truncated $1.10 thin "GeV"\/c^2$ endpoint (where only 707/1,000 bootstrap fits converge) and 20/30-bin histograms as stability checks.
- *Generated $p_T$ prior:* We use the 11-point dipole reference response and prior (@sec:mc_shape_intermediate), keeping flat $p_T$, the zero-ndf two-bin slope scan, and iterations 2--4 as diagnostic checks.
All intermediate vertex, BBC, track-hit, and PID cut tests pass ($abs(Delta)\/sigma_Delta < 0.9$), $epsilon_"BBC"^"int"$ contributes $2.76%$, pileup contributes $2.74%$, and no overlap uncertainty applies because the intermediate cross section measures the inclusive coherent-plus-incoherent sum.

=== Two-Primary-Track Exclusivity ($N_"prim" = 2$) <sec:syst_nprim>

Dropping $N_"prim" = 2$ in both data and embedding (and setting $f_(N_"prim") = 1$) shifts the integrated cross sections by $-14.9%$ in coherent (Barlow ratio $1.89$), $-6.2%$ in intermediate (ratio $0.42$), and $-4.84%$ in incoherent (ratio $2.36$, $sigma_Delta = 2.05%$).
Physically, embedding times $f_(N_"prim")$ predicts a $14$--$15%$ random-pileup loss to $N_"prim" > 2$, whereas the $phi.alt$ candidates lose slightly less ($approx 11%$ in incoherent, and 2 of 56 coherent window pairs vs. $7.7$ expected).

*Decision:* We take the integrated incoherent Barlow contribution, $sqrt(4.838^2 - 2.053^2)% approx 4.38%$, as a common normalization uncertainty across all three regions. It covers the full correction for this cut. We add no separate uncertainty for $f_(N_"prim")$. Repeating the weighted embedding measurement in each incoherent $p_T$ bin with the same data efficiency shifts the cross section by at most $0.41%$. The coherent cut test is diagnostic because removing the cut adds only two observed pairs while the embedding efficiency increases by about $14%$.

=== Transverse Vertex Radius ($V_r$) <sec:syst_vr>

Tightening $V_r <= 5 thin "cm"$ to $V_r <= 3 thin "cm"$ across data, MC, and all $rho^0$ calibration steps shifts the integrated cross sections by $+2.8%$ in coherent ($sigma_Delta = 7.7%$, ratio $0.36$), $-4.5%$ in intermediate (ratio $0.30$, passing check), and $+4.4%$ in incoherent ($sigma_Delta = 2.0%$, ratio $2.17$, fail).

As shown by the step-by-step decomposition in @tab:syst_vr, this upward shift in the coherent and incoherent regions does *not* come from mis-modeled $V_r$ resolution (direct data-vs.-MC pair removal differs by only $-1.5%$ and $-0.8%$, consistent with @fig:mc_vr_coh and @fig:mc_vr_incoh).
Instead, it comes almost entirely from recalibrating the pileup map at $V_r <= 3 thin "cm"$ ($+2.8%$ and $+1.8%$, as tighter $V_r$ suppresses slightly broader out-of-time vertices) and refitting $R$ on the reduced sideband ($+3.3%$ and $+2.9%$, a $approx 1 sigma_R$ statistical shift).

*Decision:* In the incoherent sample we assign the Barlow-subtracted shift $sqrt(4.4^2 - 2.0^2) = 3.9%$.
Although the coherent sample passes the Barlow test ($0.36$) due to larger statistical error, @tab:syst_vr proves that the identical calibration mechanism acts in both samples; we therefore assign the full *2.8%* shift in the coherent sample as well (accepting modest double-counting of $sigma_R$ rather than freezing $R$ ad hoc across cut variations).

#figure(
  kind: table,
  table(columns: (2.4fr, 1fr, 1fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Stepwise contribution under $V_r <= 3 thin "cm"$], [Coherent], [Incoherent]),
    table.hline(),
    [Direct pair removal (data vs. MC at fixed nominal weights and $R$)], [$-1.5%$], [$-0.8%$],
    [Rebuilding pileup weight map at $V_r <= 3 thin "cm"$], [$+2.8%$], [$+1.8%$],
    [Refitting sideband background ratio $R$], [$+3.3%$], [$+2.9%$],
    [Remaining recalibrations ($f_(N_"prim")$, MC efficiency/shapes)], [$-1.8%$], [$+0.5%$],
    table.hline(stroke: 0.5pt),
    [Net cross-section shift], [$+2.8%$], [$+4.4%$],
    table.hline(),
  ),
  caption: [Step-by-step decomposition of the integrated cross-section shift under $V_r <= 3 thin "cm"$.],
) <tab:syst_vr>

=== Longitudinal Vertex Window ($V_z$) <sec:syst_vz>

Varying $abs(V_z + 5 thin "cm") <= 45 thin "cm"$ to $abs(V_z + 5 thin "cm") <= 35 thin "cm"$ and $abs(V_z) <= 100 thin "cm"$ (rebuilding the pileup map, $epsilon_(V_z)$, $f_(N_"prim")$, and MC $w_(V_z)$ for each window) shifts the cross sections by $-5.8%$ (ratio $1.89$) and $-1.7%$ ($0.45$) in coherent, $-1.7%$ ($0.21$) and $-1.6%$ ($0.25$) in intermediate, and $-0.5%$ ($0.26$) and $-1.9%$ ($1.18$) in incoherent.

*Decision:* *0* assigned.
The $1.89$ ratio in coherent `vz35` is an artifact of the breakdown noted in @sec:syst_rule (the absolute error shrinks from $0.168$ to $0.164 thin "mb"$ alongside the central value, artificially collapsing $sigma_Delta$): counting directly, tightening to $35 thin "cm"$ removes $3.7$ weighted background-subtracted pairs versus $2.2$ predicted by $f_"lum"$, a normal $1 sigma$ fluctuation. All other tests pass or lie weakly in the grey zone without corroboration.

=== Number of TPC Fit Points ($N_"hits"$) <sec:syst_nhits>

Varying $N_"hits" >= 20$ to $>= 15$ and $>= 25$ across data, MC, $rho^0$ calibrations, and TOF kaon donors passes all three integrated tests: shifts (and Barlow ratios) are $0.0%$ ($0.07$) and $+9.4%$ ($0.59$, where 25 hits retains $23.1$ of $38.7$ pairs) in coherent, $-0.03%$ ($0.04$) and $+11.7%$ ($0.45$) in intermediate, and $-0.05%$ ($0.18$) and $+2.1%$ ($0.73$) in incoherent.
In differential bins (@tab:syst_pt), only the highest incoherent $p_T$ bin ($0.825$--$0.900 thin "GeV"\/c$) fails under $N_"hits" >= 25$ ($Delta = -10.07%$, $sigma_Delta = 3.85%$, ratio $2.61$), receiving a *9.31%* uncertainty (the $+34.01%$ shift in the second coherent bin has $sigma_Delta = 29.87%$, ratio $1.14$, and receives zero).

=== Kaon and Pion Identification ($chi^2_(K K)$, $chi^2_(pi pi)$, and $epsilon_"PID"^"coh"$) <sec:syst_pid>

- *Coherent ($chi^2_(K K) <= 15$ nominal):* Varying to $<= 10$ and $<= 20$ gives $-0.4%$ (ratio $0.19$) and $0.0%$ ($0.03$), passing everywhere (*0* from cut variation). Separately, the one-sided 68% CL binomial lower bound $epsilon_"PID"^"coh" = 1.00_(-0.02)$ from the empty $15 < chi^2_(K K) <= 60$ gap (@sec:pid_coh) contributes a sample-wide *$+2.0% / -0.0%$* uncertainty.
- *Intermediate and incoherent ($chi^2_(K K) <= 10$, $chi^2_(pi pi) >= 15$ nominal, rebuilding the TOF donor map for every cut):* Varying $chi^2_(pi pi)$ to $>= 10$ or $>= 20$ changes zero pairs (*0*). Varying $chi^2_(K K)$ to $<= 8$ and $<= 15$ passes in intermediate ($-0.42%$, ratio $0.09$; $+0.80%$, ratio $0.58$), while in incoherent $chi^2_(K K) <= 8$ fails ($Delta = -2.5%$, ratio $2.92$; $<= 15$ gives $+0.6%$, ratio $0.54$), assigning *2.4%* on $sigma_"incoh"$ and *3.98%* and *2.03%* in the first and third incoherent $p_T$ bins (ratios $2.04$ and $3.95$; @tab:syst_pt).

=== BBC Veto Choice <sec:syst_bbc>

Re-analyzing each sample under the opposite veto mode and with no BBC veto at all—applying the matching measured $epsilon_"BBC"$ in each case—yields integrated shifts (and ratios) of $-2.4%$ ($0.42$, no veto) and $-1.7%$ ($0.31$, both sides) in coherent; $+5.2%$ ($0.87$, no veto) and $-2.1%$ ($0.17$, either side) in intermediate; and $-2.3%$ ($1.67$, no veto) and $+1.2%$ ($0.26$, either side) in incoherent.
*Decision:* *0* additional uncertainty beyond the $epsilon_"BBC"$ calibration uncertainty itself ($0.5%$, $2.8%$, and $1.9%$, @sec:syst_eff).

=== Signal Mass Window, Signal Line Shape, and Fit Range <sec:syst_mass>

==== Signal Mass Window

Varying $1.00$--$1.04 thin "GeV"\/c^2$ simultaneously in data and MC to a narrow window ($1.005$--$1.035 thin "GeV"\/c^2$) and wide window ($0.995$--$1.045 thin "GeV"\/c^2$; extending $4.3 thin "MeV"\/c^2$ or $approx 0.6%$ beyond the generated Breit-Wigner cutoff) tests the simulated peak width and tails. Taking the full envelope gives *2.2%* (coherent, $+2.2% / -0.3%$), *7.9%* (intermediate, $-7.9% / +1.3%$), and *1.7%* (incoherent, $+1.7% / -1.1%$) on the integrals, and up to $8.05%$--$13.87%$ in individual bins (@tab:syst_pt).

==== Signal Line Shape <sec:syst_signal>

Replacing the Voigtian in mass fits with the reconstructed MC mass template (@sec:yield_template) tests the analytical peak model independently of window efficiency, giving full-difference shifts of *1.3%* ($+1.3%$ coherent), *1.8%* ($-1.8%$ intermediate), and *0.8%* ($-0.8%$ incoherent), easily covering the tiny $0.02$--$0.24%$ sideband-tail subtraction effect (@sec:yield_sideband).

==== Mass Fit Upper Bound <sec:syst_fitrange>

Lowering the upper fit bound from $1.20$ to $1.15$ and $1.10 thin "GeV"\/c^2$ (refitting and re-bootstrapping $R$; using $1.15 thin "GeV"\/c^2$ in intermediate per @sec:syst_mid) gives full-difference uncertainties of *1.6%* (coherent), *2.2%* (intermediate), and *0.3%* (incoherent).

=== Yield Extraction and Migration Correction Methods <sec:syst_method>

- *Yield method:* Replacing 2-D sideband subtraction with 1-D per-bin mass fits (@sec:yield_binfit) shifts integrated cross sections by $-3.3%$ (*3.3%* coherent), $-5.9%$ (*5.9%* intermediate), and $+1.7%$ (*1.7%* incoherent).
- *Correction method:* Taking the maximum shift among alternative migration/efficiency schemes (@tab:syst_method, @tab:mc_correction) assigns *0.8%* (coherent), *1.8%* (intermediate), and *0.1%* (incoherent) on the integrals. In differential bins (@tab:syst_pt), 2-D cell-by-cell correction sets the leading *16.16%* uncertainty in the $30$--$50 thin "MeV"\/c$ coherent $p_T$ bin (largely canceling against $+8.90%$ and $+10.55%$ in neighboring bins) and *10.46%* in the $0.30 < y < 0.50$ incoherent rapidity bin (@sec:mc_incoh_correction).

#figure(
  kind: table,
  table(columns: (1.6fr, 1.2fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Correction scheme], [Coherent], [Incoherent]),
    table.hline(),
    [Nominal], [1-D unfolding (3 iter.)], [1-D bin by bin],
    [1-D bin by bin], [$-0.8%$], [--],
    [1-D unfolding (3 iter.)], [--], [$+0.1%$],
    [2-D cell by cell], [$-0.3%$], [$0.0%$],
    table.hline(stroke: 0.5pt),
    [Assigned on integrated $sigma$], [0.8%], [0.1%],
    table.hline(),
  ),
  caption: [Integrated cross-section shifts under alternative efficiency and migration corrections in the coherent and incoherent regions (intermediate 1-D bin-by-bin shift is $-1.8%$, @tab:mc_correction).],
) <tab:syst_method>

=== Continuum Background Shape <sec:syst_bkg>

Because the continuum shape enters sideband yields solely through $R$ and bootstrap $sigma_R$ is already part of the statistical error (@sec:syst_stat), we compare all physically valid shapes in @eq:bkg_shapes against $sigma_R$ (@tab:syst_bkg; in intermediate, the three alternatives give $R = 0.0614, 0.0787, 0.0895$, within $-0.7$ to $+0.8 sigma_R$ of $0.0742 plus.minus 0.0193$).
Every valid alternative lies within $<= 0.9 sigma_R$, so *0* extra systematic is assigned.
(As noted in @sec:yield_fit, $sqrt(q)(1 + a q)$ is excluded only in coherent because tracking threshold turn-on suppresses near-threshold coherent kaons, driving the free threshold exponent to $a = 1.9$ [$68%$ range $1.4$--$2.9$, never $< 0.5$ across 2,000 resamples] vs. $a = 0.56$ in incoherent.)

#figure(
  kind: table,
  table(columns: (1.3fr, 0.8fr, 1fr, 0.8fr, 1fr), align: (left, right, right, right, right), stroke: none,
    table.hline(),
    table.header([Background model], [$R$ (coherent)], [Offset vs. $sigma_R$], [$R$ (incoherent)], [Offset vs. $sigma_R$]),
    table.hline(),
    [$B_0 thin q^a e^(-b q)$ (nominal)], [0.0870], [], [0.1364], [],
    [$B_0 (1 + a q)$], [0.0976], [$+0.3 sigma_R$], [0.1350], [$-0.1 sigma_R$],
    [$B_0 thin q^a$], [0.1178], [$+0.9 sigma_R$], [0.1403], [$+0.1 sigma_R$],
    [$B_0 sqrt(q) thin (1 + a q)$], [0.1498], [$+1.9 sigma_R$ (excluded)], [0.1392], [$+0.1 sigma_R$],
    table.hline(),
  ),
  caption: [Fitted sideband ratios $R$ across background parameterizations compared with bootstrap statistical errors ($sigma_R = 0.033$ coherent, $0.027$ incoherent).],
) <tab:syst_bkg>

=== Out-of-Time Pileup Weight <sec:syst_pileup>

Combining the 500-toy $rho^0$-map statistical RMS ($1.25%$, $1.16%$, $0.99%$) and non-same-half closure offset $w -> w\/c$ ($2.9%$, $2.49%$, $2.5%$) in quadrature (@sec:pileup_closure) assigns sample-wide pileup uncertainties of *3.1%* (coherent), *2.7%* (intermediate, $2.74%$), and *2.7%* (incoherent). Varying the ZDC residual window ($1.5 sigma$, $2.5 sigma$) shifts cross sections by $<= 0.63%$ and is already covered by the closure term.

=== Generated Kinematic Spectra ($w_(p_T)$ and $y$) <sec:syst_generated>

- *Generated $p_T$ shape:* Replacing the coherent $rho^0$ slope ($b = 411$) with the $phi.alt$-scan slope ($b = 385$), switching the intermediate 11-point reference from exponential to dipole, and varying the incoherent $phi.alt$ slope across its $plus.minus 1 sigma$ bounds ($3.08$, $3.71$) shift the integrated cross sections by *0.0%*, *0.1%*, and *0.3%*, respectively, while generating the $approx 2.8$--$3.0%$ projection uncertainty across incoherent $dif sigma \/ dif y$ bins (@tab:syst_pt, @sec:mc_shape_projections).
- *Generated $y$ shape:* Because quadratic fits $1 + a y^2$ to measured $dif sigma \/ dif y$ are consistent with flat ($a = -1.24 plus.minus 2.30$ coherent, $+0.74 plus.minus 0.98$ incoherent; @sec:mc_shape_y), reweighting to noisy unmeasured central values ($+4.0%$ on 1-D bin-by-bin coherent, $-0.1%$ incoherent) does not represent a physical systematic, and *0* is assigned.

=== Coherent/Incoherent Cross-Region Admixture <sec:syst_overlap>

Using the larger of the exponential and dipole 13-point combined-fit decompositions (@sec:joint_overlap, @tab:overlap), residual incoherent feed into $p_T <= 0.10 thin "GeV"\/c$ (*$-1.45%$* integrated) and residual coherent diffraction above $p_T > 0.30 thin "GeV"\/c$ (*$-0.23%$* integrated) are assigned as one-sided *downward* systematic uncertainties (per-bin in $p_T$, sample-averaged in $y$) without subtracting them from the central data points.

=== Data-Driven Efficiencies and Branching Ratio <sec:syst_eff>

- *BBC veto efficiency ($epsilon_"BBC"$):* $0.826 plus.minus 0.004$ (*0.5%* coherent, @sec:bbc_coh), $0.975 plus.minus 0.027$ (*2.8%* intermediate, @sec:bbc_intermediate), and $0.955 plus.minus 0.018$ (*1.9%* incoherent, @sec:bbc_incoh_eff).
- *Longitudinal vertex acceptance ($epsilon_(V_z)$):* $0.960 plus.minus 0.001$ ($0.959 plus.minus 0.001$ for both-sides veto), contributing *0.1%* across all three regions (@sec:vz_nominal).
- *Branching ratio:* $cal(B)(phi.alt -> K^+ K^-) = 0.491 plus.minus 0.005$ (PDG), contributing *1.0%* everywhere.

== Fixed Inputs and External Global Uncertainties <sec:syst_fixed>

We treat the overall normalization separately from the inputs held fixed in the analysis.
- *Global tracking efficiency and ZDC luminosity:* The tracking efficiency uncertainty is 5% for the reconstructed kaon pair. The independent luminosity uncertainty is 10%. Their quadrature sum, $sqrt(0.05^2 + 0.10^2) = 11.2%$ after rounding, is fully correlated across all bins and all three regions. We quote it separately from the totals in @tab:syst_summary and the systematic boxes.
- *2-D MC event weight $w(r, R_"ZDC")$:* Uniquely required to close run, fill, and luminosity-rate profiles simultaneously (@sec:mc_event_weight).
- *TOF-kaon donor PID map ($w_"PID"$):* Measured directly on $17.4 times 10^6$ Run-19 kaons without TPC bias and rebuilt under every track/PID variation (@sec:pid_incoh).
- *`zdcmb` hardware trigger:* Defines the $X n X n$ mutual-dissociation sample, taken as 100% efficient for $>= 1$ neutron per ZDC (@sec:dataset).
- *SCHC $sin^2 theta$ decay polarization:* Fixed to transverse photoproduction polarization along the beam axis (@sec:mc_generation).

#figure(
  kind: table,
  text(9.5pt, table(columns: (1fr, 3.4fr), align: (left, left), stroke: none,
    table.hline(),
    table.header([Varied cut / setting], [Downstream steps automatically regenerated]),
    table.hline(),
    [$V_z$ window], [Data skim; MC selection; pileup weight map over new window; $epsilon_(V_z)$; $f_(N_"prim")$; MC $w_(V_z)$],
    [$V_r$ cut], [Data skim; MC reconstructed vertex cut; $rho^0$ pileup map and coherent $rho^0$ $p_T$ shape; $f_(N_"prim")$],
    [$N_"hits"$ cut], [Data skim; MC ($N_"fit" >= N_"hits" + 1$); $rho^0$ pileup map; $f_(N_"prim")$; TOF kaon donor PID map],
    [$chi^2_(K K)$, $chi^2_(pi pi)$], [Data skim; intermediate/incoherent TOF donor map $P(p_1, p_2)$, per-pair $w_"PID"$, and MC efficiencies; coherent gap efficiency recount],
    [Mass window, fit range], [Mass fits ($R$ refitted and re-bootstrapped); identical mass window in MC embedding],
    [BBC veto mode], [Data skim; MC zero-bias veto; all $rho^0$ calibration samples; $epsilon_"BBC"$ for chosen veto],
    [$N_"prim" = 2$ dropped], [Data skim; MC selection; $f_(N_"prim") = 1$],
    table.hline(),
  )),
  caption: [End-to-end recalibration dependencies executed for each systematic variation.],
) <tab:syst_regen>
