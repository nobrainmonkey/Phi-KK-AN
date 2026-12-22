= Corrections Measured with Data <sec:efficiencies>

Four efficiency and scale-factor corrections are measured directly from Run-19 control data rather than taken from MC simulation:
+ *Longitudinal vertex-window acceptance ($epsilon_(V_z)$, @sec:vz_eff):* the fraction of genuine in-time collisions occurring inside the fiducial window $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.
+ *BBC forward-veto signal efficiency ($epsilon_"BBC"$, @sec:bbc_coh, @sec:bbc_incoh, @sec:bbc_intermediate):* the probability that a genuine photoproduction event survives the BBC veto without being self-vetoed by forward nuclear breakup fragments.
+ *Kaon particle-identification efficiency ($epsilon_"PID"$ and $w_"PID"$, @sec:pid_eff):* the efficiency of the TPC $dif E slash dif x$ cuts, measured directly on coherent $phi.alt$ candidates for $p_T <= 0.10 thin "GeV"\/c$ and via a 2-D TOF-identified kaon donor map applied as per-pair MC weights for $p_T > 0.10 thin "GeV"\/c$.
+ *Exclusivity multiplicity scale factor ($f_(N_"prim")$, @sec:nprim):* the data-to-embedding ratio of survival probabilities under the total event multiplicity cut $N_"prim" = 2$, correcting residual differences between triggered data and zero-bias embedding frames.

All four calibrations use $rho^0 -> pi^+ pi^-$ or TOF-identified kaons recorded in the same Run-19 `zdcmb` dataset, entering the cross-section denominator (@eq:xsec) directly except for $w_"PID"$, which weights reconstructed MC pairs inside $N_"corr"$ in the intermediate and incoherent regions.

== Longitudinal Vertex-Window Efficiency ($epsilon_(V_z)$) <sec:vz_eff>

Because the ZDC luminosity determination integrates over the full longitudinal beam interaction diamond without a TPC vertex cut, restricting candidates to $abs(V_z + 5 thin "cm") <= 45 thin "cm"$ ($-50 <= V_z <= 40 thin "cm"$) introduces a geometric fiducial efficiency $epsilon_(V_z)$.
(The $V_z$ dependence of track and vertex *reconstruction* inside $-50 <= V_z <= 40 thin "cm"$ is handled separately by MC embedding in @sec:mc_vz_input.)

We study the Run-19 luminous profile using two data samples that start from a common baseline of *UPC-like events*—`zdcmb` triggers in good runs passing the either-side BBC veto (`bbcEast == 0` and `bbcWest == 0`) with a reconstructed primary vertex having exactly two associated primary tracks, and *no* vertex-position cut:
- an inclusive sample of *all UPC-like two-track vertices* (@sec:vz_upclike), which diagnoses beam-pipe secondary interactions and out-of-time backgrounds; and
- a high-purity sample of *in-time coherent $pi^+ pi^-$ pairs* (@sec:vz_pion), which cleanly resolves both the narrow core and wider tails of the true in-time luminous diamond and sets the nominal efficiency $epsilon_(V_z) = 0.960$ (@sec:vz_nominal).

=== Diagnosis of Beam-Pipe and Boundary Vertices in Inclusive UPC-like Events <sec:vz_upclike>

Without PID, TOF, or kinematic restrictions, inclusive UPC-like two-track vertices exhibit two non-collision structures in the transverse plane (@fig:Vr_all, @fig:Vx_Vy_all):
- *Beam-pipe interaction ring at $V_r approx 3.8 thin "cm"$:* This ring sits at the radius of the STAR beryllium beam pipe ($3.9$--$4.0 thin "cm"$ in the Run-19 geometry). It is populated equally by LS and ULS pairs (ruling out neutral-particle decays) and is distributed nearly uniformly along $z$: for $3 < V_r < 5 thin "cm"$, successive $25 thin "cm"$ intervals of $abs(V_z)$ out to $100 thin "cm"$ contain $86$, $79$, $76$, and $70$ thousand vertices, whereas true beam-spot vertices drop by a factor of 15 over the same span. For the inclusive luminous-region fit below, we suppress these secondary pipe interactions by requiring $V_r < 3 thin "cm"$ and ULS charge (@fig:Vx_Vy_vr3_uls, @fig:Vz_all, @fig:Vz_vr3). (In the $phi.alt$ analysis itself we keep $V_r <= 5 thin "cm"$, because after PID and sideband subtraction the $phi.alt$ $V_r$ distribution shows zero excess near $3.8 thin "cm"$ and matches MC embedding closely; @fig:mc_vr_coh, @fig:mc_vr_incoh.)
- *Outer reconstruction box at $abs(V_x) = 10 thin "cm"$ or $abs(V_y) = 10 thin "cm"$:* A sharp ridge appears from $V_r = 10 thin "cm"$ out to the box corners at $10 sqrt(2) approx 14.1 thin "cm"$, corresponding to poorly constrained vertices pinned against the transverse search boundary of the vertex finder. All such boundary artifacts lie well outside our analysis cut $V_r <= 5 thin "cm"$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_vr.pdf", width: 100%), caption: [Transverse vertex radius $V_r$ for inclusive UPC-like two-track events.]) <fig:Vr_all>],
  [#figure(image("../../plots/events/vz_vxvy.pdf", width: 100%), caption: [$V_x$ versus $V_y$ for inclusive UPC-like events, showing the central beam spot, the $3.8 thin "cm"$ beam-pipe ring, and the $plus.minus 10 thin "cm"$ reconstruction boundary.]) <fig:Vx_Vy_all>],
)

#figure(image("../../plots/events/vz_vxvy_vr3_uls.pdf", width: 50%), caption: [$V_x$ versus $V_y$ for ULS pairs in UPC-like events after requiring $V_r < 3 thin "cm"$.]) <fig:Vx_Vy_vr3_uls>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_vz.pdf", width: 100%), caption: [Longitudinal vertex distribution $V_z$ for all inclusive UPC-like events.]) <fig:Vz_all>],
  [#figure(image("../../plots/events/vz_vz_vr3.pdf", width: 100%), caption: [$V_z$ distribution of UPC-like events after requiring $V_r < 3 thin "cm"$, revealing the central luminous peak atop an out-of-time plateau.]) <fig:Vz_vr3>],
)

We fit the $V_r < 3 thin "cm"$ $V_z$ distribution in $5 thin "cm"$ bins across $abs(V_z) < 190 thin "cm"$ (staying clear of the $plus.minus 200 thin "cm"$ vertex-finder limits) with a sum of two Gaussians:
$ f(V_z) = A_1 exp(-(V_z - mu_1)^2 / (2 sigma_1^2)) + A_2 exp(-(V_z - mu_2)^2 / (2 sigma_2^2)). $ <eq:vz_double_gaus>
For any single Gaussian $(mu, sigma)$, the analytic fraction contained within $-50 <= V_z <= 40 thin "cm"$ is
$ F(mu, sigma) = 1/2 [ "erf"((40 - mu) / (sqrt(2) sigma)) - "erf"((-50 - mu) / (sqrt(2) sigma)) ], $ <eq:gaus_fraction>
from which we compare three candidate window fractions:
- $f_"narrow" = F(mu_1, sigma_1)$, using only the narrow core Gaussian;
- $f_"both" = (1 - w_2) F(mu_1, sigma_1) + w_2 F(mu_2, sigma_2)$, weighting both Gaussians by the wide-component area share $w_2 = A_2 sigma_2 \/ (A_1 sigma_1 + A_2 sigma_2)$; and
- $f_"count"$, the direct histogram count fraction inside $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.

Fitting both the ULS distribution (@fig:Vz_fit_vr3_uls) and the LS-subtracted ULS $-$ LS distribution (@fig:Vz_fit_vr3_sub) yields the parameters in @tab:vz_fit.
While the narrow core is stable ($mu_1 approx -5.4 thin "cm"$, $sigma_1 approx 19$--$20 thin "cm"$, $f_"narrow" = 0.976$--$0.982$), the wide Gaussian shrinks dramatically upon LS subtraction ($sigma_2$ drops from $124$ to $64 thin "cm"$ and $w_2$ from $0.372$ to $0.242$, with poor $chi^2\/"ndf"$ of $964\/70$ and $340\/70$), because without a TOF requirement $A_2$ is dominated by the flat out-of-time pileup plateau (@sec:pileup) rather than the true luminous region.
Resolving whether the genuine *in-time* luminous diamond also possesses non-Gaussian tails requires a TOF-matched control sample.

#figure(
  table(
    columns: 7,
    align: (left, right, right, right, right, right, right),
    stroke: none,
    table.hline(),
    table.header(
      [Sample], [$sigma_1$ [cm]], [$sigma_2$ [cm]], [$w_2$], [$f_"narrow"$], [$f_"both"$], [$f_"count"$],
    ),
    table.hline(),
    [ULS],       [19.9], [124.3], [0.372], [0.976], [0.719], [0.746],
    [ULS $-$ LS], [19.0], [64.1],  [0.242], [0.982], [0.870], [0.874],
    table.hline(),
  ),
  caption: [Double-Gaussian $V_z$ fit parameters for inclusive UPC-like events with $V_r < 3 thin "cm"$. Window fractions refer to $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.],
) <tab:vz_fit>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_fit_vr3_uls.pdf", width: 100%), caption: [Double-Gaussian fit to $V_z$ of ULS pairs in inclusive UPC-like events ($V_r < 3 thin "cm"$); vertical dashed lines mark $-50$ and $+40 thin "cm"$.]) <fig:Vz_fit_vr3_uls>],
  [#figure(image("../../plots/events/vz_fit_vr3_sub.pdf", width: 100%), caption: [Same as @fig:Vz_fit_vr3_uls for the ULS $-$ LS distribution.]) <fig:Vz_fit_vr3_sub>],
)

=== In-Time Luminous Profile from Coherent $pi^+ pi^-$ Events <sec:vz_pion>

To eliminate out-of-time pileup and beam-pipe interactions completely, we select clean, in-time coherent $pi^+ pi^-$ pairs from the UPC-like baseline by requiring:
- trigger-level TOF multiplicity `#raw("TofMult") <= 6` and at least one pion track matched to a TOF hit (guaranteeing an in-time collision);
- pion identification $abs(n sigma_pi) < 3$ on both tracks;
- coherent pair transverse momentum $p_T^(pi pi) < 0.10 thin "GeV"\/c$; and
- invariant mass $0.60 < M_(pi pi) < 0.95 thin "GeV"\/c^2$ around the $rho^0(770)$ peak when filling vertex distributions.

==== Verification of $pi^+ pi^-$ Sample Purity via Modified Söding Fit

Before using these events to measure $epsilon_(V_z)$, we verify their purity by fitting the uncorrected ULS $-$ LS invariant-mass spectrum across $0.60 < M_(pi pi) < 1.20 thin "GeV"\/c^2$ (@fig:pion_mass, where LS pairs sit two orders of magnitude below ULS pairs).
Following the published STAR coherent $rho^0$ analysis (Phys. Rev. C *96*, 054904 (2017)), we fit a modified Söding parameterization incorporating coherent $rho^0(770)$, direct non-resonant $pi^+ pi^-$ ($B_(pi pi)$), $rho^0$--$omega(782)$ interference, and a linear incoherent/remnant background $f_p$:
$ (dif N) / (dif M_(pi pi)) prop lr(|A_rho (sqrt(M_(pi pi) M_rho Gamma_rho)) / (M_(pi pi)^2 - M_rho^2 + i M_rho Gamma_rho) + B_(pi pi) + C_omega e^(i phi_omega) (sqrt(M_(pi pi) M_omega Gamma_(omega -> pi pi))) / (M_(pi pi)^2 - M_omega^2 + i M_omega Gamma_omega)|)^2 + f_p, $ <eq:soding>
using mass-dependent relativistic widths, $2.5 thin "MeV"\/c^2$ bins across the $rho^0$--$omega$ interference region ($0.72$--$0.84 thin "GeV"\/c^2$), and $10 thin "MeV"\/c^2$ bins elsewhere (@fig:pion_mass_fit, @tab:pion_mass_fit).

Even without acceptance corrections, all resonance masses, widths, and interference amplitude ratios ($B_(pi pi)\/A_rho = -0.742$ vs. $-0.787$ published; $C_omega\/A_rho = 0.295$ vs. $0.358$) agree closely with the published STAR measurement ($chi^2\/"ndf" = 85.5\/86$; as in the published fit, detector mass resolution is absorbed into the effective width $Gamma_omega approx 16 thin "MeV"\/c^2$).
Inside $0.60 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, there are $56,788$ ULS pairs, $301$ LS pairs ($0.53%$), and $2,415$ fitted remnant background pairs $f_p$, establishing a coherent $pi^+ pi^-$ purity of $1 - (N_"LS" + f_p)\/N_"ULS" = 95.2%$.

#figure(image("../../plots/events/vz_pion_mass.pdf", width: 75%), caption: [Unweighted ULS and LS $M_(pi pi)$ distributions for coherent TOF-matched di-pion candidates without vertex or mass-window cuts.]) <fig:pion_mass>
#figure(image("../../plots/events/vz_pion_mass_fit.pdf", width: 85%), caption: [Modified Söding fit (@eq:soding) to the coherent ULS $-$ LS $pi^+ pi^-$ mass spectrum showing individual resonance, continuum, interference, and remnant components.]) <fig:pion_mass_fit>

#figure(
  table(
    columns: 3,
    align: (left, right, right),
    stroke: none,
    table.hline(),
    table.header([Parameter], [This control check], [STAR, PRC 96, 054904]),
    table.hline(),
    [$M_rho$ [GeV/$c^2$]],      [0.7759], [$0.7762 plus.minus 0.0006$],
    [$Gamma_rho$ [GeV/$c^2$]],  [0.151],  [$0.156 plus.minus 0.001$],
    [$B_(pi pi) \/ A_rho$ [(GeV/$c^2$)$""^(-1\/2)$]], [$-0.742$], [$-0.787$],
    [$C_omega \/ A_rho$],        [0.295],  [0.358],
    [$M_omega$ [GeV/$c^2$]],    [0.7829], [$0.7824 plus.minus 0.0008$],
    [$Gamma_omega$ [MeV/$c^2$]], [15.8],  [$17 plus.minus 2$],
    [$phi_omega$ [rad]],         [1.33],   [$1.46 plus.minus 0.11$],
    [$chi^2\/"ndf"$],            [85.5/86], [–],
    table.hline(),
  ),
  caption: [Parameters of the modified Söding fit to the uncorrected coherent ULS $-$ LS $pi^+ pi^-$ spectrum compared with published STAR results.],
) <tab:pion_mass_fit>

==== Luminous-Region Fit and Fiducial Fraction

In this pure in-time di-pion sample, the $3.8 thin "cm"$ beam-pipe ring and longitudinal pileup plateau disappear completely (@fig:pion_vr, @fig:pion_vxvy, @fig:pion_vz).
Fitting $V_z$ with the double-Gaussian model (@eq:vz_double_gaus) across four variants—ULS versus ULS $-$ LS, with and without $V_r < 3 thin "cm"$ (@tab:pion_vz_fit, @fig:pion_vz_fit_uls, @fig:pion_vz_fit_vr3_sub)—yields completely stable parameters for *both* Gaussians: $sigma_1 = 18.4$--$18.6 thin "cm"$, $sigma_2 = 32.0$--$33.3 thin "cm"$, and $w_2 = 0.155$--$0.172$, with $chi^2\/"ndf" approx 1.2$--$1.4$.
Because TOF matching guarantees zero out-of-time pileup and $w_2$ is invariant under LS subtraction and $V_r < 3 thin "cm"$, the $sigma_2 approx 32 thin "cm"$ component is a genuine wider tail of the RHIC longitudinal bunch profile rather than background.
Including both Gaussians lowers the window acceptance from $f_"narrow" = 0.985$ to $f_"both" = 0.960$, in exact agreement (within $0.001$) with the direct histogram fraction $f_"count" = 0.959$--$0.960$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_pion_vr.pdf", width: 100%), caption: [Transverse vertex radius $V_r$ of in-time coherent $pi^+ pi^-$ pairs.]) <fig:pion_vr>],
  [#figure(image("../../plots/events/vz_pion_vxvy.pdf", width: 100%), caption: [$V_x$ versus $V_y$ of in-time coherent $pi^+ pi^-$ pairs, free of the $3.8 thin "cm"$ beam-pipe ring.]) <fig:pion_vxvy>],
)
#figure(image("../../plots/events/vz_pion_vz.pdf", width: 65%), caption: [Longitudinal vertex distribution $V_z$ of in-time coherent $pi^+ pi^-$ pairs, showing zero out-of-time plateau.]) <fig:pion_vz>

#figure(
  table(
    columns: 8,
    align: (left, left, right, right, right, right, right, right),
    stroke: none,
    table.hline(),
    table.header(
      [Sample], [$V_r$ cut], [$sigma_1$ [cm]], [$sigma_2$ [cm]], [$w_2$], [$chi^2\/"ndf"$], [$f_"both"$], [$f_"count"$],
    ),
    table.hline(),
    [ULS],        [none],          [18.6], [33.3], [0.155], [81/57], [0.9595], [0.9586],
    [ULS $-$ LS], [none],          [18.5], [32.4], [0.169], [79/60], [0.9596], [0.9592],
    [ULS],        [$< 3 thin "cm"$],    [18.4], [32.2], [0.168], [56/48], [0.9603], [0.9598],
    [ULS $-$ LS], [$< 3 thin "cm"$],    [18.5], [32.0], [0.172], [56/48], [0.9603], [0.9599],
    table.hline(),
  ),
  caption: [Double-Gaussian $V_z$ fit results for in-time coherent $pi^+ pi^-$ pairs ($f_"narrow" = 0.984$--$0.985$ in all rows). Window fractions refer to $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.],
) <tab:pion_vz_fit>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_pion_fit_uls.pdf", width: 100%), caption: [Double-Gaussian fit to $V_z$ of in-time coherent ULS $pi^+ pi^-$ pairs without a $V_r$ cut.]) <fig:pion_vz_fit_uls>],
  [#figure(image("../../plots/events/vz_pion_fit_vr3_sub.pdf", width: 100%), caption: [Double-Gaussian fit to the ULS $-$ LS $V_z$ distribution of in-time coherent $pi^+ pi^-$ pairs with $V_r < 3 thin "cm"$.]) <fig:pion_vz_fit_vr3_sub>],
)

=== Nominal Vertex-Window Efficiencies <sec:vz_nominal>

Adopting the full double-Gaussian in-time di-pion fit (which also supplies the true $V_z$ reweighting target $f_"lum" (V_z)$ for MC embedding in @sec:mc_vz_input), we obtain
- $epsilon_(V_z) = 0.960 plus.minus 0.001$ ($0.9596$) for the coherent analysis (either-side BBC veto), and
- $epsilon_(V_z) = 0.959 plus.minus 0.001$ ($0.9591$) when repeated with the both-sides BBC veto in the intermediate and incoherent pipelines,
taking the $0.1%$ spread across the four variants in @tab:pion_vz_fit as the systematic uncertainty (@sec:syst_eff).

== BBC Veto Efficiency in the Coherent Region <sec:bbc_coh>

In the coherent region ($p_T <= 0.10 thin "GeV"\/c$), the either-side BBC veto (@eq:bbc_dsm_veto) rejects hadronic collisions by requiring zero small-tile activity above threshold on both East and West sides.
Because electromagnetic dissociation of the outgoing gold nuclei occasionally sprays forward fragments into the BBC acceptance ($3.3 < abs(eta) < 5.0$), the veto also discards a fraction of genuine UPC photoproduction.

We measure this signal survival efficiency $epsilon_"BBC"^"coh"$ using in-time coherent $pi^+ pi^-$ events selected as in @sec:vz_pion, with two essential modifications:
- the BBC veto itself is removed from the baseline selection so we can fit both passing and rejected subsets; and
- the trigger-level `#raw("TofMult") <= 6` cut is dropped (retaining only $>= 1$ TOF-matched pion track, two primary tracks on the vertex, $abs(n sigma_pi) < 3$, and $p_T^(pi pi) < 0.10 thin "GeV"\/c$), because high TOF multiplicity correlates with BBC activity and would bias the measured veto survival rate.

Even with *no* BBC veto, the exclusive two-track coherent peak ($p_T^(pi pi) < 0.10 thin "GeV"\/c$) remains overwhelmingly signal-dominated: across $0.60 < M_(pi pi) < 1.20 thin "GeV"\/c^2$, the LS-to-ULS ratio rises only slightly from $0.64%$ (with veto) to $1.0%$ (without veto).
We fit the ULS $-$ LS mass spectra of *all* events (@fig:bbc_pre), *passing* events (@fig:bbc_post), and *rejected* events (@fig:bbc_rejected) independently using the modified Söding model (@eq:soding).

All three fits yield $chi^2\/"ndf" approx 1$ and identical resonance parameters within statistical uncertainties (@tab:bbc_fit)—even the rejected spectrum displays the characteristic $rho^0$ peak and $rho^0$--$omega$ interference dip at $0.78 thin "GeV"\/c^2$, proving directly that the BBC veto removes genuine coherent photoproduction events (while preferentially rejecting hadronic/remnant background $f_p$, which drops from $5.8%$ overall and $10%$ in the rejected subset to $4.8%$ in the passing subset).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/BBC_veto_pre.pdf", width: 100%), caption: [Modified Söding fit to the coherent ULS $-$ LS $pi^+ pi^-$ mass spectrum *without* any BBC veto.]) <fig:bbc_pre>],
  [#figure(image("../../plots/events/BBC_veto_post.pdf", width: 100%), caption: [Modified Söding fit to coherent ULS $-$ LS $pi^+ pi^-$ events *passing* the either-side BBC veto.]) <fig:bbc_post>],
)
#figure(image("../../plots/events/BBC_veto_rejected.pdf", width: 60%), caption: [Modified Söding fit to coherent ULS $-$ LS $pi^+ pi^-$ events *rejected* by the either-side BBC veto, showing the same coherent $rho^0$--$omega$ lineshape.]) <fig:bbc_rejected>

#figure(
  table(
    columns: 4,
    align: (left, right, right, right),
    stroke: none,
    table.hline(),
    table.header([Quantity], [All events], [Pass BBC veto], [Rejected by BBC veto]),
    table.hline(),
    [$M_rho$ [GeV/$c^2$]],       [$0.7756 plus.minus 0.0012$], [$0.7759 plus.minus 0.0013$], [$0.7749 plus.minus 0.0025$],
    [$Gamma_rho$ [GeV/$c^2$]],   [$0.150 plus.minus 0.003$],   [$0.151 plus.minus 0.004$],   [$0.143 plus.minus 0.006$],
    [$B_(pi pi) \/ A_rho$ [(GeV/$c^2$)$""^(-1\/2)$]], [$-0.740 plus.minus 0.017$], [$-0.742 plus.minus 0.018$], [$-0.744 plus.minus 0.040$],
    [$C_omega \/ A_rho$],         [$0.283 plus.minus 0.049$],   [$0.295 plus.minus 0.056$],   [$0.249 plus.minus 0.103$],
    [$Gamma_omega$ [MeV/$c^2$]], [$16.2 plus.minus 4.1$],      [$16.0 plus.minus 4.5$],      [$17.0 plus.minus 8.2$],
    [$chi^2\/"ndf"$],             [81/86],  [85/86],  [87/86],
    table.hline(),
    [Signal yield (total $-$ $f_p$)], [$67586 plus.minus 793$],  [$55730 plus.minus 722$], [$11722 plus.minus 315$],
    [$rho^0$ Breit-Wigner yield],     [$72574 plus.minus 1110$], [$59688 plus.minus 990$], [$12818 plus.minus 479$],
    table.hline(),
  ),
  caption: [Modified Söding fit parameters and extracted signal yields for coherent $pi^+ pi^-$ events before, passing, and failing the either-side BBC veto.],
) <tab:bbc_fit>

Because the passing and rejected subsets are statistically disjoint, we evaluate $epsilon_"BBC" = Y_"pass" \/ (Y_"pass" + Y_"rejected")$ and propagate their independent fit uncertainties (which properly include background-decomposition errors that a naive binomial formula on $Y_"pass"\/Y_"all"$ would miss; $Y_"pass" + Y_"rejected"$ matches $Y_"all"$ within $0.2%$).
Comparing three yield definitions (@fig:bbc_compare):
- *Full Söding signal excluding remnant $f_p$ (nominal):* $epsilon_"BBC"^"coh" = 0.826 plus.minus 0.004$;
- *Isolated $rho^0$ Breit-Wigner integral ($2 m_pi$ to $M_rho + 5 Gamma_rho$):* $epsilon_"BBC" = 0.823 plus.minus 0.006$;
- *Raw ULS $-$ LS histogram count (including $f_p$):* $epsilon_"BBC" = 0.817 plus.minus 0.001$ ($0.009$ lower because the veto removes non-UPC remnant $f_p$ more strongly than signal).

Binning the raw ULS $-$ LS survival fraction across $M_(pi pi)$ and $y_(pi pi)$ inside $0.60 < M_(pi pi) < 0.95 thin "GeV"\/c^2$ (@fig:bbc_eff_mass, @fig:bbc_eff_rapidity) shows flat behavior across both mass ($chi^2 = 8.4$ for 7 bins) and rapidity ($chi^2 = 2.4$ for 8 bins across $abs(y_(pi pi)) < 1.0$).

=== Nominal Coherent BBC Veto Efficiency

We adopt $epsilon_"BBC"^"coh" = 0.826 plus.minus 0.004$ ($0.5%$ relative systematic uncertainty), which is independently confirmed in situ on the coherent $phi.alt -> K^+ K^-$ candidates themselves ($0.84 plus.minus 0.06$, @fig:bbc_phi_pass_coh).

#figure(image("../../plots/events/BBC_veto_compare.pdf", width: 65%), caption: [Coherent ULS $-$ LS $pi^+ pi^-$ spectra before and after the either-side BBC veto, annotated with the extracted survival efficiencies.]) <fig:bbc_compare>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/BBC_veto_eff_mass.pdf", width: 100%), caption: [Coherent either-side BBC veto survival fraction versus $M_(pi pi)$ from ULS $-$ LS counts.]) <fig:bbc_eff_mass>],
  [#figure(image("../../plots/events/BBC_veto_eff_rapidity.pdf", width: 100%), caption: [Coherent either-side BBC veto survival fraction versus pair rapidity $y_(pi pi)$ from ULS $-$ LS counts.]) <fig:bbc_eff_rapidity>],
)

#figure(image("../../plots/efficiency/bbc_phi_pass_vs_pt_coherent.pdf", width: 60%), caption: [Coherent $phi.alt -> K^+ K^-$: ratio of sideband-subtracted yield with a BBC veto to the yield without a veto across coherent $p_T$ bins for both veto modes.]) <fig:bbc_phi_pass_coh>

== BBC Veto in the Incoherent Region <sec:bbc_incoh>

Extending the $rho^0 -> pi^+ pi^-$ veto study above $p_T^(pi pi) = 0.10 thin "GeV"\/c$ (using the full $phi.alt$-like event selection $N_"prim" = 2$, vertex window, $N_"hits" >= 20$, $abs(n sigma_pi) < 3$, $>= 1$ TOF match, and no BBC cut) reveals a dramatic $p_T$ dependence (@tab:bbc_pass, @fig:bbc_vs_pt): the *either-side* veto loss climbs from 17% below $0.10 thin "GeV"\/c$ to 48% near $0.90 thin "GeV"\/c$, whereas the *both-sides* coincidence veto loss remains small (1--5%) across the entire $p_T$ spectrum.

#figure(
  kind: table,
  table(columns: (1.6fr, 1.2fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Control or signal sample], [Either-side veto], [Both-sides veto]),
    table.hline(),
    [Coherent $rho^0$ ($p_T <= 0.10$, Söding fit)], [$0.826 plus.minus 0.004$], [$0.992 plus.minus 0.001$],
    [Coherent $phi.alt$ ($p_T <= 0.10$, sideband yield)], [$0.84 plus.minus 0.06$], [$1.00 plus.minus 0.01$],
    [Incoherent $rho^0$ ($0.30 < p_T < 0.90$, Söding fit)], [$0.653 plus.minus 0.032$], [$0.955 plus.minus 0.018$],
    [Incoherent $rho^0$ ($0.30 < p_T < 0.90$, ULS $-$ LS count)], [$0.614 plus.minus 0.005$], [$0.960 plus.minus 0.002$],
    [Incoherent $phi.alt$ ($0.30 < p_T < 0.90$, sideband yield)], [$0.663 plus.minus 0.028$], [$0.983 plus.minus 0.011$],
    table.hline(),
  ),
  caption: [Signal survival fractions under the either-side and both-sides BBC vetoes across coherent and incoherent $rho^0$ and $phi.alt$ samples.],
) <tab:bbc_pass>

=== Physical Origin of the Forward BBC Signals

Three diagnostic tests pinpoint why BBC activity rises with $p_T$:
- *Independence from beam collision rate (@fig:bbc_vs_rate):* Neither veto survival curve varies with ZDC coincidence rate $R_"ZDC"$. Random overlapping collisions (which would scale linearly with $R_"ZDC"$) are therefore *not* the cause of BBC self-vetoing.
- *Strong same-side correlation with ZDC neutron multiplicity (@fig:bbc_vs_zdc, @fig:bbc_vs_zdc_incoh):* Grouping each ZDC's pulse height into rough single-neutron ($"ADC" < 200$), intermediate ($200$--$700$), and multi-neutron ($> 700$) classes (@fig:bbc_zdc_adc), we find that a BBC side fires four times more often when the *same-side* ZDC sees many neutrons than when it sees one neutron (e.g. rising from 8% to 33% on the West side for incoherent $rho^0$), while showing *zero* dependence on the *opposite-side* ZDC.
- *Statistical independence between East and West BBCs (@fig:bbc_product):* Across all $3 times 3$ combinations of East/West ZDC neutron classes, the fraction of events firing *both* BBCs matches the simple product of the single-side firing rates: overall, $(3.76 plus.minus 0.19)%$ observed versus $3.88%$ predicted for incoherent $rho^0$, and $(0.97 plus.minus 0.04)%$ versus $0.86%$ for coherent $rho^0$. Hadronic Au+Au collisions fire both sides simultaneously and would appear as a correlated excess above the product; no excess exists above $0.1%$.

Together, these observations show that BBC hits in two-track events originate from forward charged nuclear breakup fragments of the photoproduction collision itself—and grow at higher $p_T$ because incoherent scattering off a single nucleon violently excites and dissociates the target nucleus on one side.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/bbc_rho_pass_vs_pt.pdf", width: 100%), caption: [Fraction of $rho^0$ pairs surviving the either-side and both-sides BBC vetoes versus pair $p_T$.]) <fig:bbc_vs_pt>],
  [#figure(image("../../plots/efficiency/bbc_rho_pass_vs_rate.pdf", width: 100%), caption: [$rho^0$ BBC veto survival fractions versus ZDC coincidence rate $R_"ZDC"$, showing flat rate-independent behavior.]) <fig:bbc_vs_rate>],
  [#figure(image("../../plots/efficiency/bbc_fired_vs_zdc_coherent.pdf", width: 100%), caption: [Coherent $rho^0$: East/West BBC firing probability versus ZDC neutron class on the *same* side (filled markers) and *opposite* side (open markers).]) <fig:bbc_vs_zdc>],
  [#figure(image("../../plots/efficiency/bbc_fired_vs_zdc_incoherent.pdf", width: 100%), caption: [Same as @fig:bbc_vs_zdc for incoherent $rho^0$ ($0.30 < p_T^(pi pi) < 0.90 thin "GeV"\/c$).]) <fig:bbc_vs_zdc_incoh>],
  [#figure(image("../../plots/efficiency/bbc_both_vs_product.pdf", width: 100%), caption: [Coincident East-and-West BBC firing rate across the nine East/West ZDC neutron-class pairs compared with the product of independent single-side rates.]) <fig:bbc_product>],
  [#figure(image("../../plots/efficiency/bbc_zdc_adc.pdf", width: 100%), caption: [East and West ZDC ADC distributions in incoherent $rho^0$ events showing the boundaries of the three diagnostic neutron-multiplicity classes.]) <fig:bbc_zdc_adc>],
  [#figure(image("../../plots/efficiency/bbc_phi_pass_vs_pt.pdf", width: 100%), caption: [Incoherent $phi.alt -> K^+ K^-$: per-bin ratio of sideband-subtracted yield with a BBC veto to yield without a veto, compared with the $rho^0$ efficiency bands.]) <fig:bbc_phi_pass>],
)

=== Choice and Calibration of the Both-Sides Veto <sec:bbc_incoh_eff>

Applying the either-side veto to incoherent $phi.alt$ would discard 35% of the signal (@fig:bbc_phi_pass) and require a large $1\/0.653$ correction with a 5% systematic error that cannot be resolved across individual $p_T$ bins (and naively applying the *coherent* efficiency $0.826$ would underestimate the incoherent cross section by 22%, @tab:bbc_yields).
Adopting the *both-sides* veto preserves hadronic rejection while retaining 95.5% of the signal, and all three consistent treatments—either-side veto with $0.653$, both-sides veto with $0.955$, and no BBC veto at all—yield mutually consistent corrected incoherent $phi.alt$ totals ($331$, $335$, and $326$ pairs; @tab:bbc_yields, @sec:syst_bbc).

#figure(
  kind: table,
  table(columns: (2.2fr, 1.3fr), align: (left, center), stroke: none,
    table.hline(),
    table.header([BBC treatment on incoherent $phi.alt$], [Efficiency-corrected yield]),
    table.hline(),
    [Either-side veto, $epsilon_"BBC" = 0.653$ (incoherent $rho^0$)], [$331 plus.minus 25 plus.minus 16$],
    [Both-sides veto, $epsilon_"BBC" = 0.955$ (nominal)], [$335 plus.minus 21 plus.minus 6$],
    [No BBC veto ($epsilon_"BBC" = 1$)], [$326 plus.minus 20$],
    table.hline(stroke: 0.5pt),
    [Either-side veto miscorrected with coherent $epsilon_"BBC" = 0.826$], [261 ($-22%$ bias)],
    table.hline(),
  ),
  caption: [Total incoherent $phi.alt$ yield divided by $epsilon_"BBC"$ under three consistent BBC treatments (uncertainties are statistical and $epsilon_"BBC"$, respectively), contrasted with applying the coherent $epsilon_"BBC"$ value.],
) <tab:bbc_yields>

Measuring the both-sides veto efficiency on incoherent $rho^0$ pairs inside $0.30 < p_T^(pi pi) < 0.90 thin "GeV"\/c$ and $abs(y_(pi pi)) < 0.5$ via disjoint modified Söding fits to passing and rejected events (@fig:bbc_incoh_pass to @fig:bbc_incoh_compare) gives
$ epsilon_"BBC"^"incoh" = 0.955 plus.minus 0.018 $
($1.9%$ relative systematic uncertainty).
The isolated $rho^0$ Breit-Wigner integral ($0.946 plus.minus 0.021$), direct ULS $-$ LS count ($0.960 plus.minus 0.002$), and direct in-situ incoherent $phi.alt$ yield ratio ($0.983 plus.minus 0.011$) all confirm this value.
The $plus.minus 0.018$ fit uncertainty is wider than in the coherent region because only $564 plus.minus 230$ signal $rho^0$ pairs fail the both-sides veto and because incoherent $pi^+ pi^-$ spectra sit atop a larger partially reconstructed multi-pion continuum $f_p$, discussed next.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_post.pdf", width: 100%), caption: [Modified Söding fit to incoherent ULS $-$ LS $pi^+ pi^-$ pairs ($0.30 < p_T^(pi pi) < 0.90 thin "GeV"\/c$, $abs(y_(pi pi)) < 0.5$) *passing* the both-sides BBC veto.]) <fig:bbc_incoh_pass>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_rejected.pdf", width: 100%), caption: [Same as @fig:bbc_incoh_pass for events *rejected* by the both-sides BBC veto.]) <fig:bbc_incoh_rej>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_pre.pdf", width: 100%), caption: [Same as @fig:bbc_incoh_pass for *all* events without a BBC veto.]) <fig:bbc_incoh_all>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_compare.pdf", width: 100%), caption: [Comparison of incoherent ULS $-$ LS $pi^+ pi^-$ spectra with and without the both-sides BBC veto.]) <fig:bbc_incoh_compare>],
)

=== Nature of the Continuum Background under Incoherent $rho^0$

In the incoherent $p_T$ range, the linear remnant component $f_p$ accounts for 35--39% of the ULS $-$ LS di-pion spectrum (versus only 5% in the coherent peak; @fig:bbc_rho_mass_coh, @fig:bbc_rho_mass_incoh).
Four checks establish that this continuum consists of *partially reconstructed multi-pion photoproduction* (where two pions are reconstructed in the TPC and remaining tracks escape acceptance):
- *Large LS fraction at high $p_T$:* The LS/ULS ratio in the $rho^0$ mass window jumps from $0.3%$ below $0.05 thin "GeV"\/c$ to $22$--$26%$ above $0.40 thin "GeV"\/c$ (@fig:bbc_rho_ls). In a four-pion state ($pi^+ pi^+ pi^- pi^-$) where only two random tracks are reconstructed, ULS and LS pairs occur in a $2:1$ combinatoric ratio, so ULS $-$ LS leaves an unsubtracted continuum equal to the LS count ($approx 28%$ of ULS $-$ LS, matching the 35--39% fitted $f_p$).
- *Not PID misidentification or out-of-time pileup:* Tightening pion cuts ($abs(n sigma_pi) < 1.5$, $chi^2_(e e) > 9$, or $chi^2_(K K) > 9$) leaves the LS/ULS ratio unchanged at $21.5$--$21.8%$, and requiring *both* pions to match the TOF lowers LS/ULS only slightly to $17.3%$ (and the low-mass-to-peak ULS $-$ LS ratio only from $0.51$ to $0.42$).
- *One-sided photon-induced topology:* Among LS di-pion events, both BBCs fire together in $(7.9 plus.minus 0.3)%$ of events—at or below the $9.0%$ product of single-side rates—confirming inelastic photon--nucleon interactions rather than hadronic Au+Au collisions, and explaining why raw ULS $-$ LS counts slightly underestimate $epsilon_"BBC"$ under an either-side veto (@tab:bbc_pass).
- *No impact on $phi.alt -> K^+ K^-$:* Because the $phi.alt$ resonance is 35 times narrower than the $rho^0$ ($4.25$ vs. $150 thin "MeV"\/c^2$) and requires two identified kaons, LS pairs represent just $2.2%$ of the incoherent $phi.alt$ window and any smooth multi-body background is removed directly by $M_(K K)$ sideband subtraction.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/bbc_rho_mass_coherent.pdf", width: 100%), caption: [Coherent $pi^+ pi^-$ mass spectra without a BBC veto: ULS, LS, and ULS $-$ LS.]) <fig:bbc_rho_mass_coh>],
  [#figure(image("../../plots/efficiency/bbc_rho_mass_incoherent.pdf", width: 100%), caption: [Incoherent $pi^+ pi^-$ mass spectra without a BBC veto, showing the larger LS fraction and low-mass ULS $-$ LS plateau.]) <fig:bbc_rho_mass_incoh>],
)
#figure(image("../../plots/efficiency/bbc_rho_ls_fraction_vs_pt.pdf", width: 60%), caption: [Ratio of LS to ULS pairs in the $rho^0$ mass window and ratio of low-mass ($0.50$--$0.60 thin "GeV"\/c^2$) to peak ($0.70$--$0.85 thin "GeV"\/c^2$) ULS $-$ LS counts versus pair $p_T$, without a BBC veto.]) <fig:bbc_rho_ls>

== BBC Veto Efficiency in the Intermediate Region <sec:bbc_intermediate>

For the intermediate region ($0.10 < p_T <= 0.30 thin "GeV"\/c$, $abs(y) < 0.5$), we calibrate the both-sides BBC veto using the exact same disjoint modified Söding fit procedure on $pi^+ pi^-$ pairs ($abs(n sigma_pi) < 3$, $>= 1$ TOF match, no `#raw("TofMult")` cut; @fig:bbc_intermediate).
Excluding the fitted linear remnant $f_p$, the passing and rejected signal yields are $Y_"pass" = 11,718 plus.minus 811$ and $Y_"rejected" = 302 plus.minus 332$, giving
$ epsilon_"BBC"^"int" = Y_"pass" / (Y_"pass" + Y_"rejected") = 0.975 plus.minus 0.027 $
($2.76%$ relative systematic uncertainty, applied uniformly to both intermediate $p_T$ bins).

Because the rejected spectrum contains so few pairs ($Y_"rejected"$ is within $1 sigma$ of zero) and sits in the diffractive transition zone, $Gamma_rho$ hits its $220 thin "MeV"\/c^2$ upper parameter limit in both fits (and $Gamma_omega$ hits its lower bound in the rejected fit); however, the integrated signal fraction is insensitive to this line-shape degeneracy, as confirmed by the isolated $rho^0$ Breit-Wigner integral ($0.980 plus.minus 0.033$), the raw ULS $-$ LS count ($0.975 plus.minus 0.002$), and separate fits in $(0.10, 0.20]$ ($0.953 plus.minus 0.097$) and $(0.20, 0.30] thin "GeV"\/c$ ($0.982 plus.minus 0.016$).
Switching to the either-side veto in this interval lowers $epsilon_"BBC"$ to $0.786 plus.minus 0.034$ and discards 5 of the 25 $phi.alt$ mass-window pairs while yielding a consistent corrected cross section within uncertainties (@tab:var_mid).

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr), stroke: none, inset: 1pt,
    image("../../plots/intermediate/bbc_pass.pdf", width: 100%),
    image("../../plots/intermediate/bbc_fail.pdf", width: 100%),
  ),
  caption: [Intermediate-region ($0.10 < p_T^(pi pi) <= 0.30 thin "GeV"\/c$) ULS $-$ LS $pi^+ pi^-$ spectra and modified Söding fits for events passing (left) and failing (right) the both-sides BBC veto.],
) <fig:bbc_intermediate>

== Kaon Particle-Identification Efficiency <sec:pid_eff>

We do not use simulated TPC $dif E slash dif x$ from MC embedding to evaluate PID efficiency.
In Run-19 data, low-momentum kaon $n sigma_K$ exhibits shifts of up to $+1.6 sigma$ (@sec:nsigk_tof), and any simulated PID efficiency would depend critically on reproducing both that mean offset and the non-Gaussian tails of ionized energy loss near threshold.
Instead, we apply *no* $dif E slash dif x$ cut to embedded MC tracks (@sec:mc_eff) and determine the PID survival probability entirely from real Run-19 data: directly from the $chi^2_(K K)$ gap in the coherent $phi.alt$ sample (@sec:pid_coh), and via a two-dimensional TOF-kaon donor map in the intermediate and incoherent samples (@sec:pid_incoh).

=== Coherent Region: Direct In-Situ Gap Count <sec:pid_coh>

Below $p approx 0.30 thin "GeV"\/c$, the kaon $dif E slash dif x$ band is widely separated from pions and electrons, so any genuine coherent $phi.alt -> K^+ K^-$ pair failing our loose cut $chi^2_(K K) <= 15$ would have to appear immediately above the boundary at $chi^2_(K K) approx 15$--$30$.
Removing the $chi^2_(K K)$ cut from the coherent selection (@fig:pid_coh_gap), we inspect the wide gap $15 < chi^2_(K K) <= 60$ (up to $chi^2_(K K) approx 60$, the tuple preselection uncorrected-$chi^2_(K K) < 100$ remains 100% complete):
- Out of 60 mass-window candidates, *54* pass $chi^2_(K K) <= 15$, *0* fall anywhere inside $15 < chi^2_(K K) <= 60$, and *6* lie above $60$.
- Scaling those 6 high-$chi^2_(K K)$ background pairs by the upper-sideband ratio of gap-to-high-$chi^2_(K K)$ counts ($38\/233$) predicts $1.0$ background pair inside $15 < chi^2_(K K) <= 60$—and zero are seen.

From 54 passing pairs and 0 observed gap pairs, we adopt
$ epsilon_"PID"^"coh" = 1.00_(-0.02), $
where $0.979$ is the one-sided 68% confidence-level binomial lower bound, corresponding to an asymmetric $+2.0% / -0.0%$ systematic uncertainty on the coherent cross section (@sec:syst_pid).
Two independent checks confirm that any true inefficiency lies well inside this $2%$ bound:
- *Parametric $chi^2$ fit (@fig:pid_coh_fit):* Fitting the window $chi^2_(K K)$ spectrum to a scaled two-degree-of-freedom $chi^2$ distribution plus rising background gives scale $1.09 plus.minus 0.16$ and $epsilon_"PID" = 0.999 plus.minus 0.001$.
- *TOF kaon donor transfer (@fig:pid_coh_pool_pt, @fig:pid_coh_pool_y):* Applying the TOF donor method below to embedded coherent kaons predicts $epsilon_"PID" = 0.990$ across $p_T$ ($0.983$--$0.993$ across $y$).
We retain the direct in-situ gap count as nominal because it requires neither Gaussian-tail assumptions nor extrapolation of TOF kaons below $0.17 thin "GeV"\/c$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/pid_coherent_chi2.pdf", width: 100%), caption: [Recentered $chi^2_(K K)$ distribution of coherent candidates without a PID cut inside the mass window (points) and in the upper mass sideband (curve), highlighting the empty gap $15 < chi^2_(K K) <= 60$ (shaded).]) <fig:pid_coh_gap>],
  [#figure(image("../../plots/efficiency/pid_coherent_chi2_fit.pdf", width: 100%), caption: [Cross-check fit of coherent mass-window $chi^2_(K K)$ with a scaled two-degree-of-freedom $chi^2$ signal plus background.]) <fig:pid_coh_fit>],
  [#figure(image("../../plots/efficiency/pid_coherent_pool_pt.pdf", width: 100%), caption: [Cross-check efficiency of $chi^2_(K K) <= 15$ on embedded coherent pairs assigned TOF-donor responses versus pair $p_T$.]) <fig:pid_coh_pool_pt>],
  [#figure(image("../../plots/efficiency/pid_coherent_pool_y.pdf", width: 100%), caption: [Same as @fig:pid_coh_pool_pt versus pair rapidity $y$.]) <fig:pid_coh_pool_y>],
)

=== Intermediate and Incoherent Regions: 2-D TOF-Kaon Donor Efficiency Map <sec:pid_incoh>

For $p_T > 0.10 thin "GeV"\/c$, the tighter selection $chi^2_(K K) <= 10$ and $chi^2_(pi pi) >= 15$ has a slight momentum-dependent inefficiency (~1%) that we calibrate with a 2-D lookup map built from TOF-identified kaons in 60--80% peripheral Run-19 `zdcmb` events:
- *Equivalence of 60--80% and 70--80% centrality:* Expanding from 70--80% (@sec:nsigk_tof) to 60--80% triples the donor statistics to $17.4$ million tracks while keeping the $n sigma_K$ mean within $0.003$ above $0.20 thin "GeV"\/c$ and preserving identical widths and non-Gaussian tails (@fig:pid_tof_mean, @fig:pid_tof_width, @fig:pid_tof_shape).
- *Donor selection and purity cleaning:* Donors require $0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$, $N_"hits" >= 20$, and $p < 1.00 thin "GeV"\/c$ with *no* baseline $dif E slash dif x$ cut, binned in $10 thin "MeV"\/c$ momentum slices ($K^+$ and $K^-$ combined), storing each track's correlated pair $(n sigma_K^"corr", n sigma_pi)$. Accidental TOF mismatches (mostly pions, $approx 1,100$ tracks per $10 thin "MeV"\/c$ slice; @fig:pid_donors) are removed at low momentum where true kaons lie $> 8 sigma$ away—rejecting $abs(n sigma_pi) < 3$ for $p < 0.50 thin "GeV"\/c$ and $n sigma_K^"corr" < -6$ for $p < 0.35 thin "GeV"\/c$ (@fig:pid_donor_pi, @fig:pid_donor_k), which trims $0.2%$ of candidates. Above $0.50 thin "GeV"\/c$, no cleaning cut is applied so true kaon tails remain untouched; there $approx 1,100$ mismatches represent only $0.4$--$0.7%$ of the $165,000$--$304,000$ donors per bin, and because only $14%$ of selected embedded kaons exceed $0.50 thin "GeV"\/c$, residual mismatches bias the pair efficiency by at most $approx 0.1%$.
- *2-D pair probability map $P(p_1, p_2)$:* For every pair of $10 thin "MeV"\/c$ momentum bins $(p_1, p_2)$ with $>= 30$ donors per bin ($0.17 <= p < 1.00 thin "GeV"\/c$), we draw $10,000$ random two-track donor combinations and compute
  $ P(p_1, p_2) = ("draws satisfying " chi^2_(K K) <= 10 " and " chi^2_(pi pi) >= 15) / ("total draws") $ <eq:pid_map>
  (@fig:pid_map). Daughter momenta below $0.17 thin "GeV"\/c$ ($4.7%$ of selected embedded pairs) clamp to the $0.17$--$0.18 thin "GeV"\/c$ bin, and momenta above $1.00 thin "GeV"\/c$ ($0%$) clamp to $0.99$--$1.00 thin "GeV"\/c$. Below $0.64 thin "GeV"\/c$ (containing $99%$ of incoherent daughters), $P(p_1, p_2)$ lies between $0.977$ and $0.997$—e.g. $P(0.35, 0.35) = 0.992 plus.minus 0.001$.
- *Application to MC embedding:* Every selected reconstructed MC pair in the intermediate and incoherent pipelines is weighted by
  $ w_"PID" = P(p_(K^+), p_(K^-)) $ <eq:pid_weight>
  at its reconstructed daughter momenta, entering the MC efficiency numerator (@sec:mc_eff), unfolding response matrices, and $p_T$-slope fits (@sec:mc_shapes). The resulting effective PID efficiency (ratio of MC efficiency with and without $w_"PID"$) is *0.987* and *0.989* in the two intermediate $p_T$ bins, and *0.991* overall in the incoherent sample ($0.991$ to $0.989$ across $p_T$; @fig:pid_eff_pt, @fig:pid_eff_y). Whenever a systematic variation modifies $chi^2_(K K)$, $chi^2_(pi pi)$, or $N_"hits"$, the entire donor pool and $P(p_1, p_2)$ map are rebuilt automatically.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/pid_tof_samples_mean.pdf", width: 100%), caption: [Mean $n sigma_K$ of TOF-identified kaons versus momentum comparing 70--80% and 60--80% peripheral centrality classes.]) <fig:pid_tof_mean>],
  [#figure(image("../../plots/efficiency/pid_tof_samples_width.pdf", width: 100%), caption: [Fitted Gaussian width of $n sigma_K$ versus momentum for 70--80% and 60--80% centrality.]) <fig:pid_tof_width>],
  [#figure(image("../../plots/efficiency/pid_tof_samples_shape.pdf", width: 100%), caption: [Unit-normalized $n sigma_K$ line shapes in $0.30 < p < 0.40 thin "GeV"\/c$ for 70--80% and 60--80% centrality.]) <fig:pid_tof_shape>],
  [#figure(image("../../plots/efficiency/pid_donor_nsigma_pion.pdf", width: 100%), caption: [Donor candidate $n sigma_pi$ versus momentum showing the low-momentum pion-mismatch box removed below $0.50 thin "GeV"\/c$.]) <fig:pid_donor_pi>],
  [#figure(image("../../plots/efficiency/pid_donor_nsigma_kaon.pdf", width: 100%), caption: [Donor candidate $n sigma_K^"corr"$ versus momentum showing the outlier region removed below $0.35 thin "GeV"\/c$.]) <fig:pid_donor_k>],
  [#figure(image("../../plots/efficiency/pid_incoherent_donors.pdf", width: 100%), caption: [Retained TOF kaon donors and rejected non-kaon mismatches per $10 thin "MeV"\/c$ momentum bin.]) <fig:pid_donors>],
  [#figure(image("../../plots/efficiency/pid_incoherent_map_zoom.pdf", width: 100%), caption: [Two-dimensional pair PID survival probability $P(p_1, p_2)$ for $chi^2_(K K) <= 10$ and $chi^2_(pi pi) >= 15$ (color scale $0.95$--$1.00$).]) <fig:pid_map>],
  [#figure(image("../../plots/efficiency/pid_incoherent_eff_pt.pdf", width: 100%), caption: [Effective incoherent pair PID efficiency across pair $p_T$ bins (dashed line: sample average $0.991$).]) <fig:pid_eff_pt>],
  [#figure(image("../../plots/efficiency/pid_incoherent_eff_y.pdf", width: 100%), caption: [Same as @fig:pid_eff_pt across incoherent pair rapidity $y$ bins.]) <fig:pid_eff_y>],
)

== Exclusivity Multiplicity Scale Factor ($f_(N_"prim")$) <sec:nprim>

Because MC $phi.alt$ decays are embedded into real Run-19 zero-bias TPC events, random overlapping tracks on secondary vertices inside the zero-bias frame already cause embedded events to fail the exclusivity cut $N_"prim" = 2$ (@sec:mc_eff).
To correct for any small difference in extra-track occupancy between `zdcmb`-triggered UPC data and zero-bias embedding frames, we measure the fractional loss $ell$ of genuine two-track vertices to $N_"prim" > 2$ in both data and embedding and define the data-to-MC survival ratio
$ f_(N_"prim") = (1 - ell_"data") / (1 - ell_"emb"). $ <eq:fnprim>

- *Measurement in data ($ell_"data"$):* Using in-time coherent $rho^0 -> pi^+ pi^-$ pairs reconstructed on a two-track vertex (passing the vertex window, $N_"hits" >= 20$, $abs(n sigma_pi) < 3$, $0.60 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, $p_T^(pi pi) <= 0.10 thin "GeV"\/c$, $>= 1$ TOF match, and the either-side BBC veto built into the control tuple), the ULS $-$ LS fraction of events failing $N_"prim" = 2$ is
  $ ell_"data" = 0.1408 plus.minus 0.0012 quad (1 - ell_"data" = 0.8592). $
- *Measurement in MC embedding ($ell_"emb"$):* In each region we select opposite-sign kaons reconstructed on a common two-track vertex within the analysis vertex, track-quality, rapidity and pair-$p_T$ cuts. The BBC veto acts on the zero-bias event. We apply the event weight $w_i = w_"run,ZDC"(r_i, R_("ZDC",i)) w_(V_z)(V_(z,i)^"gen")$ to both passing and failing pairs. Zero-bias events without a matched good run have zero weight. This comparison uses no PID or generated momentum weight.
  $ ell_"emb" = (sum_("fail") w_i) / (sum_("pass") w_i + sum_("fail") w_i). $
  With the maps held fixed, the variance of each weighted sum is $sum_i w_i^2$. The losses are $0.1252$ (coherent), $0.1280$ (intermediate), and $0.1337$ (incoherent). Most of the difference between the two outer samples occurs in events with five or more extra tracks ($7.02%$ and $7.84%$, @fig:nprim_compare).
- *Resulting scale factors:* Substituting into @eq:fnprim gives
  $ f_(N_"prim")^"coh" = 0.9822, wide f_(N_"prim")^"int" = 0.9854, wide f_(N_"prim")^"incoh" = 0.9919. $
  These factors enter the denominator of @eq:xsec and raise the cross sections by $1.8%$, $1.5%$, and $0.8%$, respectively.

Diagnostic distributions confirm *why* coherent $rho^0$ provides the proper random-pileup reference for all three regions, whereas incoherent $rho^0$ does not:
- *Coherent $rho^0$ extra tracks are purely out-of-time pileup:* In data and embedding alike, $approx 86$--$87%$ of events have 0 extra primary tracks, $approx 6%$ have 1--4, and $approx 7$--$8%$ have $>= 5$ (@fig:nprim_extra, @fig:nprim_compare). The extra vertices sit widely separated from the signal vertex across the entire TPC ($"RMS"(Delta z) = 112 thin "cm"$, versus $28 thin "cm"$ expected for same-crossing collisions; @fig:nprim_dz), and the mean number of extra in-time TOF hits stays flat at $0.3$--$0.5$ regardless of how many extra TPC primary tracks appear (@fig:nprim_tof, @fig:nprim_tof_profile).
- *Incoherent $rho^0$ extra loss comes from non-exclusive in-time production:* In incoherent $rho^0$ ($0.30 < p_T^(pi pi) < 0.90 thin "GeV"\/c$), the fraction failing $N_"prim" = 2$ is $0.205$ ($6.5$ percentage points higher than coherent $rho^0$; @fig:nprim_extra_incoh, @fig:nprim_dz_incoh). However, in those incoherent events, extra in-time TOF hits rise linearly with extra primary tracks from $0.5$ up to $approx 7$ (@fig:nprim_tof_incoh, @fig:nprim_tof_profile), proving that the additional $6.5%$ comes from inelastic collisions producing extra charged particles *in the same bunch crossing* alongside the $rho^0$. By our exclusive TPC definition (@sec:event_selection), multi-track in-time final states are *not* signal and must not be corrected back in.

Because the skimmed coherent $rho^0$ tuple carries the either-side BBC veto, all three regions share $1 - ell_"data" = 0.8592$ while $ell_"emb"$ uses each region's own BBC veto (@sec:open_points).
The accuracy of the entire $N_"prim" = 2$ correction (embedding loss times $f_(N_"prim")$) on actual $phi.alt$ events is tested end-to-end by dropping the $N_"prim" = 2$ requirement altogether in data and MC, from which a $4.38%$ common normalization uncertainty is assigned across all three regions (@sec:syst_nprim).

#figure(image("../../plots/efficiency/nprim_extra_primaries.pdf", width: 60%), caption: [Number of additional primary tracks ($N_"prim" - 2$) in in-time coherent $rho^0$ events with a two-track signal vertex.]) <fig:nprim_extra>
#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/nprim_data_vs_embedding.pdf", width: 100%), caption: [Fraction of two-track signal vertices accompanied by 0, 1--4, or $>= 5$ extra primary tracks in coherent $rho^0$ data and in the weighted coherent and incoherent $phi.alt$ embedding samples.]) <fig:nprim_compare>],
  [#figure(image("../../plots/efficiency/nprim_vertex_dz.pdf", width: 100%), caption: [Longitudinal separation $Delta z$ between the highest-ranked extra vertex and the coherent $rho^0$ vertex in events failing $N_"prim" = 2$, compared with the narrow distribution expected for same-crossing pileup.]) <fig:nprim_dz>],
  [#figure(image("../../plots/efficiency/nprim_extra_tof.pdf", width: 100%), caption: [Additional in-time TOF hits beyond the two pions for coherent $rho^0$ events passing versus failing $N_"prim" = 2$.]) <fig:nprim_tof>],
  [#figure(image("../../plots/efficiency/nprim_extra_primaries_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_extra for incoherent $rho^0$ events.]) <fig:nprim_extra_incoh>],
  [#figure(image("../../plots/efficiency/nprim_vertex_dz_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_dz for incoherent $rho^0$ events.]) <fig:nprim_dz_incoh>],
  [#figure(image("../../plots/efficiency/nprim_extra_tof_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_tof for incoherent $rho^0$ events.]) <fig:nprim_tof_incoh>],
  [#figure(image("../../plots/efficiency/nprim_tof_profile.pdf", width: 100%), caption: [Mean additional in-time TOF hits versus additional TPC primary tracks for coherent and incoherent $rho^0$, compared with the slope expected if every extra track were in time.]) <fig:nprim_tof_profile>],
)
