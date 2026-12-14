= Corrections Measured with Data <sec:efficiencies>

Four corrections are measured with data and are not taken from the embedding: the fraction of the luminous region inside the vertex window (@sec:vz_eff), the efficiency of the BBC veto (@sec:bbc_coh, @sec:bbc_incoh, @sec:bbc_intermediate), the efficiency of the kaon identification (@sec:pid_eff), and the data-to-embedding factor of the two-primary-track requirement (@sec:nprim).
All four use $rho^0 -> pi^+ pi^-$ or kaons from the same data; they are factors of @eq:xsec, except the identification efficiencies in the intermediate and incoherent samples, which enter as weights in the embedding (@sec:pid_incoh).

== Vertex Selection Efficiency <sec:vz_eff>
The vertex selection efficiency is the fraction of well-reconstructed in-time vertices from the luminous region that lie inside the window $|V_z + 5 "cm"| <= 45 "cm"$. It is measured with two samples: all UPC-like events (@sec:vz_upclike), whose $V_z$ distribution has a broad background plateau, and a clean sample of coherent di-pion events (@sec:vz_pion). The di-pion sample measures the full in-time luminous region and gives the nominal value $epsilon_(V_z) = 0.960$ (@sec:vz_nominal).

Both samples start from the event selection of @sec:event_selection without the vertex requirements, referred to below as UPC-like events:
- zdcmb trigger, bad runs removed.
- Either-side BBC veto, $#raw("bbcEast") = 0  "and"  #raw("bbcWest") = 0$.
- Exactly two primary tracks matched to the same vertex.

=== Using All UPC-like Events <sec:vz_upclike>
For all UPC-like events, there is no kinematic or particle-identification restriction on the reconstructed vertices, so vertices that do not come from the collision are not rejected. @fig:Vr_all and @fig:Vx_Vy_all show, besides the beam spot, a broad ring of vertices around $V_r approx 3.8 "cm"$. Like-sign and unlike-sign pairs contribute to it about equally, so the ring is not made of decays, and its vertices are spread almost uniformly along the beam: with $3 < V_r < 5 "cm"$ there are 86, 79, 76, and 70 thousand vertices in successive $25 "cm"$ intervals of $abs(V_z)$ up to $100 "cm"$, while the vertices at the beam spot fall by a factor of 15 over the same range. The ring lies at the beryllium beam pipe, whose wall is at $3.9$ to $4.0 "cm"$ in the Run-19 geometry of STAR: its vertices are interactions in the pipe material, which give like-sign and unlike-sign pairs alike and are spread along the pipe. It is removed for the luminous-region study below by $V_r < 3 "cm"$. The $phi.alt$ candidates are selected with $V_r <= 5 "cm"$, which includes the ring, but their $V_r$ distribution after the background subtraction agrees with the embedding and shows no excess at the ring (@fig:mc_vr_coh, @fig:mc_vr_incoh).

A second, sharp structure appears at $V_r = 10 "cm"$ and extends up to $V_r = 10 sqrt(2) approx 14.1 "cm"$. In @fig:Vx_Vy_all these vertices lie on the edges of the square $|V_x| = 10 "cm"$ or $|V_y| = 10 "cm"$, which is consistent with vertices pushed to the boundary of the transverse region allowed in the vertex reconstruction rather than interactions at a physical radius. These vertices carry no information on the luminous region and are not considered further.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_vr.pdf", width: 100%), caption: [$V_r$ distribution for all UPC-like events.]) <fig:Vr_all>],
  [#figure(image("../../plots/events/vz_vxvy.pdf", width: 100%), caption: [$V_x$ versus $V_y$ distribution for all UPC-like events.]) <fig:Vx_Vy_all>],
)

To suppress secondary interactions for the efficiency study only, the following additional vertex selection criteria are implemented:
- $V_r < 3 "cm"$.
- Unlike-sign pairs only.

@fig:Vx_Vy_vr3_uls shows that the additional vertex quality cuts remove this background. @fig:Vz_all and @fig:Vz_vr3 show the $V_z$ distribution before and after the vertex quality cuts.

#figure(image("../../plots/events/vz_vxvy_vr3_uls.pdf", width: 50%), caption: [$V_x$ versus $V_y$ distribution for unlike-sign pairs in UPC-like events with $V_r < 3 "cm"$.]) <fig:Vx_Vy_vr3_uls>
#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_vz.pdf", width: 100%), caption: [$V_z$ distribution for all UPC-like events.]) <fig:Vz_all>],
  [#figure(image("../../plots/events/vz_vz_vr3.pdf", width: 100%), caption: [$V_z$ distribution for UPC-like events with $V_r < 3 "cm"$.]) <fig:Vz_vr3>],
)

The $V_z$ distribution after the vertex quality cuts is fitted with the sum of two Gaussians,
$ f(V_z) = A_1 exp(-(V_z - mu_1)^2 / (2 sigma_1^2)) + A_2 exp(-(V_z - mu_2)^2 / (2 sigma_2^2)), $ <eq:vz_double_gaus>
in 5 cm bins over $|V_z| < 190 "cm"$, which stays inside the $plus.minus 200 "cm"$ edge of the vertex reconstruction. The narrow Gaussian ($sigma_1$) describes the luminous region, while the wide Gaussian ($sigma_2$) absorbs the broad plateau seen in @fig:Vz_vr3. The fraction of a Gaussian inside the fiducial region is
$ F(mu, sigma) = 1/2 [ "erf"((40 - mu) / (sqrt(2) sigma)) - "erf"((-50 - mu) / (sqrt(2) sigma)) ], $ <eq:gaus_fraction>
from which three estimates of the fraction inside $|V_z + 5 "cm"| <= 45 "cm"$ are formed:
- $f_"narrow" = F(mu_1, sigma_1)$, from the narrow Gaussian only;
- $f_"both" = (1 - w_2) F(mu_1, sigma_1) + w_2 F(mu_2, sigma_2)$, from both Gaussians, where $w_2 = A_2 sigma_2 \/ (A_1 sigma_1 + A_2 sigma_2)$ is the area fraction of the wide Gaussian;
- $f_"count"$, the fraction of entries with $|V_z + 5 "cm"| <= 45 "cm"$, counted directly from the histogram.

The fits to the unlike-sign pairs (@fig:Vz_fit_vr3_uls) and, as a cross-check, to the unlike-sign minus like-sign (ULS $-$ LS) distribution (@fig:Vz_fit_vr3_sub) are summarized in @tab:vz_fit. In the fit figures, dashed vertical lines mark $V_z = -50$ and $40 "cm"$.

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
  caption: [Double-Gaussian fit results for UPC-like events with $V_r < 3 "cm"$. All fractions refer to $|V_z + 5 "cm"| <= 45 "cm"$.],
) <tab:vz_fit>

The narrow Gaussian is stable between the two samples ($sigma_1 approx 19$–$20 "cm"$, $mu_1 approx -5.4 "cm"$), with $f_"narrow" = 0.976$–$0.982$. The wide Gaussian, in contrast, changes substantially when the like-sign pairs are subtracted ($sigma_2$ from 124 to 64 cm, $w_2$ from 0.37 to 0.24), showing that it is driven by the residual background plateau rather than by the luminous region. The lower values of $f_"both"$ and $f_"count"$ therefore reflect background that extends beyond the window and are not used as the efficiency. This sample constrains only the narrow Gaussian; the in-time luminous region also has a wider component, which is measured with the di-pion sample. Both fits have large $chi^2\/"ndf"$ (964/70 and 340/70), as two Gaussians do not fully describe the peak-plus-plateau shape.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_fit_vr3_uls.pdf", width: 100%), caption: [Double-Gaussian fit to the $V_z$ distribution of ULS pairs in UPC-like events with $V_r < 3 "cm"$.]) <fig:Vz_fit_vr3_uls>],
  [#figure(image("../../plots/events/vz_fit_vr3_sub.pdf", width: 100%), caption: [Double-Gaussian fit to the ULS $-$ LS $V_z$ distribution in UPC-like events with $V_r < 3 "cm"$.]) <fig:Vz_fit_vr3_sub>],
)

=== Using Di-pion Events <sec:vz_pion>
To avoid the background plateau of the UPC-like events, the luminous region is also measured with a clean sample of coherently photoproduced $pi^+ pi^-$ pairs. In addition to the UPC-like event definition, the following selection is applied:
- TOF multiplicity of the trigger data $#raw("TofMult") <= 6$, and at least one track matched to the TOF.
- Both tracks satisfy $|n sigma_pi| < 3$.
- Pair transverse momentum $p_T^(pi pi) < 0.1 "GeV"\/c$ (coherent region).
- $0.60 < M_(pi pi) < 0.95 "GeV"\/c^2$ around the $rho^0$ pole, for the vertex distributions only.
The vertex coordinates are those of the vertex the two pions are matched to.

==== Di-pion Mass Spectrum
The mass spectrum in this section is not corrected for acceptance or efficiency and is not used to extract a cross section. It only serves to check that the selected di-pion sample is not background dominated and that its shape agrees with the published coherent $rho^0$ result.

@fig:pion_mass compares the unlike-sign and like-sign invariant-mass spectra of the selected pairs. The like-sign pairs are about two orders of magnitude below the unlike-sign pairs over the whole mass range. The unlike-sign minus like-sign spectrum is fitted over $0.6 < M_(pi pi) < 1.2 "GeV"\/c^2$ with the modified Söding parametrization used by STAR for coherent $rho^0$ photoproduction (Phys. Rev. C 96 (2017) 054904),
$ (d N)/(d M_(pi pi)) prop lr(|A_rho (sqrt(M_(pi pi) M_rho Gamma_rho)) / (M_(pi pi)^2 - M_rho^2 + i M_rho Gamma_rho) + B_(pi pi) + C_omega e^(i phi_omega) (sqrt(M_(pi pi) M_omega Gamma_(omega -> pi pi))) / (M_(pi pi)^2 - M_omega^2 + i M_omega Gamma_omega)|)^2 + f_p, $ <eq:soding>
with mass-dependent widths as in that reference and a linear remnant background $f_p$. The spectrum uses 2.5 MeV$\/c^2$ bins in $0.72 < M_(pi pi) < 0.84 "GeV"\/c^2$, where the $rho^0$–$omega$ interference is located, and 10 MeV$\/c^2$ bins elsewhere. The fit and its components are shown in @fig:pion_mass_fit and the parameters are compared with the published values in @tab:pion_mass_fit.

#figure(image("../../plots/events/vz_pion_mass.pdf", width: 75%), caption: [Invariant-mass spectra of unlike-sign and like-sign pion pairs passing the di-pion selection, without vertex or mass-window requirements.]) <fig:pion_mass>
#figure(image("../../plots/events/vz_pion_mass_fit.pdf", width: 85%), caption: [Modified Söding fit to the ULS $-$ LS $pi^+ pi^-$ spectrum and its components.]) <fig:pion_mass_fit>

#figure(
  table(
    columns: 3,
    align: (left, right, right),
    stroke: none,
    table.hline(),
    table.header([Parameter], [This analysis], [STAR, PRC 96, 054904]),
    table.hline(),
    [$M_rho$ [GeV$\/c^2$]],      [0.7759], [$0.7762 plus.minus 0.0006$],
    [$Gamma_rho$ [GeV$\/c^2$]],  [0.151],  [$0.156 plus.minus 0.001$],
    [$B_(pi pi) \/ A_rho$ [$("GeV"\/c^2)^(-1\/2)$]], [$-0.742$], [$-0.787$],
    [$C_omega \/ A_rho$],        [0.295],  [0.358],
    [$M_omega$ [GeV$\/c^2$]],    [0.7829], [$0.7824 plus.minus 0.0008$],
    [$Gamma_omega$ [MeV$\/c^2$]], [15.8],  [$17 plus.minus 2$],
    [$phi_omega$ [rad]],         [1.33],   [$1.46 plus.minus 0.11$],
    [$chi^2\/"ndf"$],            [85.5/86], [–],
    table.hline(),
  ),
  caption: [Modified Söding fit to the coherent unlike-sign minus like-sign $pi^+ pi^-$ spectrum, compared with the published fit. The published ratios are computed from the quoted amplitudes.],
) <tab:pion_mass_fit>

The $rho^0$ mass and width and the $omega$ parameters are close to the published values. As the spectrum is uncorrected and no systematic uncertainties are evaluated, this comparison is qualitative: it shows that the lineshape is reproduced. As in the published fit, no mass resolution is included in the model, so the fitted $Gamma_omega$ absorbs the detector resolution and is about twice the natural width. The ratio $B_(pi pi) \/ A_rho = -0.742$ is also close to the published $-0.787$, showing that the non-resonant $pi^+ pi^-$ component is described by $B_(pi pi)$ rather than absorbed into the remnant background $f_p$. Inside the mass window $0.60 < M_(pi pi) < 0.95 "GeV"\/c^2$ there are 56788 unlike-sign and 301 like-sign pairs ($N_"LS" \/ N_"ULS" = 0.0053$), and the remnant background $f_p$ amounts to 2415 pairs, giving a $pi^+ pi^-$ purity of $1 - (N_"LS" + f_p) \/ N_"ULS" = 0.952$. The selected sample is therefore dominated by coherent $pi^+ pi^-$ production.

==== Vertex Distributions and Efficiency
@fig:pion_vr and @fig:pion_vxvy show the transverse position of the di-pion vertices. Unlike the UPC-like events, there is no ring at $V_r approx 3.8 "cm"$: the vertices are concentrated around the beam spot, with only a small population at the $V_r = 10 "cm"$ reconstruction boundary. The $V_z$ distribution (@fig:pion_vz) shows no plateau, and the like-sign contribution is negligible.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_pion_vr.pdf", width: 100%), caption: [$V_r$ distribution of coherent $pi^+ pi^-$ pairs.]) <fig:pion_vr>],
  [#figure(image("../../plots/events/vz_pion_vxvy.pdf", width: 100%), caption: [$V_x$ versus $V_y$ distribution of coherent $pi^+ pi^-$ pairs.]) <fig:pion_vxvy>],
)
#figure(image("../../plots/events/vz_pion_vz.pdf", width: 65%), caption: [$V_z$ distribution of coherent $pi^+ pi^-$ pairs.]) <fig:pion_vz>

The $V_z$ distributions are fitted with the same double-Gaussian model as for the UPC-like events, for unlike-sign pairs and for unlike-sign minus like-sign pairs, with and without the $V_r < 3 "cm"$ requirement (@tab:pion_vz_fit). The fits for unlike-sign pairs without a $V_r$ requirement and for unlike-sign minus like-sign pairs with $V_r < 3 "cm"$ are shown in @fig:pion_vz_fit_uls and @fig:pion_vz_fit_vr3_sub.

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
    [ULS],        [$< 3 "cm"$],    [18.4], [32.2], [0.168], [56/48], [0.9603], [0.9598],
    [ULS $-$ LS], [$< 3 "cm"$],    [18.5], [32.0], [0.172], [56/48], [0.9603], [0.9599],
    table.hline(),
  ),
  caption: [Double-Gaussian fit results for coherent $pi^+ pi^-$ pairs. In all cases $f_"narrow" = 0.984$ to $0.985$. All fractions refer to $|V_z + 5 "cm"| <= 45 "cm"$.],
) <tab:pion_vz_fit>

In contrast to the UPC-like events, the wide Gaussian is the same in all four cases ($sigma_2 approx 32$–$33 "cm"$, $w_2 approx 0.16$–$0.17$): it does not depend on the like-sign subtraction or on the $V_r$ requirement and is therefore part of the luminous region rather than background. Since at least one track is matched to the TOF, the sample contains no out-of-time pileup, so the wide Gaussian belongs to the in-time luminous region. Both Gaussians are thus included, and the fits describe the data well ($chi^2\/"ndf" approx 1.2$–$1.4$). The wide Gaussian extends beyond the window, so $f_"both"$ is $0.025$ below $f_"narrow"$, while $f_"both"$ and $f_"count"$ agree within $0.001$. The vertex selection efficiency from the di-pion sample is $epsilon_(V_z) = 0.960$, with a spread of $0.001$ among the variations in @tab:pion_vz_fit.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/vz_pion_fit_uls.pdf", width: 100%), caption: [Double-Gaussian fit to the $V_z$ distribution of coherent ULS $pi^+ pi^-$ pairs without a $V_r$ requirement.]) <fig:pion_vz_fit_uls>],
  [#figure(image("../../plots/events/vz_pion_fit_vr3_sub.pdf", width: 100%), caption: [Double-Gaussian fit to the ULS $-$ LS $V_z$ distribution of coherent $pi^+ pi^-$ pairs with $V_r < 3 "cm"$.]) <fig:pion_vz_fit_vr3_sub>],
)

=== Nominal Vertex Selection Efficiency <sec:vz_nominal>
The UPC-like events constrain only the narrow Gaussian, whose fraction inside the window, $f_"narrow" = 0.976$–$0.982$, agrees with the di-pion value of $0.985$. The di-pion sample also measures the wide in-time component and gives $epsilon_(V_z) = 0.960$, which is used as the nominal value, with the spread of $0.001$ among its variations as the uncertainty.
The intermediate and incoherent chains repeat the measurement with the both-sides BBC veto and both obtain 0.959.

== BBC Veto Efficiency in the Coherent Range <sec:bbc_coh>
The either-side BBC veto (@eq:bbc_dsm_veto) rejects events with activity in the small BBC tiles on either side. Besides hadronic background, it also removes genuine UPC events that are accompanied by BBC activity from the breakup of the nuclei in the same collision (@sec:bbc_incoh). The corresponding efficiency is measured with coherently photoproduced $pi^+ pi^-$ pairs, as the ratio of the $rho^0$ yields with and without the veto.

The di-pion selection of the vertex study is used without the BBC veto, whose efficiency is measured, and with one change: the $#raw("TofMult") <= 6$ requirement is removed, since TOF activity is correlated with BBC activity and such a cut would bias the veto efficiency. As there, no $V_z$ requirement is applied. The selection is therefore exactly two primary tracks on one vertex, at least one track matched to the TOF, $|n sigma_pi| < 3$ for both tracks and $p_T^(pi pi) < 0.1 "GeV"\/c$ as a proxy for coherent selection. No requirement is made on the pair rapidity; the efficiency does not depend on it within $abs(y_(pi pi)) < 1$ (@fig:bbc_eff_rapidity).

The efficiency can only be measured on a sample that remains signal dominated without the BBC veto. This is ensured by the selection itself. Exactly two primary tracks identified as pions are required, and $pi^+ pi^-$ photoproduction (dominantly $rho^0$) is the most abundant exclusive final state in UPC. In addition, $p_T^(pi pi) < 0.1 "GeV"\/c$ restricts the sample to the coherent peak, a narrow window in pair transverse momentum where hadronic and incoherent contributions are small. As a result, even without the BBC veto the like-sign pairs amount to only $N_"LS" \/ N_"ULS" = 1.0%$ in $0.6 < M_(pi pi) < 1.2 "GeV"\/c^2$, compared with $0.64%$ with the veto.

The unlike-sign minus like-sign mass spectra of all selected events, of the events passing the BBC veto, and of the events rejected by it are fitted over $0.6 < M_(pi pi) < 1.2 "GeV"\/c^2$ with the modified Söding parametrization (@eq:soding), using the same binning and fit procedure as in the vertex study (@fig:bbc_pre, @fig:bbc_post, @fig:bbc_rejected). All three fits describe the data well and their shape parameters agree within uncertainties (@tab:bbc_fit), so the veto changes the yield but not the shape of the spectrum.

None of the samples is background dominated. The remnant background $f_p$ amounts to 5.8% of the unlike-sign minus like-sign pairs for all events and 4.8% for events passing the veto. The slightly larger background without the veto is expected, since the veto preferentially removes hadronic background: only about half of the like-sign pairs (750 to 379) survive the veto, compared with 82% of the signal. Two yields are extracted from each fit: the integral of the fit without the remnant background $f_p$ over the fit range, and the integral of the $rho^0$ Breit-Wigner from $2 m_pi$ to $M_rho + 5 Gamma_rho$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/BBC_veto_pre.pdf", width: 100%), caption: [Modified Söding fit to the ULS $-$ LS $pi^+ pi^-$ spectrum without the BBC veto.]) <fig:bbc_pre>],
  [#figure(image("../../plots/events/BBC_veto_post.pdf", width: 100%), caption: [Modified Söding fit to the ULS $-$ LS $pi^+ pi^-$ spectrum with the BBC veto.]) <fig:bbc_post>],
)
#figure(image("../../plots/events/BBC_veto_rejected.pdf", width: 60%), caption: [Modified Söding fit to the ULS $-$ LS $pi^+ pi^-$ spectrum of the events rejected by the BBC veto.]) <fig:bbc_rejected>

#figure(
  table(
    columns: 4,
    align: (left, right, right, right),
    stroke: none,
    table.hline(),
    table.header([], [All events], [Pass BBC veto], [Rejected by BBC veto]),
    table.hline(),
    [$M_rho$ [GeV$\/c^2$]],       [$0.7756 plus.minus 0.0012$], [$0.7759 plus.minus 0.0013$], [$0.7749 plus.minus 0.0025$],
    [$Gamma_rho$ [GeV$\/c^2$]],   [$0.150 plus.minus 0.003$],   [$0.151 plus.minus 0.004$],   [$0.143 plus.minus 0.006$],
    [$B_(pi pi) \/ A_rho$ [$("GeV"\/c^2)^(-1\/2)$]], [$-0.740 plus.minus 0.017$], [$-0.742 plus.minus 0.018$], [$-0.744 plus.minus 0.040$],
    [$C_omega \/ A_rho$],         [$0.283 plus.minus 0.049$],   [$0.295 plus.minus 0.056$],   [$0.249 plus.minus 0.103$],
    [$Gamma_omega$ [MeV$\/c^2$]], [$16.2 plus.minus 4.1$],      [$16.0 plus.minus 4.5$],      [$17.0 plus.minus 8.2$],
    [$chi^2\/"ndf"$],             [81/86],  [85/86],  [87/86],
    table.hline(),
    [Yield (all $-$ $f_p$)],      [$67586 plus.minus 793$],  [$55730 plus.minus 722$], [$11722 plus.minus 315$],
    [$rho^0$ BW yield],           [$72574 plus.minus 1110$], [$59688 plus.minus 990$], [$12818 plus.minus 479$],
    table.hline(),
  ),
  caption: [Modified Söding fits for all events, events passing the BBC veto, and events rejected by it. Statistical uncertainties from the fits; those of the amplitude ratios include the correlation with $A_rho$.],
) <tab:bbc_fit>

The fit to the rejected events (@fig:bbc_rejected) shows that these are predominantly genuine UPC-like di-pions rather than hadronic background. Their spectrum shows the same $rho^0$ lineshape, with $M_rho$, $Gamma_rho$ and $B_(pi pi) \/ A_rho$ consistent with those of the accepted events and the $rho^0$–$omega$ interference visible at $M_(pi pi) approx 0.78 "GeV"\/c^2$. The background in this sample is larger but still small: $N_"LS" \/ N_"ULS" = 2.7%$ and $f_p$ amounts to 10% of the unlike-sign minus like-sign pairs. The BBC veto therefore removes genuine UPC signal.

The efficiency is computed from the two disjoint samples as $epsilon_"BBC" = Y_"pass" \/ (Y_"pass" + Y_"rejected")$. Since the samples do not overlap, their fit uncertainties are independent and are propagated directly; a binomial uncertainty on $Y_"pass" \/ Y_"all"$ would neglect the uncertainty of the fit decomposition, which dominates the yield uncertainties. The efficiency is
- $epsilon_"BBC" = 0.826 plus.minus 0.004$ from the yield without $f_p$,
- $epsilon_"BBC" = 0.823 plus.minus 0.006$ from the $rho^0$ Breit-Wigner yield,
- $epsilon_"BBC" = 0.817 plus.minus 0.001$ from a direct unlike-sign minus like-sign count over the fit range.
The sum of the passing and rejected yields reproduces the yield of all events to 0.2%, and the ratio $Y_"pass" \/ Y_"all"$ gives consistent values (0.825 and 0.822 for the two fit-based yields). The direct count is lower because it includes the remnant background, which is preferentially removed by the veto. The spectra with and without the veto are compared in @fig:bbc_compare.

#figure(image("../../plots/events/BBC_veto_compare.pdf", width: 65%), caption: [Unlike-sign minus like-sign $pi^+ pi^-$ spectra with and without the BBC veto, with the resulting efficiencies.]) <fig:bbc_compare>

To check whether the efficiency depends on the mass or the rapidity of the pair, it is computed in bins of $M_(pi pi)$ and of the pair rapidity $y_(pi pi)$ within the $rho^0$ window $0.60 < M_(pi pi) < 0.95 "GeV"\/c^2$, from unlike-sign minus like-sign counts with binomial uncertainties (@fig:bbc_eff_mass, @fig:bbc_eff_rapidity). The efficiency does not vary with either: compared with the efficiency of the whole window, the bins give $chi^2 = 8.4$ for 7 bins in $M_(pi pi)$ (0.809–0.823) and $chi^2 = 2.4$ for 8 bins in $y_(pi pi)$ (0.814–0.821). The binned counts lie about 0.008 below the nominal value because, like the integrated count, they include the remnant background that the veto removes preferentially. The efficiency does depend on the pair transverse momentum; this is the subject of @sec:bbc_incoh.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/events/BBC_veto_eff_mass.pdf", width: 100%), caption: [BBC veto efficiency versus $M_(pi pi)$ from ULS $-$ LS counts.]) <fig:bbc_eff_mass>],
  [#figure(image("../../plots/events/BBC_veto_eff_rapidity.pdf", width: 100%), caption: [BBC veto efficiency versus the pair rapidity $y_(pi pi)$ from ULS $-$ LS counts.]) <fig:bbc_eff_rapidity>],
)


=== Nominal BBC Veto Efficiency of the Coherent Sample
We use $epsilon_"BBC"^"coh" = 0.826 plus.minus 0.004$ for the coherent analysis, from the yield without $f_p$, where the uncertainty is statistical, from the fits. The $rho^0$ Breit-Wigner yield gives a consistent result, and the coherent $phi.alt$ sample itself gives $0.84 plus.minus 0.06$ (@fig:bbc_phi_pass_coh).

#figure(image("../../plots/efficiency/bbc_phi_pass_vs_pt_coherent.pdf", width: 60%), caption: [Coherent $phi.alt$: sideband-subtracted yield with a veto over the yield without, per $p_T$ bin, for the two vetoes.]) <fig:bbc_phi_pass_coh>

== BBC Veto in the Incoherent Range <sec:bbc_incoh>

The efficiency of @sec:bbc_coh is measured at $p_T^(pi pi) < 0.1 thin "GeV"\/c$.
This section shows that it does not hold at larger pair $p_T$, identifies the origin of the BBC signals, and measures the efficiency of the both-sides veto used for the incoherent sample (@eq:bbc_dsm_veto).
The study uses $rho^0 -> pi^+ pi^-$ with the event selection of the $phi.alt$ analysis and no BBC requirement.

=== Origin of the BBC Signals

@tab:bbc_pass gives the fraction of the signal that passes each veto.
The either-side loss grows with the pair $p_T$, from 17% below $0.1 thin "GeV"\/c$ to 48% at $0.9 thin "GeV"\/c$, while the both-sides loss stays between 1 and 5% (@fig:bbc_vs_pt).

#figure(
  kind: table,
  table(columns: (1.6fr, 1.2fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Sample], [Either-side veto], [Both-sides veto]),
    table.hline(),
    [Coherent $rho^0$, fit], [$0.826 plus.minus 0.004$], [$0.992 plus.minus 0.001$],
    [Coherent $phi.alt$], [$0.84 plus.minus 0.06$], [$1.00 plus.minus 0.01$],
    [Incoherent $rho^0$, fit], [$0.653 plus.minus 0.032$], [$0.955 plus.minus 0.018$],
    [Incoherent $rho^0$, count], [$0.614 plus.minus 0.005$], [$0.960 plus.minus 0.002$],
    [Incoherent $phi.alt$], [$0.663 plus.minus 0.028$], [$0.983 plus.minus 0.011$],
    table.hline(),
  ),
  caption: [Fraction of the signal passing the BBC veto. "Fit" is the Söding-fit method of @sec:bbc_coh, "count" the unlike-sign minus like-sign count; the $phi.alt$ values are ratios of sideband-subtracted yields. Incoherent: $0.3 < p_T < 0.9 thin "GeV"\/c$.],
) <tab:bbc_pass>

Three observations identify the source of the signals.
- *No dependence on the ZDC coincidence rate* (@fig:bbc_vs_rate). The veto is therefore not a random veto from other collisions, which would become more frequent with the rate.
- *Correlation with the neutron multiplicity on the same side* (@fig:bbc_vs_zdc, @fig:bbc_vs_zdc_incoh). A BBC side fires when the ZDC of the same side shows many neutrons: for incoherent $rho^0$ on the west side, in 8% of the events with one neutron and in 33% of the events with many. It does not depend on the ZDC of the other side.
- *The two sides are independent* (@fig:bbc_product). For incoherent $rho^0$ both sides fire in $(3.76 plus.minus 0.19)%$ of the events, where the product of the two single-side rates gives 3.88%; for coherent $rho^0$ the values are $(0.97 plus.minus 0.04)%$ and 0.86%. A hadronic collision would fire both sides together and appear as an excess over the product; there is none beyond 0.1%.
The BBC signals are fragments of the nuclear breakup of the event itself.
They are more frequent at large $p_T$ because incoherent production excites the target nucleus.

The neutron classes are defined by the ADC sum of one ZDC (below 200, 200 to 700, above 700), chosen from the single-neutron peak (@fig:bbc_zdc_adc); they are used only to show the mechanism.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/bbc_rho_pass_vs_pt.pdf", width: 100%), caption: [Fraction of $rho^0$ passing the BBC veto against the pair $p_T$, for a veto when either side fired and for a veto only when both sides fired.]) <fig:bbc_vs_pt>],
  [#figure(image("../../plots/efficiency/bbc_rho_pass_vs_rate.pdf", width: 100%), caption: [The same fractions against the ZDC coincidence rate. A veto caused by unrelated collisions would fall with the rate.]) <fig:bbc_vs_rate>],
  [#figure(image("../../plots/efficiency/bbc_fired_vs_zdc_coherent.pdf", width: 100%), caption: [Coherent $rho^0$: fraction of events with BBC East (West) fired against the neutron class of the ZDC on the same side (full symbols) and on the other side (open symbols).]) <fig:bbc_vs_zdc>],
  [#figure(image("../../plots/efficiency/bbc_fired_vs_zdc_incoherent.pdf", width: 100%), caption: [Same as @fig:bbc_vs_zdc for incoherent $rho^0$.]) <fig:bbc_vs_zdc_incoh>],
  [#figure(image("../../plots/efficiency/bbc_both_vs_product.pdf", width: 100%), caption: [Fraction of events with both BBC sides fired in the nine combinations of ZDC classes, compared with the product of the two single-side fractions of the same class.]) <fig:bbc_product>],
  [#figure(image("../../plots/efficiency/bbc_zdc_adc.pdf", width: 100%), caption: [ADC sum of the ZDC East and West for incoherent $rho^0$ events, with the boundaries of the three neutron classes.]) <fig:bbc_zdc_adc>],
  [#figure(image("../../plots/efficiency/bbc_phi_pass_vs_pt.pdf", width: 100%), caption: [Incoherent $phi.alt$: sideband-subtracted yield with a veto over the yield without, per $p_T$ bin, for the two vetoes; the bands are the $rho^0$ values.]) <fig:bbc_phi_pass>],
)

=== Choice of the Veto

For the incoherent sample the either-side veto would require a correction of $1\/0.65$ with a relative uncertainty of 5%, which cannot be measured in bins of $p_T$ because the Söding fit is not stable in single bins.
The both-sides veto keeps the rejection of events with activity on both sides, the signature of a hadronic collision, and loses about 4%.
The corrected incoherent $phi.alt$ yields of the three treatments agree (@tab:bbc_yields), which is also the test of the BBC veto in @sec:syst_bbc.
The $phi.alt$ sample shows the same behaviour as the $rho^0$ in every $p_T$ bin (@fig:bbc_phi_pass).

#figure(
  kind: table,
  table(columns: (2.2fr, 1.3fr), align: (left, center), stroke: none,
    table.hline(),
    table.header([Treatment], [Corrected yield]),
    table.hline(),
    [Either-side veto, $epsilon = 0.653$ (incoherent $rho^0$)], [$331 plus.minus 25 plus.minus 16$],
    [Both-sides veto, $epsilon = 0.955$ (incoherent $rho^0$)], [$335 plus.minus 21 plus.minus 6$],
    [No veto], [$326 plus.minus 20$],
    table.hline(stroke: 0.5pt),
    [Either-side veto, $epsilon = 0.826$ (coherent $rho^0$)], [261],
    table.hline(),
  ),
  caption: [Incoherent $phi.alt$ yield divided by the veto efficiency, summed over the seven $p_T$ bins, for three treatments of the BBC. The uncertainties are statistical and from the efficiency. The last row applies the coherent efficiency to the incoherent sample and gives a yield about 22% below the nominal value.],
) <tab:bbc_yields>

=== Efficiency of the Both-Sides Veto <sec:bbc_incoh_eff>

The efficiency is measured as in @sec:bbc_coh, with the $rho^0$ pairs taken in $0.3 < p_T^(pi pi) < 0.9 thin "GeV"\/c$ and $abs(y) < 0.5$: the Söding fits of the pairs passing and rejected by the both-sides veto give (@fig:bbc_incoh_pass, @fig:bbc_incoh_rej, @fig:bbc_incoh_all, @fig:bbc_incoh_compare)
$ epsilon_"BBC"^"incoh" = 0.955 plus.minus 0.018. $
The $rho^0$ Breit-Wigner yield gives $0.946 plus.minus 0.021$ and the direct unlike-sign minus like-sign count $0.960 plus.minus 0.002$.
The $phi.alt$ sample itself, from the ratio of the yields of the analysis with the both-sides veto and without a veto, gives $0.983 plus.minus 0.011$.
The fit value is used, with its uncertainty as a systematic uncertainty of 1.9%.

The uncertainty is larger than in the coherent range for two reasons: the sample of rejected pairs is small ($564 plus.minus 230$ fitted pairs), and the remnant background under the incoherent $rho^0$ is large (next section), so that the fitted yields carry uncertainties of about 11%.
The efficiency is computed from the passing and the rejected sample, which are disjoint; the ratio of the passing sample to the fit of all events, 0.927, is less precise and agrees within these uncertainties.
The count, which does not depend on the fits, and the $phi.alt$ sample confirm the value.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_post.pdf", width: 100%), caption: [Modified Söding fit to the ULS $-$ LS $pi^+ pi^-$ spectrum of the events passing the both-sides veto, $0.3 < p_T^(pi pi) < 0.9 thin "GeV"\/c$.]) <fig:bbc_incoh_pass>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_rejected.pdf", width: 100%), caption: [Same as @fig:bbc_incoh_pass for the events rejected by the both-sides veto.]) <fig:bbc_incoh_rej>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_pre.pdf", width: 100%), caption: [Same as @fig:bbc_incoh_pass for all events, without a veto.]) <fig:bbc_incoh_all>],
  [#figure(image("../../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_compare.pdf", width: 100%), caption: [ULS $-$ LS spectra in the incoherent range with and without the both-sides veto, with the resulting efficiencies.]) <fig:bbc_incoh_compare>],
)

=== Background under the Incoherent $rho^0$

In the incoherent range the Söding fits assign 35 to 39% of the unlike-sign minus like-sign count to the remnant background, against 5% for coherent $rho^0$.
This background consists of $pi pi$ pairs from events with more charged particles than the two reconstructed tracks.
- The like-sign pairs, which a pure $pi^+ pi^-$ event cannot produce, are 0.3% of the unlike-sign pairs below $0.05 thin "GeV"\/c$ and 22 to 26% above $0.4 thin "GeV"\/c$ (@fig:bbc_rho_ls), and the ULS $-$ LS spectrum of the incoherent range sits on a plateau below the peak that the coherent spectrum does not have (@fig:bbc_rho_mass_coh, @fig:bbc_rho_mass_incoh).
- If such events contribute unlike-sign and like-sign pairs in the ratio 2:1, as for four charged pions of which two are found, a background equal to the like-sign count survives the subtraction: 28% of the unlike-sign minus like-sign count, comparable to the 35 to 39% that the fits find.
- Electron or kaon rejection and a tighter pion identification change nothing: in the incoherent range the like-sign pairs remain 21.8% of the unlike-sign pairs with $chi^2_(e e) > 9$ or $chi^2_(K K) > 9$ and are 21.5% with $abs(n sigma_pi) < 1.5$, so the background is not misidentification. Requiring both pions to be TOF-matched lowers the like-sign fraction only to 17.3%, and the ratio of the plateau to the peak, defined as in @fig:bbc_rho_ls, only from 0.51 to 0.42, so the background is not out-of-time pileup.
- These events fire the BBC more often than the signal, but one-sidedly: for the like-sign pairs both sides fire in $(7.9 plus.minus 0.3)%$ of the events, below the 9.0% expected from the two sides separately. They are photon-induced events with several produced particles and not hadronic collisions.
This is why the direct count lies below the fit for the either-side veto in @tab:bbc_pass: the veto removes this background preferentially.
The $phi.alt$ yield is not exposed to it: the peak is narrow, the sideband subtraction removes the continuum, and the like-sign pairs in the $phi.alt$ window are 2% of the unlike-sign pairs.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/bbc_rho_mass_coherent.pdf", width: 100%), caption: [$pi^+ pi^-$ mass spectra without a BBC veto in the coherent range: unlike-sign, like-sign, and their difference.]) <fig:bbc_rho_mass_coh>],
  [#figure(image("../../plots/efficiency/bbc_rho_mass_incoherent.pdf", width: 100%), caption: [Same as @fig:bbc_rho_mass_coh in the incoherent range.]) <fig:bbc_rho_mass_incoh>],
)
#figure(image("../../plots/efficiency/bbc_rho_ls_fraction_vs_pt.pdf", width: 60%), caption: [Against the pair $p_T$, without a BBC veto: ratio of like-sign to unlike-sign pairs in the $rho^0$ window, and ratio of the ULS $-$ LS counts in $0.50 < M_(pi pi) < 0.60$ and $0.70 < M_(pi pi) < 0.85 thin "GeV"\/c^2$.]) <fig:bbc_rho_ls>

== BBC Veto in the Intermediate Range <sec:bbc_intermediate>

We determine the efficiency for $0.10 < p_T^(pi pi) <= 0.30 thin "GeV"\/c$ and $abs(y)<0.5$ with the same modified Söding fit as in @sec:bbc_incoh_eff. We require $abs(n sigma_pi)<3$ for both tracks and at least one TOF match, with no requirement on the number of fired TOF channels. We fit the ULS $-$ LS spectra of the disjoint passing and rejected samples over $0.60$--$1.20 thin "GeV"\/c^2$ (@fig:bbc_intermediate).
After excluding the fitted remnant $f_p$ we obtain $Y_"pass"=11 718 plus.minus 811$ and $Y_"reject"=302 plus.minus 332$, giving
$ epsilon_"BBC"^"int" = Y_"pass" / (Y_"pass"+Y_"reject") = 0.975 plus.minus 0.027. $

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr), stroke: none, inset: 1pt,
    image("../../plots/intermediate/bbc_pass.pdf", width: 100%),
    image("../../plots/intermediate/bbc_fail.pdf", width: 100%),
  ),
  caption: [Intermediate $pi^+ pi^-$ mass spectra and modified Söding fits for pairs passing (left) and rejected by (right) the both-sides BBC veto.],
) <fig:bbc_intermediate>

The rejected yield is compatible with zero. The fitted $Gamma_rho$ reaches its upper bound of $220 thin "MeV"\/c^2$ in both fits, and the rejected spectrum also puts $Gamma_omega$ at its lower bound. We use the fits to estimate the veto efficiency only. The $rho^0$ Breit–Wigner yield gives $0.980 plus.minus 0.033$ and the direct ULS $-$ LS count gives $0.975 plus.minus 0.002$. The latter counts residual background as well as signal.

Separate fits in the two $p_T$ bins give $0.953 plus.minus 0.097$ and $0.982 plus.minus 0.016$, consistent with a common efficiency. We use the full-interval value and its 2.76% relative uncertainty in both bins. The either-side veto gives $0.786 plus.minus 0.034$ and retains only 20 of the 25 $phi.alt$ mass-window pairs. With the respective BBC corrections the two cross sections agree within their uncertainties. The both-sides veto retains more signal with a smaller efficiency uncertainty.

== Kaon Identification Efficiency <sec:pid_eff>

The $dif E slash dif x$ of the embedding is not used.
The reason is the calibration of the simulated $dif E slash dif x$ at low momentum.
In data the kaon band is displaced from its expectation by up to $1.6 sigma$ (@sec:nsigk_tof), and the identification efficiency depends on this displacement and on the tails of the response.
An efficiency taken from the simulation would be as good as its description of both, which cannot be verified with the kaons of this analysis.
Kaons identified by the TOF in the same runs have the response of the real detector by construction.
The efficiency of the kaon identification is measured with data: in the $phi.alt$ sample itself for the coherent analysis, and with TOF-identified kaons for the intermediate and incoherent samples.
The embedding efficiency of @sec:mc_eff therefore contains no identification requirement; we apply the measured efficiency to selected embedded pairs in the intermediate and incoherent analyses.

=== Coherent Sample <sec:pid_coh>

The coherent kaons have momenta of 0.1 to $0.3 thin "GeV"\/c$, where the kaon band is far from all others.
A kaon pair that fails $chi^2_(K K) <= 15$ would lie just above the requirement.
The coherent selection is therefore applied without the identification requirement, and the pairs in the mass window are counted below the requirement and in the gap $15 < chi^2_(K K) <= 60$ above it (@fig:pid_coh_gap).
The upper end of the gap is set by the preselection of the tuple, which is complete up to a corrected $chi^2_(K K)$ of about 60.

Of the 60 pairs in the mass window, 54 are below the requirement, none is in the gap, and six lie above 60; these six are taken as background.
Scaled by the ratio of the pairs above the mass window in the gap and above 60 (38 to 233), they predict 1.0 background pair in the gap of the window.
The efficiency is
$ epsilon_"PID"^"coh" = 1.00_(-0.02), $
with the one-sided binomial lower limit at 68% confidence level, 0.979, computed from the raw counts.
The cross section can therefore only be higher, by at most 2.0% (@sec:syst_pid).
Two independent estimates were made as cross-checks.
- _A fit of the $chi^2_(K K)$ distribution._ For true kaon pairs $chi^2_(K K)$ follows a $chi^2$ distribution with two degrees of freedom, up to a scale that accounts for the width of the response. Fitting this shape plus a rising background to the pairs in the mass window gives a scale of $1.09 plus.minus 0.16$, no background, and an efficiency of $0.999 plus.minus 0.001$ (@fig:pid_coh_fit).
- _TOF-identified kaons._ The method of the next section, applied to the coherent kaons: every embedded kaon takes the $dif E slash dif x$ response of a TOF-identified kaon of its momentum, with $K^+$ and $K^-$ together as there. This gives 0.990, the same in every $p_T$ bin and 0.983 to 0.993 in rapidity (@fig:pid_coh_pool_pt, @fig:pid_coh_pool_y).
The three numbers, 1.00, 0.999, and 0.990, lie within the quoted $1.00_(-0.02)$.
The count in the $phi.alt$ sample itself is used because it needs no assumption about the shape of the response and no transfer from another sample.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/pid_coherent_chi2.pdf", width: 100%), caption: [Corrected $chi^2_(K K)$ of the coherent candidates selected without the identification requirement: pairs in the mass window (points) and above it (line). The dashed line marks the requirement and the band the gap $15 < chi^2_(K K) <= 60$.]) <fig:pid_coh_gap>],
  [#figure(image("../../plots/efficiency/pid_coherent_chi2_fit.pdf", width: 100%), caption: [Cross-check: $chi^2_(K K)$ of the coherent pairs in the mass window fitted with a kaon shape and a rising background.]) <fig:pid_coh_fit>],
  [#figure(image("../../plots/efficiency/pid_coherent_pool_pt.pdf", width: 100%), caption: [Cross-check: efficiency of $chi^2_(K K) <= 15$ for embedded coherent pairs with the response of TOF-identified kaons, against the pair $p_T$.]) <fig:pid_coh_pool_pt>],
  [#figure(image("../../plots/efficiency/pid_coherent_pool_y.pdf", width: 100%), caption: [Same as @fig:pid_coh_pool_pt against the pair rapidity.]) <fig:pid_coh_pool_y>],
)

=== Intermediate and Incoherent Samples: Map from TOF-Identified Kaons <sec:pid_incoh>

At the momenta of the incoherent kaons the bands approach each other, and the efficiency of $chi^2_(K K) <= 10$ and $chi^2_(pi pi) >= 15$ is not one.
It is measured with TOF-identified kaons, selected as in @sec:nsigk_tof but with the $m^2$ window extended to $0.28 thin "GeV"^2\/c^4$ and without the requirement on $n sigma_K$, so that they are independent of the TPC $dif E slash dif x$.
The calibration of @sec:nsigk_tof uses the 70--80% centrality class; for the map the 60--80% class is used, which has more kaons.
The two samples have the same response: the fitted means of $n sigma_K$ agree within 0.003 above $0.2 thin "GeV"\/c$, the widths agree, and the shapes agree including the tails (@fig:pid_tof_mean, @fig:pid_tof_width, @fig:pid_tof_shape).

*Donors.*
The kaon sample is selected with $0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$, $N_"hits" >= 20$, and $p < 1 thin "GeV"\/c$: 17.4 million tracks, sorted into momentum intervals of $10 thin "MeV"\/c$, with $K^+$ and $K^-$ together.
Each track keeps its measured $(n sigma_K^"corr", n sigma_pi)$ as a pair of numbers, which preserves their correlation and the tails of the response.
The TOF sample contains wrongly matched tracks, mostly pions, at a level of about 1100 per momentum interval (@fig:pid_donors).
They are removed where they cannot be confused with a kaon: tracks with $abs(n sigma_pi) < 3$ below $0.50 thin "GeV"\/c$, where a kaon is more than $8 sigma$ above the pion band, and tracks with $n sigma_K^"corr" < -6$ below $0.35 thin "GeV"\/c$ (@fig:pid_donor_pi, @fig:pid_donor_k); this removes 0.2% of the candidates.
Above $0.5 thin "GeV"\/c$ no such cut is possible and none is made.
If the wrongly matched tracks stay at about 1100 per interval there, they are 0.4 to 0.7% of the 165000 to 304000 donors per interval.
14% of the kaons of the selected embedded pairs are above $0.5 thin "GeV"\/c$, so even if every wrongly matched donor failed the identification, the efficiency would be underestimated by about 0.1%, against an inefficiency of 0.9%.

*Map.*
For every pair of momentum intervals $(p_1, p_2)$, one donor is drawn for each kaon, 10000 times, and
$ P(p_1, p_2) = ("draws with " chi^2_(K K) <= 10 " and " chi^2_(pi pi) >= 15) / "all draws" $ <eq:pid_map>
is the probability that a kaon pair with these momenta passes the identification (@fig:pid_donors, @fig:pid_map).
Intervals with fewer than 30 donors are not used; this affects only $p < 0.17 thin "GeV"\/c$.
A kaon below $0.17 thin "GeV"\/c$ takes the first filled interval, $0.17$--$0.18 thin "GeV"\/c$, and one above $1 thin "GeV"\/c$ the last, $0.99$--$1.00 thin "GeV"\/c$; 4.7% of the selected embedded pairs have a kaon below $0.17 thin "GeV"\/c$, and none has one above $1 thin "GeV"\/c$.
Below $0.64 thin "GeV"\/c$, where 99% of the kaons of the selected embedded pairs are, the map is between 0.977 and 0.997, for example $P(0.35, 0.35) = 0.992 plus.minus 0.001$; above, it falls steeply.

*Use in the embedding.*
Each reconstructed pair in these two samples receives the weight
$ w_"PID" = P(p_(K^+), p_(K^-)) $ <eq:pid_weight>
evaluated at the reconstructed momenta of its two kaons.
The weight multiplies the event weight in the numerator of the efficiency (@sec:mc_eff) and in the response matrices, so the identification efficiency is applied pair by pair with the momentum distribution of the selected pairs, and is not a separate factor in @eq:xsec.
The same weight is used when the generated $p_T$ spectrum of the embedding is fitted to the data (@sec:mc_shapes), because the data contain the identification requirement.
The identification efficiency alone, the ratio of the efficiency with and without the weight, is 0.987 and 0.989 in the two intermediate bins. In the incoherent sample it is 0.991 overall and falls from 0.991 to 0.989 between the first and the last $p_T$ bin (@fig:pid_eff_pt, @fig:pid_eff_y).

The map is rebuilt for every variation that changes the identification requirements or $N_"hits"$.
Apart from the residual wrongly matched tracks above $0.5 thin "GeV"\/c$, it is taken as correct: the donors are kaons of the same runs, identified without the TPC.
The method is the one that predicts the loss of the electron rejection in @sec:incoh_tof_pool, where it reproduces the observed loss.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/pid_tof_samples_mean.pdf", width: 100%), caption: [Mean $n sigma_K$ of TOF-identified kaons against momentum for the 70--80% and the 60--80% centrality class.]) <fig:pid_tof_mean>],
  [#figure(image("../../plots/efficiency/pid_tof_samples_width.pdf", width: 100%), caption: [Width of $n sigma_K$ for the two classes.]) <fig:pid_tof_width>],
  [#figure(image("../../plots/efficiency/pid_tof_samples_shape.pdf", width: 100%), caption: [$n sigma_K$ of the two classes for $0.3 < p < 0.4 thin "GeV"\/c$, normalized to unit area.]) <fig:pid_tof_shape>],
  [#figure(image("../../plots/efficiency/pid_donor_nsigma_pion.pdf", width: 100%), caption: [$n sigma_pi$ against momentum of the donor candidates, with the region removed as wrongly matched pions.]) <fig:pid_donor_pi>],
  [#figure(image("../../plots/efficiency/pid_donor_nsigma_kaon.pdf", width: 100%), caption: [Corrected $n sigma_K$ against momentum of the donor candidates, with the region removed below the kaon band.]) <fig:pid_donor_k>],
  [#figure(image("../../plots/efficiency/pid_incoherent_donors.pdf", width: 100%), caption: [TOF-identified kaons per momentum interval of $10 thin "MeV"\/c$ used as donors, and the tracks removed from them as non-kaons.]) <fig:pid_donors>],
  [#figure(image("../../plots/efficiency/pid_incoherent_map_zoom.pdf", width: 100%), caption: [Probability $P(p_1, p_2)$ that a kaon pair passes $chi^2_(K K) <= 10$ and $chi^2_(pi pi) >= 15$, with the colour scale from 0.95 to 1.]) <fig:pid_map>],
  [#figure(image("../../plots/efficiency/pid_incoherent_eff_pt.pdf", width: 100%), caption: [Identification efficiency of the selected embedded pairs against the pair $p_T$; the dashed line is the value of the whole sample.]) <fig:pid_eff_pt>],
  [#figure(image("../../plots/efficiency/pid_incoherent_eff_y.pdf", width: 100%), caption: [Same as @fig:pid_eff_pt against the pair rapidity.]) <fig:pid_eff_y>],
)

== Two-Primary-Track Requirement <sec:nprim>

The embedding efficiency contains the requirement $N_"prim" = 2$: the embedded $phi.alt$ is reconstructed inside a real zero-bias event, and additional primary tracks of that event make it fail.
So the loss is already inside the efficiency of @sec:mc_eff.
The question is whether the embedding loses the same fraction of good events as the data do.
The loss $ell$, the fraction of good pairs that fail the requirement because of additional tracks from other collisions, is therefore measured once in data, with coherent $rho^0 -> pi^+ pi^-$, and once in the embedding, and the efficiency is multiplied by their ratio,
$ f_(N_"prim") = (1 - ell_"data") / (1 - ell_"emb"). $ <eq:fnprim>
$f_(N_"prim")$ is a scale factor between data and simulation for this one requirement: if the embedding loses less than the data, its efficiency is too high, and the factor, below one, corrects it.

*Data.*
Coherent $rho^0$ pairs at a two-track vertex are selected with the event selection of the $phi.alt$ analysis, $abs(n sigma_pi) < 3$, $0.6 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, $p_T < 0.1 thin "GeV"\/c$, and at least one TOF-matched pion, so that the pair is in time.
The fraction of unlike-sign minus like-sign pairs in events with $N_"prim" eq.not 2$ is
$ ell_"data" = 0.1408 plus.minus 0.0012. $

*Embedding.*
We count the same fraction for embedded $phi.alt$ with both kaons on a vertex with exactly two primary tracks, applying the BBC veto, $abs(y)<0.5$ and the pair $p_T$ selection of the sample without event weights.
In order of increasing $p_T$ range, $ell_"emb"$ is 0.1269, 0.1308 and 0.1363.
The coherent and incoherent embeddings differ by 0.9 points, all of it in the events with five or more additional primary tracks ($0.071$ against $0.080$; @fig:nprim_compare); its origin is not identified.

The embedding loses slightly less than the data, and the factors are
$ f_(N_"prim")^"coh" = 0.984, wide f_(N_"prim")^"int" = 0.989, wide f_(N_"prim")^"incoh" = 0.995. $
They enter the denominator of @eq:xsec and raise the cross sections by 1.6%, 1.2% and 0.5%, respectively.
In data 86% of the pairs are in events with no other primary track; the others have a few to several tens of additional primary tracks (@fig:nprim_extra).
The embedding has the same structure: the fractions of pairs with no, one to four, and five or more additional primary tracks are 0.859, 0.061, and 0.080 in data, 0.873, 0.056, and 0.071 in the coherent embedding, and 0.864, 0.056, and 0.080 in the incoherent embedding (@fig:nprim_compare). The zero-bias events carry nearly the additional activity of the data, and the factor $f_(N_"prim")$ corrects the remainder.
The additional vertices are displaced from the pair vertex over the whole length of the TPC, with an RMS of $112 thin "cm"$ where a second collision in the same crossing would give $28 thin "cm"$ (@fig:nprim_dz), and the events that fail have almost as few additional TOF hits as those that pass (@fig:nprim_tof).
The additional tracks are therefore from out-of-time collisions, which is the kind of loss that the embedding into zero-bias events is expected to model and that depends on the collision rate.

*What is not corrected.*
In incoherent $rho^0$ events the fraction failing the requirement is 0.205, against 0.141 for coherent $rho^0$: an additional loss of 6.5%.
It is of a different kind (@fig:nprim_extra_incoh, @fig:nprim_dz_incoh, @fig:nprim_tof_incoh, @fig:nprim_tof_profile).
For coherent $rho^0$ the mean number of additional in-time TOF hits stays near 0.3 to 0.5 whatever the number of additional primary tracks, as expected for tracks from other crossings, which leave no TOF hit.
For incoherent $rho^0$ it rises with the number of additional tracks, from 0.5 to about 7: these are particles of the same collision, produced together with the $rho^0$.
These events are not exclusive, and by the definition of the measurement (@sec:event_selection) they are not signal; no correction is made for them.

The factor corrects the central value.
How well the whole correction for this requirement, the embedding loss times $f_(N_"prim")$, describes the data is a separate question, answered by the variation in which the requirement is dropped in data and embedding; we assign 4.1% to all three samples (@sec:syst_nprim).
The coherent $rho^0$ control tuple already requires the either-side BBC veto. All three samples therefore use the same data efficiency, 0.8592. For the intermediate and incoherent samples only the embedding side of @eq:fnprim follows the both-sides veto (@sec:open_points).

#figure(image("../../plots/efficiency/nprim_extra_primaries.pdf", width: 60%), caption: [Number of primary tracks in the event beyond the two of the pair, for coherent $rho^0$ pairs with a TOF-matched pion.]) <fig:nprim_extra>
#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/efficiency/nprim_data_vs_embedding.pdf", width: 100%), caption: [Fraction of pairs with no, one to four, and five or more additional primary tracks in the event: coherent $rho^0$ data and the embedded coherent and incoherent $phi.alt$.]) <fig:nprim_compare>],
  [#figure(image("../../plots/efficiency/nprim_vertex_dz.pdf", width: 100%), caption: [Pairs failing $N_"prim" = 2$ whose vertex is not the highest-ranked one: $z$ of the highest-ranked vertex minus $z$ of the pair vertex, compared with the expectation for a second collision in the same bunch crossing.]) <fig:nprim_dz>],
  [#figure(image("../../plots/efficiency/nprim_extra_tof.pdf", width: 100%), caption: [TOF hits beyond those matched to the two pions, for pairs passing and failing $N_"prim" = 2$.]) <fig:nprim_tof>],
  [#figure(image("../../plots/efficiency/nprim_extra_primaries_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_extra for incoherent $rho^0$ pairs.]) <fig:nprim_extra_incoh>],
  [#figure(image("../../plots/efficiency/nprim_vertex_dz_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_dz for incoherent $rho^0$ pairs.]) <fig:nprim_dz_incoh>],
  [#figure(image("../../plots/efficiency/nprim_extra_tof_incoherent.pdf", width: 100%), caption: [Same as @fig:nprim_tof for incoherent $rho^0$ pairs.]) <fig:nprim_tof_incoh>],
  [#figure(image("../../plots/efficiency/nprim_tof_profile.pdf", width: 100%), caption: [Mean number of additional in-time TOF hits against the number of additional primary tracks for coherent and incoherent $rho^0$; the line is the expectation if every additional track were in time.]) <fig:nprim_tof_profile>],
)
