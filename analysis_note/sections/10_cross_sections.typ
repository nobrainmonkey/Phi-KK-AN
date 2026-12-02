= Cross Sections <sec:xsec>

== Definition

The cross section in a bin of pair rapidity or pair transverse momentum is
$ sigma_"bin" = N_"corr" / (epsilon_"PID" thin epsilon_(V_z) thin epsilon_"BBC" thin f_(N_"prim") thin L thin cal(B)), $ <eq:xsec>
and the differential cross sections follow from the bin widths,
$ (dif sigma) / (dif y) = sigma_"bin" / (Delta y), wide (dif sigma) / (dif p_T) = sigma_"bin" / (Delta p_T), wide (dif sigma) / (dif p_T^2) = sigma_"bin" / (p_(T,"high")^2 - p_(T,"low")^2). $
The $p_T$ spectra are for $abs(y) < 0.5$ and $dif sigma \/ dif y$ is integrated over the $p_T$ range of the sample.
$N_"corr"$ is the number of $phi.alt -> K^+ K^-$ produced in the bin with the vertex inside the $V_z$ window: the yield $S$ of @sec:yields corrected for acceptance, efficiency, and migration between bins with the embedding (@sec:mc_correction).
The $phi.alt$ is counted over its line shape from $2 m_K$ to $m_0 + 5 Gamma$, the range of the generated Breit–Wigner (@sec:mc_generation); the tail above is not corrected for, because its size depends on the form of the line shape far from the peak (3.2% for the fixed-width form of the generation).
The factors are listed in @tab:xsec_factors.
For the incoherent sample the kaon-identification efficiency is applied pair by pair inside the embedding efficiency (@sec:pid_incoh), so it does not appear as a separate factor.

#figure(
  kind: table,
  table(columns: (1.6fr, 1fr, 1fr, 1.6fr), align: (left, center, center, left), stroke: none,
    table.hline(),
    table.header([Factor], [Coherent], [Incoherent], [Source]),
    table.hline(),
    [$epsilon_"PID"$], [1.000], [in $N_"corr"$], [@sec:pid_eff],
    [$epsilon_(V_z)$], [0.960], [0.959], [@sec:vz_nominal],
    [$epsilon_"BBC"$], [0.826 (either side)], [0.955 (both sides)], [@sec:bbc_coh, @sec:bbc_incoh],
    [$f_(N_"prim")$], [0.984], [0.995], [@sec:nprim],
    [$L$ [$upright(mu)"b"^(-1)$]], [12.676], [12.676], [@eq:lumi_nominal],
    [$cal(B)(phi.alt -> K^+ K^-)$], [0.491], [0.491], [PDG],
    table.hline(),
  ),
  caption: [Factors of @eq:xsec for the nominal selection.],
) <tab:xsec_factors>

The sample is the zdcmb trigger, which requires neutrons in both ZDCs.
The results are therefore cross sections with mutual neutron emission; no correction to other breakup modes is made.
The incoherent cross section includes $phi.alt$ production with nucleon dissociation (@sec:event_selection).

*Which correction is used.*
The two samples use different corrections, for a reason that is set out in @sec:mc_correction.
- _Coherent:_ the pair-$p_T$ resolution is comparable to the width of the bins, so that only 46 to 72% of the selected pairs are reconstructed in the bin in which they were generated. The yields are unfolded with the response matrix (three iterations), and the unfolded spectra are the result.
- _Incoherent:_ the bins are wide compared with the resolution (87 to 99% on the diagonal). There is no migration to unfold, and the yields are divided by the bin-by-bin efficiency.
In both cases the yield is the sideband-subtracted one of @sec:yield_sideband.
Every other combination is computed as well and serves as a cross-check: the fits in bins in place of the sideband yield, the other of the two corrections, and a two-dimensional bin-by-bin correction in which each $(y, p_T)$ cell is divided by its own efficiency before the cells are added.
Their differences from the nominal result enter the systematic uncertainty as the yield method and the correction method (@sec:systematics).

The unfolded coherent bins are correlated with each other through the migration.
The uncertainties quoted for each bin are the diagonal ones, and the bins are treated as independent in the sum and in the fit of @sec:joint_fit; in the sum the correlations nearly cancel, because the unfolding moves pairs between bins without changing their total.

== Results

The integrated cross sections for $abs(y) < 0.5$ are
$ sigma_"coh" (p_T <= 0.1 thin "GeV"\/c) &= 1.006 plus.minus 0.168 "(stat)" thin ""^(+0.078)_(-0.077) "(syst)" thin "mb", \
  sigma_"incoh" (0.3 < p_T < 0.9 thin "GeV"\/c) &= 0.263 plus.minus 0.018 "(stat)" plus.minus 0.020 "(syst)" thin "mb". $ <eq:xsec_result>
The systematic uncertainties are those of @sec:systematics; the global uncertainties of the tracking efficiency and of the luminosity are not included.
The relative systematic uncertainty is the same in all bins of a sample, except for the overlap of the two samples in the $p_T$ bins and for the generated $p_T$ shape, which is larger in the $dif sigma \/ dif y$ bins (8.0% in total for the incoherent sample; @sec:syst_generated).
The statistical uncertainty contains the pair counts and the bootstrap uncertainty of the sideband ratio $R$ (@sec:yield_sideband), which is common to all bins and is added linearly in the sum over the bins; the statistical uncertainty of the embedding is negligible.

@fig:xsec_dpt and @fig:xsec_dy show $dif sigma \/ dif p_T$ and $dif sigma \/ dif y$, and @fig:xsec_dpt2_lin and @fig:xsec_dpt2_log show $dif sigma \/ dif p_T^2$ on linear and logarithmic scales with the combined fit of @sec:joint_fit.
The values are listed in @tab:xsec_coh and @tab:xsec_incoh.
The integrated cross section is the sum of the $p_T$ bins; the sum of the $y$ bins gives $1.016 thin "mb"$ and $0.264 thin "mb"$, the difference being the different treatment of the same pairs in the two projections.

#figure(image("../../results/combined/output/final_dpt.pdf", width: 100%), caption: [$dif sigma \/ dif p_T$ of coherent (left) and incoherent (right) $phi.alt$ photoproduction. Bars are statistical and boxes systematic uncertainties.]) <fig:xsec_dpt>

#figure(image("../../results/combined/output/final_dy.pdf", width: 100%), caption: [$dif sigma \/ dif y$ of coherent (left) and incoherent (right) $phi.alt$ photoproduction. Bars are statistical and boxes systematic uncertainties.]) <fig:xsec_dy>

#figure(image("../../results/combined/output/final_dpt2_linear.pdf", width: 100%), caption: [$dif sigma \/ dif p_T^2$ on linear scales with the combined fit of @sec:joint_fit and its 68% band.]) <fig:xsec_dpt2_lin>

#figure(image("../../results/combined/output/final_dpt2_log.pdf", width: 75%), caption: [$dif sigma \/ dif p_T^2$ of both samples on logarithmic scales, with the combined fit, its coherent and incoherent parts, and their 68% bands.]) <fig:xsec_dpt2_log>

#figure(
  kind: table,
  text(9pt, table(columns: (1.2fr, 1.5fr, 1.5fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([$p_T$ [GeV/$c$]], [$dif sigma \/ dif p_T$ [mb/(GeV/$c$)]], [$dif sigma \/ dif p_T^2$ [mb/(GeV/$c$)$""^2$]]),
    table.hline(),
    [$0$--$0.030$], [$4.86 plus.minus 1.93 thin ""^(+0.38)_(-0.37)$], [$162 plus.minus 64 thin ""^(+13)_(-12)$],
    [$0.030$--$0.050$], [$16.9 plus.minus 4.1 thin ""^(+1.3)_(-1.3)$], [$211 plus.minus 51 thin ""^(+16)_(-16)$],
    [$0.050$--$0.065$], [$19.2 plus.minus 5.1 thin ""^(+1.5)_(-1.5)$], [$167 plus.minus 44 thin ""^(+13)_(-13)$],
    [$0.065$--$0.100$], [$6.72 plus.minus 2.89 thin ""^(+0.52)_(-0.56)$], [$40.7 plus.minus 17.5 thin ""^(+3.2)_(-3.4)$],
    table.hline(stroke: 0.5pt),
    [$y$], [$dif sigma \/ dif y$ [mb]], [],
    table.hline(stroke: 0.5pt),
    [$-0.50$ to $-0.25$], [$0.674 plus.minus 0.232 thin ""^(+0.053)_(-0.052)$], [],
    [$-0.25$ to $0.25$], [$1.103 plus.minus 0.438 thin ""^(+0.086)_(-0.085)$], [],
    [$0.25$ to $0.50$], [$1.183 plus.minus 0.265 thin ""^(+0.092)_(-0.091)$], [],
    table.hline(),
  )),
  caption: [Coherent differential cross sections (unfolded, three iterations) for $abs(y) < 0.5$ ($p_T$ spectra) and $p_T <= 0.1 thin "GeV"\/c$ ($dif sigma \/ dif y$). The first uncertainty is statistical and the second systematic.],
) <tab:xsec_coh>

#figure(
  kind: table,
  text(9pt, table(columns: (1.2fr, 1.5fr, 1.5fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([$p_T$ [GeV/$c$]], [$dif sigma \/ dif p_T$ [mb/(GeV/$c$)]], [$dif sigma \/ dif p_T^2$ [mb/(GeV/$c$)$""^2$]]),
    table.hline(),
    [$0.300$--$0.425$], [$0.618 plus.minus 0.098 plus.minus 0.046$], [$0.853 plus.minus 0.135 plus.minus 0.064$],
    [$0.425$--$0.525$], [$0.536 plus.minus 0.077 plus.minus 0.040$], [$0.564 plus.minus 0.081 plus.minus 0.042$],
    [$0.525$--$0.600$], [$0.542 plus.minus 0.074 plus.minus 0.041$], [$0.482 plus.minus 0.065 plus.minus 0.036$],
    [$0.600$--$0.675$], [$0.466 plus.minus 0.061 plus.minus 0.035$], [$0.365 plus.minus 0.048 plus.minus 0.027$],
    [$0.675$--$0.750$], [$0.334 plus.minus 0.050 plus.minus 0.025$], [$0.234 plus.minus 0.035 plus.minus 0.018$],
    [$0.750$--$0.825$], [$0.226 plus.minus 0.041 plus.minus 0.017$], [$0.144 plus.minus 0.026 plus.minus 0.011$],
    [$0.825$--$0.900$], [$0.194 plus.minus 0.037 plus.minus 0.015$], [$0.113 plus.minus 0.022 plus.minus 0.008$],
    table.hline(stroke: 0.5pt),
    [$y$], [$dif sigma \/ dif y$ [mb]], [],
    table.hline(stroke: 0.5pt),
    [$-0.5$ to $-0.3$], [$0.278 plus.minus 0.034 plus.minus 0.022$], [],
    [$-0.3$ to $-0.1$], [$0.255 plus.minus 0.033 plus.minus 0.020$], [],
    [$-0.1$ to $0.1$], [$0.251 plus.minus 0.034 plus.minus 0.020$], [],
    [$0.1$ to $0.3$], [$0.255 plus.minus 0.034 plus.minus 0.020$], [],
    [$0.3$ to $0.5$], [$0.280 plus.minus 0.036 plus.minus 0.022$], [],
    table.hline(),
  )),
  caption: [Incoherent differential cross sections (bin-by-bin correction) for $abs(y) < 0.5$ ($p_T$ spectra) and $0.3 < p_T < 0.9 thin "GeV"\/c$ ($dif sigma \/ dif y$). The first uncertainty is statistical and the second systematic.],
) <tab:xsec_incoh>
