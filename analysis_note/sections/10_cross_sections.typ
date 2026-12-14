#import "pt_tables.typ": coh-pt, mid-pt, inc-pt, pt-rows, coh-y, inc-y, y-rows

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
For the intermediate and incoherent samples the kaon-identification efficiency is applied pair by pair inside the embedding efficiency (@sec:pid_incoh), so it does not appear as a separate factor.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.45fr, 1fr, 1.12fr, 1fr, 1.25fr), align: (left, center, center, center, left), stroke: none,
    table.hline(),
    table.header([Factor], [Coherent], [Intermediate], [Incoherent], [Source]),
    table.hline(),
    [$epsilon_"PID"$], [1.000], [in $N_"corr"$], [in $N_"corr"$], [@sec:pid_eff],
    [$epsilon_(V_z)$], [0.960], [0.959], [0.959], [@sec:vz_nominal],
    [$epsilon_"BBC"$], [0.826], [0.975], [0.955], [@sec:bbc_coh, @sec:bbc_intermediate, @sec:bbc_incoh],
    [$f_(N_"prim")$], [0.984], [0.989], [0.995], [@sec:nprim],
    [$L$ [$upright(mu)"b"^(-1)$]], [12.676], [12.676], [12.676], [@eq:lumi_nominal],
    [$cal(B)(phi.alt -> K^+ K^-)$], [0.491], [0.491], [0.491], [PDG],
    table.hline(),
  )),
  caption: [Factors of @eq:xsec. The coherent selection vetoes a signal on either BBC side. The other two selections veto a coincidence.],
) <tab:xsec_factors>

The sample is the zdcmb trigger, which requires neutrons in both ZDCs.
The results are therefore cross sections with mutual neutron emission; no correction to other breakup modes is made.
The incoherent cross section includes $phi.alt$ production with nucleon dissociation (@sec:event_selection).

*Which correction is used.*
The correction follows the resolution and the binning of each sample (@sec:mc_correction).
- _Coherent:_ the pair-$p_T$ resolution is comparable to the width of the bins, so that only 46 to 72% of the selected pairs are reconstructed in the bin in which they were generated. The yields are unfolded with the response matrix (three iterations), and the unfolded spectra are the result.
- _Intermediate:_ we unfold the two pair-$p_T$ bins with one iteration, using the response and starting spectrum of @sec:mc_intermediate_correction. The corrected yields are $592.9 plus.minus 242.3$ and $256.0 plus.minus 81.0$ pairs. We divide by $Delta(p_T^2)=0.03$ and $0.05 thin ("GeV"\/c)^2$ for the squared-momentum projection.
- _Incoherent:_ the bins are wide compared with the resolution (87 to 99% on the diagonal). Residual migration is small, and we divide the yields by the bin-by-bin efficiency.
We use the sideband yields of @sec:yield_sideband. Fits in individual mass bins and the alternative one-dimensional correction test the extraction and correction methods. In the coherent and incoherent regions we also correct each $(y,p_T)$ cell before projection (@sec:syst_method).

Migration correlates the unfolded coherent bins. We quote the diagonal statistical errors and neglect the migration covariances in the sum and in @sec:joint_fit. The integrated sideband yield includes the common contribution from $R$ (@sec:syst_stat). For the intermediate integral the full two-bin statistical covariance gives a correlation coefficient of $+0.226$ and a statistical uncertainty of $0.0473 thin "mb"$.

== Results

The integrated cross sections for $abs(y) < 0.5$ are
$ sigma_"coh" (p_T <= 0.1 thin "GeV"\/c) &= 1.006 plus.minus 0.168 "(stat)" thin ""^(+0.078)_(-0.077) "(syst)" thin "mb", \
  sigma_"mid" (0.1 < p_T <= 0.3 thin "GeV"\/c) &= 0.1476 plus.minus 0.0473 "(stat)" plus.minus 0.0175 "(syst)" thin "mb", \
  sigma_"incoh" (0.3 < p_T < 0.9 thin "GeV"\/c) &= 0.263 plus.minus 0.018 "(stat)" plus.minus 0.020 "(syst)" thin "mb". $ <eq:xsec_result>
The systematic uncertainties are those of @sec:systematics; the global uncertainties of the tracking efficiency and of the luminosity are not included.
The $p_T$ and $y$ spectra use the same binwise prescription (@tab:syst_pt). Corresponding $p_T$ and $p_T^2$ bins have identical relative uncertainties.
The statistical errors include the uncertainty of the sideband ratio $R$ measured separately in each sample (@sec:yield_sideband).

@fig:xsec_dpt and @fig:xsec_dy show $dif sigma \/ dif p_T$ and $dif sigma \/ dif y$, and @fig:xsec_dpt2_lin and @fig:xsec_dpt2_log show $dif sigma \/ dif p_T^2$ on linear and logarithmic scales with the combined fit of @sec:joint_fit.
The values are listed in @tab:xsec_coh, @tab:xsec_mid and @tab:xsec_incoh. The intermediate points measure the sum of the two production mechanisms. No separate rapidity spectrum is extracted in that interval.
The integrated cross section is the sum of the $p_T$ bins; for the coherent and incoherent samples the sum of the $y$ bins gives $1.016 thin "mb"$ and $0.264 thin "mb"$, the difference being the different treatment of the same pairs in the two projections.

#figure(image("../../results/combined/output/final_dpt.pdf", width: 100%), caption: [$dif sigma \/ dif p_T$ in the coherent, intermediate and incoherent regions, from left to right. Bars are statistical and boxes systematic uncertainties.]) <fig:xsec_dpt>

#figure(image("../../results/combined/output/final_dy.pdf", width: 100%), caption: [$dif sigma \/ dif y$ of coherent (left) and incoherent (right) $phi.alt$ photoproduction. Bars are statistical and boxes systematic uncertainties.]) <fig:xsec_dy>

#figure(image("../../results/combined/output/final_dpt2_linear.pdf", width: 100%), caption: [$dif sigma \/ dif p_T^2$ on linear scales with the combined fit of @sec:joint_fit and its 68% band.]) <fig:xsec_dpt2_lin>

#figure(image("../../results/combined/output/final_dpt2_log.pdf", width: 75%), caption: [$dif sigma \/ dif p_T^2$ of all three regions on logarithmic scales, with the combined fit, its coherent and incoherent parts, and their 68% bands.]) <fig:xsec_dpt2_log>

#figure(
  kind: table,
  text(9pt, table(columns: (1.2fr, 1.5fr, 1.5fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([$p_T$ [GeV/$c$]], [$dif sigma \/ dif p_T$ [mb/(GeV/$c$)]], [$dif sigma \/ dif p_T^2$ [mb/(GeV/$c$)$""^2$]]),
    table.hline(),
    ..pt-rows(coh-pt, 2, 1),
    table.hline(stroke: 0.5pt),
    [$y$], [$dif sigma \/ dif y$ [mb]], [],
    table.hline(stroke: 0.5pt),
    ..y-rows(coh-y),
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
    ..pt-rows(mid-pt, 4, 4),
    table.hline(),
  )),
  caption: [Inclusive intermediate cross sections for $abs(y)<0.5$. The upper edge of each $p_T$ bin is included. The uncertainties are statistical and systematic, respectively.],
) <tab:xsec_mid>

#figure(
  kind: table,
  text(9pt, table(columns: (1.2fr, 1.5fr, 1.5fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([$p_T$ [GeV/$c$]], [$dif sigma \/ dif p_T$ [mb/(GeV/$c$)]], [$dif sigma \/ dif p_T^2$ [mb/(GeV/$c$)$""^2$]]),
    table.hline(),
    ..pt-rows(inc-pt, 4, 4),
    table.hline(stroke: 0.5pt),
    [$y$], [$dif sigma \/ dif y$ [mb]], [],
    table.hline(stroke: 0.5pt),
    ..y-rows(inc-y),
    table.hline(),
  )),
  caption: [Incoherent differential cross sections (bin-by-bin correction) for $abs(y) < 0.5$ ($p_T$ spectra) and $0.3 < p_T < 0.9 thin "GeV"\/c$ ($dif sigma \/ dif y$). The first uncertainty is statistical and the second systematic.],
) <tab:xsec_incoh>
