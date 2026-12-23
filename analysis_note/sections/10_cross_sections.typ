#import "pt_tables.typ": coh-pt, mid-pt, inc-pt, pt-rows, coh-y, inc-y, y-rows

= Cross Sections <sec:xsec>

== Definition and Normalization Factors

In each kinematic bin of pair transverse momentum $p_T$ or pair rapidity $y$, the integrated bin cross section is
$ sigma_"bin" = N_"corr" / (epsilon_"PID" thin epsilon_(V_z) thin epsilon_"BBC" thin f_(N_"prim") thin L thin cal(B)), $ <eq:xsec>
from which the differential cross sections follow by dividing by the bin width:
$ (dif sigma) / (dif y) = sigma_"bin" / (Delta y), wide (dif sigma) / (dif p_T) = sigma_"bin" / (Delta p_T), wide (dif sigma) / (dif p_T^2) = sigma_"bin" / (p_(T,"high")^2 - p_(T,"low")^2). $
All pair-$p_T$ and $p_T^2$ spectra cover mid-rapidity $abs(y) < 0.5$, while $dif sigma \/ dif y$ is integrated over each sample's fiducial $p_T$ interval ($p_T <= 0.10 thin "GeV"\/c$ for coherent and $0.30 < p_T < 0.90 thin "GeV"\/c$ for incoherent).

Here $N_"corr"$ is the number of in-time $phi.alt -> K^+ K^-$ decays produced inside the bin within $abs(V_z + 5 thin "cm") <= 45 thin "cm"$, obtained by correcting the pileup-weighted sideband-subtracted signal yield $S$ (@sec:yields) for geometric acceptance, tracking and vertexing efficiency, and bin-to-bin migration via MC embedding (@sec:mc_correction).
All global denominator factors in @eq:xsec are compiled in @tab:xsec_factors.
In the intermediate and incoherent regions, momentum-dependent kaon PID survival probabilities ($w_"PID"$, @sec:pid_incoh) weight every reconstructed MC pair inside $N_"corr"$, so the external factor $epsilon_"PID"$ in @eq:xsec is set to $1$ there.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.45fr, 1fr, 1.12fr, 1fr, 1.25fr), align: (left, center, center, center, left), stroke: none,
    table.hline(),
    table.header([Factor], [Coherent], [Intermediate], [Incoherent], [Reference]),
    table.hline(),
    [$epsilon_"PID"$], [1.000], [1 (via $w_"PID"$ in $N_"corr"$)], [1 (via $w_"PID"$ in $N_"corr"$)], [@sec:pid_eff],
    [$epsilon_(V_z)$], [0.960], [0.959], [0.959], [@sec:vz_nominal],
    [$epsilon_"BBC"$], [0.826], [0.975], [0.955], [@sec:bbc_coh, @sec:bbc_intermediate, @sec:bbc_incoh],
    [$f_(N_"prim")$], [0.9822], [0.9854], [0.9919], [@sec:nprim],
    [$L$ [$upright(mu)"b"^(-1)$]], [12.676], [12.676], [12.676], [@eq:lumi_nominal],
    [$cal(B)(phi.alt -> K^+ K^-)$], [0.491], [0.491], [0.491], [PDG],
    table.hline(),
  )),
  caption: [Global normalization and data-driven efficiency factors entering @eq:xsec (coherent uses the either-side BBC veto; intermediate and incoherent use the both-sides BBC veto).],
) <tab:xsec_factors>

Three physical scope conditions define the reported cross sections:
- *Mutual neutron breakup ($X n X n$):* Because events are triggered by `zdcmb`, all cross sections require mutual forward neutron emission in both ZDCs without extrapolating to $0 n$ or $X n 0 n$ topologies. @sec:final_xnxn explains what this condition contains in coherent and incoherent production.
- *Exclusivity and nucleon dissociation:* Central exclusivity ($N_"prim" = 2$) excludes events with extra in-time charged tracks inside the TPC, while the both-sides BBC veto used for $p_T > 0.10 thin "GeV"\/c$ retains incoherent photoproduction accompanied by one-sided target nucleon dissociation (@sec:event_selection).
- *Resonance mass interval:* Efficiencies are normalized to the generated relativistic Breit-Wigner line shape over $2 m_K <= m <= m_(phi.alt) + 5 Gamma_(phi.alt)$ without extrapolating to the model-dependent $approx 3.2%$ far off-shell tail above $m_(phi.alt) + 5 Gamma_(phi.alt)$ (@sec:mc_generation).

=== Summary of Migration and Covariance Treatment by Region

- *Coherent ($p_T <= 0.10 thin "GeV"\/c$):* Because detector $p_T$ resolution ($approx 12 thin "MeV"\/c$) is comparable to the $15$--$35 thin "MeV"\/c$ bin widths ($46$--$72%$ diagonal retention), sideband yields are unfolded with 3 D'Agostini iterations (@sec:mc_compare). Differential tables quote diagonal statistical errors; when summing $p_T$ bins to obtain $sigma_"coh"$, positive and negative migration covariances cancel within $2%$ and are neglected, whereas the 100%-correlated background-ratio uncertainty $sigma_R$ is added linearly across bins (@sec:syst_stat).
- *Intermediate ($0.10 < p_T <= 0.30 thin "GeV"\/c$):* The two inclusive $p_T$ bins are unfolded with 1 D'Agostini iteration using the frozen 11-point reference response and prior (@sec:mc_intermediate_correction), giving $N_"corr" = 592.9 plus.minus 242.3$ and $256.0 plus.minus 81.0$ pairs before dividing by $Delta p_T = 0.10 thin "GeV"\/c$ or $Delta(p_T^2) = 0.03$ and $0.05 thin ("GeV"\/c)^2$. Propagating the full $2 times 2$ data covariance (including shared $sigma_R$) yields a $+0.226$ inter-bin statistical correlation that is included in $sigma_"int"$.
- *Incoherent ($0.30 < p_T < 0.90 thin "GeV"\/c$):* With wide bins ($87$--$99%$ diagonal retention), sideband yields are divided directly by 1-D bin-by-bin efficiencies $epsilon_"bin"$, adding the shared $sigma_R$ error linearly in $sigma_"incoh"$.

== Integrated and Differential Cross Sections

Summing the differential $p_T$ bins across each region yields the mid-rapidity ($abs(y) < 0.5$) integrated cross sections:
$ sigma_"coh" (p_T <= 0.10 thin "GeV"\/c) &= 1.008 plus.minus 0.168 "(stat)" thin ""^(+0.080)_(-0.079) "(syst)" thin "mb", \
  sigma_"int" (0.10 < p_T <= 0.30 thin "GeV"\/c) &= 0.1480 plus.minus 0.0475 "(stat)" plus.minus 0.0177 "(syst)" thin "mb", \
  sigma_"incoh" (0.30 < p_T < 0.90 thin "GeV"\/c) &= 0.264 plus.minus 0.018 "(stat)" plus.minus 0.020 "(syst)" thin "mb". $ <eq:xsec_result>
(Integrating over the rapidity spectra $dif sigma \/ dif y$ instead of $dif sigma \/ dif p_T$ gives consistent totals of $1.0178 thin "mb"$ in coherent and $0.2645 thin "mb"$ in incoherent, differing slightly only because 1-D corrections treat the two projections differently.)
The quoted systematic uncertainties include the analysis and branching-ratio sources in @sec:systematics. The separate 11.2% scale uncertainty (@sec:syst_fixed) contributes 0.113, 0.0165, and 0.029 mb to the three integrals, respectively.

@fig:xsec_dpt and @fig:xsec_dy display the differential spectra $dif sigma \/ dif p_T$ and $dif sigma \/ dif y$, while @fig:xsec_dpt2_lin and @fig:xsec_dpt2_log present $dif sigma \/ dif p_T^2$ on linear and logarithmic scales overlaid with the 13-point combined fit (@sec:joint_fit).
Numerical values for all bins are tabulated in @tab:xsec_coh, @tab:xsec_mid, and @tab:xsec_incoh (corresponding $p_T$ and $p_T^2$ bins share identical relative statistical and systematic uncertainties).

#figure(image("../../results/combined/output/final_dpt.pdf", width: 100%), caption: [Differential cross sections $dif sigma \/ dif p_T$ at $abs(y) < 0.5$ in the coherent, intermediate (inclusive coherent + incoherent), and incoherent regions (left to right). Vertical bars denote statistical uncertainties and boxes denote systematic uncertainties.]) <fig:xsec_dpt>

#figure(image("../../results/combined/output/final_dy.pdf", width: 100%), caption: [Differential cross sections $dif sigma \/ dif y$ for coherent ($p_T <= 0.10 thin "GeV"\/c$, left) and incoherent ($0.30 < p_T < 0.90 thin "GeV"\/c$, right) $phi.alt$ photoproduction.]) <fig:xsec_dy>

#figure(image("../../results/combined/output/final_dpt2_linear.pdf", width: 100%), caption: [Differential cross sections $dif sigma \/ dif p_T^2$ on linear vertical scales across the three $p_T$ regions overlaid with the 13-point combined fit (@sec:joint_fit) and its 68% statistical band.]) <fig:xsec_dpt2_lin>

#figure(image("../../results/combined/output/final_dpt2_log.pdf", width: 75%), caption: [Differential cross section $dif sigma \/ dif p_T^2$ across all 13 bins on a logarithmic scale, showing the combined fit, decomposed coherent and incoherent contributions, and 68% statistical bands.]) <fig:xsec_dpt2_log>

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
  caption: [Coherent differential cross sections (3-iteration unfolding) for $abs(y) < 0.5$ ($p_T$ and $p_T^2$ spectra) and $p_T <= 0.10 thin "GeV"\/c$ ($dif sigma \/ dif y$). Uncertainties are statistical and systematic, respectively.],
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
  caption: [Inclusive intermediate differential cross sections (1-iteration unfolding, coherent + incoherent sum) for $abs(y) < 0.5$ in $(0.10, 0.20]$ and $(0.20, 0.30] thin "GeV"\/c$. Uncertainties are statistical and systematic, respectively.],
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
  caption: [Incoherent differential cross sections (1-D bin-by-bin correction) for $abs(y) < 0.5$ ($p_T$ and $p_T^2$ spectra) and $0.30 < p_T < 0.90 thin "GeV"\/c$ ($dif sigma \/ dif y$). Uncertainties are statistical and systematic, respectively.],
) <tab:xsec_incoh>
