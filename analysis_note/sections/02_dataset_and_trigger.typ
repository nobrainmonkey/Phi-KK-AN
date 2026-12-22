= Dataset and Trigger <sec:dataset>

This measurement uses the Run-19 Au+Au collision dataset at $sqrt(s_(N N)) = 200 thin "GeV"$, reconstructed in the `MuDst` data format with STAR production library `SL23e`.
Run 19 was the first Au+Au physics run after the full installation of the inner Time Projection Chamber (iTPC) upgrade, which increased the number of inner-sector pad rows from 13 to 40.
The denser inner-sector sampling extends charged-particle tracking down to transverse momenta of $p_T tilde.op 60 thin "MeV"\/c$ and widens the pseudorapidity coverage to $abs(eta) lt.tilde 1.5$.

This low-momentum capability is essential for reconstructing $phi.alt -> K^+ K^-$ in UPCs.
A photoproduced $phi.alt$ meson carries very small transverse momentum—typically tens of $"MeV"\/c$ in coherent production—and in the $phi.alt$ rest frame each daughter kaon has momentum
$ p^* = sqrt((m_(phi.alt) / 2)^2 - m_K^2) approx 127 thin "MeV"\/c, $ <eq:kaon_momentum>
where $m_(phi.alt) = 1019.461 thin "MeV"\/c^2$ and $m_K = 493.677 thin "MeV"\/c^2$.
In the laboratory frame, most daughter kaons have transverse momenta near $100 thin "MeV"\/c$, right at the lower edge of TPC tracking acceptance.

== Trigger Selection

No dedicated UPC vector-meson trigger was operated during this Run-19 dataset.
Instead, we analyze events recorded with the Zero Degree Calorimeter minimum-bias trigger (`zdcmb`), summarized as follows:
- *Offline trigger ID:* `700001`;
- *Hardware condition:* East ZDC signal, West ZDC signal, and an East--West ZDC time-to-analog converter (TAC) timing coincidence, with *no* Time-of-Flight (TOF) multiplicity requirement and *no* BBC veto at trigger level;
- *Recorded sample size:* $138.38$ million events (prescale factor equal to 1).

In heavy-ion UPCs, additional soft virtual photons exchanged during the encounter can excite both nuclei—most often through the Giant Dipole Resonance (GDR)—causing each excited nucleus to emit one or more neutrons along the beam direction.
Because these forward neutrons travel near beam rapidity into the East and West ZDCs ($theta < 2 thin "mrad"$), the `zdcmb` coincidence trigger naturally records exclusive photoproduction events accompanied by mutual Coulomb dissociation ($X n X n$), alongside peripheral and central hadronic Au+Au collisions that are later removed offline. In incoherent production the struck nucleus also breaks up and emits neutrons by itself (@sec:final_xnxn).
Crucially, because `zdcmb` places no condition on the TOF detector, it records coherent $phi.alt -> K^+ K^-$ decays whose soft daughter kaons curl up before reaching the TOF radius.

@fig:run19_zdcmb_rate shows the ZDC and BBC coincidence rates during data taking.
The ZDC coincidence rate $R_"ZDC"$ spans $1.35$ to $6.6 thin "kHz"$, with 99.6% of events recorded between $1.5$ and $5.0 thin "kHz"$.
This corresponds to clean, low-luminosity beam conditions: the mean interval between ZDC coincidences (which include both hadronic collisions and mutual electromagnetic dissociation) is $200$--$700 thin upright(mu)"s"$, several times longer than the $approx 40 thin upright(mu)"s"$ TPC drift window, so overlapping hadronic collisions in the same TPC readout frame are rare.
Out-of-time *electromagnetic* pileup is nevertheless substantial: exclusive UPC pairs produced without mutual neutron emission occur at a much higher cross section than `zdcmb` triggers and require no neutron coincidence to leave tracks in the TPC during its $40 thin upright(mu)"s"$ drift window, contributing 12--18% of selected two-track vertices (@sec:pileup).

#figure(image("../../plots/events/all_bbc_zdc_coin.pdf", width: 75%), caption: [ZDC and BBC coincidence rates for the Run-19 Au+Au `zdcmb` trigger sample.])<fig:run19_zdcmb_rate>

No offline threshold is applied to the ZDC analog-to-digital converter (ADC) pulse heights, and we treat the `zdcmb` hardware trigger as 100% efficient for events with at least one neutron hitting each ZDC; no systematic uncertainty is assigned to this trigger definition (@sec:syst_fixed).
Unattenuated ZDC signals that exceed the 12-bit ADC dynamic range are recorded in the overflow bin, producing the sharp spike at the upper edge of @fig:run19_zdcua.

#figure(image("../../plots/events/all_zdc_ua.pdf", width: 75%), caption: [East and West ZDC unattenuated ADC distributions for the Run-19 Au+Au `zdcmb` trigger.])<fig:run19_zdcua>

== Luminosity

Run-by-run integrated luminosities for the `zdcmb` trigger are taken from the #link("https://www.star.bnl.gov/protected/common/common2019/trigger2019/lumiAu200GeV/")[STAR Run-19 luminosity database], which derives luminosity from the ZDC scaler coincidence rate and the calibrated ZDC coincidence cross section.
Plotting the live ZDC coincidences per run, $chevron.l R_"ZDC" chevron.r times t_"run" times "livetime"$ (where $t_"run"$ is the run duration), against the database luminosity yields a constant effective ZDC cross section of $12.2 thin "b"$ across runs and collision rates (@fig:run19_lumi_vs_zdc_rate).
Similarly, the number of recorded `zdcmb` events scales linearly with the database luminosity from run to run (@fig:run19_lumi_vs_events), confirming consistent DAQ livetime and luminosity accounting throughout the dataset.

Before bad-run rejection, the total integrated luminosity for trigger `700001` (with unit prescale) is $L_"int" = 13.2666 thin upright(mu)"b"^(-1)$.
The overall luminosity normalization uncertainty is common to all reported cross sections and is noted separately from the internal systematic budget (@sec:syst_fixed).

#figure(
  image("../../plots/events/zdc_rate_vs_lumi.pdf", width: 100%),
  caption: [Live ZDC coincidences per run versus database integrated luminosity (left), and their ratio—the implied ZDC coincidence cross section—versus the mean ZDC coincidence rate (right).],
)<fig:run19_lumi_vs_zdc_rate>

#figure(
  image("../../plots/events/lumi_vs_events.pdf", width: 100%),
  caption: [Recorded `zdcmb` events per run versus integrated luminosity (left), and recorded events per unit luminosity across runs (right).],
)<fig:run19_lumi_vs_events>

== Bad-Run Rejection

Runs with degraded detector or TPC tracking performance are excluded using #link("https://drupal.star.bnl.gov/STAR/pwg/common/bes-ii-run-qa/Run19-AuAu-200-GeV-COL")[the standard STAR BES-II Run QA bad-run list for Run-19 $200 thin "GeV"$ Au+Au collisions].
Five runs in our trigger sample appear on this bad-run list; their individual integrated luminosities are listed in @tab:bad_run_lumi.

#figure(
  table(
    columns: 2,
    align: center,
    stroke: none,
    table.hline(),
    table.header([Run number], [Integrated luminosity \[$upright(mu)"b"^(-1)$\]]),
    table.hline(),
    [20191005], [0.145248],
    [20191015], [0.000152],
    [20192001], [0.040369],
    [20193001], [0.404860],
    [20193019], [0.000067],
    table.hline(),
    [Total], [0.590695],
    table.hline(),
  ),
  caption: [Integrated luminosity of the five BES-II QA bad runs removed from the Run-19 Au+Au dataset.],
) <tab:bad_run_lumi>

Subtracting these five runs leaves 35 good physics runs with a nominal integrated luminosity of
$ L_"nominal" = 12.6759 thin upright(mu)"b"^(-1). $ <eq:lumi_nominal>
