= Monte Carlo Embedding: Acceptance, Efficiency, and Unfolding <sec:mc>

Geometric acceptance, track and primary-vertex reconstruction efficiency, and momentum-resolution migration for $phi.alt -> K^+ K^-$ are evaluated using Monte Carlo (MC) signal events embedded into real Run-19 zero-bias TPC data.
Because daughter kaons carry only $p^* approx 127 thin "MeV"\/c$ in the $phi.alt$ rest frame, this is the largest numerical correction in the measurement: the probability of reconstructing both kaons onto an exclusive two-track primary vertex is roughly $0.8%$ in the coherent region, $1.0$--$3.3%$ across the intermediate region, and $21%$ on average in the incoherent region.

This section documents MC generation and zero-bias embedding (@sec:mc_generation), run-rate and longitudinal-vertex reweighting (@sec:mc_event_weight), validation of reconstructed distributions against data (@sec:mc_validation), reweighting to realistic pair-$p_T$ spectra (@sec:mc_shapes), resulting acceptance-times-efficiency curves (@sec:mc_eff), bin-migration and iterative unfolding corrections with their closure and toy-MC checks (@sec:mc_correction), and an explicit assessment of what the simulation guarantees and where its assumptions lie (@sec:mc_summary, @tab:mc_checks).

Each embedded $phi.alt$ event carries a composite MC weight
$ w_"MC" = underbrace(w(r, R_"ZDC") thin w_(V_z)(z_"gen"), "event weight") times underbrace(w_(p_T)(p_T^"gen"), "generated " p_T " shape") times underbrace(w_"PID" (p_(K^+), p_(K^-)), "kaon PID"). $ <eq:mc_weight>
The event weight and generated-$p_T$ spectrum weight depend solely on truth-level quantities and multiply *both* the generated denominator and the reconstructed numerator; the data-driven PID weight $w_"PID"$ (@eq:pid_weight, used in the intermediate and incoherent regions, while $w_"PID" equiv 1$ in the coherent region where $epsilon_"PID"^"coh"$ enters @eq:xsec externally) depends on reconstructed daughter momenta and multiplies selected numerator pairs only.
No rapidity reweighting is applied (@sec:mc_shape_y).

== Signal Generation and Zero-Bias Embedding <sec:mc_generation>

Embedded MC samples are produced in six stages:
+ *Parent kinematics and Breit-Wigner line shape:* A custom generator samples $phi.alt$ mesons uniformly in transverse momentum, rapidity, and azimuth across two kinematic sets (@tab:mc_samples): $p_T^"gen" in [0, 0.15] thin "GeV"\/c$ for the coherent analysis and $p_T^"gen" in [0, 1.00] thin "GeV"\/c$ for the intermediate and incoherent analyses, both covering $y^"gen" in [-0.55, 0.55]$. Generating flat distributions slightly beyond the fiducial boundaries ($p_T <= 0.10$ or $0.90 thin "GeV"\/c$, $abs(y) < 0.5$) provides uniform statistics everywhere and captures resolution feed-in across edges; physical $p_T$ shapes are imposed afterward via $w_(p_T)(p_T^"gen")$ (@sec:mc_shapes).
  The generated $phi.alt$ mass $m$ follows a fixed-width relativistic Breit-Wigner distribution truncated at five natural widths above the pole:
  $ (dif N) / (dif m) prop m / ((m^2 - m_(phi.alt)^2)^2 + (m_(phi.alt) Gamma_(phi.alt))^2), wide 2 m_K <= m <= m_(phi.alt) + 5 Gamma_(phi.alt) = 1.040706 thin "GeV"\/c^2, $
  with PDG values $m_(phi.alt) = 1.019461 thin "GeV"\/c^2$ and $Gamma_(phi.alt) = 4.249 thin "MeV"\/c^2$. Extending this fixed-width curve to infinity would place $3.2%$ of its area above $m_(phi.alt) + 5 Gamma_(phi.alt)$ ($0.7 thin "MeV"\/c^2$ above our $1.04 thin "GeV"\/c^2$ mass window); because distant off-shell tails depend on unknown form factors, we define our reported cross sections directly over the truncated interval $[2 m_K, m_(phi.alt) + 5 Gamma_(phi.alt)]$ without extrapolating beyond $m_(phi.alt) + 5 Gamma_(phi.alt)$ (@sec:xsec).
+ *Production vertex:* Transverse vertex coordinates follow a Gaussian centered on the Run-19 beam spot $(V_x, V_y) = (-0.33, -0.36) thin "cm"$ with width $sigma_(x,y) = 0.10 thin "cm"$. Along the beamline ($V_z$ centered at $-5.45 thin "cm"$), each set comprises two sub-productions: roughly $45%$ generated with $sigma_z = 18.6 thin "cm"$ (matching the narrow di-pion luminous core in @sec:vz_pion) and $55%$ with $sigma_z = 40.0 thin "cm"$ to ensure high statistics in the outer $V_z$ tails prior to reweighting.
+ *Polarized two-kaon decay:* Each $phi.alt$ decays to $K^+ K^-$ uniformly in rest-frame azimuth and with polar angular distribution
  $ (dif N) / (dif (cos theta)) = 3 / 4 (1 - cos^2 theta), $
  where $theta$ is the $K^+$ polar angle relative to the beam axis in the $phi.alt$ rest frame. This $sin^2 theta$ distribution corresponds to transverse vector-meson polarization under $s$-channel helicity conservation (SCHC) at small $p_T$. Because coherent kaons emitted along the beam escape or curl below threshold, the coherent acceptance depends strongly on this angular assumption (@sec:mc_eff, @sec:syst_fixed).
+ *GEANT3 transport and TPC response:* Daughter kaons propagate through the Run-19 STAR detector geometry (`y2019a`) via Starsim/GEANT3—modeling energy loss, multiple Coulomb scattering, hadronic interactions, and $K^plus.minus$ decays in flight—followed by `TpcRS` ionization and electronics response simulation.
+ *Zero-bias TPC mixing and reconstruction:* Simulated TPC pad signals are merged at the ADC level into real Run-19 Au+Au zero-bias events using `StTpcMixerMaker` and reconstructed with the `P2019a` chain (database timestamp `DbV20231208`). Every embedded $phi.alt$ thus experiences real TPC noise, dead sectors, out-of-time pileup tracks, and secondary vertices from the actual Run-19 beam environment.
+ *Truth matching and minitree output:* Reconstructed events are converted to `UPCDst` and summarized into an uncut minitree containing one entry per generated $phi.alt$ (preserving all non-reconstructed decays for the efficiency denominator). Reconstructed tracks are matched to generated $K^+$ and $K^-$ daughters via STAR truth hit association (`idTruth`), and reconstructed pair variables are evaluated only when *both* selected vertex tracks match the two generated kaons.

@tab:mc_samples summarizes the generated and selected event statistics across the 10 production files per set (2 produced at RCF and 8 at OSC with identical generator settings).

#figure(
  kind: table,
  table(columns: (1.1fr, 1.2fr, 1.2fr, 1.2fr, 1.4fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Embedding set], [Generated $p_T^"gen"$ [GeV/$c$]], [$sigma_z = 18.6 thin "cm"$], [$sigma_z = 40 thin "cm"$], [Selected pairs]),
    table.hline(),
    [Coherent set], [0--0.15], [14.8 million], [17.8 million], [137 thousand (coherent)],
    [Wide-range set], [0--1.00], [14.7 million], [17.6 million], [3.6 million (incoherent)],
    table.hline(),
  ),
  caption: [Generated $phi.alt$ event counts in the two embedding sets across both $V_z$ widths, and surviving reconstructed pairs for the coherent and incoherent selections. Applying the intermediate selection ($0.10 < p_T <= 0.30 thin "GeV"\/c$) to the wide-range set yields 123 thousand selected pairs.],
) <tab:mc_samples>

Embedded candidates undergo the exact same kinematic, vertex, multiplicity, and quality selections as data (@sec:candidates): two truth-matched opposite-sign primary tracks forming a two-track vertex, $N_"prim" = 2$ summed across all vertices in the zero-bias event, the region's BBC veto evaluated on the zero-bias trigger bits, $abs(V_z + 5 thin "cm") <= 45 thin "cm"$, $V_r <= 5 thin "cm"$, $N_"fit" >= 21$ (equivalent to $N_"hits" >= 20$, @eq:nhits_cut; plots in this section show $N_"fit"$), $abs(y) < 0.5$, the region's pair-$p_T$ interval, and $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$.
No simulated $dif E slash dif x$ cut is applied.

*Generator truth verification:* Checking the generated rest-frame $cos theta$ distribution against $3\/4 thin (1 - cos^2 theta)$ across the full sample and in split $p_T$ and $abs(y)$ halves (@fig:mc_decay_coh, @fig:mc_decay_incoh) yields $chi^2$ values (for 19 ndf) of $8.5$--$22.2$ in the coherent set and $16.3$--$37.5$ in the wide-range set (where $37.5\/19$ across $7 times 10^6$ events corresponds to tiny sub-per-mille bin fluctuations with zero effect on efficiency).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/decay_angle_coherent.pdf", width: 100%), caption: [Coherent embedding: generated $cos theta$ of the $K^+$ relative to the beam axis in the $phi.alt$ rest frame (all events and lower/upper $p_T^"gen"$ halves) compared with $3\/4 thin (1 - cos^2 theta)$.]) <fig:mc_decay_coh>],
  [#figure(image("../../plots/mc/decay_angle_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_decay_coh for the wide-range (intermediate/incoherent) embedding set.]) <fig:mc_decay_incoh>],
)

== Event-Level Reweighting: Run, ZDC Rate, and Vertex <sec:mc_event_weight>

Every embedded event (numerator and denominator alike) receives an event-environment weight
$ w_"event" = w(r, R_"ZDC") thin w_(V_z)(z_"gen") $
aligning the zero-bias background frames and generated collision vertices with the triggered physics dataset.

=== Run and ZDC Coincidence-Rate Weight $w(r, R_"ZDC")$

Although zero-bias background frames were sampled from the same 6 RHIC fills and 35 good runs as our `zdcmb` physics data, their time profiles differ systematically: `zdcmb` triggers accumulate in proportion to instantaneous luminosity ($prop R_"ZDC"$), whereas zero-bias triggers are clocked uniformly in wall time and therefore over-sample low-rate periods near the end of each fill.
Because higher collision rates add out-of-time pileup tracks that fail $N_"prim" = 2$ and degrade tracking, the full selection efficiency drops by 11% (coherent) and 9% (incoherent) as $R_"ZDC"$ rises from $1.2$ to $5.2 thin "kHz"$ (@fig:mc_eff_rate_coh, @fig:mc_eff_rate_incoh).
Leaving the zero-bias frames unweighted would therefore overestimate the reconstruction efficiency.

While `StTpcMixerMaker` overwrites the event header run ID to `1`, it preserves the fill number and ZDC East, West, and coincidence scaler readings—uniquely identifying the true run number $r$ for every zero-bias event (the $approx 5%$ of zero-bias frames originating from excluded bad runs receive $w(r, R_"ZDC") = 0$).
In 2-D bins of individual run $r$ times $100 thin "Hz"$ slices of $R_"ZDC"$ (@fig:mc_weight_map, covering 99.99% of physics data across $1.35 < R_"ZDC" < 6.6 thin "kHz"$), we define
$ w(r, R_"ZDC") = (N_"data" (r, R_"ZDC") \/ N_"data") / (N_"MC" (r, R_"ZDC") \/ N_"MC"). $

- *Closure and independent rate checks:* Before reweighting, $10.7%$, $6.8%$, and $11.8%$ of coherent embedding frames are misdistributed relative to data in $R_"ZDC"$, fill, and run, respectively (half the $L_1$ distance $1\/2 sum abs(hat(p)_i - hat(q)_i)$; wide-range values are $0.4$--$0.6$ points smaller). Applying $w(r, R_"ZDC")$ brings rate, fill, and run into exact agreement by construction (@fig:mc_weight_closure to @fig:mc_weight_closure_run) while retaining an effective statistical size $n_"eff" = (sum w)^2 \/ sum w^2 = 0.84 N$. Better still, on two variables *not* used in defining the weight—the ZDC East and West singles rates—the misplaced fraction drops from $9.7%$ and $8.0%$ down to $1.4%$ (@fig:mc_weights_east, @fig:mc_weights_west).
- *Comparison with simpler 1-D weightings:* Weighting in $R_"ZDC"$ alone, $("fill", R_"ZDC")$, or run $r$ alone fails to align run state and within-run luminosity decay simultaneously (@fig:mc_weights_misplaced, @fig:mc_weights_misplaced_incoh; small $0.2$--$0.5%$ non-zero bars for $w(r, R_"ZDC")$ in those summary plots simply reflect applying $w_(V_z)$ and $w_(p_T)$ alongside $w(r, R_"ZDC")$). Across all five weightings (@tab:mc_weightings), full-selection efficiencies shift by at most $0.76%$ (unweighted) and $0.09$--$0.33%$ (1-D weightings); because the 1-D alternatives fail closure by construction, $w(r, R_"ZDC")$ is fixed without an extra systematic variation (@sec:syst_fixed).

#figure(
  kind: table,
  table(columns: (1.2fr, 1.3fr, 1.3fr, 1.3fr, 1.3fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Event weighting], [Coherent, 2-track vertex], [Coherent, full selection], [Incoherent, 2-track vertex], [Incoherent, full selection]),
    table.hline(),
    [Unweighted], [0.9600 ($+0.56%$)], [0.8006 ($+0.76%$)], [26.185 ($+0.46%$)], [21.238 ($+0.57%$)],
    [$w(R_"ZDC")$], [0.9565 ($+0.20%$)], [0.7972 ($+0.33%$)], [26.114 ($+0.19%$)], [21.166 ($+0.23%$)],
    [$w("fill", R_"ZDC")$], [0.9562 ($+0.17%$)], [0.7962 ($+0.21%$)], [26.096 ($+0.12%$)], [21.137 ($+0.09%$)],
    [$w(r)$], [0.9560 ($+0.14%$)], [0.7964 ($+0.23%$)], [26.101 ($+0.14%$)], [21.152 ($+0.16%$)],
    [$w(r, R_"ZDC")$ (nominal)], [0.9546], [0.7946], [26.065], [21.118],
    table.hline(),
  ),
  caption: [Embedding efficiencies (in percent) at the two-track-vertex stage and after full selection under five event-weighting schemes, showing relative shifts against the nominal 2-D weight $w(r, R_"ZDC")$.],
) <tab:mc_weightings>

#figure(image("../../plots/mc/run_zdc_weight_coherent.pdf", width: 75%), caption: [Two-dimensional event weight map $w(r, R_"ZDC")$ for the coherent embedding across runs (chronological columns) and $100 thin "Hz"$ bins of $R_"ZDC"$ (white cells have zero MC entries).]) <fig:mc_weight_map>
#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/weight_closure_rate.pdf", width: 100%), caption: [Ratio of embedding to data versus ZDC coincidence rate $R_"ZDC"$ before (open) and after (filled) applying $w(r, R_"ZDC")$.]) <fig:mc_weight_closure>],
  [#figure(image("../../plots/mc/weight_closure_fill.pdf", width: 100%), caption: [Same as @fig:mc_weight_closure versus RHIC fill number.]) <fig:mc_weight_closure_fill>],
  [#figure(image("../../plots/mc/weight_closure_run.pdf", width: 100%), caption: [Same as @fig:mc_weight_closure versus run index.]) <fig:mc_weight_closure_run>],
  [#figure(image("../../plots/mc/weights_misplaced_coherent.pdf", width: 100%), caption: [Coherent embedding: misplaced fraction ($1\/2 thin L_1$ distance vs. data) across five scaler/run variables for the five tested event weightings.]) <fig:mc_weights_misplaced>],
  [#figure(image("../../plots/mc/weights_misplaced_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_weights_misplaced for the wide-range embedding.]) <fig:mc_weights_misplaced_incoh>],
  [#figure(image("../../plots/mc/weights_closure_east_coherent.pdf", width: 100%), caption: [Coherent embedding-to-data ratio versus ZDC East singles rate (not used in defining the weight) before and after $w(r, R_"ZDC")$.]) <fig:mc_weights_east>],
  [#figure(image("../../plots/mc/weights_closure_west_coherent.pdf", width: 100%), caption: [Same as @fig:mc_weights_east for the ZDC West singles rate.]) <fig:mc_weights_west>],
  [#figure(image("../../plots/mc/efficiency_rate_coherent.pdf", width: 100%), caption: [Full coherent selection efficiency in MC embedding versus ZDC coincidence rate $R_"ZDC"$.]) <fig:mc_eff_rate_coh>],
  [#figure(image("../../plots/mc/efficiency_rate_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_rate_coh for the incoherent selection.]) <fig:mc_eff_rate_incoh>],
)

=== Longitudinal Luminous-Region Weight $w_(V_z)(z_"gen")$ <sec:mc_vz_input>

After pileup weighting (@sec:pileup), data yields represent pure in-time collisions distributed along the double-Gaussian luminous profile $f_"lum" (z)$ measured from TOF-matched coherent di-pions (@sec:vz_pion).
Because the coherent $phi.alt$ efficiency drops by $approx 40%$ from the center of the TPC ($0.87%$) to the edges of the $plus.minus 45 thin "cm"$ vertex window ($0.52$--$0.55%$, as near-threshold kaons exit the endcaps with fewer pad rows; @fig:mc_eff_vz_coh, whereas incoherent efficiency is nearly flat, @fig:mc_eff_vz_incoh), matching the true in-time $V_z$ profile is essential.

Rather than tuning $V_z$ to the sparse $phi.alt$ data, we reweight the generated mixture of narrow ($sigma_z = 18.6 thin "cm"$, fraction $f_"narrow" approx 0.45$) and wide ($sigma_z = 40.0 thin "cm"$) MC sub-productions,
$ g_"MC" (z) = f_"narrow" G(z; -5.45, 18.6) + (1 - f_"narrow") G(z; -5.45, 40.0) quad (z "in cm"), $
directly to $f_"lum" (z)$ via the continuous mixture ratio
$ w_(V_z)(z_"gen") = f_"lum" (z_"gen") / g_"MC" (z_"gen"). $
Dividing by the combined mixture density $g_"MC"$ prevents large weight spikes in the outer tails of the $18.6 thin "cm"$ sub-sample, yielding $n_"eff" = 0.965 N$ and closure within $0.8%$ (coherent) and $0.5%$ (incoherent) across $abs(V_z + 5 thin "cm") <= 45 thin "cm"$ (@fig:mc_vz_weight to @fig:mc_vz_closure).
All MC efficiencies are defined for $abs(z_"gen" + 5 thin "cm") <= 45 thin "cm"$, while the fraction of the luminous diamond outside this window is accounted for by $epsilon_(V_z)$ (@sec:vz_nominal).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/vz_generated_coherent.pdf", width: 100%), caption: [Generated $V_z$ components ($sigma_z = 18.6$ and $40 thin "cm"$), their unweighted sum, the target in-time di-pion profile $f_"lum"$, and the reweighted MC distribution (dashed lines mark $-50$ and $+40 thin "cm"$).]) <fig:mc_vz_weight>],
  [#figure(image("../../plots/mc/vz_weight.pdf", width: 100%), caption: [Longitudinal vertex weight function $w_(V_z)(z_"gen")$ for both embedding sets.]) <fig:mc_vz_weight_fn>],
  [#figure(image("../../plots/mc/vz_closure.pdf", width: 100%), caption: [Ratio of reweighted generated $V_z$ to the target luminous profile $f_"lum"$.]) <fig:mc_vz_closure>],
  [#figure(image("../../plots/mc/efficiency_vz_coherent.pdf", width: 100%), caption: [Coherent selection efficiency versus generated vertex position $z_"gen"$.]) <fig:mc_eff_vz_coh>],
  [#figure(image("../../plots/mc/efficiency_vz_incoherent.pdf", width: 100%), caption: [Incoherent selection efficiency versus generated vertex position $z_"gen"$.]) <fig:mc_eff_vz_incoh>],
)

== Validation of Reconstructed Embedding against Data <sec:mc_validation>

Before using the embedding to correct yields, we compare fully weighted MC distributions (@eq:mc_weight, including the $p_T^"gen"$ weights derived in @sec:mc_shapes and normalized to data area) against pileup-weighted ULS mass-window candidates in data ($44$ weighted coherent pairs and $362$ weighted incoherent pairs, which include $approx 12%$ smooth continuum background under the peak; quoted $chi^2$ values use data statistical errors).

=== Reconstructed $M_(K K)$ Line Shape, Energy-Loss Shift, and Resolution

In the coherent region, two competing low-momentum effects sculpt the reconstructed $M_(K K)$ peak away from a symmetric Voigtian (@fig:mc_mass_shape to @fig:mc_mass_reco):
- *Threshold acceptance bias ($+4.3 thin "MeV"\/c^2$):* Because tracking efficiency rises steeply with daughter momentum near $127 thin "MeV"\/c$, decays from the upper side of the natural $phi.alt$ Breit-Wigner are reconstructed preferentially, shifting the mean *generated* mass of surviving coherent pairs from $1019.2$ to $1023.5 thin "MeV"\/c^2$.
- *Material ionization loss ($-5.4 thin "MeV"\/c^2$):* Slow kaons lose energy traversing the beam pipe and inner TPC material before reaching the active gas, shifting reconstructed minus generated mass by $-5.4 thin "MeV"\/c^2$ on average ($"RMS" = 4.1 thin "MeV"\/c^2$).

Combining both effects places the mean reconstructed coherent MC mass at $1018.1 thin "MeV"\/c^2$—matching the downward-shifted coherent data peak ($1018.1 plus.minus 1.6 thin "MeV"\/c^2$ in @sec:yield_fit), whereas for faster incoherent kaons acceptance is flat across mass and the net shift is negligible ($-0.1 thin "MeV"\/c^2$, $"RMS" = 2.2 thin "MeV"\/c^2$; @fig:mc_mass_shift_incoh).

Fitting the reconstructed MC mass histogram directly to the data spectrum as a signal template with a single free mass offset (@fig:mc_template_fit, @fig:mc_template_fit_incoh) quantitatively validates both the simulated energy loss and momentum resolution:
- The best-fit peak shift between MC and data is $+0.8^(+1.0)_(-1.1) thin "MeV"\/c^2$ (coherent) and $+0.2 plus.minus 0.2 thin "MeV"\/c^2$ (incoherent)—consistent with zero within $1 sigma$, confirming that near-threshold kaon energy loss and turn-on momentum are accurately modeled.
- The MC template matches or outperforms the free-width Voigtian with one fewer parameter ($chi^2\/"ndf" = 34.9\/35$ vs. $39.7\/34$ in coherent; $119.0\/135$ vs. $118.7\/134$ in incoherent) and gives consistent signal yields ($39.3 plus.minus 10.2$ vs. $37.5 plus.minus 12.5$ coherent; $322.2 plus.minus 18.6$ vs. $324.2 plus.minus 19.0$ incoherent).
- Convolving the MC template with extra Gaussian smearing $sigma_"extra"$ monotonically worsens $-2 ln L$ from zero smearing onward ($Delta (-2 ln L) = 1$ at $sigma_"extra" approx 2.6$ and $0.9 thin "MeV"\/c^2$; @fig:mc_smear_coh, @fig:mc_smear_incoh), showing no underestimated detector resolution.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/mass_generated_coherent.pdf", width: 100%), caption: [Coherent embedding: generated $phi.alt$ mass for all generated decays versus decays surviving full reconstruction, illustrating high-mass threshold selection.]) <fig:mc_mass_shape>],
  [#figure(image("../../plots/mc/mass_shift_coherent.pdf", width: 100%), caption: [Coherent embedding: reconstructed minus generated mass $M_(K K) - m$ of selected pairs.]) <fig:mc_mass_shift>],
  [#figure(image("../../plots/mc/mass_reconstructed_coherent.pdf", width: 100%), caption: [Coherent embedding: generated versus reconstructed mass distributions prior to the $1.00$--$1.04 thin "GeV"\/c^2$ window cut (dashed lines).]) <fig:mc_mass_reco>],
  [#figure(image("../../plots/mc/mass_template_fit_coherent.pdf", width: 100%), caption: [Coherent data mass spectrum fitted with the free-width Voigtian versus the MC embedding mass template.]) <fig:mc_template_fit>],
  [#figure(image("../../plots/mc/mass_smearing_scan_coherent.pdf", width: 100%), caption: [Coherent sample: profile likelihood change $Delta(-2 ln L)$ when convolving the MC mass template with extra Gaussian width $sigma_"extra"$.]) <fig:mc_smear_coh>],
  [#figure(image("../../plots/mc/mass_smearing_scan_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_smear_coh for the incoherent sample.]) <fig:mc_smear_incoh>],
  [#figure(image("../../plots/mc/mass_shift_incoherent.pdf", width: 100%), caption: [Incoherent embedding: reconstructed minus generated mass $M_(K K) - m$ of selected pairs.]) <fig:mc_mass_shift_incoh>],
  [#figure(image("../../plots/mc/mass_template_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_template_fit for the incoherent data mass spectrum.]) <fig:mc_template_fit_incoh>],
)

=== Single-Track Quality, Daughter Kinematics, Radial Vertex, and Event Rates

Comparing single-track, vertex, and event variables between data and weighted MC (@fig:mc_hits_coh to @fig:mc_vz_selected_incoh) shows consistent agreement across all quantities that enter the acceptance:
- *Daughter $p_T$ and $eta$:* Single-kaon transverse momenta agree closely in both regions ($chi^2\/"ndf" = 8.5\/9$ coherent, $24.0\/17$ incoherent), as does incoherent kaon $eta$ ($7.2\/18$). Coherent kaon $eta$ gives $27.5\/18$, reflecting a $1.6 sigma$ statistical fluctuation toward $y > 0$ in the 54 coherent candidates (mean $eta = 0.24 plus.minus 0.09$ in data vs. $0.09$ in flat-$y$ MC, consistent with the flat $dif sigma \/ dif y$ result in @sec:mc_shape_y).
- *TPC fit points ($N_"fit"$) and $dif E slash dif x$ hits:* $N_"fit"$ shapes match well ($9.2\/18$ coherent, $30.7\/27$ incoherent), with small $approx 1.5$-hit offsets in the means ($33.1 plus.minus 0.9$ data vs. $31.6$ MC in coherent; $50.4 plus.minus 0.5$ vs. $51.9$ in incoherent). Because `StMinuitVertexFinder` already enforces 20 global fit points on two-track vertices, lowering the cut to $N_"hits" >= 15$ adds *zero* data pairs in $15 <= N_"hits" <= 19$ ($0.03%$ in MC; @fig:mc_minhits_coh, @fig:mc_minhits_incoh), making our nominal $N_"hits" >= 20$ efficiency $> 99.9%$ after vertexing and completely insensitive to a 1.5-hit mean shift (tested directly by varying $N_"hits"$ to 15 and 25 in @sec:syst_nhits). Differences in $dif E slash dif x$ hit counts ($27.0$ vs. $23.2$ coherent; $46.2$ vs. $47.5$ incoherent) have zero impact because no $dif E slash dif x$-hit cut or MC $dif E slash dif x$ value is used.
- *Transverse vertex radius $V_r$:* Relaxing $V_r <= 5 thin "cm"$ (@fig:mc_vr_coh, @fig:mc_vr_incoh), sideband-subtracted data and MC agree both inside the $3 < V_r <= 5 thin "cm"$ ring tested by our `vr3` systematic variation ($(17 plus.minus 6)%$ data vs. $15.9%$ MC in coherent; $(6.1 plus.minus 1.3)%$ vs. $5.3%$ in incoherent) and in the $5 < V_r <= 10 thin "cm"$ tail rejected by the nominal cut ($2.2%$ data vs. $2.2%$ MC in incoherent; $1.7$ pairs or $4%$ vs. $3.0%$ in coherent).
- *Post-selection ZDC rates and $V_z$:* Even though $w(r, R_"ZDC")$ and $w_(V_z)$ are calibrated prior to selection, the surviving MC pairs reproduce the ZDC coincidence and East/West singles rates of selected data pairs (@fig:mc_zdc_selected to @fig:mc_zdc_west_incoh; e.g. $chevron.l R_"ZDC" chevron.r = 3.07 plus.minus 0.03$ vs. $3.09 thin "kHz"$ in incoherent, where 26 units of $chi^2\/"ndf" = 33\/8$ come from a single tail bin with 1 observed vs. 5.5 expected pairs) as well as the reconstructed $V_z$ profiles ($chi^2\/"ndf" = 24.6\/17$ coherent, $19.2\/17$ incoherent; @fig:mc_vz_selected_coh, @fig:mc_vz_selected_incoh), jointly validating the data pileup weights, MC vertex weights, and simulated $V_z$ efficiency curve.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/kaon_nhits_fit_coherent.pdf", width: 100%), caption: [Coherent sample: daughter $N_"fit"$ in pileup-weighted mass-window data versus weighted MC embedding.]) <fig:mc_hits_coh>],
  [#figure(image("../../plots/mc/kaon_nhits_dedx_coherent.pdf", width: 100%), caption: [Coherent sample: number of TPC $dif E slash dif x$ hits per daughter track.]) <fig:mc_dedx_coh>],
  [#figure(image("../../plots/mc/kaon_pt_coherent.pdf", width: 100%), caption: [Coherent sample: single-kaon transverse momentum.]) <fig:mc_kaon_pt_coh>],
  [#figure(image("../../plots/mc/kaon_eta_coherent.pdf", width: 100%), caption: [Coherent sample: single-kaon pseudorapidity $eta$.]) <fig:mc_kaon_eta_coh>],
  [#figure(image("../../plots/mc/kaon_nhits_fit_incoherent.pdf", width: 100%), caption: [Incoherent sample: daughter $N_"fit"$ in pileup-weighted mass-window data versus weighted MC embedding.]) <fig:mc_hits_incoh>],
  [#figure(image("../../plots/mc/kaon_nhits_dedx_incoherent.pdf", width: 100%), caption: [Incoherent sample: number of TPC $dif E slash dif x$ hits per daughter track.]) <fig:mc_dedx_incoh>],
  [#figure(image("../../plots/mc/kaon_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: single-kaon transverse momentum.]) <fig:mc_kaon_pt_incoh>],
  [#figure(image("../../plots/mc/kaon_eta_incoherent.pdf", width: 100%), caption: [Incoherent sample: single-kaon pseudorapidity $eta$.]) <fig:mc_kaon_eta_incoh>],
  [#figure(image("../../plots/mc/min_hits_coherent.pdf", width: 100%), caption: [Coherent sample: smaller $N_"hits"$ of the two daughters with the data cut lowered to 15 versus uncut MC embedding.]) <fig:mc_minhits_coh>],
  [#figure(image("../../plots/mc/min_hits_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_minhits_coh for the incoherent sample.]) <fig:mc_minhits_incoh>],
  [#figure(image("../../plots/mc/vr_data_coherent.pdf", width: 100%), caption: [Coherent sample: sideband-subtracted $V_r$ distribution without the $V_r$ cut versus weighted MC (normalized inside $V_r <= 5 thin "cm"$; dashed lines at $3$ and $5 thin "cm"$).]) <fig:mc_vr_coh>],
  [#figure(image("../../plots/mc/vr_data_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_vr_coh for the incoherent sample.]) <fig:mc_vr_incoh>],
  [#figure(image("../../plots/mc/zdc_rate_coherent.pdf", width: 100%), caption: [ZDC coincidence rate $R_"ZDC"$ of selected coherent candidates in data and weighted MC.]) <fig:mc_zdc_selected>],
  [#figure(image("../../plots/mc/zdc_rate_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_zdc_selected for selected incoherent candidates.]) <fig:mc_zdc_selected_incoh>],
  [#figure(image("../../plots/mc/zdc_east_coherent.pdf", width: 100%), caption: [ZDC East singles rate of selected coherent candidates.]) <fig:mc_zdc_east_coh>],
  [#figure(image("../../plots/mc/zdc_west_coherent.pdf", width: 100%), caption: [ZDC West singles rate of selected coherent candidates.]) <fig:mc_zdc_west_coh>],
  [#figure(image("../../plots/mc/zdc_east_incoherent.pdf", width: 100%), caption: [ZDC East singles rate of selected incoherent candidates.]) <fig:mc_zdc_east_incoh>],
  [#figure(image("../../plots/mc/zdc_west_incoherent.pdf", width: 100%), caption: [ZDC West singles rate of selected incoherent candidates.]) <fig:mc_zdc_west_incoh>],
  [#figure(image("../../plots/mc/vz_selected_coherent.pdf", width: 100%), caption: [Reconstructed $V_z$ of selected coherent candidates in pileup-weighted data versus weighted MC.]) <fig:mc_vz_selected_coh>],
  [#figure(image("../../plots/mc/vz_selected_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_vz_selected_coh for selected incoherent candidates.]) <fig:mc_vz_selected_incoh>],
)

== Generated Kinematic Spectra ($w_(p_T)$ and Rapidity) <sec:mc_shapes>

Because MC events are generated flat in $p_T^"gen"$ and $y^"gen"$ whereas efficiency varies across finite bins (and across the full $p_T$ range integrated into $dif sigma \/ dif y$), we reweight $p_T^"gen"$ in each region using data-driven physical shapes.

=== Coherent Region: Nuclear Form-Factor Shape from Coherent $rho^0$ <sec:mc_shape_coh>

With only 39 signal pairs, the coherent $phi.alt$ sample cannot resolve the fine low-$p_T$ interference dip on its own.
However, in coherent photoproduction the photon--dipole state couples coherently to the entire gold nucleus, so the coherent peak shape is governed by the gold nuclear form factor and photon transverse-momentum spectrum—both universal across vector-meson species.
We therefore extract the nominal coherent $p_T$ weight from high-statistics in-time (TOF-matched, LS-subtracted) coherent $rho^0 -> pi^+ pi^-$ events passing the coherent $phi.alt$ event cuts at $abs(y_(pi pi)) < 0.5$ (where daughter pions carry $270$--$450 thin "MeV"\/c$, making acceptance and resolution distortions across $0$--$0.10 thin "GeV"\/c$ small compared with the nuclear slope).

After fixing the small incoherent tail ($2.9%$ below $0.10 thin "GeV"\/c$) via an exponential fit $p_T e^(-b_"incoh" p_T^2)$ across $0.25 < p_T^(pi pi) < 0.60 thin "GeV"\/c$ ($b_"incoh" = 5.9 thin ("GeV"\/c)^(-2)$), we fit $0 <= p_T^(pi pi) <= 0.10 thin "GeV"\/c$ (@fig:mc_rho_pt) with
$ (dif N) / (dif p_T) prop p_T thin e^(-b thin p_T^2) thin [1 - c thin e^(-p_T^2 \/ (2 s^2))], $ <eq:rho_shape>
where $b$ is the nuclear exponential slope and $(c, s)$ parameterize the destructive interference dip near $p_T -> 0$ between the two oppositely moving gold nuclei acting as photon emitter and target.
The fit ($chi^2\/"ndf" = 47.9\/36$) yields
$ b = 410.6 plus.minus 4.6 thin ("GeV"\/c)^(-2), wide c = 0.914 plus.minus 0.007, wide s = 20.5 plus.minus 0.5 thin "MeV"\/c $ <eq:rho_shape_result>
(varying the upper fit bound to $0.08$ or $0.12 thin "GeV"\/c$ shifts $b$ to $430$ or $399$ and $s$ to $21.8$ or $19.7 thin "MeV"\/c$).
Evaluating @eq:rho_shape at $p_T^"gen"$ across $[0, 0.15] thin "GeV"\/c$ defines $w_(p_T)$ (@fig:mc_gen_pt_coh; the $0.10$--$0.15 thin "GeV"\/c$ overflow carries just $approx 2%$ of the weight).

*Direct check against coherent $phi.alt$ data:* Scanning $b$ (at fixed $c, s$) by comparing reconstructed weighted MC against sideband-subtracted coherent $phi.alt$ yields across ten $10 thin "MeV"\/c$ bins (@fig:mc_coh_scan, @fig:mc_coh_check) gives a best-fit $phi.alt$ slope of $b = 385^(+96)_(-86) thin ("GeV"\/c)^(-2)$, completely consistent with the $rho^0$ slope $b = 411$ ($chi^2\/"ndf" = 7.1\/9$; STARlight gives $8.6\/9$, raw $rho^0$ histogram $7.5\/9$, whereas unweighted flat $p_T^"gen"$ is strongly disfavored at $21.3\/9$).
We use $b = 385 thin ("GeV"\/c)^(-2)$ as the coherent $p_T$-shape systematic variation (@sec:syst_generated).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/pt_shape_rho_coherent.pdf", width: 100%), caption: [In-time LS-subtracted $rho^0$ pair-$p_T$ spectrum fitted with @eq:rho_shape plus fixed incoherent tail (dotted curve omits the low-$p_T$ interference factor).]) <fig:mc_rho_pt>],
  [#figure(image("../../plots/mc/generated_pt_coherent.pdf", width: 100%), caption: [Generated coherent $phi.alt$ $p_T^"gen"$ distribution before and after applying $w_(p_T)$ (dashed line marks $0.10 thin "GeV"\/c$).]) <fig:mc_gen_pt_coh>],
  [#figure(image("../../plots/mc/pt_shape_chi2_coherent.pdf", width: 100%), caption: [$chi^2$ scan of reconstructed coherent MC against coherent $phi.alt$ data as a function of nuclear slope $b$ (shaded band: $chi^2_"min" + 1$).]) <fig:mc_coh_scan>],
  [#figure(image("../../plots/mc/pt_shape_check_coherent.pdf", width: 100%), caption: [Coherent $phi.alt$ data in ten $10 thin "MeV"\/c$ bins compared with reconstructed MC under four $p_T^"gen"$ shapes: nominal $rho^0$ fit, $phi.alt$-scan minimum, STARlight, and unweighted flat $p_T$.]) <fig:mc_coh_check>],
)

=== Incoherent Region: Slope Extracted Directly from $phi.alt$ Data <sec:mc_shape_incoh>

Unlike coherent nuclear scattering, incoherent photoproduction scatters off a single nucleon, where the $t$-slope depends on the transverse size of the $q overline(q)$ dipole—a meson-dependent quantity known from HERA to be flatter for the smaller $s overline(s)$ $phi.alt$ than for the $rho^0$.
(Indeed, an exponential fit to incoherent $rho^0$ data in @fig:mc_rho_pt_incoh gives a poor fit, $b = 3.84 plus.minus 0.05 thin ("GeV"\/c)^(-2)$ with $chi^2\/"ndf" = 291\/118$, and is shown purely for reference; it never enters any $phi.alt$ result or systematic uncertainty.)

Because the incoherent $phi.alt$ sample contains 320 signal pairs, it determines its own exponential slope directly: we weight embedded events by
$ (dif N) / (dif p_T) prop p_T thin e^(-b thin p_T^2) $ <eq:incoh_shape>
(together with $w_"event"$ and $w_"PID"$) and scan $b$ against the seven sideband-subtracted incoherent $phi.alt$ $p_T$ bins (@fig:mc_incoh_scan, @fig:mc_incoh_check).
The $chi^2$ minimum occurs at
$ b = 3.39 thin ("GeV"\/c)^(-2) quad (1 sigma "interval:" thick 3.08 < b < 3.71 thin ("GeV"\/c)^(-2), thick chi^2\/"ndf" = 1.6\/5), $
compared with $49.4\/6$ for flat $p_T^"gen"$ (@fig:mc_gen_pt_incoh) and matching the final 13-point combined-fit slope ($b = 3.33 plus.minus 0.29$, @eq:joint_result).
The $plus.minus 1 sigma$ bounds ($3.08$ and $3.71 thin ("GeV"\/c)^(-2)$) define the incoherent $p_T$-shape systematic variations (@sec:syst_generated).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/pt_shape_chi2_incoherent.pdf", width: 100%), caption: [$chi^2$ scan of reconstructed incoherent MC against the seven incoherent $phi.alt$ data bins versus slope $b$ (shaded band: $chi^2_"min" + 1$).]) <fig:mc_incoh_scan>],
  [#figure(image("../../plots/mc/pt_shape_incoherent.pdf", width: 100%), caption: [Incoherent $phi.alt$ data across the seven analysis bins compared with reconstructed MC using the fitted slope $b = 3.39$ versus flat $p_T^"gen"$.]) <fig:mc_incoh_check>],
  [#figure(image("../../plots/mc/pt_shape_rho_incoherent.pdf", width: 100%), caption: [Reference $rho^0$ pair-$p_T$ spectrum fitted across $0.30$--$0.90 thin "GeV"\/c$ (not used in the $phi.alt$ analysis).]) <fig:mc_rho_pt_incoh>],
  [#figure(image("../../plots/mc/generated_pt_incoherent.pdf", width: 100%), caption: [Generated wide-range $phi.alt$ $p_T^"gen"$ distribution before and after weighting with $b = 3.39 thin ("GeV"\/c)^(-2)$.]) <fig:mc_gen_pt_incoh>],
)

=== Intermediate Region: Non-Circular 11-Point Combined Reference Spectrum <sec:mc_shape_intermediate>

Across $0.10 < p_T <= 0.30 thin "GeV"\/c$, coherent diffraction falls steeply while incoherent production takes over.
To specify their relative normalization without circularly using the two intermediate data points being corrected, we fit the two-component model of @eq:joint_model exclusively to the *11 outer points* (4 coherent + 7 incoherent), obtaining a frozen reference spectrum $D_11 (t)$ in $t = p_T^2$ ($R_"WS" = 7.204 thin "fm"$, $rho^0$ interference parameters $c, s$, and exponential incoherent slope $b = 3.395 thin ("GeV"\/c)^(-2)$).
Including the $p_T -> p_T^2$ Jacobian on flat-$p_T^"gen"$ MC gives the nominal intermediate weight and initial unfolding prior (@fig:mc_prior_intermediate):
$ w_(p_T)(p_T^"gen") prop 2 p_T^"gen" thin D_11 ((p_T^"gen")^2). $ <eq:intermediate_weight>

This 11-point reference remains frozen when all 13 points are fitted in @sec:joint_fit.
Replacing the exponential incoherent term in $D_11 (t)$ with the 11-point dipole fit ($Q_0^2 = 0.791 thin ("GeV"\/c)^2$) and rebuilding the MC weights, feed-in fractions, and response matrix defines the intermediate $p_T$-shape systematic uncertainty (@sec:syst_generated; folded against the two data bins, $D_11$ gives $chi^2\/"ndf" = 1.55\/1$ vs. $2.34\/1$ for flat $p_T$, while a zero-ndf two-bin exponential slope scan minimizing at $b = 16.75 thin ("GeV"\/c)^(-2)$ serves as an auxiliary stability check).

#figure(image("../../plots/intermediate/prior_pt.pdf", width: 65%), caption: [Generated $phi.alt$ $p_T$ prior from the frozen 11-point reference fit (unit-normalized over $0 < p_T <= 1.0 thin "GeV"\/c$, zoomed to $0.10 < p_T <= 0.30 thin "GeV"\/c$) showing coherent and incoherent components.]) <fig:mc_prior_intermediate>

=== Rapidity Shape and How $w_(p_T)$ Affects $p_T$ vs. $y$ Projections <sec:mc_shape_y>

Across one unit of mid-rapidity ($abs(y) < 0.5$), UPC photoproduction varies slowly, so we keep the flat generated rapidity profile ($w_y equiv 1$).
Fitting the measured $dif sigma \/ dif y$ spectra to $N (1 + a y^2)$ (@fig:mc_yshape_coh, @fig:mc_yshape_incoh) confirms flatness within uncertainties: $a = -1.24 plus.minus 2.30$ in coherent ($chi^2\/"ndf" = 2.3\/2$ for a constant) and $a = +0.74 plus.minus 0.98$ in incoherent ($0.65\/4$ for a constant).
Because neither quadratic curvature differs significantly from zero, reweighting to $1 + a y^2$ is kept as a diagnostic check rather than an assigned systematic (@sec:syst_generated).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/y_shape_coherent.pdf", width: 100%), caption: [Measured coherent $dif sigma \/ dif y$ fitted with a constant and with $N (1 + a y^2)$.]) <fig:mc_yshape_coh>],
  [#figure(image("../../plots/mc/y_shape_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_yshape_coh for incoherent $dif sigma \/ dif y$.]) <fig:mc_yshape_incoh>],
)

==== Differential Sensitivity of $p_T$ vs. $y$ Projections to $w_(p_T)$ <sec:mc_shape_projections>

Varying the generated $p_T$ slope affects $p_T$ bins and $y$ bins very differently:
- *Narrow $p_T$ bins are nearly insensitive:* Within a single $p_T$ bin (width $<< 1\/sqrt(b)$ in incoherent, and unfolded in coherent), reweighting $p_T^"gen"$ shifts the integrated incoherent $p_T$ sum by only $minus.plus 0.3%$ and individual $p_T$ bins by $< 0.5%$ (@tab:syst_pt).
- *Rapidity bins integrate across a steep $p_T$-efficiency gradient:* Each $y$ bin integrates over the entire region's $p_T$ span, across which incoherent efficiency climbs fourfold (from $9.4%$ to $38.2%$). Shifting the incoherent slope between $3.08$ and $3.71 thin ("GeV"\/c)^(-2)$ therefore moves every incoherent $dif sigma \/ dif y$ bin by $minus.plus 2.8$--$3.0%$ ($0.5$--$0.8%$ in coherent $y$ bins under $b = 411 -> 385$), an intrinsic projection uncertainty that 1-D unfolding in $y$ cannot remove (@tab:syst_pt).

== Acceptance and Reconstruction Efficiency <sec:mc_eff>

In any 1-D analysis bin of $p_T$ or $y$, the bin-by-bin MC efficiency ratio is defined as
$ epsilon_"bin" = (sum_("selected in recon. bin") w_"MC") / (sum_("generated in true bin") w_"MC"), $ <eq:mc_eff>
where the denominator sums generated $phi.alt$ decays inside the fiducial vertex window $abs(z_"gen" + 5 thin "cm") <= 45 thin "cm"$ and fiducial kinematic partner range ($abs(y^"gen") < 0.5$ for $p_T$ bins, or the region's $p_T^"gen"$ interval for $y$ bins), while the numerator sums truth-matched pairs reconstructed in that bin (including net bin-to-bin migration, addressed in @sec:mc_correction, and including $w_"PID"$ for intermediate and incoherent pairs).
With all weights applied, the effective MC statistical sizes ($0.42 N$ coherent, $0.70 N$ wide-range; e.g. $76,000$ effective selected coherent pairs) keep relative MC statistical errors below $1%$ in every bin.

@tab:mc_cutflow breaks down the sequential survival fractions, @fig:mc_eff_coh to @fig:mc_eff2d_incoh plot the 1-D and 2-D efficiencies, and @tab:mc_eff tabulates $epsilon_"bin"$ across coherent and incoherent bins (intermediate values appear in @sec:mc_intermediate_correction).

#figure(
  kind: table,
  table(columns: (2fr, 1fr, 1fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([Sequential requirement], [Coherent], [Incoherent]),
    table.hline(),
    [Both daughter kaons reconstructed as primary tracks], [0.0100], [0.2735],
    [Matched to the same primary vertex], [0.9966], [0.9997],
    [Signal vertex has exactly two primary tracks], [0.9542], [0.9533],
    [$N_"prim" = 2$ across all vertices in the event], [0.8746], [0.8660],
    [BBC veto evaluated on zero-bias background frame], [0.9974], [0.9994],
    [Both tracks $N_"hits" >= 20$ ($N_"fit" >= 21$)], [0.9990], [0.9994],
    [Reconstructed $abs(V_z + 5 thin "cm") <= 45 thin "cm"$], [0.9978], [0.9988],
    [Reconstructed $V_r <= 5 thin "cm"$], [0.9702], [0.9779],
    [Reconstructed pair $y$ and $p_T$ inside region], [0.9894], [0.9857],
    [Reconstructed mass inside $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$], [0.9972], [0.9822],
    [Kaon PID ($w_"PID"$ in MC; external factor in coherent)], [from data], [0.9906],
    table.hline(stroke: 0.5pt),
    [Combined MC efficiency], [0.00795], [0.2112],
    table.hline(),
  ),
  caption: [Step-by-step relative survival fractions in weighted MC embedding for $phi.alt$ generated inside $abs(z_"gen" + 5 thin "cm") <= 45 thin "cm"$, $abs(y^"gen") < 0.5$, and each sample's $p_T^"gen"$ interval.],
) <tab:mc_cutflow>

Several physical features stand out in @tab:mc_cutflow and @tab:mc_eff:
- *Near-threshold tracking dominates the loss:* Reconstructing both soft kaons accounts for virtually the entire inefficiency ($1.00%$ survival in coherent, $27.35%$ in incoherent). Once both tracks exist, all subsequent cuts combined retain $79%$ (coherent) and $77%$ (incoherent), where the single largest remaining loss ($approx 13%$ at $N_"prim" = 2$) comes directly from real zero-bias TPC data rather than GEANT simulation. Notably, evaluating the BBC veto on zero-bias frames removes $<= 0.26%$, independently confirming that random pileup BBC vetoes are negligible (@sec:bbc_incoh).
- *Kinematics of the $0.80%$ coherent efficiency:* At $y = 0$ and $p_T approx 0$, daughters carry only $p approx 127 thin "MeV"\/c$ and fail to reach 20 pad rows, so coherent efficiency dips near $y = 0$ ($0.51%$ in $abs(y) < 0.25$) and doubles at $0.25 < abs(y) < 0.50$ ($0.99%$ and $1.22%$) where longitudinal boost increases total momentum (@fig:mc_eff_coh_y). The $23%$ excess at $y > 0$ ($1.22%$) over $y < 0$ ($0.99%$) arises directly from the eastward shift of the luminous diamond ($V_z approx -5.4 thin "cm"$), which gives forward-going tracks longer TPC path length than backward-going tracks (replicating the $y > 0$ excess seen in data, @sec:coh_pair). Across $0 < p_T <= 0.10 thin "GeV"\/c$, $epsilon_"bin"$ drops gently from $1.08%$ to $0.69%$ because larger parent $p_T$ splits momentum unevenly between the two daughters, lowering the mean $p_T$ of the *softer* kaon from $104$ to $91 thin "MeV"\/c$.
- *Incoherent efficiency:* As parent $p_T$ boosts both daughters well above threshold, $epsilon_"bin"$ rises fourfold from $9.42%$ ($0.300$--$0.425 thin "GeV"\/c$) to $38.23%$ ($0.825$--$0.900 thin "GeV"\/c$) while staying flat at $approx 21.3%$ across all five rapidity bins.
- *Polarization sensitivity ($cos theta$):* Coherent acceptance peaks at $1.9%$ for transverse decays ($cos theta = 0$) and vanishes completely for $abs(cos theta) > 0.6$ where one daughter points toward the beamline with insufficient track $p_T$ (@fig:mc_eff_costheta_coh). Because SCHC ($sin^2 theta$) places $79%$ of decays inside $abs(cos theta) < 0.6$ whereas an unpolarized isotropic decay places only $60%$ there (lowering average coherent efficiency from $0.79%$ to $0.55%$), an isotropic assumption would raise $sigma_"coh"$ by $approx 40%$; by contrast, incoherent acceptance varies weakly ($20.7%$ to $24.2%$ across $abs(cos theta)$, @fig:mc_eff_costheta_incoh).

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.3fr, 1fr, 0.3fr, 1.3fr, 1fr), align: (left, right, center, left, right), stroke: none,
    table.hline(),
    table.header(table.cell(colspan: 2, align: center)[Coherent], [], table.cell(colspan: 2, align: center)[Incoherent]),
    table.hline(),
    [$p_T$ [GeV/$c$]], [$epsilon_"bin"$ [%]], [], [$p_T$ [GeV/$c$]], [$epsilon_"bin"$ [%]],
    [$0$--$0.030$], [1.080], [], [$0.300$--$0.425$], [9.42],
    [$0.030$--$0.050$], [0.793], [], [$0.425$--$0.525$], [17.35],
    [$0.050$--$0.065$], [0.736], [], [$0.525$--$0.600$], [24.33],
    [$0.065$--$0.100$], [0.694], [], [$0.600$--$0.675$], [29.07],
    [], [], [], [$0.675$--$0.750$], [32.70],
    [], [], [], [$0.750$--$0.825$], [35.69],
    [], [], [], [$0.825$--$0.900$], [38.23],
    table.hline(stroke: 0.5pt),
    [$y$], [$epsilon_"bin"$ [%]], [], [$y$], [$epsilon_"bin"$ [%]],
    [$-0.50$ to $-0.25$], [0.992], [], [$-0.5$ to $-0.3$], [21.28],
    [$-0.25$ to $0.25$], [0.510], [], [$-0.3$ to $-0.1$], [21.58],
    [$0.25$ to $0.50$], [1.220], [], [$-0.1$ to $0.1$], [20.97],
    [], [], [], [$0.1$ to $0.3$], [21.57],
    [], [], [], [$0.3$ to $0.5$], [21.56],
    table.hline(),
  )),
  caption: [Bin-by-bin MC efficiencies $epsilon_"bin"$ (@eq:mc_eff; MC statistical errors are $< 1%$ relative; incoherent values include $w_"PID"$).],
) <tab:mc_eff>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/decay_angle_efficiency_coherent.pdf", width: 100%), caption: [Coherent full-selection efficiency versus generated rest-frame decay angle $abs(cos theta)$.]) <fig:mc_eff_costheta_coh>],
  [#figure(image("../../plots/mc/decay_angle_efficiency_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_costheta_coh for the incoherent selection.]) <fig:mc_eff_costheta_incoh>],
)

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/efficiency_pt_coherent.pdf", width: 100%), caption: [Coherent efficiency versus pair $p_T$: analysis-bin $epsilon_"bin"$ (points) and fine-binned true-momentum efficiency (curve).]) <fig:mc_eff_coh>],
  [#figure(image("../../plots/mc/efficiency_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_coh versus pair rapidity $y$.]) <fig:mc_eff_coh_y>],
  [#figure(image("../../plots/mc/efficiency_pt_incoherent.pdf", width: 100%), caption: [Incoherent efficiency versus pair $p_T$ with (filled) and without (open) the $w_"PID"$ weight.]) <fig:mc_eff_incoh>],
  [#figure(image("../../plots/mc/efficiency_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_incoh versus pair rapidity $y$.]) <fig:mc_eff_incoh_y>],
  [#figure(image("../../plots/mc/efficiency_2d_coherent.pdf", width: 100%), caption: [Two-dimensional coherent efficiency (in percent) across $(p_T, y)$ cells.]) <fig:mc_eff2d_coh>],
  [#figure(image("../../plots/mc/efficiency_2d_incoherent.pdf", width: 100%), caption: [Two-dimensional incoherent efficiency (in percent) across $(p_T, y)$ cells.]) <fig:mc_eff2d_incoh>],
)

*Reconstructed kinematic closure:* Comparing reconstructed weighted MC projections directly against sideband-subtracted data yields (@fig:mc_closure_coh to @fig:mc_closure_incoh_y) gives $chi^2\/"ndf" = 1.0\/3$ ($p_T$) and $2.4\/2$ ($y$) in coherent, and $1.6\/6$ ($p_T$) and $0.7\/4$ ($y$) in incoherent.
Notably, because $y^"gen"$ is completely unadjusted (flat), the $2.4\/2$ agreement in coherent $y$—across a factor-of-2.4 detector efficiency jump between mid-rapidity and forward bins—demonstrates that the simulated acceptance profile and a flat rapidity cross section jointly describe the data.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/closure_pt_coherent.pdf", width: 100%), caption: [Sideband-subtracted coherent yields per unit $p_T$ compared with area-normalized reconstructed weighted MC.]) <fig:mc_closure_coh>],
  [#figure(image("../../plots/mc/closure_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh across coherent rapidity $y$ bins.]) <fig:mc_closure_coh_y>],
  [#figure(image("../../plots/mc/closure_pt_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh across incoherent $p_T$ bins.]) <fig:mc_closure_incoh>],
  [#figure(image("../../plots/mc/closure_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh_y across incoherent rapidity $y$ bins.]) <fig:mc_closure_incoh_y>],
)

== Correcting for Efficiency and Bin-to-Bin Migration <sec:mc_correction>

Detector momentum resolution smears pairs across neighboring kinematic bins.
Depending on the ratio of detector resolution to bin width, we use iterative Bayesian (D'Agostini) unfolding with 3 iterations in the narrow coherent bins, 1 iteration in the two intermediate bins, and 1-D bin-by-bin efficiency division in the wide incoherent bins—using the complementary methods (plus a 2-D cell-by-cell correction in the coherent and incoherent samples) to evaluate the correction-method systematic uncertainty (@sec:syst_method).

=== Resolution and Migration Matrices <sec:mc_migration>

@fig:mc_res_pt_coh through @fig:mc_response_y_incoh and @tab:mc_purity quantify detector resolution and diagonal bin-retention fractions across the coherent and incoherent regions:
- *Incoherent ($p_T$ and $y$):* Pair-$p_T$ resolution is $approx 10 thin "MeV"\/c$ inside $75$--$125 thin "MeV"\/c$-wide bins, so $87$--$99%$ of selected pairs remain in their generated $p_T$ bin ($88$--$91%$ bin purity) and $98$--$99%$ remain in their generated $y$ bin. Migration is negligible.
- *Coherent $p_T$:* Resolution is $approx 12 thin "MeV"\/c$ inside $15$--$35 thin "MeV"\/c$-wide bins spanning the narrow nuclear peak, so only $46$--$72%$ of pairs stay in their generated bin and *35--55% of reconstructed bin contents migrated from neighboring bins*.
- *Coherent $y$:* Although rapidity resolution is narrow ($0.026$, double-peaked at $plus.minus 0.02$ from slow-kaon energy loss) and $88$--$100%$ of pairs remain in their generated bin, the outer bins ($0.25 < abs(y) < 0.50$) have *twice* the reconstruction efficiency of the central bin ($abs(y) < 0.25$). Consequently, the $approx 11%$ inward feed from the high-efficiency outer bins contributes *28% of all pairs reconstructed in the central rapidity bin* ($72%$ purity).

#figure(
  kind: table,
  table(columns: (1.3fr, 1.6fr, 1.6fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Spectrum], [Fraction staying in generated bin], [Purity of reconstructed bin]),
    table.hline(),
    [Coherent $p_T$ (4 bins)], [0.66, 0.58, 0.46, 0.72], [0.62, 0.62, 0.45, 0.65],
    [Coherent $y$ (3 bins)], [0.88, 1.00, 0.89], [0.99, 0.72, 0.99],
    [Incoherent $p_T$ (7 bins)], [0.87--0.99], [0.88--0.91],
    [Incoherent $y$ (5 bins)], [0.98--0.99], [0.97--0.98],
    table.hline(),
  ),
  caption: [Diagonal retention and purity fractions of selected embedded pairs across analysis bins.],
) <tab:mc_purity>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/resolution_pt_coherent.pdf", width: 100%), caption: [Coherent embedding: pair-$p_T$ resolution (reconstructed minus generated $p_T$).]) <fig:mc_res_pt_coh>],
  [#figure(image("../../plots/mc/resolution_y_coherent.pdf", width: 100%), caption: [Coherent embedding: pair-rapidity resolution (reconstructed minus generated $y$).]) <fig:mc_res_y_coh>],
  [#figure(image("../../plots/mc/resolution_pt_incoherent.pdf", width: 100%), caption: [Incoherent embedding: pair-$p_T$ resolution.]) <fig:mc_res_pt_incoh>],
  [#figure(image("../../plots/mc/resolution_y_incoherent.pdf", width: 100%), caption: [Incoherent embedding: pair-rapidity resolution.]) <fig:mc_res_y_incoh>],
  [#figure(image("../../plots/mc/migration_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ row-normalized migration matrix (generated rows $->$ reconstructed columns).]) <fig:mc_response>],
  [#figure(image("../../plots/mc/migration_y_coherent.pdf", width: 100%), caption: [Coherent rapidity $y$ row-normalized migration matrix.]) <fig:mc_response_y_coh>],
  [#figure(image("../../plots/mc/migration_pt_incoherent.pdf", width: 100%), caption: [Incoherent $p_T$ row-normalized migration matrix.]) <fig:mc_response_incoh>],
  [#figure(image("../../plots/mc/migration_y_incoherent.pdf", width: 100%), caption: [Incoherent rapidity $y$ row-normalized migration matrix.]) <fig:mc_response_y_incoh>],
)

=== Three Correction Methods and Boundary Handling <sec:mc_methods>

We implement and compare three efficiency-and-migration schemes:
- *1-D bin-by-bin correction ($S_i \/ epsilon_("bin",i)$):* Divides each bin's yield directly by $epsilon_"bin"$ (@eq:mc_eff). Because $epsilon_"bin"$ counts migrated pairs in its numerator, it is exact if the MC spectrum matches nature, keeps bin errors uncorrelated, and avoids unfolding noise—making it optimal for the low-migration incoherent region—but relies on the MC prior whenever migration is large.
- *2-D cell-by-cell correction:* Divides each 2-D $(y, p_T)$ cell yield $S_(a b)$ by its local 2-D efficiency $epsilon_(a b)$ before summing over $y$ or $p_T$. This removes any assumption about how $y$ is distributed within a $p_T$ bin (or how $p_T$ is distributed within a $y$ bin), though it still treats migration bin by bin and suffers from large statistical fluctuations when cells contain only 2--3 pairs.
- *1-D iterative D'Agostini unfolding:* Encodes both efficiency and migration in the full response matrix
  $ cal(R)_(i j) = (sum_("recon. in " i ", gen. in " j) w_"MC") / (sum_("gen. in " j) w_"MC"), wide epsilon_j = sum_i cal(R)_(i j), $ <eq:response>
  and iteratively updates the truth estimate $T_j^((k))$ starting from the weighted MC prior $T_j^((0))$ given measured data yields $M_i$:
  $ T_j^((k+1)) = T_j^((k)) / epsilon_j sum_i cal(R)_(i j) M_i / (sum_l cal(R)_(i l) T_l^((k))). $ <eq:dagostini>
  Analytical Jacobian propagation across all $k$ iterations yields the full unfolded data covariance matrix.
- *Overflow bins and orthogonal feed-in:* To model migration across the edges of the unfolded variable itself, each response matrix includes extra generated guard bins outside the fiducial edges (an upper guard bin up to $0.15$ or $1.00 thin "GeV"\/c$ in $p_T$, a lower guard bin $[0, 0.10]$ for intermediate and $[0.20, 0.30] thin "GeV"\/c$ for incoherent $p_T$, and $plus.minus [0.50, 0.55]$ guard bins in $y$) that participate in @eq:dagostini and are dropped afterward. Small feed-in from events generated outside the *orthogonal* variable's fiducial cut ($0.4$--$1.2%$ in coherent/incoherent, $1.3$--$1.4%$ in intermediate) is subtracted multiplicatively from $M_i$ prior to unfolding using the MC in-acceptance fraction.

=== Comparison of Methods on Coherent Data <sec:mc_compare>

@tab:mc_methods and @fig:mc_unfold_compare to @fig:mc_errors_y_coh compare the three methods on coherent data:
- In coherent $p_T$, 1-D and 2-D bin-by-bin results oscillate by $5$--$16%$ around the unfolded spectrum across adjacent bins (classic migration redistribution) while agreeing on the integrated sum within $< 1%$.
- In coherent $y$, central values agree within $4%$, while unfolding reports a $40%$ statistical error in the central bin ($abs(y) < 0.25$) versus $30%$ for bin-by-bin—because unfolding honestly propagates the statistical uncertainty of the outer data bins from which $28%$ of central-bin candidates migrated, rather than treating that $28%$ feed-in as perfectly known from simulation.
Because $35$--$55%$ of coherent $p_T$ bin contents migrate from neighbors, we adopt *unfolding (3 iterations)* as nominal for the coherent sample.

#figure(
  kind: table,
  table(columns: (1.6fr, 1.5fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Ratio to 3-iteration unfolding], [Coherent $p_T$ bins], [Coherent $y$ bins]),
    table.hline(),
    [1-D bin by bin], [1.08, 0.94, 1.05, 0.95], [1.00, 0.96, 1.00],
    [2-D cell by cell], [1.09, 0.84, 1.11, 1.03], [0.99, 0.98, 1.01],
    table.hline(stroke: 0.5pt),
    [Relative statistical error [%]], [], [],
    table.hline(stroke: 0.5pt),
    [1-D bin by bin], [34, 29, 29, 40], [35, 30, 23],
    [2-D cell by cell], [37, 33, 32, 44], [35, 30, 23],
    [Unfolding, 3 iterations (nominal)], [40, 24, 26, 43], [34, 40, 22],
    table.hline(),
  ),
  caption: [Comparison of 1-D bin-by-bin, 2-D cell-by-cell, and 3-iteration unfolding corrections across coherent $p_T$ and $y$ bins.],
) <tab:mc_methods>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_pt_coherent.pdf", width: 100%), caption: [Coherent $dif N \/ dif p_T$: nominal 3-iteration unfolding compared with 1-D bin-by-bin, 2-D cell-by-cell, and alternative-prior unfolding.]) <fig:mc_unfold_compare>],
  [#figure(image("../../plots/mc/unfolding_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_unfold_compare for coherent $dif N \/ dif y$.]) <fig:mc_unfold_y_coh>],
  [#figure(image("../../plots/mc/unfolding_ratio_pt_coherent.pdf", width: 100%), caption: [Ratio of alternative corrections to nominal unfolding across coherent $p_T$ bins.]) <fig:mc_ratio_pt_coh>],
  [#figure(image("../../plots/mc/unfolding_ratio_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_ratio_pt_coh across coherent $y$ bins.]) <fig:mc_ratio_y_coh>],
  [#figure(image("../../plots/mc/correction_errors_pt_coherent.pdf", width: 100%), caption: [Relative statistical uncertainty per coherent $p_T$ bin for the three correction methods.]) <fig:mc_errors_pt_coh>],
  [#figure(image("../../plots/mc/correction_errors_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_errors_pt_coh across coherent $y$ bins.]) <fig:mc_errors_y_coh>],
)

=== Split-Sample Closure Test <sec:mc_closure>

Splitting the MC embedding by odd/even entry index into independent Half A (response and prior) and Half B (pseudo-data with identical spectrum; holding $R$ fixed wherever data sideband formulas enter), 3-iteration unfolding recovers Half B's true coherent spectrum within $1.5%$ across all bins (statistical test precision $0.8$--$1.2%$; within $1.9%$ across 1--5 iterations before noise reaches $-2.2 plus.minus 1.6%$ at 10 iterations; @fig:mc_3A_pt, @fig:mc_3A_y), verifying the response, guard-bin, and feed-in algebra.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/closure_3A_pt_coherent.pdf", width: 100%), caption: [Coherent split-sample closure test in $p_T$: Half B unfolded with Half A's response (same spectrum) relative to Half B truth across iteration counts.]) <fig:mc_3A_pt>],
  [#figure(image("../../plots/mc/closure_3A_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3A_pt for coherent rapidity $y$.]) <fig:mc_3A_y>],
)

=== Choice of Iteration Count: Stress Tests and Prior Independence <sec:mc_iterations>

To choose the optimal iteration count $k$, we balance prior bias removal against variance amplification (@fig:mc_3B_pt to @fig:mc_unfold_iter_y):
- *Reweighted MC stress test:* Reweighting Half B truth to the $phi.alt$-fitted slope ($b = 385$) while unfolding with Half A's nominal $rho^0$-slope response ($b = 411$), the bias in the steepest coherent $p_T$ bin ($0.065$--$0.100 thin "GeV"\/c$) shrinks from $-3.9%$ at $k = 1$ to $-1.7%$ at $k = 2$ and *$-0.7%$ at $k = 3$* (while all other $p_T$ bins stay within $1.7%$). In rapidity, all bins shift uniformly by $-0.8%$ at every $k$, reflecting the projection effect of @sec:mc_shape_projections rather than migration.
- *Prior test directly on data:* Unfolding coherent data twice—using responses and priors built with $b = 411$ versus $b = 385$—reduces the maximum $p_T$-bin difference from $3.5%$ ($k = 1$) to $1.1%$ ($k = 2$) and *$<= 0.5%$ ($0.1%$ in the last bin) at $k = 3$*.
- *Statistical variance growth:* Unfolded coherent $p_T$ errors climb continuously from $18$--$28%$ ($k = 1$) to $24$--$43%$ ($k = 3$) and $42$--$63%$ ($k = 10$), whereas rapidity errors plateau at $k = 3$.

Selecting *3 iterations* reduces prior dependence below $1%$ everywhere without inflating statistical errors by the extra $40$--$80%$ incurred at $k = 10$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/stress_3B_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ stress test: Half B reweighted to $b = 385$ and unfolded with Half A's $b = 411$ response relative to Half B truth.]) <fig:mc_3B_pt>],
  [#figure(image("../../plots/mc/stress_3B_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3B_pt for coherent rapidity $y$.]) <fig:mc_3B_y>],
  [#figure(image("../../plots/mc/prior_3C_pt_coherent.pdf", width: 100%), caption: [Coherent data unfolded with $b = 385$ prior/response relative to nominal $b = 411$ unfolding across iterations.]) <fig:mc_3C_pt>],
  [#figure(image("../../plots/mc/prior_3C_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3C_pt for coherent rapidity $y$.]) <fig:mc_3C_y>],
  [#figure(image("../../plots/mc/unfolding_iterations_pt_coherent.pdf", width: 100%), caption: [Relative statistical uncertainty of unfolded coherent $p_T$ bins versus iteration count (dashed line marks $k = 3$).]) <fig:mc_unfold_iter>],
  [#figure(image("../../plots/mc/unfolding_iterations_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_unfold_iter for coherent rapidity $y$ bins.]) <fig:mc_unfold_iter_y>],
)

=== Toy Monte Carlo Validation at Data Statistics (39 Coherent Pairs) <sec:mc_toys>

To verify that 3-iteration unfolding remains unbiased and yields accurate error bars at $S_"coh" approx 39$ pairs, we generate $10,000$ Poisson-fluctuated toy experiments scaled to the observed window signal-plus-background and sideband counts in each bin (drawing empirical pileup weights from data, forming $S = W_"win" - R W_"out"$ at fixed $R$, and unfolding with Half A's response; the 24 coherent $p_T$ toys with a negative bin yield are skipped and conservatively counted as uncovered).

Across all $10,000$ toys (@tab:mc_toys, @fig:mc_toys_bias to @fig:mc_toys_cov_y):
- Mean unfolded values match truth within $<= 0.7%$ in coherent $p_T$ ($<= 1.8%$ in $y$, $<= 1.0%$ in incoherent).
- Mean Jacobian uncertainties match the actual toy-to-toy RMS spread within $1.5%$, and $1 sigma$ intervals cover truth in *66.6--68.4%* of trials.
- Apparent pull widths exceeding unity ($1.05$--$1.38$ when dividing each toy residual by that toy's *own* count-estimated error) are a standard small-Poisson correlation artifact (downward count fluctuations underestimate their own $sqrt(N)$ error, correlating value and error at $0.94$--$0.99$); dividing by the fixed true ensemble RMS yields pull widths of *$0.99$--$1.01$* in every bin (@fig:mc_toys_pull).
- Repeating the $10,000$ toys with $b = 385$ truth against $b = 411$ response confirms $0.0%$ last-bin bias at $k = 3$ (@fig:mc_toys_iter, @fig:mc_toys_iter_y).

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.2fr, 1.7fr, 1.2fr, 1.2fr, 1.2fr, 1.2fr), align: (left, center, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Spectrum], [Mean bias [%]], [Mean err. / RMS], [Pull width (own)], [Pull width (fixed)], [$1 sigma$ coverage [%]]),
    table.hline(),
    [Coherent $p_T$], [$-0.5, -0.6, -0.2, -0.7$], [0.995--1.007], [1.05--1.24], [0.99--1.01], [66.6--67.9],
    [Coherent $y$], [$-1.8, -0.2, +0.3$], [0.99--1.01], [1.06--1.38], [0.99--1.01], [67.2--67.6],
    [Incoherent $p_T$], [$-0.2$ to $-1.0$], [0.990--0.999], [1.02--1.03], [1.00--1.01], [66.8--67.8],
    [Incoherent $y$], [$-0.5$ to $-0.9$], [0.997--1.014], [1.00--1.02], [0.99--1.00], [67.5--68.4],
    table.hline(),
  )),
  caption: [Summary of $10,000$ toy unfolding experiments ($k = 3$) at data statistics. "Own" divides each toy residual by its per-toy error; "fixed" divides by the fixed ensemble error.],
) <tab:mc_toys>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/toys_bias_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ toys: fractional bias (mean unfolded minus truth, divided by truth).]) <fig:mc_toys_bias>],
  [#figure(image("../../plots/mc/toys_error_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ toys: ratio of mean Jacobian error to ensemble RMS spread.]) <fig:mc_toys_err>],
  [#figure(image("../../plots/mc/toys_pull_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ toys: pull width evaluated with per-toy errors versus fixed ensemble errors.]) <fig:mc_toys_pull>],
  [#figure(image("../../plots/mc/toys_coverage_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ toys: $68%$ confidence-interval coverage per bin.]) <fig:mc_toys_cov>],
  [#figure(image("../../plots/mc/toys_bias_iterations_pt_coherent.pdf", width: 100%), caption: [Coherent $p_T$ toys: fractional bias versus iteration count when unfolding $b = 385$ truth with $b = 411$ response.]) <fig:mc_toys_iter>],
  [#figure(image("../../plots/mc/toys_bias_iterations_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_toys_iter for coherent rapidity $y$ bins.]) <fig:mc_toys_iter_y>],
  [#figure(image("../../plots/mc/toys_bias_y_coherent.pdf", width: 100%), caption: [Coherent $y$ toys: fractional bias per bin.]) <fig:mc_toys_bias_y>],
  [#figure(image("../../plots/mc/toys_coverage_y_coherent.pdf", width: 100%), caption: [Coherent $y$ toys: $68%$ confidence-interval coverage per bin.]) <fig:mc_toys_cov_y>],
)

=== Refolding and Bin-Correlation Checks on Coherent Data <sec:mc_unfolding>

- *Refolding consistency:* Folding the 3-iteration unfolded coherent spectra back through $cal(R)_(i j)$ reproduces the measured yields with $chi^2 = 0.5$ across the four $p_T$ bins and $0.0$ across the three $y$ bins (@fig:mc_refold, @fig:mc_refold_y), showing mild regularization without over-smoothing.
- *Inter-bin correlations:* Unfolded coherent $y$ bins are virtually uncorrelated (@fig:mc_unfold_corr_y), while unfolded coherent $p_T$ bins exhibit $+0.2$ to $+0.3$ nearest-neighbor and $-0.3$ to $-0.1$ next-neighbor correlations (@fig:mc_unfold_corr). Because positive and negative off-diagonal terms cancel almost exactly in the sum (full covariance gives $803$ vs. $784$ pairs from diagonal errors alone, a $2%$ difference in uncertainty), we quote diagonal bin uncertainties and treat coherent bins as independent in the integrated sum and 13-point fit (@sec:xsec, @sec:joint_fit).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_refolding_pt_coherent.pdf", width: 100%), caption: [Refolded coherent $p_T$ spectrum compared with measured sideband yields.]) <fig:mc_refold>],
  [#figure(image("../../plots/mc/unfolding_refolding_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_refold for coherent rapidity $y$.]) <fig:mc_refold_y>],
  [#figure(image("../../plots/mc/unfolding_correlation_pt_coherent.pdf", width: 100%), caption: [Statistical correlation matrix across unfolded coherent $p_T$ bins.]) <fig:mc_unfold_corr>],
  [#figure(image("../../plots/mc/unfolding_correlation_y_coherent.pdf", width: 100%), caption: [Statistical correlation matrix across unfolded coherent rapidity $y$ bins.]) <fig:mc_unfold_corr_y>],
)

=== Alternative Correction Schemes Not Adopted <sec:mc_rejected>

- *Full 2-D $(y, p_T)$ unfolding:* With 39 coherent signal pairs spread across 12 reconstructed cells (averaging 3 pairs/cell, including a negative-yield cell), inverting a multi-dozen-cell 2-D response matrix is severely underconstrained and simply returns the prior.
- *Sequential 2-D efficiency division followed by migration-only unfolding (or vice versa):* Efficiency belongs to truth space whereas raw yields live in reconstructed space; dividing reconstructed cells by efficiency *before* undoing migration applies the wrong efficiency across steep acceptance gradients (such as coherent $y$), while dividing by $epsilon_"bin"$ and then unfolding double-counts migration. The full response matrix $cal(R)_(i j)$ (@eq:response) treats both consistently in one step.

=== Incoherent Region: 1-D Bin-by-Bin Correction <sec:mc_incoh_correction>

Applying the identical suite of unfolding checks to the wide incoherent bins (@fig:mc_unfold_compare_incoh to @fig:mc_errors_pt_incoh) confirms that 1-D bin-by-bin efficiency division is optimal:
- *Agreement with unfolding:* 3-iteration unfolding agrees with 1-D bin-by-bin within $1.6%$ in every $p_T$ bin, $0.2%$ in every $y$ bin, and $0.1%$ on $sigma_"incoh"$, with flat errors and closure from $k = 2$--$3$ onward. Keeping 1-D bin-by-bin avoids inter-bin correlations, avoids choosing an iteration count, and gives slightly smaller statistical errors ($13$--$19%$ vs. $14$--$20%$ in $p_T$).
- *Split-sample closure:* Half B closes within $1.1%$ across all bins (averaging $-0.6%$ in $p_T$ and $-0.7%$ in $y$, traced to an odd/even entry efficiency offset in the two RCF sub-files that cancels when the full sample is used).
- *Slope stress tests on $y$:* Reweighting Half B to the $plus.minus 1 sigma$ slope bounds ($b = 3.08$ and $3.71$) closes within $1.3%$ in $p_T$ while shifting $y$ bins by $plus.minus (2.6$--$2.9)%$, confirming the projection systematic discussed in @sec:mc_shape_projections. Deliberately testing an exaggerated wrong slope ($b = 3.84$ from incoherent $rho^0$; @fig:mc_3B_incoh_rho, @fig:mc_3B_incoh_rho_y) still closes in $p_T$ while shifting $y$ by $-4.1$ to $-4.6%$, verifying sensitivity.
- *2-D cell-by-cell check:* 2-D cell correction agrees within $0.2%$ across all $p_T$ bins and on $sigma_"incoh"$. In the forward-most rapidity bin ($0.30 < y < 0.50$), 2-D cell correction lies $10.46%$ below 1-D bin-by-bin (whereas 1-D unfolding agrees within $0.05%$): in that rapidity slice, the data happen to have fewer pairs in the lowest-$p_T$, $9.4%$-efficiency cell ($S = 5.4$ vs. $8.6$--$9.4$ in the other four $y$ slices) and more pairs in the high-$p_T$, $33$--$38%$-efficiency cells, lowering the cell-weighted sum relative to the sample-averaged 1-D efficiency. This full $10.46%$ difference is retained in the correction-method systematic envelope of that bin (@tab:syst_pt).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_pt_incoherent.pdf", width: 100%), caption: [Incoherent $dif N \/ dif p_T$: nominal 1-D bin-by-bin correction compared with unfolding, 2-D cell-by-cell, and alternative-prior unfolding.]) <fig:mc_unfold_compare_incoh>],
  [#figure(image("../../plots/mc/unfolding_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_unfold_compare_incoh for incoherent $dif N \/ dif y$.]) <fig:mc_unfold_y_incoh>],
  [#figure(image("../../plots/mc/unfolding_ratio_pt_incoherent.pdf", width: 100%), caption: [Ratio of alternative corrections to nominal 1-D bin-by-bin across incoherent $p_T$ bins.]) <fig:mc_ratio_pt_incoh>],
  [#figure(image("../../plots/mc/unfolding_ratio_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_ratio_pt_incoh across incoherent $y$ bins.]) <fig:mc_ratio_y_incoh>],
  [#figure(image("../../plots/mc/closure_3A_pt_incoherent.pdf", width: 100%), caption: [Incoherent split-sample closure test in $p_T$.]) <fig:mc_3A_pt_incoh>],
  [#figure(image("../../plots/mc/closure_3A_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_3A_pt_incoh for incoherent rapidity $y$.]) <fig:mc_3A_y_incoh>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_low.pdf", width: 100%), caption: [Incoherent $p_T$ stress test at lower $phi.alt$ slope bound ($b = 3.08$).]) <fig:mc_3B_incoh_low>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_low.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_low for incoherent rapidity $y$.]) <fig:mc_3B_incoh_low_y>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_high.pdf", width: 100%), caption: [Incoherent $p_T$ stress test at upper $phi.alt$ slope bound ($b = 3.71$).]) <fig:mc_3B_incoh_high>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_high.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_high for incoherent rapidity $y$.]) <fig:mc_3B_incoh_high_y>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_rho.pdf", width: 100%), caption: [Sensitivity test in $p_T$ reweighting Half B to the mismatched incoherent $rho^0$ slope ($b = 3.84$).]) <fig:mc_3B_incoh_rho>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_rho.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_rho in $y$, demonstrating expected projection shift under a mismatched $p_T$ slope.]) <fig:mc_3B_incoh_rho_y>],
  [#figure(image("../../plots/mc/unfolding_iterations_pt_incoherent.pdf", width: 100%), caption: [Relative statistical error of unfolded incoherent $p_T$ bins versus iteration count.]) <fig:mc_unfold_iter_incoh>],
  [#figure(image("../../plots/mc/correction_errors_pt_incoherent.pdf", width: 100%), caption: [Relative statistical uncertainty per incoherent $p_T$ bin across the three correction methods.]) <fig:mc_errors_pt_incoh>],
)

=== Intermediate Region: 1-Iteration Unfolding in $p_T$ <sec:mc_intermediate_correction>

For the two intermediate reconstructed bins—$(0.10, 0.20]$ and $(0.20, 0.30] thin "GeV"\/c$—we construct a $2 times 4$ response matrix $cal(R)_(i j)$ spanning four generated intervals $[0, 0.10]$, $(0.10, 0.20]$, $(0.20, 0.30]$, and $(0.30, 1.00] thin "GeV"\/c$ (@fig:mc_response_intermediate, @fig:mc_eff_intermediate).
While $99.1%$ and $92.4%$ of selected pairs generated inside the two intermediate bins stay in their own bin, roughly $20%$ of pairs *reconstructed* in $(0.20, 0.30] thin "GeV"\/c$ feed down from above $0.30 thin "GeV"\/c$ (raising $epsilon_"bin"$ from true efficiencies of $0.974%$ and $3.349%$ to $1.266%$ and $3.957%$).

After trimming $1.30%$ and $1.43%$ for out-of-acceptance rapidity/vertex feed-in, we apply *1 iteration* of D'Agostini unfolding (@eq:dagostini) using the frozen 11-point reference prior (@sec:mc_shape_intermediate), obtaining $593 plus.minus 242$ and $256 plus.minus 81$ corrected pairs (versus $596 plus.minus 244$ and $238 plus.minus 86$ from 1-D bin-by-bin; @fig:mc_unfold_intermediate) before dividing by $Delta p_T$ or $Delta (p_T^2)$.
Propagating the full $2 times 2$ data covariance (including shared $sigma_R$, @sec:yield_intermediate) gives a $+0.23$ inter-bin statistical correlation.

With only two measured bins, 1 iteration already recovers split-sample truth to $-2.3%$ and $-1.3%$ (iterations 2--4 give no improvement, and a flat-$p_T$ stress test closes to $+0.6%$ and $-5.8%$), while $10,000$ fixed-$R$ Poisson toys yield pull widths of $1.01$ and $1.05$ with $67.7%$ and $67.4%$ $1 sigma$ coverage (counting 182 negative-yield toys as uncovered).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/intermediate/response_pt.pdf", width: 100%), caption: [Intermediate $2 times 4$ response matrix $cal(R)_(i j)$ (in percent, including selection efficiency) mapping four generated $p_T^"gen"$ intervals into the two reconstructed intermediate bins.]) <fig:mc_response_intermediate>],
  [#figure(image("../../plots/intermediate/efficiency_pt.pdf", width: 100%), caption: [Intermediate true generated-bin efficiency ($sum_i cal(R)_(i j)$) compared with bin-by-bin $epsilon_"bin"$ (markers offset horizontally by $3 thin "MeV"\/c$).]) <fig:mc_eff_intermediate>],
)

#figure(image("../../plots/intermediate/unfolding_pt.pdf", width: 64%), caption: [Intermediate MC-corrected $dif N \/ dif p_T$ comparing 1-iteration unfolding (nominal) against 1-D bin-by-bin correction (statistical errors only; markers offset by $3 thin "MeV"\/c$).]) <fig:mc_unfold_intermediate>

=== Summary of Migration Corrections <sec:mc_correction_summary>

@tab:mc_correction summarizes the nominal migration corrections and systematic cross-checks across all three $p_T$ regions.

#figure(
  kind: table,
  text(9pt, table(columns: (1.4fr, 1.5fr, 1.4fr, 1.5fr), align: left, stroke: none,
    table.hline(),
    table.header([Quantity], [Coherent], [Intermediate], [Incoherent]),
    table.hline(),
    [Retention in generated $p_T$ bin], [46--72%], [92--99%], [87--99%],
    [Nominal correction], [1-D unfolding, 3 iter.], [1-D unfolding, 1 iter.], [1-D bin by bin],
    [Alternative cross-checks], [1-D and 2-D bin by bin], [1-D bin by bin], [1-D unfolding (3 iter.), 2-D bin by bin],
    [Shift on integrated $sigma$], [$-0.8%$, $-0.3%$], [$-1.8%$], [$+0.1%$, $0.0%$],
    [Assigned systematic on $sigma$], [0.8%], [1.8%], [0.1%],
    table.hline(),
  )),
  caption: [Overview of nominal efficiency/migration corrections and integrated cross-section shifts across the three $p_T$ regions (per-bin differential shifts are evaluated separately in @sec:syst_method).],
) <tab:mc_correction>

== Embedding Validation Summary and Scope of Assumptions <sec:mc_summary>

Because the coherent cross section relies on a $approx 0.8%$ simulation-based acceptance, we summarize explicitly what the embedding is asked to model, how each element is verified in data, where known imperfections are absorbed into systematics, and what external assumptions remain (@tab:mc_checks):

- *Scope of simulation:* Only near-threshold kaon tracking, two-track vertexing, and momentum/mass resolution come from GEANT/`TpcRS`. Every other ingredient—$dif E slash dif x$ PID, forward BBC breakup rates, luminous $V_z$ diamond, and extra-track multiplicity loss—is calibrated from or anchored to Run-19 data.
- *Direct experimental validations:*
  - *Event environment:* Reweighted zero-bias frames match post-selection ZDC coincidence and East/West singles rates, and reproduce the $approx 13$--$14%$ out-of-time extra-track loss within $0.5$--$1.4$ percentage points (corrected via $f_(N_"prim")$).
  - *Vertex and near-threshold energy loss:* Reconstructed $V_z$ and $V_r$ profiles match data across a $40%$ $V_z$ efficiency gradient, and the simulated coherent $M_(K K)$ peak reproduces the net $-1.4 thin "MeV"\/c^2$ shift from threshold acceptance plus material energy loss within $+0.8^(+1.0)_(-1.1) thin "MeV"\/c^2$ with no extra smearing needed.
  - *Kinematic shapes and cut stability:* Efficiency-corrected $dif sigma \/ dif y$ spectra are flat and forward--backward symmetric despite a $2.4 times$ coherent acceptance variation across $y$; incoherent $dif sigma \/ dif p_T^2$ follows a clean single exponential across an eightfold drop; and cross sections remain stable under harsh cut variations (such as raising $N_"hits"$ to 25, which removes $40%$ of coherent pairs; @sec:app_variations).
- *Known imperfections covered by systematics:* Dropping $N_"prim" = 2$ entirely reveals a $approx 4$-point difference between incoherent $phi.alt$ data and the $rho^0$-calibrated $f_(N_"prim")$ correction, assigned as a $4.38%$ common normalization systematic (@sec:syst_nprim); small $approx 1.5$-hit mean offsets in $N_"fit"$ are covered by $N_"hits"$ cut tests (@sec:syst_nhits); and simulated $dif E slash dif x$ is bypassed altogether.
- *Unmeasured external assumptions:* Data internal to this analysis cannot measure an overall multiplicative tracking-efficiency scale factor for $100$--$200 thin "MeV"\/c$ kaons (deferred to global STAR tracking systematics, @sec:open_points), cannot directly observe decays at $abs(cos theta) > 0.6$ where coherent acceptance vanishes (relying on SCHC $sin^2 theta$ polarization), and define cross sections over the generated Breit-Wigner mass range $[2 m_K, m_(phi.alt) + 5 Gamma_(phi.alt)]$.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 2.3fr, 1.9fr), align: (left, left, left), stroke: none, inset: (x: 4pt, y: 2.8pt),
    table.hline(),
    table.header([Component], [Validation test], [Outcome]),
    table.hline(),
    [Event weight $w(r, R_"ZDC")$], [MC vs. data in $R_"ZDC"$, fill, run, and ZDC East/West singles], [Exact in $(r, R_"ZDC")$; singles misplacement cut from $8$--$10%$ to $1.4%$],
    [Post-selection rates], [ZDC rates of selected MC pairs vs. data], [Agree; $chevron.l R_"ZDC" chevron.r = 3.09$ vs. $3.07 plus.minus 0.03 thin "kHz"$ (incoherent)],
    [Vertex weight $w_(V_z)$], [Reweighted $z_"gen"$ vs. di-pion $f_"lum"$], [Closure within $0.8%$; $n_"eff" = 0.965 N$],
    [Post-selection $V_z$], [Reconstructed $V_z$ of selected pairs vs. data], [$chi^2\/"ndf" = 24.6\/17$ (coherent), $19.2\/17$ (incoherent)],
    [Generator decay angle], [Generated $cos theta$ across $p_T$ and $y$ slices], [Matches $3\/4 thin (1 - cos^2 theta)$; $chi^2 = 8.5$--$37.5$ for 19 ndf],
    [Mass peak shift], [MC mass template fitted to data with free shift], [$+0.8^(+1.0)_(-1.1) thin "MeV"\/c^2$ (coh.), $+0.2 plus.minus 0.2 thin "MeV"\/c^2$ (incoh.)],
    [Mass resolution], [MC template vs. Voigtian and extra smearing scan], [Matches or improves $chi^2$; best fit at $sigma_"extra" = 0$],
    [Daughter kinematics], [Single-kaon $p_T$ and $eta$ vs. data], [Agree ($chi^2\/"ndf" = 8.5\/9, 24.0\/17$ in $p_T$; $27.5\/18, 7.2\/18$ in $eta$)],
    [TPC fit points], [$N_"fit"$ and low-hit tail down to 15 hits], [Means within $1.5$ hits; empty $15$--$19$ hit tail in data and MC],
    [Radial vertex $V_r$], [Uncut sideband-subtracted $V_r$ vs. MC], [$3$--$5 thin "cm"$ fraction: $(17 plus.minus 6)%$ vs. $15.9%$ (coh.), $(6.1 plus.minus 1.3)%$ vs. $5.3%$ (incoh.)],
    [Coherent $p_T$ shape], [Scan of slope $b$ against coherent $phi.alt$ data], [$b = 385^(+96)_(-86)$ vs. $411$ from $rho^0$; flat $p_T$ disfavored],
    [Incoherent $p_T$ shape], [Scan of slope $b$ against incoherent $phi.alt$ data], [$b = 3.39 plus.minus 0.32 thin ("GeV"\/c)^(-2)$, $chi^2\/"ndf" = 1.6\/5$],
    [Reconstructed 1-D spectra], [Weighted MC vs. sideband yields in $p_T$ and $y$], [$chi^2\/"ndf" = 1.0\/3, 2.4\/2$ (coh.); $1.6\/6, 0.7\/4$ (incoh.)],
    [Refolding], [Unfolded coherent spectra folded through $cal(R)_(i j)$], [$chi^2 = 0.5$ across 4 $p_T$ bins, $0.0$ across 3 $y$ bins],
    [Split-sample closure], [Half B unfolded with Half A response], [Within $1.5%$ (coherent), $1.1%$ (incoherent)],
    [Intermediate unfolding], [1 iteration: split-sample closure and $10,000$ toys], [Closure within $2.3%$; $67.4$--$67.7%$ $1 sigma$ coverage],
    [Coherent prior decay], [Stress test and data prior comparison vs. iterations], [Prior dependence $< 1%$ at $k = 3$ iterations],
    [Coherent & incoherent toys], [$10,000$ Poisson toys at observed counts], [Bias $<= 1.8%$; fixed-error pull width $0.99$--$1.01$; $67$--$68%$ coverage],
    [Correction methods], [Unfolding vs. 1-D and 2-D bin-by-bin], [Integrals agree within $0.8%$ (coherent) and $0.1%$ (incoherent)],
    [End-to-end cut stability], [Full recalibration across 30+ variations], [Stable within assigned systematics (@sec:app_variations)],
    table.hline(),
  )),
  caption: [Summary of validation tests and closure checks for the MC embedding and unfolding chain.],
) <tab:mc_checks>
