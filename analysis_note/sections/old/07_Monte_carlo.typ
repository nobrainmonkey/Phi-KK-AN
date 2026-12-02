= Monte Carlo Procedure

Monte Carlo embedding is used to determine the acceptance and reconstruction efficiency for $phi.alt -> K^+ K^-$ candidates. At low momentum, the reconstruction of both daughter kaons strongly affects the probability of reconstructing an accepted two-track vertex. The embedding therefore allows the combined effects of kaon tracking, vertex reconstruction, and event-multiplicity requirements to be evaluated.

The Monte Carlo events are generated and processed as follows:

+ *Parent kinematics and mass.* A custom generator macro constructs $phi.alt$ mesons with uniform transverse momentum, rapidity, and azimuthal angle. The generation ranges are $p_T^phi.alt in [0, 0.15] "GeV"\/c$ for the coherent analysis and $p_T^phi.alt in [0, 1] "GeV"\/c$ for the incoherent analysis. Both samples use $y^phi.alt in [-0.55, 0.55]$ and full azimuthal coverage. These flat distributions provide sampling coverage rather than a physical model of the production spectra.

  The $phi.alt$ mass is sampled from a truncated, fixed-width relativistic Breit–Wigner distribution,
  $
    frac(upright("d")N, upright("d")m)
    prop
    frac(m, (m^2 - m_0^2)^2 + (m_0 Gamma)^2),
  $
  with $m_0 = 1.019461 "GeV"\/c^2$, $Gamma = 4.249 "MeV"\/c^2$, and
  $
    2 m_K <= m <= m_0 + 5 Gamma
    = 1.040706 "GeV"\/c^2.
  $

+ *Vertex.* The production vertex is sampled from a Gaussian centered at $(V_x, V_y, V_z) = (-0.33, -0.36, -5.45) thin "cm"$ with $sigma_(x,y) = 0.1 thin "cm"$. The longitudinal width, $sigma_z = 18.6 thin "cm"$, matches the narrow component of the di-pion luminous region (@sec:vz_pion). Additional coherent and incoherent samples with $sigma_z = 40 thin "cm"$ populate the tails of the $V_z$ distribution; for both analyses about 45% of the events are at $18.6 thin "cm"$ and 55% at $40 thin "cm"$.

+ *Decay generation.* Each $phi.alt$ is decayed into $K^+ K^-$ with
  $
    frac(upright("d") N, upright("d")(cos theta))
    = frac(3, 4)(1 - cos^2 theta),
  $
  and uniform decay azimuth, assuming transverse polarization relative to the generator's quantization axis. Here $theta$ is measured relative to the fixed $z$ axis in the parent rest-frame coordinate system. The daughter four-momenta are boosted to the laboratory frame and passed to `StarKinematics`. The dependence of the acceptance correction on the assumed decay distribution will be evaluated as a modeling uncertainty or re-weighted according to the data distribution.

+ *Detector simulation.* The generated kaons are transported through the STAR detector using Starsim/GEANT3, including the detector geometry, material interactions, decays, and magnetic field. The simulation uses the Run-19 `y2019a` geometry, and the TPC response is simulated with `TpcRS`.

+ *Embedding and reconstruction.* The simulated TPC response is combined with real Run-19 Au+Au zero-bias TPC data using `StTpcMixerMaker`. The combined events are then reconstructed to account for the effects of detector occupancy and pileup on tracking and vertex finding. The reconstruction uses the `P2019a` configuration with database timestamp option `DbV20231208` and the embedding-specific chain options.

+ *Analysis output.* The reconstructed events are reduced to UPCDst format, retaining the information needed for the analysis and associations between reconstructed tracks and generated kaons. These truth associations identify correctly reconstructed signal pairs when calculating efficiencies and detector-response matrices.

== Event-distribution weighting <sec:mc_event_weight>

Each embedded event is weighted by
$
  w = w(r, R) dot w_(V_z)(z_"gen").
$
- $w(r, R)$, in zero-bias run $r$ and ZDC coincidence rate $R$, makes the embedded events follow the run and rate distribution of the data.
- $w_(V_z)(z_"gen")$ reweights the generated vertices, produced with $sigma_z = 18.6$ and $40 thin "cm"$, to the in-time luminous region measured in data (@sec:mc_vz_input).

The vertex distribution is not tuned to the $phi.alt$ candidates. The data are corrected for out-of-time pileup, so they contain only in-time pairs, and the luminous region is the input vertex distribution for the embedding.
The same weight is applied to the generated denominator and the reconstructed numerator. Both factors describe the event, not the $phi.alt$ kinematics, so they are determined once from all embedded samples, coherent and incoherent together.

=== ZDC rate and run

The embedding backgrounds are zero-bias events from the same six fills and 35 runs as the signal data. The two samples are nevertheless distributed differently in time. The zdcmb events are recorded in proportion to $R$, while the zero-bias events are recorded uniformly in time, so the embedding over-represents the low-rate end of each fill.

The embedding sets the run number to 1. The run of each zero-bias event is recovered from its ZDC scaler reading: the combination of fill, ZDC East, ZDC West, and coincidence rate belongs to exactly one run in the data. About 5% of the embedded events carry readings that are not in the good-run data and receive zero weight.

The weight is
$
  w(r, R) = frac(N_"data" (r, R) \/ N_"data", N_"MC" (r, R) \/ N_"MC"),
$
in bins of one run times $100 "Hz"$ in $R$ (@fig:mc_weight_map). The target is the distribution of all good-run zdcmb events, which follows the luminosity. It spans $1.35 < R < 6.6 "kHz"$ and is fully covered by the binning; only 0.01% of the data fall in bins without embedded events.

#figure(image("../../mc_analysis/weights/run_zdc_weight.pdf", width: 85%), caption: [Event weight $w(r, R)$ of the embedding, one column per run (fill in parentheses), shown in the bins that contain data.])<fig:mc_weight_map>

@fig:mc_weight_closure compares four weightings:
- A weight in $R$ alone, or in fill and $R$, leaves the mix of runs wrong.
- A weight per run leaves the rate distribution inside each run wrong, because the data follow the rate while the zero-bias events follow time.
- Only $w(r, R)$ reproduces the rate, fill, and run distributions together.

The other weightings are discarded as they do not pass the closure test. The single $w(r, R)$ also closes on the coherent and the incoherent samples separately (@fig:mc_weight_closure_sample). It leaves about 1.5% of the events misplaced in the ZDC East and West singles rates, which vary inside a $(r, R)$ bin. The effective sample size after weighting is $n_"eff" = (sum w)^2 \/ sum w^2 = 0.84 N$. Simple efficiencies of the embedded sample (a reconstructed two-track vertex, the BBC veto) change by about 1% between no weight and $w(r, R)$, and by at most 0.3% among the weightings.

#figure(image("../../mc_analysis/event_weight/compare_weights.pdf", width: 70%), caption: [Weighted embedding over data versus ZDC coincidence rate, fill, and run, for no weight and four event weights, all samples together. The legends give the fraction of misplaced events, $1/2 sum |"MC" - "data"|$ over the normalized bins.])<fig:mc_weight_closure>

#figure(image("../../mc_analysis/weights/run_zdc_closure.pdf", width: 70%), caption: [Embedding over data versus ZDC coincidence rate, fill, and run, for the coherent and incoherent samples, without weight (open) and with $w(r, R)$ (filled).])<fig:mc_weight_closure_sample>

=== Vertex distribution: the luminous region as input <sec:mc_vz_input>

After the pileup correction the data contain only in-time pairs, whose vertices follow the in-time luminous region. Its shape, $f_"lum"$, is the double Gaussian fitted to the TOF-matched di-pions (@sec:vz_pion), the same function that gives $epsilon_(V_z)$. It is an input from data: the vertex distribution of the embedding is set to $f_"lum"$ and is not tuned to the vertices of the $phi.alt$ candidates. The generated vertex distribution of a sample set is the mixture of its two generated widths,
$
  g_"MC" (z) = f_"narrow" G(z; -5.45, 18.6) + (1 - f_"narrow") G(z; -5.45, 40) quad [z "in cm"],
$
where $G$ is a unit-area Gaussian and $f_"narrow"$ is the fraction of the set's events generated with $sigma_z = 18.6 "cm"$, counted separately for the coherent and incoherent sets. The factor that turns the generated mixture into the luminous region is
$
  w_(V_z)(z) = f_"lum" (z) \/ g_"MC" (z).
$
Dividing by the mixture, rather than by the Gaussian of each event's own sample, keeps the $18.6 "cm"$ events from large weights in the tails, where the $40 "cm"$ events are. The weighted generated vertices follow $f_"lum"$ within 1% (@fig:mc_vz_weight), and $n_"eff" = 0.965 N$ inside the window for both sets.

The embedding efficiencies are defined for generated vertices inside the window $|V_z + 5 "cm"| <= 45 "cm"$. The fraction of the luminous region inside the window is $epsilon_(V_z)$ (@sec:vz_nominal), applied separately.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../mc_analysis/weights/vz_weight.pdf", width: 100%), caption: [Generated vertex distributions, the in-time luminous region, the weighted embedding (top), and $w_(V_z)$ for the coherent and incoherent sets (bottom).]) <fig:mc_vz_weight>],
  [#figure(image("../../mc_analysis/weights/vz_closure.pdf", width: 100%), caption: [Weighted embedding over the in-time luminous region versus generated vertex position; the window is dashed.]) <fig:mc_vz_closure>],
)

*Multiplicity will not be reweighted.* Instead, the loss caused by the event and vertex primary-track multiplicity requirements will be studied explicitly using the embedded sample after the ZDC-rate weighting and with the luminous-region vertex distribution.

The generated kinematic distributions will also be accounted for when averaging efficiencies or constructing response matrices for the physical signal spectra. Sensitivity to the assumed signal distributions will be evaluated.

== Validation against data <sec:mc_validation>

Before the embedding is used for corrections, its reconstructed signal is compared with the data. The embedded events are reduced to a flat tuple with one entry per generated $phi.alt$, which holds the generated and the reconstructed quantities of the same pair. The comparisons use the truth-matched pairs that pass the event, vertex, track-quality, and pair requirements of the data (@sec:candidates), without PID, in the mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$, filled with the event weight. The data are the pileup-weighted ULS pairs in the same window; they include the PID requirements and about 10% background.

As a check of the tuple, the generated decay angle follows $3\/4 thin (1 - cos^2 theta)$ in every $p_T$ and rapidity range.

=== Mass line shape and resolution

The reconstructed mass of the embedded coherent pairs is not a Voigtian (@fig:mc_mass_shape):
- At low pair $p_T$ the kaon momentum is set by the pair mass, and the tracking efficiency rises steeply with it. The selected pairs therefore come mostly from the high-mass side of the Breit–Wigner.
- Energy loss moves the reconstructed mass about $5 thin "MeV"\/c^2$ below the generated one.
For the incoherent pairs the acceptance is flat in mass and there is no shift.

The reconstructed shape is tested on the data as a fixed template. The signal is the embedded shape with only its yield free, added to the nominal background, and fitted to the data mass spectrum with the same likelihood as the Voigtian of @sec:coh_diff_fit (@fig:mc_template_fit).
- The template describes both spectra at least as well as the Voigtian with free mass and width, and needs no mass shift.
- The signal yields of the two models agree to about one pair for the coherent and three pairs for the incoherent sample, so the yields of @sec:candidates are unchanged.
- Convolving the template with an additional Gaussian does not improve either fit: the data prefer no additional smearing.
The mass resolution of the embedding is adequate at the precision of the data.

#figure(image("../../mc_analysis/efficiencies/step0_validation/mass_shape_coherent.pdf", width: 90%), caption: [Coherent embedding. Top left: generated mass of all pairs and of the selected pairs. Top right: reconstructed minus generated mass of the selected pairs. Bottom left: generated and reconstructed mass of the selected pairs. Bottom right: data mass spectrum fitted with the Voigtian and with the reconstructed embedded shape.])<fig:mc_mass_shape>

#figure(
  stack(
    dir: ttb,
    spacing: 0.6em,
    image("../../mc_analysis/efficiencies/minitree/rc_template_fit_sample0.pdf", width: 90%),
    image("../../mc_analysis/efficiencies/minitree/rc_template_fit_sample1.pdf", width: 90%),
  ),
  caption: [Data mass spectrum fitted with the reconstructed embedded shape as a fixed template (left), and the change of the fit likelihood when the template is convolved with an additional Gaussian of width $sigma_"extra"$ (right), for the coherent (top) and incoherent (bottom) samples.],
)<fig:mc_template_fit>

=== Track hits and kaon kinematics

The embedding is generated flat in pair $p_T$ and rapidity, so its kaons do not have the $(p_T, eta)$ distribution of the data, and the number of hits on a track depends on both. For this comparison only, each embedded track is weighted by the ratio of data to embedding in coarse cells of track $(p_T, eta)$. This is a diagnostic and not a correction; no weight is applied to pairs.

@fig:mc_hits_coh and @fig:mc_hits_incoh compare $N_"fit"$, the number of $dif E slash dif x$ hits, $p_T$, and $eta$ of the kaons, for both charges together and for $K^+$ and $K^-$ separately.
- Coherent: all distributions agree.
- Incoherent: the shapes agree, but the data have on average about 2.4 hits (5%) fewer than the embedding, in $N_"fit"$ and in the $dif E slash dif x$ hits, and equally for both charges.

The number of $dif E slash dif x$ hits does not enter the tracking correction, because the PID efficiency is determined from data. The effect of the hit deficit on the efficiency will be evaluated by varying the $N_"hits"$ requirement (@eq:nhits_cut) in data and embedding together, for both analyses, and assigned as a systematic uncertainty.

=== ZDC rates of the selected pairs

The bottom rows of @fig:mc_hits_coh and @fig:mc_hits_incoh compare the ZDC coincidence, East, and West rates of the selected pairs, filled with the event weight alone. The weight $w(r, R)$ is derived from all events before any selection (@sec:mc_event_weight); the agreement after the full selection shows that it also holds for the reconstructed signal.

#figure(image("../../mc_analysis/efficiencies/step0_validation/nhits_zdc_coherent_trkw.pdf", width: 100%), caption: [Coherent sample, reconstructed embedding (red) against data (points) for pairs in the mass window. Rows: both charges, $K^+$, $K^-$; columns: $N_"fit"$, $dif E slash dif x$ hits, kaon $p_T$, kaon $eta$. Bottom row: ZDC coincidence, East, and West rates of the pairs, and the track weight in $(p_T, eta)$. The embedding is scaled to the data in every panel.])<fig:mc_hits_coh>

#figure(image("../../mc_analysis/efficiencies/step0_validation/nhits_zdc_incoherent_trkw.pdf", width: 100%), caption: [Same as @fig:mc_hits_coh for the incoherent sample.])<fig:mc_hits_incoh>

=== Conclusion

The embedding passes the quality checks. The reconstructed line shape and mass resolution, the kaon kinematics, the track hit counts, and the ZDC rates of the selected pairs agree with the data within the statistical precision. The one difference found, the hit count in the incoherent sample, is at the level of a few percent and is covered by a systematic uncertainty. The embedding is used for the corrections without further tuning.

== Studies using the embedded sample

The embedded events will be used to study:

- The efficiency of the event and vertex multiplicity requirements.
- The combined acceptance, kaon-tracking, and vertex-reconstruction efficiency.
- Momentum and rapidity resolution, including systematic reconstruction shifts.
- Migration between analysis bins, suitable binning, and the response needed for unfolding or forward-folding corrections.

Particle-identification and trigger efficiencies are determined separately and are not included in the embedding-based tracking correction. The treatment of the BBC veto is defined consistently with the external trigger correction to avoid counting the same inefficiency twice.