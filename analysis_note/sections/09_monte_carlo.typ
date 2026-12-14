= Monte Carlo: Acceptance and Efficiency <sec:mc>

The acceptance and the reconstruction and selection efficiency of $phi.alt -> K^+ K^-$ are determined with Monte Carlo embedding.
This is the largest correction of the analysis: the decay kaons are soft, and the probability to reconstruct both of them on one two-track vertex is below 1% for coherent and 26% for incoherent production.
The section describes the generation and reconstruction of the embedded events (@sec:mc_generation), the event weights that make them follow the data (@sec:mc_event_weight), the validation of the reconstructed signal against data (@sec:mc_validation), the generated spectra (@sec:mc_shapes), the efficiency (@sec:mc_eff), and the correction for efficiency and migration with the tests behind it (@sec:mc_correction).
The last part, @sec:mc_summary, asks how far the embedding can be trusted and where it cannot, and @tab:mc_checks there collects the closure tests.

Three weights are applied to an embedded $phi.alt$:
$ w_"MC" = underbrace(w(r, R) thin w_(V_z)(z_"gen"), "event") times underbrace(w_(p_T)(p_T^"gen"), "generated " p_T " spectrum") times underbrace(w_"PID" (p_(K^+), p_(K^-)), "identification"). $ <eq:mc_weight>
The event weight and the spectrum weight are functions of generated quantities and are applied to the generated and to the selected pairs; the identification weight (@eq:pid_weight) is a function of the reconstructed kaon momenta and is applied to the selected pairs only.
There is no weight in rapidity (@sec:mc_shape_y).

== Generation and Reconstruction <sec:mc_generation>

The Monte Carlo events are generated and processed as follows.

+ *Parent kinematics and mass.* A custom generator produces $phi.alt$ mesons uniform in transverse momentum, rapidity, and azimuth. The generation ranges are $p_T in [0, 0.15] thin "GeV"\/c$ for the coherent analysis and $p_T in [0, 1] thin "GeV"\/c$ for the intermediate and incoherent analyses, both sets with $y in [-0.55, 0.55]$. The flat distributions provide coverage; the physical spectra are imposed by weights (@sec:mc_shapes). The generation ranges extend beyond the analysis ranges, so that pairs generated outside and reconstructed inside are simulated.

  The $phi.alt$ mass is sampled from a truncated, fixed-width relativistic Breit–Wigner distribution,
  $
    frac(upright("d")N, upright("d")m)
    prop
    frac(m, (m^2 - m_0^2)^2 + (m_0 Gamma)^2),
  $
  with $m_0 = 1.019461 thin "GeV"\/c^2$, $Gamma = 4.249 thin "MeV"\/c^2$, and $2 m_K <= m <= m_0 + 5 Gamma = 1.040706 thin "GeV"\/c^2$.
  The upper limit lies $0.7 thin "MeV"\/c^2$ above the upper edge of the mass window, $1.04 thin "GeV"\/c^2$.
  Of the same distribution extended from $2 m_K$ to infinity, 3.2% lies above the limit.
  The efficiency is defined relative to the $phi.alt$ generated inside the range, and no correction is applied for the part outside: the cross sections refer to this truncated line shape (@sec:xsec).

+ *Vertex.* The production vertex is sampled from a Gaussian centered at $(V_x, V_y, V_z) = (-0.33, -0.36, -5.45) thin "cm"$ with $sigma_(x,y) = 0.1 thin "cm"$. The longitudinal width, $sigma_z = 18.6 thin "cm"$, matches the narrow component of the di-pion luminous region (@sec:vz_pion). Additional samples with $sigma_z = 40 thin "cm"$ populate the tails of the $V_z$ distribution; for both generated samples about 45% of the events are generated with $18.6 thin "cm"$ and 55% with $40 thin "cm"$.

+ *Decay.* Each $phi.alt$ is decayed into $K^+ K^-$ with
  $
    frac(upright("d") N, upright("d")(cos theta))
    = frac(3, 4)(1 - cos^2 theta),
  $
  and uniform decay azimuth, where $theta$ is the angle of the $K^+$ to the beam axis in the $phi.alt$ rest frame. This is the distribution of a transversely polarized $phi.alt$ with the beam axis as quantization axis, as expected for $s$-channel helicity conservation at the small transverse momenta of this analysis. The coherent efficiency depends strongly on this angle (@sec:mc_eff), and the sensitivity of the result to the assumed distribution is not evaluated (@sec:syst_fixed).

+ *Detector simulation.* The kaons are transported through the STAR detector with Starsim/GEANT3, including the detector geometry, material interactions, decays, and the magnetic field. The simulation uses the Run-19 `y2019a` geometry, and the TPC response is simulated with `TpcRS`.

+ *Embedding and reconstruction.* The simulated TPC response is combined with real Run-19 Au+Au zero-bias TPC data using `StTpcMixerMaker`, and the combined events are reconstructed with the `P2019a` configuration, database timestamp `DbV20231208`, and the embedding chain options. The embedded $phi.alt$ therefore sees the occupancy, the out-of-time tracks, and the additional vertices of real events at the collision rates of the data taking.

+ *Analysis output.* The reconstructed events are reduced to the UPCDst format with the association between reconstructed tracks and generated kaons, and then to a tuple with one entry per generated $phi.alt$ that holds the generated and the reconstructed quantities of the same pair. A reconstructed track is associated with a generated kaon through the truth identifier that the reconstruction assigns to it (`idTruth`); no requirement is made on the quality of this association. Reconstructed quantities are used only for pairs whose two tracks are matched to the two generated kaons.

@tab:mc_samples lists the two sample sets.
Each consists of ten files, two produced at RCF and eight at OSC with the same generator settings; every generated $phi.alt$ is kept, also when nothing is reconstructed, so that the files contain the denominator of the efficiency.

#figure(
  kind: table,
  table(columns: (1.1fr, 1.2fr, 1.2fr, 1.2fr, 1.4fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Set], [Generated $p_T$ [GeV/$c$]], [$sigma_z = 18.6 thin "cm"$], [$sigma_z = 40 thin "cm"$], [Selected pairs]),
    table.hline(),
    [Coherent], [0--0.15], [14.8 million], [17.8 million], [137 thousand],
    [Wide range], [0--1], [14.7 million], [17.6 million], [3.6 million],
    table.hline(),
  ),
  caption: [Generated $phi.alt$ of the two embedding sets for the two vertex widths, and selected pairs for the coherent and incoherent analyses, respectively. Applying the intermediate selection to the same wide-range sample gives 123 thousand pairs.],
) <tab:mc_samples>

The embedded pairs are selected with the requirements of the data (@sec:candidates): the two matched kaons on one vertex with unlike charges, $N_"prim" = 2$ in the event, the BBC veto evaluated on the zero-bias event (either side for the coherent and both sides for the intermediate and incoherent selections, as in data), the vertex window and $V_r$, $N_"hits" >= 20$ for both tracks, the pair $p_T$ and rapidity ranges, and the mass window.
Two points of bookkeeping: the embedding tuple stores $N_"fit"$, which counts the vertex, so the requirement $N_"hits" = N_"fit" - 1 >= 20$ (@eq:nhits_cut) is applied as $N_"fit" >= 21$, and the figures of this section show $N_"fit"$; and $N_"prim"$ is the sum over all vertices of the event, as in data.
No requirement is made on the simulated $dif E slash dif x$.
For the intermediate and incoherent samples the identification efficiency measured in data enters as the weight $w_"PID"$ on every selected pair (@eq:pid_weight); for the coherent sample it is a separate factor of the cross section (@sec:pid_eff).

*Check of the tuple.*
The generated decay angle is compared with $3\/4 thin (1 - cos^2 theta)$ for all pairs, for the lower and the upper half of the $p_T$ range, and for $abs(y)$ below and above 0.25 (@fig:mc_decay_coh, @fig:mc_decay_incoh show the first three).
The $chi^2$ for 19 degrees of freedom are 12.5, 12.4, 22.2, 16.0, and 8.5 for the coherent set and 29.4, 26.9, 16.3, 37.5, and 21.4 for the incoherent set.
The largest value, 37.5 for $abs(y) < 0.25$, is not a good $chi^2$; with the 7 million incoherent pairs of this comparison it corresponds to deviations of a few per mille in a bin, far below anything the efficiency is sensitive to.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/decay_angle_coherent.pdf", width: 100%), caption: [Coherent embedding: generated $cos theta$ of the $K^+$ against the beam axis in the pair rest frame, for all pairs and for the lower and upper half of the $p_T$ range, with $3\/4 thin (1 - cos^2 theta)$.]) <fig:mc_decay_coh>],
  [#figure(image("../../plots/mc/decay_angle_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_decay_coh for the incoherent embedding.]) <fig:mc_decay_incoh>],
)

== Event Weights <sec:mc_event_weight>

Each embedded event is weighted by
$
  w_"event" = w(r, R) dot w_(V_z)(z_"gen").
$
- $w(r, R)$, in zero-bias run $r$ and ZDC coincidence rate $R$, makes the embedded events follow the run and rate distribution of the data. The run fixes the state of the detector (dead regions, calibrations), and the coincidence rate represents the beam conditions inside the detector at that moment: the occupancy and the number of out-of-time collisions in the TPC. Weighting in both puts every embedded $phi.alt$ into the detector and beam conditions in which the data were recorded. This is possible because the zero-bias events cover nearly all runs of the data.
- $w_(V_z)(z_"gen")$ reweights the generated vertices, produced with $sigma_z = 18.6$ and $40 thin "cm"$, to the in-time luminous region measured in data.

Both factors describe the event and not the $phi.alt$ kinematics, and they are applied to the generated denominator and to the selected numerator alike.

=== ZDC Rate and Run

The embedding backgrounds are zero-bias events from the same six fills and 35 runs as the signal data.
The two samples are nevertheless distributed differently in time: the zdcmb events are recorded in proportion to $R$, while the zero-bias events are recorded uniformly in time, so the embedding over-represents the low-rate end of each fill.
The detector occupancy, the number of out-of-time tracks, and with them the efficiency of the vertex and $N_"prim"$ requirements depend on the rate: in the embedding the efficiency of the full selection falls by 11% (coherent) and 9% (incoherent) between 1.2 and $5.2 thin "kHz"$ (@fig:mc_eff_rate_coh, @fig:mc_eff_rate_incoh).
An embedding that over-represents low rates would overestimate the efficiency.

The embedding sets the run number to 1, but it keeps the fill number and the ZDC scaler rates of the zero-bias event.
The run of each zero-bias event is recovered from them: the combination of fill, ZDC East, ZDC West, and coincidence rate belongs to exactly one run in the data.
About 5% of the embedded events carry readings that are not in the good-run data and receive zero weight.

The weight is
$
  w(r, R) = frac(N_"data" (r, R) \/ N_"data", N_"MC" (r, R) \/ N_"MC"),
$
in bins of one run times $100 thin "Hz"$ in $R$ (@fig:mc_weight_map).
The target is the distribution of all good-run zdcmb events, which follows the luminosity.
It spans $1.35 < R < 6.6 thin "kHz"$ and is fully covered by the binning; only 0.01% of the data fall in bins without embedded events.

*What the weight achieves.*
@fig:mc_weight_closure to @fig:mc_weight_closure_run compare the embedding with the data in rate, fill, and run.
Without a weight, 10.7% of the coherent embedded events are misplaced in rate, 6.8% in fill, and 11.8% in run (half of the summed absolute difference of the normalized distributions; for the incoherent set the three numbers are 0.4 to 0.6 percentage points lower).
With $w(r, R)$ the embedding has the run and rate distribution of the data; this holds by construction, and the figures show that the binning covers the data.
Two quantities in which the weight is not defined test it:
- the ZDC East and West singles rates, which vary inside a $(r, R)$ bin: the misplaced fraction falls from 9.7% and 8.0% without the weight to 1.4% with it (@fig:mc_weights_east, @fig:mc_weights_west);
- the rates of the pairs that pass the full selection (@sec:mc_validation), which show that the weight derived from all events also holds for the reconstructed signal.

*Alternatives that were tried.*
- A weight in $R$ alone, or in fill and $R$, leaves the mix of runs wrong.
- A weight per run leaves the rate distribution inside each run wrong, because the data follow the rate while the zero-bias events follow time.
Only $w(r, R)$ reproduces rate, fill, and run together.
@fig:mc_weights_misplaced and @fig:mc_weights_misplaced_incoh show the misplaced fraction in the five quantities for each weighting.
These two figures are made with the vertex and $p_T$ weights applied as well, which is why their numbers differ slightly from the ones above and why the weight that is used does not give exactly zero there (0.3% in rate, 0.2% in fill, 0.5% in run).
@tab:mc_weightings shows what the choice does to the efficiency: the unweighted embedding overestimates the efficiency of the full selection by 0.8% (coherent) and 0.6% (incoherent), and the other weightings by 0.1 to 0.3%.
Since the alternatives are known to be wrong and the remaining freedom is this small, the weight is not varied as a systematic source (@sec:syst_fixed).

#figure(
  kind: table,
  table(columns: (1.2fr, 1.3fr, 1.3fr, 1.3fr, 1.3fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Weighting], [Coherent, two-track vertex], [Coherent, full selection], [Incoherent, two-track vertex], [Incoherent, full selection]),
    table.hline(),
    [None], [0.9600 ($+0.56%$)], [0.8006 ($+0.76%$)], [26.185 ($+0.46%$)], [21.238 ($+0.57%$)],
    [$w(R)$], [0.9565 ($+0.20%$)], [0.7972 ($+0.33%$)], [26.114 ($+0.19%$)], [21.166 ($+0.23%$)],
    [$w("fill", R)$], [0.9562 ($+0.17%$)], [0.7962 ($+0.21%$)], [26.096 ($+0.12%$)], [21.137 ($+0.09%$)],
    [$w(r)$], [0.9560 ($+0.14%$)], [0.7964 ($+0.23%$)], [26.101 ($+0.14%$)], [21.152 ($+0.16%$)],
    [$w(r, R)$, used], [0.9546], [0.7946], [26.065], [21.118],
    table.hline(),
  ),
  caption: [Efficiency in percent of two selections in the embedding under the five event weightings, with the change relative to the weight that is used.],
) <tab:mc_weightings>

The effective sample size after this weight is $n_"eff" = (sum w)^2 \/ sum w^2 = 0.84 N$ for both sets.

#figure(image("../../plots/mc/run_zdc_weight_coherent.pdf", width: 75%), caption: [Event weight $w(r, R)$ of the coherent embedding, one column per run in time order, in bins of $100 thin "Hz"$ of the ZDC coincidence rate. White: no embedded event.]) <fig:mc_weight_map>
#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/weight_closure_rate.pdf", width: 100%), caption: [Embedding over data against the ZDC coincidence rate for both sample sets, without (open) and with (filled) the weight $w(r, R)$.]) <fig:mc_weight_closure>],
  [#figure(image("../../plots/mc/weight_closure_fill.pdf", width: 100%), caption: [Same as @fig:mc_weight_closure against the fill.]) <fig:mc_weight_closure_fill>],
  [#figure(image("../../plots/mc/weight_closure_run.pdf", width: 100%), caption: [Same as @fig:mc_weight_closure against the run.]) <fig:mc_weight_closure_run>],
  [#figure(image("../../plots/mc/weights_misplaced_coherent.pdf", width: 100%), caption: [Coherent embedding: misplaced fraction against the data in the ZDC coincidence rate, the fill, the run, and the ZDC East and West singles rates, for the five weightings that were tried.]) <fig:mc_weights_misplaced>],
  [#figure(image("../../plots/mc/weights_misplaced_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_weights_misplaced for the incoherent embedding.]) <fig:mc_weights_misplaced_incoh>],
  [#figure(image("../../plots/mc/weights_closure_east_coherent.pdf", width: 100%), caption: [Coherent embedding over data against the ZDC East singles rate, without a weight and with $w(r, R)$. The weight is not defined in this variable.]) <fig:mc_weights_east>],
  [#figure(image("../../plots/mc/weights_closure_west_coherent.pdf", width: 100%), caption: [Same as @fig:mc_weights_east for the ZDC West singles rate.]) <fig:mc_weights_west>],
  [#figure(image("../../plots/mc/efficiency_rate_coherent.pdf", width: 100%), caption: [Efficiency of the coherent selection in the embedding against the ZDC coincidence rate.]) <fig:mc_eff_rate_coh>],
  [#figure(image("../../plots/mc/efficiency_rate_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_rate_coh for the incoherent selection.]) <fig:mc_eff_rate_incoh>],
)

=== Vertex Distribution <sec:mc_vz_input>

After the pileup correction the data contain only in-time pairs, whose vertices follow the in-time luminous region.
Its shape, $f_"lum"$, is the double Gaussian fitted to the TOF-matched di-pions (@sec:vz_pion), the same function that gives $epsilon_(V_z)$.
It is an input from data: the vertex distribution of the embedding is set to $f_"lum"$ and is not tuned to the vertices of the $phi.alt$ candidates.
The generated vertex distribution of a sample set is the mixture of its two generated widths,
$
  g_"MC" (z) = f_"narrow" G(z; -5.45, 18.6) + (1 - f_"narrow") G(z; -5.45, 40) quad [z "in cm"],
$
where $G$ is a unit-area Gaussian and $f_"narrow"$ is the fraction of the events generated with $sigma_z = 18.6 thin "cm"$, counted separately for the coherent and incoherent sets.
The weight is
$
  w_(V_z)(z) = f_"lum" (z) \/ g_"MC" (z).
$
Dividing by the mixture, rather than by the Gaussian of each event's own sample, keeps the $18.6 thin "cm"$ events from large weights in the tails, where the $40 thin "cm"$ events are.

*Why it matters.*
The coherent efficiency depends strongly on the vertex position: it is 0.87% at the center of the TPC and 0.52 to 0.55% at the edges of the vertex window (@fig:mc_eff_vz_coh), because kaons at the lower edge of the momentum acceptance are lost when the track is short.
For the incoherent sample the dependence is weak (@fig:mc_eff_vz_incoh).
The vertex distribution of the embedding therefore has to be that of the in-time data, and it is taken from the di-pions rather than from the $phi.alt$ candidates because those contain out-of-time pairs before weighting and are few.

*Closure.*
The weighted generated vertices follow $f_"lum"$ within 0.8% (coherent) and 0.5% (incoherent) over the vertex window (@fig:mc_vz_weight to @fig:mc_vz_closure), and $n_"eff" = 0.965 N$ inside the window.
A test with content is the reconstructed $V_z$ of the selected pairs, which is compared with the data in @sec:mc_validation.

The embedding efficiencies are defined for generated vertices inside the window $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.
The fraction of the luminous region inside the window is $epsilon_(V_z)$ (@sec:vz_nominal), applied separately.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/vz_generated_coherent.pdf", width: 100%), caption: [Generated $V_z$ of the coherent embedding: the two generated widths, their sum, the in-time luminous region, and the weighted embedding. Dashed lines mark the vertex window.]) <fig:mc_vz_weight>],
  [#figure(image("../../plots/mc/vz_weight.pdf", width: 100%), caption: [Vertex weight $w_(V_z)$ against the generated $V_z$ for both sample sets.]) <fig:mc_vz_weight_fn>],
  [#figure(image("../../plots/mc/vz_closure.pdf", width: 100%), caption: [Weighted embedding over the luminous region against the generated $V_z$.]) <fig:mc_vz_closure>],
  [#figure(image("../../plots/mc/efficiency_vz_coherent.pdf", width: 100%), caption: [Efficiency of the coherent selection against the generated $V_z$.]) <fig:mc_eff_vz_coh>],
  [#figure(image("../../plots/mc/efficiency_vz_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_vz_coh for the incoherent selection.]) <fig:mc_eff_vz_incoh>],
)

== Validation against Data <sec:mc_validation>

Before the embedding is used for corrections, its reconstructed signal is compared with the data.
The comparisons use the matched pairs that pass the selection of the data in the mass window, with all weights of @eq:mc_weight, scaled to the data.
The weight of the generated $p_T$ spectrum is part of them; it is derived in @sec:mc_shapes, after this section, and is used here already because the kaon kinematics depend on it.
The data are the pileup-weighted ULS pairs in the same window (44 weighted pairs for the coherent and 362 for the incoherent sample); they include the identification requirements and the background under the peak, about 12%.
With so few coherent pairs the comparisons are tests of gross features, and the quoted $chi^2$ values use the data uncertainties only.

=== Mass Line Shape and Resolution

The reconstructed mass of the embedded coherent pairs is not a Voigtian (@fig:mc_mass_shape to @fig:mc_mass_reco).
- At low pair $p_T$ the kaon momentum is set by the pair mass, and the tracking efficiency rises steeply with it. The selected pairs therefore come mostly from the high-mass side of the Breit–Wigner: their mean generated mass is $1023.5 thin "MeV"\/c^2$, against $1019.2 thin "MeV"\/c^2$ for all generated pairs.
- Energy loss in the material moves the reconstructed mass $5.4 thin "MeV"\/c^2$ below the generated one on average, with an RMS of $4.1 thin "MeV"\/c^2$.
The two effects combine to a mean reconstructed mass of $1018.1 thin "MeV"\/c^2$ before the mass-window requirement, below the $phi.alt$ mass.
The data show the same displacement: the Voigtian fitted to the coherent candidates peaks at $1018.1 plus.minus 1.6 thin "MeV"\/c^2$ (@sec:yield_fit).
A mean and a fitted peak are not the same quantity; the like-for-like comparison is the fit of the embedded shape itself to the data, described next, which moves the shape by $0.8 thin "MeV"\/c^2$, within its uncertainty of about $1 thin "MeV"\/c^2$.
This agreement is a test of the part of the simulation that matters most for the coherent efficiency, the energy loss and the acceptance of kaons near the tracking threshold: a peak position off by a few $"MeV"\/c^2$ would have shown that the kaon momenta at which tracks are found are not those of the data.
For the incoherent pairs the acceptance is flat in mass and the shift is $-0.1 thin "MeV"\/c^2$ with an RMS of $2.2 thin "MeV"\/c^2$ (@fig:mc_mass_shift_incoh).

The reconstructed shape is tested on the data as a template: the signal is the embedded shape, with its yield and a common shift in mass as the only free parameters, added to the nominal background and fitted to the data mass spectrum with the same likelihood as the Voigtian (@fig:mc_template_fit, @fig:mc_template_fit_incoh).
- The fit moves the template by $+0.8^(+1.0)_(-1.1) thin "MeV"\/c^2$ (coherent) and $+0.2 plus.minus 0.2 thin "MeV"\/c^2$ (incoherent), with the uncertainty taken where $-2 ln L$ rises by one unit: the peak positions of embedding and data agree within the statistical uncertainty of the data.
- The template describes both spectra as well as the Voigtian with free mass and width, with one parameter less: $chi^2\/"ndf" = 34.9\/35$ against $39.7\/34$ for the coherent and $119.0\/135$ against $118.7\/134$ for the incoherent sample.
- The signal yields of the two models agree: $39.3 plus.minus 10.2$ pairs with the template against $37.5 plus.minus 12.5$ with the Voigtian for the coherent sample, and $322.2 plus.minus 18.6$ against $324.2 plus.minus 19.0$ for the incoherent sample.
- Convolving the template with an additional Gaussian does not improve either fit: the likelihood is best with no additional smearing, and rises by one unit of $-2 ln L$ at a width of about $2.6 thin "MeV"\/c^2$ for the coherent and $0.9 thin "MeV"\/c^2$ for the incoherent sample (@fig:mc_smear_coh, @fig:mc_smear_incoh).
The mass resolution of the embedding is adequate at the precision of the data.
The template is used as the signal-shape variation of @sec:syst_signal.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/mass_generated_coherent.pdf", width: 100%), caption: [Coherent embedding: generated mass of all generated pairs and of the selected pairs.]) <fig:mc_mass_shape>],
  [#figure(image("../../plots/mc/mass_shift_coherent.pdf", width: 100%), caption: [Coherent embedding: reconstructed minus generated mass of the selected pairs.]) <fig:mc_mass_shift>],
  [#figure(image("../../plots/mc/mass_reconstructed_coherent.pdf", width: 100%), caption: [Coherent embedding: generated and reconstructed mass of the selected pairs before the mass-window requirement (dashed lines).]) <fig:mc_mass_reco>],
  [#figure(image("../../plots/mc/mass_template_fit_coherent.pdf", width: 100%), caption: [Coherent data mass spectrum fitted with the Voigtian and with the reconstructed mass distribution of the embedding as a fixed template.]) <fig:mc_template_fit>],
  [#figure(image("../../plots/mc/mass_smearing_scan_coherent.pdf", width: 100%), caption: [Coherent sample: change of $-2 ln L$ of the template fit when the embedded mass shape is convolved with an additional Gaussian of width $sigma_"extra"$.]) <fig:mc_smear_coh>],
  [#figure(image("../../plots/mc/mass_smearing_scan_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_smear_coh for the incoherent sample.]) <fig:mc_smear_incoh>],
  [#figure(image("../../plots/mc/mass_shift_incoherent.pdf", width: 100%), caption: [Incoherent embedding: reconstructed minus generated mass of the selected pairs.]) <fig:mc_mass_shift_incoh>],
  [#figure(image("../../plots/mc/mass_template_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_template_fit for the incoherent sample.]) <fig:mc_template_fit_incoh>],
)

=== Track Hits and Kaon Kinematics

@fig:mc_hits_coh to @fig:mc_kaon_eta_incoh compare $N_"fit"$, the number of $dif E slash dif x$ hits, $p_T$, and $eta$ of the kaons of the selected pairs.
The embedding carries the weight of the generated $p_T$ spectrum, so no further reweighting of the tracks is needed for the comparison.
- *Kaon $p_T$ and $eta$.* The $p_T$ shapes agree for both samples ($chi^2\/"ndf" = 8.5\/9$ coherent, $24.0\/17$ incoherent), and so does the incoherent $eta$ ($7.2\/18$). The coherent $eta$ comparison is the poorest of the set ($27.5\/18$): the data have more pairs at positive rapidity than the embedding, which is generated flat in $y$ (mean kaon $eta$ of $0.24 plus.minus 0.09$ against 0.09, a $1.6 sigma$ difference). This is the same asymmetry as in $dif sigma \/ dif y$ and is within its statistical uncertainty.
- *$N_"fit"$.* The distributions agree in shape ($9.2\/18$ and $30.7\/27$). The means differ by about one and a half hits in opposite directions for the two samples: $33.1 plus.minus 0.9$ in data against 31.6 in the embedding for the coherent kaons, and $50.4 plus.minus 0.5$ against 51.9 for the incoherent kaons.
- *$dif E slash dif x$ hits.* The data have more hits than the embedding in the coherent sample ($27.0 plus.minus 1.0$ against 23.2; $31.6\/22$) and slightly fewer in the incoherent sample ($46.2 plus.minus 0.5$ against 47.5; $26.8\/30$).

The number of $dif E slash dif x$ hits does not enter the correction: no requirement is made on it, and the identification efficiency is determined from data.
$N_"fit"$ enters through the requirement $N_"hits" >= 20$, which both samples pass with 99.9% efficiency or more in the embedding once the two tracks form a vertex (@tab:mc_cutflow).
A difference of one or two hits in the mean therefore changes nothing unless the tail at low $N_"fit"$ is wrong.
The tail is empty: with the requirement lowered to 15 hits no data pair has a kaon with 15 to 19 hits, and 0.03% of the embedded pairs do (@fig:mc_minhits_coh, @fig:mc_minhits_incoh), because the vertex finder already requires 20 fit points on the tracks that form a vertex (@sec:minuit_vertex).
Moving the requirement to 15 and 25 in data and embedding together is the corresponding variation, and both pass (@sec:syst_nhits).

*Radial vertex position.*
The analysis requires $V_r <= 5 thin "cm"$ in data and in the embedding.
@fig:mc_vr_coh and @fig:mc_vr_incoh compare the $V_r$ of the candidates selected without this requirement.
The distributions agree.
- _Below $5 thin "cm"$._ Of the pairs with $V_r <= 5 thin "cm"$, those with $3 < V_r <= 5 thin "cm"$ are $(17 plus.minus 6)%$ in the coherent data against 15.9% in the embedding, and $(6.1 plus.minus 1.3)%$ against 5.3% for the incoherent sample. This is what the tighter requirement at $3 thin "cm"$, used as a variation, removes (@sec:syst_vr).
- _Above $5 thin "cm"$._ This is what the nominal requirement removes. The data have 7.2 sideband-subtracted incoherent pairs between 5 and $10 thin "cm"$ next to 319.9 below, a loss of 2.2%; the requirement removes 2.2% of the embedded pairs (@tab:mc_cutflow). For the coherent sample the data have 1.7 pairs between 5 and $10 thin "cm"$ next to 38.7 below, 4%, against 3.0% in the embedding; with fewer than two pairs this number carries no statistical weight.
The requirement at $5 thin "cm"$ is therefore described by the embedding within the precision of the data, and so is the tighter one at $3 thin "cm"$.

=== Event Quantities of the Selected Pairs

The ZDC coincidence, East, and West rates of the selected embedded pairs agree with those of the data pairs (@fig:mc_zdc_selected to @fig:mc_zdc_west_incoh).
The weight $w(r, R)$ is derived from all events before any selection, and the efficiency depends on the rate; the agreement after the full selection shows that the embedding has the rate dependence of the data.
The mean coincidence rate of the selected incoherent pairs is $3.07 plus.minus 0.03 thin "kHz"$ in data and $3.09 thin "kHz"$ in the embedding; for the coherent pairs it is $3.24 plus.minus 0.08 thin "kHz"$ against $3.09 thin "kHz"$, a $1.8 sigma$ difference ($chi^2\/"ndf" = 13.0\/7$).
The singles rates agree ($chi^2\/"ndf"$ of $8.3\/9$ and $5.2\/6$ for the coherent, $8.8\/10$ and $2.5\/8$ for the incoherent pairs).
The $chi^2$ of the incoherent coincidence-rate comparison is large ($33\/8$), but 26 of it come from a single bin with one observed pair where 5.5 are expected. The $chi^2$ uses the uncertainty of that one weighted pair; the Poisson probability to observe at most one pair for 5.5 expected is about 3%, an unlikely but not an alarming fluctuation among the bins that are compared.

The reconstructed $V_z$ of the selected pairs also agrees (@fig:mc_vz_selected_coh, @fig:mc_vz_selected_incoh; $chi^2\/"ndf" = 24.6\/17$ and $19.2\/17$).
This tests three things together: the pileup weight of the data, the vertex weight of the embedding, and the $V_z$ dependence of the efficiency.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/kaon_nhits_fit_coherent.pdf", width: 100%), caption: [Coherent sample: $N_"fit"$ of the kaons of the pairs in the mass window, data (pileup weighted) and weighted embedding scaled to the data.]) <fig:mc_hits_coh>],
  [#figure(image("../../plots/mc/kaon_nhits_dedx_coherent.pdf", width: 100%), caption: [Coherent sample: number of $dif E slash dif x$ hits of the kaons.]) <fig:mc_dedx_coh>],
  [#figure(image("../../plots/mc/kaon_pt_coherent.pdf", width: 100%), caption: [Coherent sample: kaon $p_T$.]) <fig:mc_kaon_pt_coh>],
  [#figure(image("../../plots/mc/kaon_eta_coherent.pdf", width: 100%), caption: [Coherent sample: kaon pseudorapidity.]) <fig:mc_kaon_eta_coh>],
  [#figure(image("../../plots/mc/kaon_nhits_fit_incoherent.pdf", width: 100%), caption: [Incoherent sample: $N_"fit"$ of the kaons of the pairs in the mass window, data (pileup weighted) and weighted embedding scaled to the data.]) <fig:mc_hits_incoh>],
  [#figure(image("../../plots/mc/kaon_nhits_dedx_incoherent.pdf", width: 100%), caption: [Incoherent sample: number of $dif E slash dif x$ hits of the kaons.]) <fig:mc_dedx_incoh>],
  [#figure(image("../../plots/mc/kaon_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: kaon $p_T$.]) <fig:mc_kaon_pt_incoh>],
  [#figure(image("../../plots/mc/kaon_eta_incoherent.pdf", width: 100%), caption: [Incoherent sample: kaon pseudorapidity.]) <fig:mc_kaon_eta_incoh>],
  [#figure(image("../../plots/mc/min_hits_coherent.pdf", width: 100%), caption: [Coherent sample: smaller $N_"hits"$ of the two kaons, data with the requirement lowered to 15 and embedding without a hit requirement.]) <fig:mc_minhits_coh>],
  [#figure(image("../../plots/mc/min_hits_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_minhits_coh for the incoherent sample.]) <fig:mc_minhits_incoh>],
  [#figure(image("../../plots/mc/vr_data_coherent.pdf", width: 100%), caption: [Coherent sample: $V_r$ of the candidates selected without the $V_r$ requirement, data (pileup weighted, sideband subtracted) and weighted embedding scaled to the data at $V_r <= 5 thin "cm"$; the lines mark 3 and $5 thin "cm"$.]) <fig:mc_vr_coh>],
  [#figure(image("../../plots/mc/vr_data_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_vr_coh for the incoherent sample.]) <fig:mc_vr_incoh>],
  [#figure(image("../../plots/mc/zdc_rate_coherent.pdf", width: 100%), caption: [ZDC coincidence rate of the selected coherent pairs, data and weighted embedding.]) <fig:mc_zdc_selected>],
  [#figure(image("../../plots/mc/zdc_rate_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_zdc_selected for the incoherent pairs.]) <fig:mc_zdc_selected_incoh>],
  [#figure(image("../../plots/mc/zdc_east_coherent.pdf", width: 100%), caption: [ZDC East singles rate of the selected coherent pairs.]) <fig:mc_zdc_east_coh>],
  [#figure(image("../../plots/mc/zdc_west_coherent.pdf", width: 100%), caption: [ZDC West singles rate of the selected coherent pairs.]) <fig:mc_zdc_west_coh>],
  [#figure(image("../../plots/mc/zdc_east_incoherent.pdf", width: 100%), caption: [ZDC East singles rate of the selected incoherent pairs.]) <fig:mc_zdc_east_incoh>],
  [#figure(image("../../plots/mc/zdc_west_incoherent.pdf", width: 100%), caption: [ZDC West singles rate of the selected incoherent pairs.]) <fig:mc_zdc_west_incoh>],
  [#figure(image("../../plots/mc/vz_selected_coherent.pdf", width: 100%), caption: [Reconstructed $V_z$ of the selected coherent pairs, data (pileup weighted) and weighted embedding.]) <fig:mc_vz_selected_coh>],
  [#figure(image("../../plots/mc/vz_selected_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_vz_selected_coh for the incoherent pairs.]) <fig:mc_vz_selected_incoh>],
)

== Generated Spectra <sec:mc_shapes>

The embedding is generated flat in $p_T$ and $y$.
The efficiency varies across a bin, strongly so in the coherent sample, so the result depends on the spectrum inside the bins.
The generated pairs are weighted to a spectrum taken from data.

=== Coherent: Shape of the Coherent Peak from $rho^0$ <sec:mc_shape_coh>

The coherent $phi.alt$ sample has too few pairs to determine its own $p_T$ shape.
The shape is measured with coherent $rho^0 -> pi^+ pi^-$ in the same data.
The reconstructed $rho^0$ spectrum is fitted directly, without a correction for resolution or acceptance: the pions of a $rho^0$ have momenta of 270 to $450 thin "MeV"\/c$ in its rest frame, far above the tracking threshold, so both effects are taken to be small against the structure that is fitted. This is an assumption of the procedure; its consequence for the $phi.alt$ is covered by the check against the $phi.alt$ data below.
The function is
$ (dif N) / (dif p_T) prop p_T thin e^(-b thin p_T^2) thin [1 - c thin e^(-p_T^2 \/ (2 s^2))]. $ <eq:rho_shape>
$b$ is the slope of the falling side of the coherent peak; $c$ and $s$ are the depth and the width of the suppression at very low $p_T$ caused by the destructive interference of the two production amplitudes.

The $rho^0$ sample uses the event selection and the vertex window of the $phi.alt$ analysis, $abs(n sigma_pi) < 3$, $0.6 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, $abs(y) < 0.5$, and a TOF match on at least one track, so that it contains no out-of-time pileup; like-sign pairs are subtracted.
The fit has two steps: an incoherent contribution $prop p_T thin e^(-b_"inc" p_T^2)$ is fitted in $0.25 < p_T < 0.60 thin "GeV"\/c$, which gives $b_"inc" = 5.9 thin ("GeV"\/c)^(-2)$, and fixed; @eq:rho_shape is then fitted from 0 to $0.10 thin "GeV"\/c$ (@fig:mc_rho_pt).
The result is
$ b = 410.6 plus.minus 4.6 thin ("GeV"\/c)^(-2), wide c = 0.914 plus.minus 0.007, wide s = 20.5 plus.minus 0.5 thin "MeV"\/c, $ <eq:rho_shape_result>
with $chi^2\/"ndf" = 47.9\/36$.
Fit ranges ending at $0.08$ and $0.12 thin "GeV"\/c$ move $b$ to 430 and 399 and $s$ to 21.8 and $19.7 thin "MeV"\/c$; above about $0.10 thin "GeV"\/c$ the spectrum has diffractive structure that the function does not describe.
The incoherent contribution below $0.1 thin "GeV"\/c$ is 2.9%.

The weight of a coherent embedded pair is @eq:rho_shape evaluated at the generated $p_T$ (@fig:mc_gen_pt_coh).
The function is also used between 0.10 and $0.15 thin "GeV"\/c$, the part of the generated range above the measurement, where it does not describe the $rho^0$ spectrum; this region carries about 2% of the weight and enters the result only through the pairs that migrate from there into the last bin.
Using the $rho^0$ shape for the $phi.alt$ is justified for coherent production: the photon couples to the nucleus as a whole, so the $p_T$ shape of the coherent peak measures the size of the nucleus and the photon flux, which are the same for every vector meson.
The same argument does not hold for incoherent production (@sec:mc_shape_incoh).

*Check against the $phi.alt$ data.*
With $c$ and $s$ fixed, the slope $b$ is scanned, and for each value the reconstructed $p_T$ distribution of the weighted embedding is compared with the sideband-subtracted data in ten bins of $10 thin "MeV"\/c$ (@fig:mc_coh_scan).
The $chi^2$ uses the expected fluctuation of each bin rather than the observed one, so that bins with few pairs are treated correctly.
The best value is $b = 385$ with a $1 sigma$ interval of 299 to $481 thin ("GeV"\/c)^(-2)$, compatible with the $rho^0$ value; at $b = 411$ the $chi^2\/"ndf"$ is $7.1\/9$.
@fig:mc_coh_check shows the data against the reconstructed embedding for four generated shapes.
The embedding without a $p_T$ weight is disfavoured ($21.3\/9$); weighting with the STARlight coherent $phi.alt$ spectrum ($8.6\/9$) describes the data as well, and so does weighting with the measured $rho^0$ histogram in place of the fitted function ($7.5\/9$, not drawn).
The fitted slope is used as the variation of the generated $p_T$ shape (@sec:syst_generated).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/pt_shape_rho_coherent.pdf", width: 100%), caption: [Pair $p_T$ of coherent $rho^0$ (TOF-matched, $abs(y) < 0.5$, like-sign subtracted) with the fit of @eq:rho_shape plus the fixed incoherent contribution; dotted: the same without the low-$p_T$ suppression.]) <fig:mc_rho_pt>],
  [#figure(image("../../plots/mc/generated_pt_coherent.pdf", width: 100%), caption: [Generated pair $p_T$ of the coherent embedding as generated and with the $p_T$ weight; dashed lines mark the measured range.]) <fig:mc_gen_pt_coh>],
  [#figure(image("../../plots/mc/pt_shape_chi2_coherent.pdf", width: 100%), caption: [$chi^2$ of the coherent $phi.alt$ data against the reconstructed embedding as a function of the slope $b$, with $c$ and $s$ fixed; the band marks $chi^2_"min" + 1$.]) <fig:mc_coh_scan>],
  [#figure(image("../../plots/mc/pt_shape_check_coherent.pdf", width: 100%), caption: [Coherent $phi.alt$ data in ten $p_T$ bins against the reconstructed embedding with four generated shapes: the $rho^0$ shape (nominal), the best slope of the scan, the STARlight spectrum, and no weight.]) <fig:mc_coh_check>],
)

=== Incoherent: Slope from the $phi.alt$ Data <sec:mc_shape_incoh>

*The $rho^0$ slope is not used for incoherent production.*
In incoherent production the photon interacts with a single nucleon, and the $p_T$ slope reflects the size of that interaction, which depends on the vector meson: the measurements at HERA show that the slopes of different vector mesons on the nucleon differ strongly.
The $rho^0$ therefore cannot stand in for the $phi.alt$ here, in contrast to coherent production, where the nucleus sets the scale.
For reference only, @fig:mc_rho_pt_incoh shows the $rho^0$ spectrum in the incoherent range with a fit of $p_T thin e^(-b p_T^2)$: it gives $b = 3.84 plus.minus 0.05 thin ("GeV"\/c)^(-2)$, does not describe the spectrum ($chi^2\/"ndf" = 291\/118$), and changes between 3.5 and 4.5 with the fit range.
This value is $1.4 sigma$ from the slope of the $phi.alt$ data given below, so the two measurements of this analysis would not by themselves exclude the $rho^0$ slope.
The decision does not rest on that comparison. It rests on the physics argument, and on the fact that the incoherent $phi.alt$ sample is large enough to determine its own slope, so that nothing has to be borrowed.
The $rho^0$ slope enters no number of the analysis, neither the nominal result nor a variation. It appears once more, as a deliberate sabotage of the stress test (@sec:mc_incoh_correction).

*Slope from the $phi.alt$ data.*
The incoherent $phi.alt$ sample has enough pairs to determine its own slope.
The spectrum is taken as
$ (dif N) / (dif p_T) prop p_T thin e^(-b thin p_T^2), $ <eq:incoh_shape>
and for each $b$ on a grid, the selected embedded pairs are weighted with @eq:incoh_shape at the generated $p_T$, with the event weight, and with the identification weight (the data contain the identification requirements), and their reconstructed $p_T$ distribution in the seven analysis bins is compared with the sideband-subtracted data.
The minimum is at
$ b = 3.39 thin ("GeV"\/c)^(-2), quad 3.08 < b < 3.71 "at" chi^2_"min" + 1, $
with $chi^2\/"ndf" = 1.6\/5$ (@fig:mc_incoh_scan, @fig:mc_incoh_check); the unweighted embedding gives $49.4\/6$.
@fig:mc_gen_pt_incoh shows the generated spectrum with this weight.
The bounds of this interval are the variations of the generated $p_T$ shape (@sec:syst_generated): all variations of the incoherent slope come from the $phi.alt$ data themselves.
The slope of the corrected spectrum in the combined fit (@eq:joint_result) is consistent with the value used to weight the embedding.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/pt_shape_chi2_incoherent.pdf", width: 100%), caption: [$chi^2$ of the incoherent $phi.alt$ data against the reconstructed embedding as a function of the slope $b$; the band marks $chi^2_"min" + 1$.]) <fig:mc_incoh_scan>],
  [#figure(image("../../plots/mc/pt_shape_incoherent.pdf", width: 100%), caption: [Incoherent $phi.alt$ data in the analysis bins against the reconstructed embedding with the fitted slope (nominal) and with no weight.]) <fig:mc_incoh_check>],
  [#figure(image("../../plots/mc/pt_shape_rho_incoherent.pdf", width: 100%), caption: [Pair $p_T$ of $rho^0$ up to $1 thin "GeV"\/c$ with $p_T thin e^(-b p_T^2)$ fitted in the incoherent range. Shown for reference; this slope is not used for the $phi.alt$.]) <fig:mc_rho_pt_incoh>],
  [#figure(image("../../plots/mc/generated_pt_incoherent.pdf", width: 100%), caption: [Generated pair $p_T$ of the incoherent embedding as generated and with the $p_T$ weight.]) <fig:mc_gen_pt_incoh>],
)

=== Intermediate: Combined $phi.alt$ Spectrum <sec:mc_shape_intermediate>

Both production mechanisms contribute between $0.10$ and $0.30 thin "GeV"\/c$. To fix their relative weights without using the two yields being corrected, we fit the model of @eq:joint_model to the four coherent and seven incoherent points. Denote this reference spectrum in $t = p_T^2$ by $D_11(t)$. The embedding is generated uniformly in $p_T$, so its weight includes the Jacobian
$ w_(p_T)(p_T) prop 2 p_T D_11(p_T^2). $ <eq:intermediate_weight>
The reference uses the Woods–Saxon form factor with $R_"WS" = 7.204 thin "fm"$, the interference suppression of @sec:joint_model, and an exponential incoherent term with $b = 3.395 thin ("GeV"\/c)^(-2)$. We use the same weight for the response and the initial unfolding prior. The reference stays fixed when all 13 measured points enter the fit in @sec:joint_results.

#figure(image("../../plots/intermediate/prior_pt.pdf", width: 65%), caption: [Generated $phi.alt$ spectrum used to correct the two intermediate bins. The coherent and incoherent contributions have the relative normalization of the 11-point reference fit. Their sum has unit integral over $0 < p_T <= 1 thin "GeV"\/c$. Only the measured intermediate interval is shown.]) <fig:mc_prior_intermediate>

We repeat the correction with the dipole form of @eq:joint_incoh fitted to the same 11 points ($Q_0^2 = 0.791 thin ("GeV"\/c)^2$), rebuilding the response, the feed-in fractions and the prior together. This gives the shape uncertainty (@sec:syst_generated). After normalization to the observed signal, the folded reference spectrum gives $chi^2\/"ndf"=1.55\/1$, compared with $2.34\/1$ for flat $p_T$. A scan of the incoherent slope against the two intermediate yields has a minimum at $b = 16.75 thin ("GeV"\/c)^(-2)$. With a floating normalization, two bins leave no degrees of freedom to test that shape. We use the scan only as a check.

=== Rapidity <sec:mc_shape_y>

The embedding is flat in $y$ within $abs(y) < 0.55$, and no rapidity weight is applied: over one unit of rapidity around zero the photoproduction cross section is assumed to vary slowly, and the data do not ask for more.
The measured $dif sigma \/ dif y$ fitted with $1 + a y^2$ gives $a = -1.24 plus.minus 2.30$ (coherent) and $0.74 plus.minus 0.98$ (incoherent), both compatible with zero, and a constant describes both ($chi^2\/"ndf" = 2.3\/2$ and $0.65\/4$; @fig:mc_yshape_coh, @fig:mc_yshape_incoh).
A variation that reweights the embedding to the fitted shapes was built. Since both slopes are compatible with zero, it does not represent a known difference between data and simulation, and no uncertainty is assigned from it (@sec:syst_generated).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/y_shape_coherent.pdf", width: 100%), caption: [Measured coherent $dif sigma \/ dif y$ with a constant and with $N (1 + a y^2)$.]) <fig:mc_yshape_coh>],
  [#figure(image("../../plots/mc/y_shape_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_yshape_coh for the incoherent sample.]) <fig:mc_yshape_incoh>],
)

=== How the $p_T$ Shape Enters the Two Projections <sec:mc_shape_projections>

The generated $p_T$ slope matters differently for the $p_T$ bins and for the $y$ bins.
- A $p_T$ bin is narrow compared with the scale $1\/sqrt(b)$ of the spectrum, so its efficiency barely depends on $b$. For the incoherent sample the cross section summed over the $p_T$ bins changes by $minus.plus 0.3%$ between the bounds of the slope.
- A $y$ bin integrates over the whole $p_T$ range, across which the incoherent efficiency rises by a factor of four, so its efficiency follows the assumed spectrum: the cross section summed over the $y$ bins changes by $minus.plus 2.8%$ between the bounds.
For coherent production we vary the $p_T$ shape using the slope fitted to the $phi.alt$ data in place of the $rho^0$ slope. @tab:syst_pt gives the binwise uncertainties for both samples.
The coherent $p_T$ bins are unfolded, which removes most of their dependence on the prior (@sec:mc_iterations); the rapidity bins keep theirs, because no unfolding in $y$ can remove the dependence of a $y$ bin on the $p_T$ spectrum inside it.

== Efficiency <sec:mc_eff>

The efficiency of a bin of pair $p_T$ or $y$ is the ratio
$ epsilon_"bin" = (sum w_"MC" " of the selected pairs reconstructed in the bin") / (sum w_"MC" " of the generated pairs generated in the bin"), $ <eq:mc_eff>
with the weights of @eq:mc_weight.
The denominator contains the pairs generated with the vertex inside the $V_z$ window and, for a $p_T$ bin, with $abs(y^"gen") < 0.5$, or for a $y$ bin, within the $p_T$ range of the sample.
The numerator uses reconstructed quantities, so $epsilon_"bin"$ contains the net migration between bins in addition to the efficiency; how the migration is treated in each sample is the subject of @sec:mc_correction.
It includes the geometrical acceptance, the tracking of both kaons, the reconstruction of the two-track vertex, the $N_"prim" = 2$ requirement, the BBC veto on the zero-bias event, $N_"hits"$, the mass window, and for the intermediate and incoherent samples the kaon identification through $w_"PID"$.
It does not include the factors of @sec:efficiencies measured with data: $epsilon_(V_z)$, the fraction of the luminous region inside the vertex window; the BBC veto efficiency of the signal event itself; $f_(N_"prim")$, the ratio of data to embedding for the efficiency of the $N_"prim" = 2$ requirement (@sec:nprim); and the coherent identification efficiency.

@tab:mc_cutflow shows how the efficiency is built up, @fig:mc_eff_coh to @fig:mc_eff2d_incoh show the efficiencies, and @tab:mc_eff lists them for the coherent and incoherent samples. The intermediate efficiencies are given with the response in @sec:mc_intermediate_correction.

#figure(
  kind: table,
  table(columns: (2fr, 1fr, 1fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([Requirement], [Coherent], [Incoherent]),
    table.hline(),
    [Both kaons reconstructed], [0.0100], [0.2735],
    [On one vertex], [0.9966], [0.9997],
    [Vertex has two primary tracks], [0.9542], [0.9533],
    [$N_"prim" = 2$ in the event], [0.8746], [0.8660],
    [BBC veto on the zero-bias event], [0.9974], [0.9994],
    [$N_"hits" >= 20$], [0.9990], [0.9994],
    [Vertex window (reconstructed)], [0.9978], [0.9988],
    [$V_r <= 5 thin "cm"$], [0.9702], [0.9779],
    [Pair $y$ and $p_T$ (reconstructed)], [0.9894], [0.9857],
    [Mass window], [0.9972], [0.9822],
    [Kaon identification], [from data], [0.9906],
    table.hline(stroke: 0.5pt),
    [All], [0.00795], [0.2112],
    table.hline(),
  ),
  caption: [Efficiency of each requirement in the weighted embedding, relative to the previous one, for pairs generated in the vertex window, $abs(y) < 0.5$, and the $p_T$ range of the sample.],
) <tab:mc_cutflow>

The table shows where the efficiency is lost and which parts of the simulation it depends on.
Almost all of the loss is in the first line, the reconstruction of both kaons as primary tracks: only 1.0% of the coherent and 27% of the incoherent pairs pass it.
Once both kaons are reconstructed, the remaining requirements keep 79% (coherent) and 77% (incoherent) of the pairs, of which the largest single loss, 13%, is the $N_"prim" = 2$ requirement, an effect of the zero-bias event and not of the simulation of the kaons.
The BBC veto evaluated on the zero-bias event costs 0.3% or less, which confirms that random BBC vetoes are negligible and that the veto efficiency of @sec:bbc_coh is a property of the signal event.
- *Coherent.* The efficiency is 0.8% on average. A coherent $phi.alt$ is nearly at rest in the transverse plane, and its kaons have $p approx 127 thin "MeV"\/c$ at mid-rapidity, below the momentum at which a kaon crosses enough of the TPC to be reconstructed. The efficiency vanishes at $y = 0$ and rises with $abs(y)$, where the longitudinal boost raises the kaon momenta (@fig:mc_eff_coh_y); the central rapidity bin has about half the efficiency of the outer ones (0.51% against 0.99% and 1.22%). The two outer bins differ by 23%, the positive side being higher. This comes from the vertex distribution: the efficiency of an outer bin depends strongly on $V_z$, in opposite directions for the two bins (for vertices between $-40$ and $-25 thin "cm"$ the bin at positive rapidity has eight times the efficiency of the one at negative rapidity, and between $+25$ and $+40 thin "cm"$ the reverse), the embedding is symmetric under $(y, V_z) -> (-y, -V_z)$ within its statistics, and the luminous region is centered at about $V_z = -5 thin "cm"$ (@sec:vz_pion), on the side that favors positive rapidity. The data show more pairs at positive rapidity as well (@sec:mc_validation). The efficiency falls with $p_T$ by a third across the coherent peak because it is set by the softer kaon: with increasing pair $p_T$ the two kaons share the momentum less evenly, the mean generated $p_T$ of the softer kaon falls from 104 to $91 thin "MeV"\/c$ across the four bins, and at a fixed $p_T$ of the softer kaon the efficiency is nearly the same in all of them.
- *Incoherent.* The efficiency rises from 9% to 38% with $p_T$, as the kaons move away from the tracking threshold, and is flat in $y$ at 21%.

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
    [$y$], [], [], [$y$], [],
    [$-0.50$ to $-0.25$], [0.992], [], [$-0.5$ to $-0.3$], [21.28],
    [$-0.25$ to $0.25$], [0.510], [], [$-0.3$ to $-0.1$], [21.58],
    [$0.25$ to $0.50$], [1.220], [], [$-0.1$ to $0.1$], [20.97],
    [], [], [], [$0.1$ to $0.3$], [21.57],
    [], [], [], [$0.3$ to $0.5$], [21.56],
    table.hline(),
  )),
  caption: [Bin-by-bin efficiency of @eq:mc_eff. The statistical uncertainties of the embedding are below 1% of the values. The incoherent efficiency includes the identification weight.],
) <tab:mc_eff>

*Dependence on the decay angle.*
@fig:mc_eff_costheta_coh and @fig:mc_eff_costheta_incoh show the efficiency against the generated $abs(cos theta)$.
For the coherent sample it falls from 1.9% for kaons emitted perpendicular to the beam to zero above $abs(cos theta) = 0.6$: a kaon of $127 thin "MeV"\/c$ emitted towards the beam has too little transverse momentum to be reconstructed.
Only decays across the beam are seen, and the fraction of all decays that they represent is taken from the assumed $sin^2 theta$ distribution.
The coherent cross section therefore scales with the assumed fraction of decays in the visible region. To give the size: 79% of the decays have $abs(cos theta) < 0.6$ for $sin^2 theta$ and 60% for an isotropic decay, and the efficiency of @fig:mc_eff_costheta_coh averaged over an isotropic distribution is 0.55% in place of 0.79%, so an isotropic decay would give a cross section about 40% larger.
For the incoherent sample the efficiency rises only from 20.7% to 24.2% between $abs(cos theta) = 0$ and 1, and the assumption matters little.
Inside the visible region the assumed distribution is compatible with the data. The test is indirect: the reconstructed $p_T$ and $eta$ of the kaons, which are determined by the decay angle, are compared between embedding and data (@fig:mc_kaon_pt_coh, @fig:mc_kaon_eta_coh; $chi^2\/"ndf" = 8.5\/9$ and $27.5\/18$), and with 39 pairs it can exclude only a grossly different distribution.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/decay_angle_efficiency_coherent.pdf", width: 100%), caption: [Coherent efficiency of the full selection against the generated $abs(cos theta)$ of the decay.]) <fig:mc_eff_costheta_coh>],
  [#figure(image("../../plots/mc/decay_angle_efficiency_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_costheta_coh for the incoherent sample.]) <fig:mc_eff_costheta_incoh>],
)

*Dependence on the generated spectrum.*
The lines in @fig:mc_eff_coh to @fig:mc_eff_incoh_y show the efficiency against the generated quantity in fine bins.
Where the efficiency varies within an analysis bin, the bin-by-bin value depends on how the pairs are distributed inside the bin, which is the reason for weighting the embedding to measured spectra.
The generated $p_T$ variations change the integrated cross sections by 0.0% (coherent) and 0.3% (incoherent) at the quoted precision. Their effects on the two projections are given in @tab:syst_pt.

*Statistics.*
With all weights the effective sample size of the generated pairs is $0.42 N$ (coherent) and $0.70 N$ (incoherent).
The coherent efficiency rests on 137 thousand selected embedded pairs, equivalent to 76 thousand unweighted ones, so its statistical uncertainty is below 1% in every bin.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/efficiency_pt_coherent.pdf", width: 100%), caption: [Coherent efficiency against the pair $p_T$: bin-by-bin values (points) and selected over generated pairs against the generated $p_T$ in fine bins (line).]) <fig:mc_eff_coh>],
  [#figure(image("../../plots/mc/efficiency_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_coh against the pair rapidity.]) <fig:mc_eff_coh_y>],
  [#figure(image("../../plots/mc/efficiency_pt_incoherent.pdf", width: 100%), caption: [Incoherent efficiency against the pair $p_T$, with (full) and without (open) the identification weight.]) <fig:mc_eff_incoh>],
  [#figure(image("../../plots/mc/efficiency_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_eff_incoh against the pair rapidity.]) <fig:mc_eff_incoh_y>],
  [#figure(image("../../plots/mc/efficiency_2d_coherent.pdf", width: 100%), caption: [Coherent efficiency in cells of $p_T$ and $y$, in percent.]) <fig:mc_eff2d_coh>],
  [#figure(image("../../plots/mc/efficiency_2d_incoherent.pdf", width: 100%), caption: [Incoherent efficiency in cells of $p_T$ and $y$, in percent.]) <fig:mc_eff2d_incoh>],
)

*Closure of the weighted embedding.*
The reconstructed $p_T$ and $y$ distributions of the weighted, selected embedded pairs are compared with the sideband-subtracted data in @fig:mc_closure_coh to @fig:mc_closure_incoh_y, normalized to the data.
The $chi^2\/"ndf"$ are $1.0\/3$ and $2.4\/2$ for the coherent and $1.6\/6$ and $0.7\/4$ for the incoherent sample, where the number of degrees of freedom counts the normalization only.
The agreement in $p_T$ is the content of the scans of @sec:mc_shapes: the incoherent slope was fitted to these seven bins, which is why the same $chi^2$ is quoted there with 5 degrees of freedom.
The agreement in $y$ is not imposed: the embedding is flat in the generated rapidity, and the reconstructed distribution is flat times the efficiency, which for the coherent sample differs by factors of 1.9 and 2.4 between the central and the outer bins.
That the data follow it means that the measured rapidity dependence of the efficiency and a flat cross section describe the data together.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/closure_pt_coherent.pdf", width: 100%), caption: [Sideband-subtracted coherent yields per unit $p_T$ against the weighted reconstructed embedding, normalized to the data.]) <fig:mc_closure_coh>],
  [#figure(image("../../plots/mc/closure_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh in $y$.]) <fig:mc_closure_coh_y>],
  [#figure(image("../../plots/mc/closure_pt_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh for the incoherent sample.]) <fig:mc_closure_incoh>],
  [#figure(image("../../plots/mc/closure_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_closure_coh_y for the incoherent sample.]) <fig:mc_closure_incoh_y>],
)

== Correcting for Efficiency and Migration <sec:mc_correction>

The efficiency of @sec:mc_eff says how many of the produced pairs are found.
It does not say _where_ they are found: a pair generated in one bin of $p_T$ or $y$ can be reconstructed in another.
The coherent yields are unfolded with three iterations, the intermediate yields with one. We divide the incoherent yields by their bin-by-bin efficiencies. In each range the other one-dimensional method provides a systematic variation. The coherent and incoherent samples also allow a two-dimensional bin-by-bin correction. We take the largest absolute shift in each bin and evaluate the integral separately.

=== How Much the Bins Migrate <sec:mc_migration>

@fig:mc_res_pt_coh to @fig:mc_res_y_incoh show the resolution of the pair $p_T$ and rapidity for the selected embedded pairs, and @fig:mc_response to @fig:mc_response_y_incoh the migration matrices: for the pairs generated in a bin, the fraction reconstructed in each bin.

- *Incoherent.* The $p_T$ resolution is about $10 thin "MeV"\/c$ and the bins are 75 to $125 thin "MeV"\/c$ wide. Between 87 and 99% of the pairs are reconstructed in the bin in which they were generated, and 98 to 99% in rapidity. There is very little to correct.
- *Coherent, $p_T$.* The resolution is similar, $12 thin "MeV"\/c$, but the bins are 15 to $35 thin "MeV"\/c$ wide, because the whole coherent peak is only $100 thin "MeV"\/c$ wide and its shape is what is measured. Only 46 to 72% of the pairs stay in their bin, and between 35 and 55% of what is reconstructed in a bin was generated in another one (@tab:mc_purity).
- *Coherent, $y$.* The rapidity resolution is 0.026, with two peaks at about $plus.minus 0.02$ from the energy loss of the two slow kaons. This is small against the bin widths, and 88 to 100% of the pairs stay in their bin. The problem here is a different one: the efficiency of the central bin is about half that of the outer bins (@tab:mc_eff). The 11 to 12% of the outer pairs that migrate inwards are therefore a large contamination of the central bin: 28% of the pairs reconstructed in the central bin were generated outside it (@tab:mc_purity).

#figure(
  kind: table,
  table(columns: (1.3fr, 1.6fr, 1.6fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Stay in their generated bin], [Generated in their reconstructed bin]),
    table.hline(),
    [Coherent $p_T$], [0.66, 0.58, 0.46, 0.72], [0.62, 0.62, 0.45, 0.65],
    [Coherent $y$], [0.88, 1.00, 0.89], [0.99, 0.72, 0.99],
    [Incoherent $p_T$], [0.87 to 0.99], [0.88 to 0.91],
    [Incoherent $y$], [0.98 to 0.99], [0.97 to 0.98],
    table.hline(),
  ),
  caption: [Diagonal fractions of the migration matrices of the selected embedded pairs, per analysis bin. Left: of the pairs generated in a bin, the fraction reconstructed in it. Right: of the pairs reconstructed in a bin, the fraction generated in it.],
) <tab:mc_purity>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/resolution_pt_coherent.pdf", width: 100%), caption: [Coherent embedding: reconstructed minus generated pair $p_T$ of the selected pairs.]) <fig:mc_res_pt_coh>],
  [#figure(image("../../plots/mc/resolution_y_coherent.pdf", width: 100%), caption: [Coherent embedding: reconstructed minus generated pair rapidity.]) <fig:mc_res_y_coh>],
  [#figure(image("../../plots/mc/resolution_pt_incoherent.pdf", width: 100%), caption: [Incoherent embedding: reconstructed minus generated pair $p_T$.]) <fig:mc_res_pt_incoh>],
  [#figure(image("../../plots/mc/resolution_y_incoherent.pdf", width: 100%), caption: [Incoherent embedding: reconstructed minus generated pair rapidity.]) <fig:mc_res_y_incoh>],
  [#figure(image("../../plots/mc/migration_pt_coherent.pdf", width: 100%), caption: [Coherent sample: fraction of the selected pairs of a generated $p_T$ bin (rows) reconstructed in each analysis bin (columns).]) <fig:mc_response>],
  [#figure(image("../../plots/mc/migration_y_coherent.pdf", width: 100%), caption: [Coherent sample: the same for the pair rapidity.]) <fig:mc_response_y_coh>],
  [#figure(image("../../plots/mc/migration_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: the same for the pair $p_T$.]) <fig:mc_response_incoh>],
  [#figure(image("../../plots/mc/migration_y_incoherent.pdf", width: 100%), caption: [Incoherent sample: the same for the pair rapidity.]) <fig:mc_response_y_incoh>],
)

=== Three Ways to Correct <sec:mc_methods>

*One-dimensional bin by bin.*
The yield of a bin is divided by $epsilon_"bin"$ of @eq:mc_eff, the pairs reconstructed in the bin over the pairs generated in it.
The migration is inside the ratio: pairs that migrate in are counted in the numerator.
This is exact if the embedding has the true spectrum, because then the number that migrates in is the true one.
This is the nominal correction for the incoherent sample. It does not mix the measured yields of different bins.
Its weakness is that it _borrows_ the spectrum of the embedding: the contamination from the neighbours is taken from the simulation and not from the data.

*Two-dimensional bin by bin.*
The yield of every $(y, p_T)$ cell is divided by the efficiency of that cell, and the corrected cells are added over $y$ for a $p_T$ bin, or over $p_T$ for a $y$ bin.
A $p_T$ bin then no longer relies on how the embedding distributes the pairs in rapidity inside it, and a $y$ bin no longer relies on the $p_T$ spectrum inside it.
The migration is still treated bin by bin.
The price is the statistical uncertainty of cells with very few pairs: the coherent sample has 39 pairs in 12 cells.

*Unfolding.*
The response matrix
$ cal(R)_(i j) = (sum w_"MC" " of the selected pairs reconstructed in bin " i " and generated in bin " j) / (sum w_"MC" " of the generated pairs in bin " j) $ <eq:response>
contains the efficiency ($sum_i cal(R)_(i j)$ is the efficiency of generated bin $j$) and the migration.
The yields $M_i$ are unfolded with the iterative method of D'Agostini,
$ T_j^((k+1)) = T_j^((k)) / epsilon_j sum_i cal(R)_(i j) M_i / (sum_l cal(R)_(i l) T_l^((k))), wide epsilon_j = sum_i cal(R)_(i j), $ <eq:dagostini>
starting from the generated spectrum of the embedding, $T^((0))$, the prior.
Each iteration moves the result away from the prior and towards what the data say about the contamination between bins; the first iteration is close to the bin-by-bin correction, and many iterations approach the inversion of the matrix, which amplifies the statistical fluctuations of the data.
The number of iterations is therefore a choice between a remaining dependence on the prior and statistical noise.
The uncertainties of the yields are propagated through every iteration with the full derivative of the result with respect to the input, which gives the covariance matrix of the unfolded bins.

*Boundaries.*
Pairs can also migrate across the edges of the measured range.
In $p_T$ each response includes a generated bin above the upper edge, extending to the generation limit. A lower bin covers $0$ to $0.10 thin "GeV"\/c$ for the intermediate sample and $0.20$ to $0.30 thin "GeV"\/c$ for the incoherent sample. The rapidity responses include a bin of width 0.05 on each side.
The smearing across the edges is then part of the matrix, and the outer bins are left out when the result is reported.
Pairs generated outside the acceptance of the _other_ variable and reconstructed inside, the feed-in, account for 0.4 to 1.2% of selected pairs in the coherent and incoherent bins and 1.3 to 1.4% in the intermediate bins. We multiply the data yields by the fraction generated inside before unfolding.

=== The Three Corrections on the Coherent Data <sec:mc_compare>

@fig:mc_unfold_compare to @fig:mc_errors_y_coh show the three corrections applied to the coherent yields, their ratios to the unfolded result, and the statistical uncertainty of each; @tab:mc_methods gives the numbers.

#figure(
  kind: table,
  table(columns: (1.6fr, 1.5fr, 1.2fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Ratio to the unfolded result], [$p_T$ bins], [$y$ bins]),
    table.hline(),
    [1-D bin by bin], [1.08, 0.94, 1.05, 0.95], [1.00, 0.96, 1.00],
    [2-D bin by bin], [1.09, 0.84, 1.11, 1.03], [0.99, 0.98, 1.01],
    table.hline(stroke: 0.5pt),
    [Statistical uncertainty [%]], [], [],
    table.hline(stroke: 0.5pt),
    [1-D bin by bin], [34, 29, 29, 40], [35, 30, 23],
    [2-D bin by bin], [37, 33, 32, 44], [35, 30, 23],
    [Unfolding, 3 iterations], [40, 24, 26, 43], [34, 40, 22],
    table.hline(),
  ),
  caption: [Coherent sample: the two bin-by-bin corrections relative to the unfolded result, and the relative statistical uncertainty of every bin for the three corrections.],
) <tab:mc_methods>

Two things are visible.
- In $p_T$ the bin-by-bin corrections scatter around the unfolded result, by 5 to 8% for the 1-D and by up to 16% for the 2-D correction, with a pattern that alternates between neighbours. This is the signature of migration treated differently: what one method assigns to a bin, another assigns to its neighbour. The sums agree within 1% (@sec:syst_method).
- In $y$ the central values agree within 4%, but the uncertainty of the central bin differs: 30% for the bin-by-bin corrections and 40% for the unfolding (777 against 1063 produced $phi.alt$). The bin-by-bin uncertainty is smaller because it takes the 28% contamination of that bin from the embedding as known; the unfolding determines it from the outer bins of the data, whose statistical fluctuations then enter. The unfolded uncertainty is the honest one if the rapidity distribution is not known, and it is not (@sec:syst_generated).

*Decision for the coherent sample.*
With 35 to 55% of the content of a $p_T$ bin coming from other bins and 28% of the central rapidity bin coming from outside, the coherent result should not rest on the embedding having the right spectrum.
The unfolding is used, and the two bin-by-bin corrections are the cross-checks.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_pt_coherent.pdf", width: 100%), caption: [Coherent sample: corrected $dif N \/ dif p_T$ from the unfolding (nominal), the 1-D and 2-D bin-by-bin corrections, and the unfolding with the alternative prior.]) <fig:mc_unfold_compare>],
  [#figure(image("../../plots/mc/unfolding_y_coherent.pdf", width: 100%), caption: [Coherent sample: the same for $dif N \/ dif y$.]) <fig:mc_unfold_y_coh>],
  [#figure(image("../../plots/mc/unfolding_ratio_pt_coherent.pdf", width: 100%), caption: [Coherent sample: ratio of the other corrections to the nominal one in bins of $p_T$.]) <fig:mc_ratio_pt_coh>],
  [#figure(image("../../plots/mc/unfolding_ratio_y_coherent.pdf", width: 100%), caption: [Coherent sample: the same in bins of $y$.]) <fig:mc_ratio_y_coh>],
  [#figure(image("../../plots/mc/correction_errors_pt_coherent.pdf", width: 100%), caption: [Coherent sample: relative statistical uncertainty of every $p_T$ bin for the three corrections.]) <fig:mc_errors_pt_coh>],
  [#figure(image("../../plots/mc/correction_errors_y_coherent.pdf", width: 100%), caption: [Coherent sample: the same for the $y$ bins.]) <fig:mc_errors_y_coh>],
)

=== Does the Unfolding Work? Closure with Independent Halves <sec:mc_closure>

Before the unfolding is trusted on data it is tested on the embedding, where the answer is known.
The embedded events are split in two halves by the parity of their entry number.
Half A builds the response matrix and the prior, as in the analysis; half B is treated as data, and its generated spectrum is the truth that has to be recovered.
Wherever data yields enter the tests below, the sideband ratio $R$ of the yield extraction (@sec:yield_sideband; not the ZDC rate of the event weight) is held fixed at its nominal value.

*Same spectrum in both halves* (@fig:mc_3A_pt, @fig:mc_3A_y).
At three iterations the unfolded half B agrees with its truth within 1.5%, with a statistical precision of the test of 0.8 to 1.2%.
From one to five iterations all bins stay within 1.9%; the first $p_T$ bin moves slowly away with more iterations, to $-2.2 plus.minus 1.6%$ at ten, as the statistical precision of the test degrades.
The unfolding, the treatment of the outer bins, and the feed-in correction are therefore implemented correctly.
With the same spectrum in both halves this test cannot say anything about the dependence on the prior; that is the next test.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/closure_3A_pt_coherent.pdf", width: 100%), caption: [Coherent closure test: half B unfolded with the response of half A, same generated spectrum, relative to the truth of half B, for several numbers of iterations.]) <fig:mc_3A_pt>],
  [#figure(image("../../plots/mc/closure_3A_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3A_pt for the rapidity.]) <fig:mc_3A_y>],
)

=== How Many Iterations: the Stress Test and the Prior <sec:mc_iterations>

The question behind the number of iterations is: if the true spectrum is not the one of the embedding, how many iterations does the unfolding need to find it, and what does that cost?

*Stress test* (@fig:mc_3B_pt, @fig:mc_3B_y).
Half B is reweighted to a different $p_T$ spectrum, the slope fitted to the $phi.alt$ data ($b = 385$) in place of the $rho^0$ slope (411) with which half A is weighted, and unfolded with the unchanged response and prior of half A.
After one iteration the last $p_T$ bin is off by $-3.9%$: the result still carries the prior.
After two iterations it is $-1.7%$, after three $-0.7%$, after five $-0.2%$.
The other bins stay within 1.7% at three iterations; the first bin, at $-1.7%$, is where the same-slope closure already stands at $-1.5%$.
In rapidity every bin moves by $-0.8$ to $-0.9%$ relative to the same-slope closure ($-1.4$, $-0.9$, $+0.5%$), to $-2.3$, $-1.7$, and $-0.3%$, at every number of iterations. This is not a migration effect but the dependence of a rapidity bin on the $p_T$ spectrum inside it, which no unfolding in $y$ can remove (@sec:mc_shape_projections); the prior check below finds the same size, and it is assigned as an uncertainty of the $dif sigma \/ dif y$ bins.

*Prior check on the data* (@fig:mc_3C_pt, @fig:mc_3C_y).
The same question is asked of the data themselves: the yields are unfolded twice, with the response and prior built with the $rho^0$ slope and with the $phi.alt$ slope, and the two results are compared.
After one iteration they differ by 3.5% in the last $p_T$ bin; after two by 1.1%; after three by 0.1%, and by at most 0.5% in any bin.
Three iterations are enough for the result to forget which of the two priors it started from.
In rapidity the two results differ by 0.5 to 0.8% at every number of iterations, the same effect as in the stress test.

*The cost* (@fig:mc_unfold_iter, @fig:mc_unfold_iter_y).
The statistical uncertainty of the coherent $p_T$ bins grows with every iteration and does not saturate: from 18--28% after one iteration to 24--43% after three and 42--63% after ten.
In rapidity it saturates after three.

*Decision: three iterations.*
This is the point at which the dependence on the prior has dropped below 1% in the bin where it is largest.
Beyond it, further iterations buy little and cost much. In the stress test the last bin moves from $-0.7%$ at three to $0.0%$ at ten iterations, within the statistical precision of the test, while the first bin drifts from $-1.7$ to $-2.4%$. In the toy experiments with the $phi.alt$ slope as truth (@sec:mc_toys, @fig:mc_toys_iter) the last bin is unbiased at three iterations, and at ten two other bins have drifted by about 2%. Over the same range the statistical uncertainty of the data grows by 40 to 80%.
For the incoherent sample and for the rapidity bins the result does not change after three iterations, so the same number is used everywhere.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/stress_3B_pt_coherent.pdf", width: 100%), caption: [Coherent stress test: half B reweighted to the $phi.alt$ slope and unfolded with the response and prior of half A ($rho^0$ slope), relative to its truth, for several numbers of iterations.]) <fig:mc_3B_pt>],
  [#figure(image("../../plots/mc/stress_3B_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3B_pt for the rapidity.]) <fig:mc_3B_y>],
  [#figure(image("../../plots/mc/prior_3C_pt_coherent.pdf", width: 100%), caption: [Coherent data unfolded with the $phi.alt$-slope response and prior, relative to the result with the $rho^0$ slope, for several numbers of iterations.]) <fig:mc_3C_pt>],
  [#figure(image("../../plots/mc/prior_3C_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_3C_pt for the rapidity.]) <fig:mc_3C_y>],
  [#figure(image("../../plots/mc/unfolding_iterations_pt_coherent.pdf", width: 100%), caption: [Coherent sample: relative statistical uncertainty of the unfolded $p_T$ bins against the number of iterations; the dashed line marks three.]) <fig:mc_unfold_iter>],
  [#figure(image("../../plots/mc/unfolding_iterations_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_unfold_iter for the rapidity bins.]) <fig:mc_unfold_iter_y>],
)

=== Does It Work with 39 Pairs? Toy Experiments <sec:mc_toys>

The tests above use tens of thousands (coherent) to millions (incoherent) of embedded pairs.
The data have 39.
Two questions remain: is the unfolding still unbiased when the input fluctuates as much as the data do, and are the uncertainties it reports of the right size?

*Construction.*
Half B of the embedding is scaled to the measured signal.
In every bin, the number of pairs in the mass window and the number outside are drawn from Poisson distributions with the expectations of the data (signal plus background inside, the observed number outside), and each drawn pair is given a pileup weight picked at random from the weights of the data pairs of that bin.
The yield is formed as in the analysis, $S = W_"win" - R W_"out"$ (the weighted pairs inside and outside the mass window and the sideband ratio of @sec:yield_sideband), with $R$ held fixed at its nominal value, and unfolded with the response of half A and three iterations.
This is repeated 10000 times, and each result is compared with the truth of half B.

*Results* (@tab:mc_toys; @fig:mc_toys_bias to @fig:mc_toys_cov for the $p_T$ bins, @fig:mc_toys_bias_y and @fig:mc_toys_cov_y for the rapidity bins).
- The mean of the unfolded values is within 1% of the truth in every $p_T$ bin and within 2% in rapidity.
- The spread of the unfolded values equals the mean reported uncertainty within 1.5%.
- The truth lies within one reported uncertainty in 67 to 68% of the toys, as it should.
- The distribution of the unfolded values is close to a Gaussian, with a small positive skewness as expected for small counts.

The width of the pull distribution, on the other hand, is 1.05 to 1.38.
This looked like a sign of underestimated uncertainties, and it is not.
The uncertainty of each toy is computed from the counts of that toy, so a toy that fluctuates low also reports a small uncertainty, and its pull is inflated; the correlation between the value and its uncertainty is 0.94 to 0.99.
With one fixed uncertainty per bin for all toys the pull width is $1.00 plus.minus 0.01$ in every bin (@fig:mc_toys_pull).

*With a different true slope.*
With the $phi.alt$ slope as truth and the $rho^0$ response, the bias of the last $p_T$ bin is $-3.7%$ after one iteration, $0.0%$ after three, and $-1.0%$ after ten, where the second bin has drifted to $-2.1%$ and the third to $+1.7%$ (@fig:mc_toys_iter).
In rapidity the bias changes by less than 1% after the second iteration (@fig:mc_toys_iter_y), as in the stress test.
The toys confirm the choice of three iterations at the statistics of the data.

In 24 of the 10000 $p_T$ toys a bin has a negative yield; these are not unfolded and are counted as not covered.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.2fr, 1.7fr, 1.2fr, 1.2fr, 1.2fr, 1.2fr), align: (left, center, center, center, center, center), stroke: none,
    table.hline(),
    table.header([], [Bias [%]], [Uncertainty / spread], [Pull width, own], [Pull width, fixed], [Coverage [%]]),
    table.hline(),
    [Coherent $p_T$], [$-0.5$, $-0.6$, $-0.2$, $-0.7$], [0.995--1.007], [1.05--1.24], [0.99--1.01], [66.6--67.9],
    [Coherent $y$], [$-1.8$, $-0.2$, $+0.3$], [0.99--1.01], [1.06--1.38], [0.99--1.01], [67.2--67.6],
    [Incoherent $p_T$], [$-0.2$ to $-1.0$], [0.990--0.999], [1.02--1.03], [1.00--1.01], [66.8--67.8],
    [Incoherent $y$], [$-0.5$ to $-0.9$], [0.997--1.014], [1.00--1.02], [0.99--1.00], [67.5--68.4],
    table.hline(),
  )),
  caption: [Toy experiments at the statistics of the data, three iterations, truth with the nominal spectrum. "Own" and "fixed" refer to the uncertainty used in the pull: that of each toy, or one value per bin.],
) <tab:mc_toys>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/toys_bias_pt_coherent.pdf", width: 100%), caption: [Coherent toys, $p_T$ bins: mean of the unfolded values minus the truth, relative to the truth.]) <fig:mc_toys_bias>],
  [#figure(image("../../plots/mc/toys_error_pt_coherent.pdf", width: 100%), caption: [Coherent toys, $p_T$ bins: mean reported uncertainty over the spread of the unfolded values.]) <fig:mc_toys_err>],
  [#figure(image("../../plots/mc/toys_pull_pt_coherent.pdf", width: 100%), caption: [Coherent toys, $p_T$ bins: width of the pull distribution with the uncertainty of each toy and with one fixed uncertainty per bin.]) <fig:mc_toys_pull>],
  [#figure(image("../../plots/mc/toys_coverage_pt_coherent.pdf", width: 100%), caption: [Coherent toys, $p_T$ bins: fraction of the toys in which the truth lies within one reported uncertainty.]) <fig:mc_toys_cov>],
  [#figure(image("../../plots/mc/toys_bias_iterations_pt_coherent.pdf", width: 100%), caption: [Coherent toys, $p_T$ bins: bias against the number of iterations for a truth with the $phi.alt$ slope.]) <fig:mc_toys_iter>],
  [#figure(image("../../plots/mc/toys_bias_iterations_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_toys_iter for the rapidity bins.]) <fig:mc_toys_iter_y>],
  [#figure(image("../../plots/mc/toys_bias_y_coherent.pdf", width: 100%), caption: [Coherent toys, $y$ bins: bias.]) <fig:mc_toys_bias_y>],
  [#figure(image("../../plots/mc/toys_coverage_y_coherent.pdf", width: 100%), caption: [Coherent toys, $y$ bins: coverage.]) <fig:mc_toys_cov_y>],
)

=== Checks on the Unfolded Data <sec:mc_unfolding>

- *Refolding.* The unfolded result, folded back with the response, reproduces the data yields (@fig:mc_refold, @fig:mc_refold_y): the $chi^2$ is 0.5 for the four $p_T$ bins and zero for the rapidity bins. After three iterations the unfolded spectrum is not yet the exact solution in $p_T$, which is the intended regularization.
- *Correlations.* The unfolded $p_T$ bins are correlated through the migration: neighbours positively, with coefficients of 0.2 to 0.3, and bins further apart negatively, with $-0.3$ to $-0.1$ (@fig:mc_unfold_corr). The rapidity bins are nearly uncorrelated (@fig:mc_unfold_corr_y).

*How the correlations are used.*
The uncertainty quoted for a bin is the diagonal one, which is the correct uncertainty of that bin, as the toys show.
In the integrated coherent cross section and in the combined fit the bins are treated as independent.
For the sum this is a good approximation, because the positive and negative correlations nearly cancel: the unfolding moves pairs between bins and hardly changes their total. The uncertainty of the summed coherent yield is 803 with the full covariance matrix and 784 with the diagonal elements only, a difference of 2%.
For the fit of @sec:joint_fit it is an approximation that is stated there.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_refolding_pt_coherent.pdf", width: 100%), caption: [Coherent sample: the unfolded $p_T$ spectrum folded with the response, against the data yields.]) <fig:mc_refold>],
  [#figure(image("../../plots/mc/unfolding_refolding_y_coherent.pdf", width: 100%), caption: [Same as @fig:mc_refold for the rapidity.]) <fig:mc_refold_y>],
  [#figure(image("../../plots/mc/unfolding_correlation_pt_coherent.pdf", width: 100%), caption: [Coherent sample: correlation matrix of the unfolded $p_T$ bins.]) <fig:mc_unfold_corr>],
  [#figure(image("../../plots/mc/unfolding_correlation_y_coherent.pdf", width: 100%), caption: [Coherent sample: correlation matrix of the unfolded rapidity bins.]) <fig:mc_unfold_corr_y>],
)

=== What Was Considered and Not Done <sec:mc_rejected>

- *Unfolding in two dimensions.* It would treat $p_T$ and $y$ together and remove the dependence of each projection on the spectrum of the other. With 39 pairs in 12 cells, three pairs per cell on average and one cell with a negative yield, a response with several tens of generated cells cannot be constrained by the data; the result would be the prior.
- *Dividing by a two-dimensional efficiency first and unfolding the migration afterwards*, or the reverse. Efficiency and migration do not commute: the efficiency belongs to the generated bin and the yield to the reconstructed one. Correcting the efficiency of a reconstructed cell before moving the pairs back assigns the wrong efficiency to the migrated pairs, which matters exactly where it varies most, across the jump in rapidity; dividing by the reconstructed-over-generated ratio and then unfolding counts the migration twice. The response matrix handles both in one step.
- *More iterations.* See @sec:mc_iterations.
- *The two-dimensional bin by bin as the result.* It removes the dependence of a $y$ bin on the $p_T$ spectrum without any inversion, which makes it a useful cross-check, but it does not address the migration in $p_T$ and its cells are too sparse for the coherent sample (@tab:mc_methods).

=== The Incoherent Sample: Bin by Bin <sec:mc_incoh_correction>

For the incoherent sample the same tests were made, and they show that there is nothing for the unfolding to do.
- The migration is small (@tab:mc_purity).
- The unfolding and the 1-D bin-by-bin correction agree: the unfolded $p_T$ bins are within 1.6% and the $y$ bins within 0.2% of the bin-by-bin result, and the integrated cross sections agree to 0.1% (@fig:mc_unfold_compare_incoh to @fig:mc_ratio_y_incoh). The 2-D correction agrees in $p_T$ within 0.2% and in the integrated cross section; one of its rapidity bins is discussed below.
- The result does not depend on the number of iterations: the closure and the stress tests give the same values from the second iteration on (@fig:mc_3A_pt_incoh, @fig:mc_3B_incoh_low), and the statistical uncertainty is flat from three iterations on (@fig:mc_unfold_iter_incoh).
- The closure test closes within 1.1% (@fig:mc_3A_pt_incoh, @fig:mc_3A_y_incoh). On average the bins are 0.6% ($p_T$) and 0.7% ($y$) low, at every number of iterations. This is a difference between the two halves of the embedding and not an effect of the unfolding: with the weights, the efficiency of half B is lower than that of half A by $0.66 plus.minus 0.12%$. Most of it comes from the two files of the set that were produced at RCF, in which the entries with odd entry number have a 2.5 and 2.7% lower weighted efficiency than those with even entry number (about 1% without the weights); in the eight files produced at OSC the difference is 0.6% or less. The cause has not been found. The analysis uses all entries, so the split does not enter the result: the efficiency of the full sample lies between those of the two halves, about 0.3% from each, which is small against the systematic uncertainties.
- The toys give a bias of 1% or less and a coverage of 67 to 68% (@tab:mc_toys).

The bin-by-bin correction is therefore kept for the incoherent sample: it gives the same result, its uncertainties are uncorrelated and slightly smaller (13 to 19% against 14 to 20% in the $p_T$ bins, @fig:mc_errors_pt_incoh), and it does not depend on a number of iterations.

*What the stress tests show for the rapidity.*
The incoherent stress tests reweight half B to the bounds of the slope fitted to the $phi.alt$ data, 3.08 and 3.71 (@fig:mc_3B_incoh_low to @fig:mc_3B_incoh_high_y).
In $p_T$ the unfolded result stays within 1.3% of the truth.
In rapidity the bins are off by $+1.7$ to $+2.4%$ (lower bound) and $-3.0$ to $-3.6%$ (upper bound), at any number of iterations, which is 2.6 to 2.9% either way around the offset of the closure test. On the data, unfolding with the response and prior of the two bounds moves the rapidity bins by the same amount in the opposite direction ($-2.7$ to $-2.9%$ and $+2.8$ to $+3.0%$). The nominal corrections give the binwise shifts in @tab:syst_pt.
This is the dependence of a rapidity bin on the $p_T$ spectrum inside it, which is assigned as a systematic uncertainty of the $dif sigma \/ dif y$ bins (@sec:syst_generated); the test shows that it is a property of the projection and not of the correction method.

As a deliberate sabotage, the same test was made with the slope of the incoherent $rho^0$, 3.84, which is known not to describe the $phi.alt$ (@sec:mc_shape_incoh).
It is expected not to close in rapidity, and it does not: $-4.1$ to $-4.6%$ in the rapidity bins (@fig:mc_3B_incoh_rho_y). In $p_T$ it closes like the other tests (@fig:mc_3B_incoh_rho), because a $p_T$ bin does not depend on the slope.
It is shown to demonstrate that the test is sensitive to a wrong spectrum; it enters no number of the analysis.

*One feature that is not understood.*
In the last incoherent rapidity bin ($0.3 < y < 0.5$), the two-dimensional correction gives a cross section 10.46% below the nominal value. The one-dimensional unfolding agrees within 0.05%. We include the 10.46% difference in this bin (@tab:syst_pt). Its origin is unresolved.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/mc/unfolding_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: corrected $dif N \/ dif p_T$ from the 1-D bin-by-bin correction (nominal), the unfolding, the 2-D bin-by-bin correction, and the unfolding with the alternative prior.]) <fig:mc_unfold_compare_incoh>],
  [#figure(image("../../plots/mc/unfolding_y_incoherent.pdf", width: 100%), caption: [Incoherent sample: the same for $dif N \/ dif y$.]) <fig:mc_unfold_y_incoh>],
  [#figure(image("../../plots/mc/unfolding_ratio_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: ratio of the other corrections to the nominal one in bins of $p_T$.]) <fig:mc_ratio_pt_incoh>],
  [#figure(image("../../plots/mc/unfolding_ratio_y_incoherent.pdf", width: 100%), caption: [Incoherent sample: the same in bins of $y$.]) <fig:mc_ratio_y_incoh>],
  [#figure(image("../../plots/mc/closure_3A_pt_incoherent.pdf", width: 100%), caption: [Incoherent closure test in $p_T$: half B unfolded with the response of half A, relative to its truth.]) <fig:mc_3A_pt_incoh>],
  [#figure(image("../../plots/mc/closure_3A_y_incoherent.pdf", width: 100%), caption: [Same as @fig:mc_3A_pt_incoh for the rapidity.]) <fig:mc_3A_y_incoh>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_low.pdf", width: 100%), caption: [Incoherent stress test in $p_T$: half B reweighted to the lower bound of the $phi.alt$ slope.]) <fig:mc_3B_incoh_low>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_low.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_low for the rapidity.]) <fig:mc_3B_incoh_low_y>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_high.pdf", width: 100%), caption: [Incoherent stress test in $p_T$: half B reweighted to the upper bound of the $phi.alt$ slope.]) <fig:mc_3B_incoh_high>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_high.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_high for the rapidity.]) <fig:mc_3B_incoh_high_y>],
  [#figure(image("../../plots/mc/stress_3B_pt_incoherent_rho.pdf", width: 100%), caption: [Deliberate sabotage: half B reweighted to the slope of the incoherent $rho^0$, in $p_T$. This spectrum is known to be wrong for the $phi.alt$.]) <fig:mc_3B_incoh_rho>],
  [#figure(image("../../plots/mc/stress_3B_y_incoherent_rho.pdf", width: 100%), caption: [Same as @fig:mc_3B_incoh_rho for the rapidity: the test fails, as it should.]) <fig:mc_3B_incoh_rho_y>],
  [#figure(image("../../plots/mc/unfolding_iterations_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: relative statistical uncertainty of the unfolded $p_T$ bins against the number of iterations.]) <fig:mc_unfold_iter_incoh>],
  [#figure(image("../../plots/mc/correction_errors_pt_incoherent.pdf", width: 100%), caption: [Incoherent sample: relative statistical uncertainty of every $p_T$ bin for the three corrections.]) <fig:mc_errors_pt_incoh>],
)

=== Intermediate: Unfolding in $p_T$ <sec:mc_intermediate_correction>

For the two reconstructed bins we keep four generated bins in @eq:response, with edges $0$, $0.10$, $0.20$, $0.30$ and $1.00 thin "GeV"\/c$. Of the selected pairs generated in the two measured bins, 99.1% and 92.4%, respectively, stay in their own bin. The reverse fractions depend on the spectrum. About 20% of the selected pairs reconstructed in the upper bin come from above $0.30 thin "GeV"\/c$ in the weighted embedding. The outer generated bins account for migration across both edges.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/intermediate/response_pt.pdf", width: 100%), caption: [Intermediate response $cal(R)_(i j)$ in percent, including the selection efficiency. Each row gives the probabilities for one generated interval to contribute to the two reconstructed bins.]) <fig:mc_response_intermediate>],
  [#figure(image("../../plots/intermediate/efficiency_pt.pdf", width: 100%), caption: [Intermediate selection efficiency by generated bin ($sum_i cal(R)_(i j)$) and the ratio of reconstructed to generated pairs in the same bin (@eq:mc_eff). The markers are offset by $3 thin "MeV"\/c$ for clarity.]) <fig:mc_eff_intermediate>],
)

The efficiencies by generated bin are 0.974% and 3.349%. Including migration in the numerator of @eq:mc_eff gives 1.266% and 3.957% (@fig:mc_eff_intermediate). Before unfolding we remove 1.30% and 1.43% of the respective yields for feed-in from outside the generated rapidity or vertex acceptance. We apply one iteration of @eq:dagostini to the two sideband-subtracted yields and retain the two inner generated bins. This gives $593 plus.minus 242$ and $256 plus.minus 81$ pairs, compared with $596 plus.minus 244$ and $238 plus.minus 86$ for the bin-by-bin correction. We convert to $p_T^2$ only after the correction.

#figure(image("../../plots/intermediate/unfolding_pt.pdf", width: 64%), caption: [Intermediate $dif N \/ dif p_T$ after the Monte Carlo correction alone. One iteration of unfolding and the bin-by-bin correction use the spectrum in @fig:mc_prior_intermediate. The uncertainties are statistical and the markers are offset by $3 thin "MeV"\/c$.]) <fig:mc_unfold_intermediate>

The data covariance includes the common background ratio $R$ (@sec:yield_intermediate). We propagate it through the unfolding at fixed response. The resulting correlation coefficient is $+0.23$, which enters the uncertainty on the sum. We calculate the statistical covariance of the simulated response separately.

*Choice of one iteration.* With only two measured bins, further iterations have little power to distinguish migration across the outer boundaries from a fluctuation in either yield. In a test with independent halves of the embedding, one iteration recovers the generated yields to $-2.3%$ and $-1.3%$. Iterations two through four do not improve this closure. As a stress test, changing the test spectrum to flat $p_T$ gives differences of $+0.6%$ and $-5.8%$ after one iteration.

In 10 000 simulated experiments at the observed signal level, the response and the background ratio $R$ are fixed. The pull widths for the two bins are 1.01 and 1.05. The one-standard-deviation intervals cover the true yields in 67.7% and 67.4% of the experiments, counting the 182 experiments with a negative input yield as uncovered. This tests the counting uncertainty of the unfolding. The data result also includes the uncertainty of $R$.

=== Summary of the Correction <sec:mc_correction_summary>

@tab:mc_correction summarizes the choice of correction and the corresponding systematic variations.

#figure(
  kind: table,
  text(9pt, table(columns: (1.4fr, 1.5fr, 1.4fr, 1.5fr), align: left, stroke: none,
    table.hline(),
    table.header([], [Coherent], [Intermediate], [Incoherent]),
    table.hline(),
    [Staying in $p_T$ bin], [46 to 72%], [92 to 99%], [87 to 99%],
    [Result], [unfolding, 3 iterations], [unfolding, 1 iteration], [1-D bin by bin],
    [Cross-checks], [1-D and 2-D bin by bin], [1-D bin by bin], [unfolding and 2-D bin by bin],
    [Difference on $sigma$], [$-0.8%$, $-0.3%$], [$-1.8%$], [$+0.1%$, $0.0%$],
    [Assigned on $sigma$], [0.8%], [1.8%], [0.1%],
    table.hline(),
  )),
  caption: [Correction for efficiency and migration. The percentages in the last two rows refer to the integral of each range. The uncertainty of each differential point is evaluated separately.],
) <tab:mc_correction>

== Why the Embedding Is Trusted, and Where It Is Not <sec:mc_summary>

The efficiency of this analysis is small and comes from a simulation, so the question of how far it can be trusted deserves an explicit answer.
The argument has four parts: what the embedding is asked to describe, how each of these is tested, where it is known to be imperfect, and what is not tested.

*What the embedding has to describe.*
@tab:mc_cutflow separates the efficiency into the probability to reconstruct both kaons and the efficiency of the remaining requirements.
The second part is close to one except for the $N_"prim" = 2$ requirement, and that loss comes from the real zero-bias event into which the $phi.alt$ is embedded.
The quantities that the simulation itself has to get right are therefore few: the reconstruction of kaons near the tracking threshold, the vertex they form, and the mass they reconstruct to.
Everything else is either taken from data (identification, BBC activity of the signal event, luminous region, rate of additional tracks) or imposed on the embedding from data (run and rate distribution, vertex distribution, $p_T$ spectrum).

*How each part is tested.*
- _The environment._ The $phi.alt$ is embedded into zero-bias events of the same runs, weighted to the rate distribution of the triggered data. After the full selection, the embedded pairs have the ZDC coincidence and singles rates of the data pairs (@fig:mc_zdc_selected to @fig:mc_zdc_west_incoh). The loss to the $N_"prim" = 2$ requirement, measured in the same way in both, is 12.7% (coherent), 13.1% (intermediate) and 13.6% (incoherent) for the embedded $phi.alt$ and 14.1% for coherent $rho^0$ in data (@sec:nprim), and the difference is corrected by $f_(N_"prim")$. (The cut flow of @tab:mc_cutflow gives 12.5 and 13.4%: it is weighted and applies the requirement before the BBC veto and the vertex requirements, while @sec:nprim counts unweighted pairs that pass them.)
- _The vertex distribution._ The reconstructed $V_z$ of the selected pairs agrees with the data (@fig:mc_vz_selected_coh, @fig:mc_vz_selected_incoh), although the coherent efficiency changes by 40% across the window. The radial position $V_r$ agrees as well (@fig:mc_vr_coh, @fig:mc_vr_incoh).
- _Kaons near threshold._ The reconstructed mass of the coherent pairs is displaced by two competing effects of several $"MeV"\/c^2$, the acceptance in generated mass and the energy loss; the embedding predicts a displacement to a mean of $1018.1 thin "MeV"\/c^2$, and fitted to the data the embedded shape moves by $0.8 thin "MeV"\/c^2$, within the statistical uncertainty of about $1 thin "MeV"\/c^2$ (@sec:mc_validation). The embedded mass shape describes the data spectra without additional smearing. The $p_T$ and $eta$ distributions of the kaons agree.
- _The kinematic dependence of the efficiency._ The coherent efficiency differs by factors of 1.9 and 2.4 between the central and the two outer rapidity bins, and the incoherent efficiency by a factor of four across $p_T$. After the correction, $dif sigma \/ dif y$ is flat and symmetric within its uncertainties for both samples (@fig:xsec_dy), as expected for a symmetric collision over one unit of rapidity, and the incoherent $dif sigma \/ dif p_T^2$ is a single exponential over a factor of eight in cross section in the combined fit (@sec:joint_results). Neither is guaranteed by the procedure: a wrong rapidity or momentum dependence of the efficiency would distort them.
- _Stability of the corrected result._ Within the tests of @sec:systematics, the cross sections are stable when the selection is changed in ways that change the efficiency substantially: $N_"hits"$ from 15 to 25 (the coherent sample loses 40% of its pairs), the vertex window from $plus.minus 35$ to $plus.minus 100 thin "cm"$, the three treatments of the BBC veto, the mass window, and the three corrections for efficiency and migration (@sec:app_variations).
- _The correction for migration._ The coherent unfolding recovers the truth of an independent half of the embedding within 1.5%, loses its dependence on the prior within three iterations, and at the statistics of the data is unbiased within 1% with uncertainties of the right size (@sec:mc_correction).

*Where it is known to be imperfect.*
- The loss to the $N_"prim" = 2$ requirement. The $rho^0$ comparison above agrees to 0.5 to 1.4 percentage points and is corrected by $f_(N_"prim")$. But when the requirement is dropped, the incoherent $phi.alt$ data lose about four percentage points less than the correction expects, and the coherent data are compatible with that; 4.1% is assigned in each of the three regions (@sec:syst_nprim).
- The mean number of hits differs by one to two hits between data and embedding, in opposite directions for the two samples; the requirement at 20 hits is insensitive to it (@sec:syst_nhits).
- The $dif E slash dif x$ of the embedding is not used at all.

*What is not tested.*
- The absolute efficiency to reconstruct a kaon of 100 to $200 thin "MeV"\/c$ cannot be measured with the data of this analysis. The checks above constrain its dependence on momentum, rapidity, vertex position, and rate, and the agreement of the mass peak constrains the energy loss, but a common scale factor would go unnoticed. This is the content of the global tracking uncertainty, which is not yet assigned (@sec:open_points).
- The decay-angle distribution outside the visible region. The coherent efficiency is zero for $abs(cos theta) > 0.6$ (@fig:mc_eff_costheta_coh), so the fraction of decays there is taken from the assumed $sin^2 theta$. Inside the visible region the assumption is compatible with the data, through an indirect test with little power: the reconstructed kaon $p_T$ and $eta$ distributions, which follow from the decay angle, agree with the data.
- The part of the mass line shape above the generated range, 3.2% for the generated fixed-width form, is not corrected for (@sec:mc_generation).
- For the coherent sample the checks against the $phi.alt$ data have the power of 39 pairs.

@tab:mc_checks collects the tests.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 2.3fr, 1.9fr), align: (left, left, left), stroke: none, inset: (x: 4pt, y: 2.8pt),
    table.hline(),
    table.header([Check], [Test], [Result]),
    table.hline(),
    [Event weight $w(r, R)$], [embedding against data in rate, fill, run, and the ZDC singles rates], [run and rate by construction; 1.4% misplaced in the singles rates (9.7% and 8.0% without weight)],
    [Event weight after selection], [ZDC rates of the selected pairs against data], [agree; mean rate $3.09$ against $3.07 plus.minus 0.03 thin "kHz"$ (incoherent)],
    [Vertex weight], [weighted generated $V_z$ against the luminous region], [within 0.8%; $n_"eff" = 0.965 N$],
    [Vertex after selection], [reconstructed $V_z$ of the selected pairs against data], [$chi^2\/"ndf" = 24.6\/17$, $19.2\/17$],
    [Tuple], [generated decay angle in ranges of $p_T$ and $y$], [follows $1 - cos^2 theta$; $chi^2$ of 8.5 to 37.5 for 19 degrees of freedom],
    [Mass peak], [embedded shape fitted to the data with a free shift], [shift $+0.8^(+1.0)_(-1.1) thin "MeV"\/c^2$ (coherent), $+0.2 plus.minus 0.2 thin "MeV"\/c^2$ (incoherent)],
    [Mass shape], [embedded template fitted to the data spectrum], [as good as the Voigtian; no extra smearing],
    [Kaon kinematics], [$p_T$ and $eta$ of the kaons], [agree; coherent $eta$ $27.5\/18$],
    [Track hits], [$N_"fit"$ of data and embedding], [means differ by 1.5 hits; integrated $N_"hits"$ tests pass],
    [Radial vertex position], [$V_r$ of data and embedding without the requirement], [$3$ to $5 thin "cm"$: $17 plus.minus 6%$ against 15.9%, $6.1 plus.minus 1.3%$ against 5.3%],
    [Coherent $p_T$ shape], [scan of $b$ against the $phi.alt$ data], [$385^(+96)_(-86)$ against 411 from $rho^0$; unweighted disfavoured],
    [Incoherent $p_T$ shape], [scan of $b$ against the $phi.alt$ data; the $rho^0$ slope is not used], [$3.39 plus.minus 0.32$; $chi^2\/"ndf" = 1.6\/5$],
    [Reconstructed spectra], [weighted embedding against data in $p_T$ and $y$], [$chi^2\/"ndf" = 1.0\/3$, $2.4\/2$; $1.6\/6$, $0.7\/4$],
    [Refolding], [unfolded coherent result folded with the response], [reproduces the data yields; $chi^2 = 0.5$ for the four $p_T$ bins],
    [Unfolding, closure], [half B unfolded with the response of half A], [within 1.5% (coherent), 1.1% (incoherent)],
    [Intermediate unfolding], [one iteration, split sample and 10 000 toys], [closure within 2.3%, coverage 67 to 68%],
    [Coherent prior], [stress test and prior check on data against the number of iterations], [prior dependence below 1% at three iterations],
    [Outer samples, toys], [10000 toys at the statistics of the data], [bias within 1 to 2%; coverage 67 to 68%],
    [Three corrections], [unfolding, 1-D and 2-D bin by bin], [integrated cross sections within 0.8% (coherent), 0.1% (incoherent)],
    [Corrected result], [selection variations that change the efficiency], [stable (@sec:app_variations)],
    table.hline(),
  )),
  caption: [Closure tests and checks of the embedding and of the correction.],
) <tab:mc_checks>
