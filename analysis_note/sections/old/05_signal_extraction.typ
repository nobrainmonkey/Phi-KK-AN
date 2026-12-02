= Candidate Selection and Raw Yields <sec:candidates>
This section combines the event selection (@sec:event_selection) with the track requirements of @sec:tracks to select coherent and incoherent $phi.alt$ candidates.
In both cases the raw yield is the number of ULS pairs in the mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$, before background subtraction, acceptance and efficiency corrections, and luminosity normalization.
The cutflow tables start from the preselected ULS pairs of @sec:tracks and count pairs over the full mass range, $M_(K K) < 1.2 thin "GeV"\/c^2$, and in the mass window.
An $N-1$ distribution shows one variable with all other nominal requirements applied; no mass-window requirement is applied to these distributions.
In the figures, dashed lines mark the cut values of the plotted variable, or the mass window in mass spectra.

== Coherent and Incoherent Regions <sec:pt_regions>

In coherent production the photon couples to the nucleus as a whole, so the pair $p_T$ is limited by the nuclear size, $p_T^(K K) lt.tilde planck c \/ R_"Au"$; incoherent production on individual nucleons extends to much larger $p_T^(K K)$.
We define the two regions by a cut on the pair $p_T$ alone:
$ "coherent:" p_T^(K K) <= 0.1 thin "GeV"\/c, wide "incoherent:" 0.3 < p_T^(K K) < 0.9 thin "GeV"\/c. $ <eq:pt_regions>
The upper limit of the incoherent region follows from the electron-rejection study of @sec:incoh_electron.

@fig:pt_regions shows the pair $p_T$ before any kaon identification.
The ULS spectrum has a pronounced coherent peak below $0.1 thin "GeV"\/c$ that is absent in the LS pairs, and the two regions are well separated by the $p_T$ cut alone.
This separation depends only on the nuclear form factor and not on the produced vector meson, so it holds even though the sample is still dominated by pions at this stage.

#figure(image("../../plots/track/qa/pair/pair_pt_regions.pdf", width: 60%), caption: [Pair $p_T$ of ULS and LS pairs, with the coherent and incoherent regions of @eq:pt_regions.]) <fig:pt_regions>

== Coherent Candidates <sec:coh_selection>

=== Selection

@tab:coh_selection lists the nominal coherent selection, and @tab:coh_cutflow gives the cumulative ULS pair counts.
The pair, kaon-identification, and track-momentum requirements are motivated in @sec:coh_pair, @sec:coh_pid, and @sec:coh_trackpt.
@fig:coh_nm1_vz and @fig:coh_nm1_vr show the $N-1$ distributions of the vertex coordinates.

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [BBC veto; $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [ULS; $p_T^(K K) <= 0.1 thin "GeV"\/c$; $abs(y_(K K)) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 15$],
    [Track momentum], [Both tracks: $p_T <= 0.20 thin "GeV"\/c$],
    [Mass window], [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$],
    table.hline(),
  ),
  caption: [Nominal coherent selection.],
) <tab:coh_selection>

#figure(
  kind: table,
  [#include "../../plots/signal/coherent/cutflow.typ"],
  caption: [Cumulative ULS pair counts for the coherent selection.],
) <tab:coh_cutflow>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_vz.pdf", width: 100%), caption: [$N-1$ distribution of $V_z$ for coherent candidates.]) <fig:coh_nm1_vz>],
  [#figure(image("../../plots/signal/coherent/nm1_vr.pdf", width: 100%), caption: [$N-1$ distribution of $V_r$ for coherent candidates.]) <fig:coh_nm1_vr>],
)

=== Pair Transverse Momentum and Rapidity <sec:coh_pair>

The requirement $p_T^(K K) <= 0.1 thin "GeV"\/c$ selects the coherent region of @eq:pt_regions (@fig:coh_nm1_pair_pt).

The pair-rapidity window is chosen from the mass spectra in four signed-rapidity intervals (@fig:coh_rap_0 to @fig:coh_rap_3), with all other nominal requirements applied except the track-momentum requirement.
Mass-window pairs occur only in the three inner intervals, $-0.5 <= y_(K K) <= 0.5$; the interval $0.5 < y_(K K) <= 1$ contains none.
The full rapidity distribution (@fig:coh_rapidity_full) shows that no mass-window pair lies at $abs(y_(K K)) > 0.5$ on either side.
We therefore use $abs(y_(K K)) < 0.5$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_pair_pt.pdf", width: 100%), caption: [$N-1$ distribution of $p_T^(K K)$ for coherent candidates.]) <fig:coh_nm1_pair_pt>],
  [#figure(image("../../plots/signal/coherent_rap_range/pair_rapidity.pdf", width: 100%), caption: [Pair rapidity inside and outside the mass window, before the track-momentum requirement.]) <fig:coh_rapidity_full>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin0.pdf", width: 100%), caption: [ULS mass spectrum for $-0.5 <= y_(K K) < -0.25$, without the rapidity and track-momentum requirements.]) <fig:coh_rap_0>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin1.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $abs(y_(K K)) <= 0.25$.]) <fig:coh_rap_1>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin2.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.25 < y_(K K) <= 0.5$.]) <fig:coh_rap_2>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin3.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.5 < y_(K K) <= 1$.]) <fig:coh_rap_3>],
)

=== Kaon Identification <sec:coh_pid>

In the coherent region the decay kaons have momenta below about $0.3 thin "GeV"\/c$ (@fig:coh_track_p), where the kaon and pion $dif E slash dif x$ bands are well separated (@fig:dedx_p).
A loose requirement, $chi^2_(K K) <= 15$, is therefore applied.
@fig:coh_nm1_pid shows its $N-1$ distribution.

#figure(image("../../plots/signal/coherent/nm1_pid.pdf", width: 60%), caption: [$N-1$ distribution of $chi^2_(K K)$ for coherent candidates.]) <fig:coh_nm1_pid>

=== Track Transverse Momentum <sec:coh_trackpt>

The pair $p_T^(K K)$ is the magnitude of the vector sum of the two track transverse momenta, so a low pair $p_T$ does not imply that each track has low $p_T$.
@fig:coh_nm1_trackpt shows the larger of the two track momenta, and @fig:coh_mass_trackpt the mass spectrum before and after requiring $p_T <= 0.20 thin "GeV"\/c$ for both tracks.
For nearly back-to-back tracks, the track-momentum requirement is correlated with $M_(K K)$ and suppresses the higher-mass population, while it keeps all mass-window pairs.
We adopt $p_T <= 0.20 thin "GeV"\/c$ for both tracks.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_track_pt_max.pdf", width: 100%), caption: [$N-1$ distribution of the larger track $p_T$ for coherent candidates.]) <fig:coh_nm1_trackpt>],
  [#figure(image("../../plots/signal/coherent/mass_track_pt_selection.pdf", width: 100%), caption: [Coherent mass spectrum before and after the track-momentum requirement.]) <fig:coh_mass_trackpt>],
)

=== Mass Spectrum and Raw Yield

@fig:coh_mass shows the mass spectrum after the nominal coherent selection.
The number of ULS pairs in the mass window is the coherent raw yield,
$ N_"raw"^"coh" = 54. $ <eq:nraw_coh>
@fig:coh_pair_pt, @fig:coh_pair_y, and @fig:coh_pair_phi show the pair distributions of the mass-window pairs; their track distributions are collected in @sec:app_coh.

#figure(image("../../plots/signal/coherent/mass.pdf", width: 75%), caption: [Invariant-mass spectrum after the nominal coherent selection.]) <fig:coh_mass>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/pair_pt.pdf", width: 100%), caption: [$p_T^(K K)$ of the coherent mass-window pairs.]) <fig:coh_pair_pt>],
  [#figure(image("../../plots/signal/coherent/pair_rapidity.pdf", width: 100%), caption: [$y_(K K)$ of the coherent mass-window pairs.]) <fig:coh_pair_y>],
  [#figure(image("../../plots/signal/coherent/pair_phi.pdf", width: 100%), caption: [Pair azimuth of the coherent mass-window pairs.]) <fig:coh_pair_phi>],
)

=== Uncorrected Differential Yields <sec:coh_diff>

The coherent candidates are divided into four bins of $p_T^(K K)$ with edges $0, 30, 50, 70, 100 thin "MeV"\/c$ and three bins of $y_(K K)$ with edges $-0.5, -0.25, 0.25, 0.5$.
Two uncorrected yields are extracted in each bin:
- *With the track-momentum requirement:* the requirement removes most pairs outside the mass window, so the background shape is unconstrained and no fit is made. The yield is the number of ULS pairs in the mass window, $N_"win"$.
- *Without the track-momentum requirement:* the pairs outside the window constrain the background, and the yield is extracted from a fit of signal plus background to the mass spectrum.

The track-momentum requirement keeps all mass-window pairs (@sec:coh_trackpt), so $N_"win"$ is the same in both samples.
@fig:coh_raw_2d shows $N_"win"$ in each cell of $y_(K K)$ and $p_T^(K K)$ after the nominal selection.

#figure(image("../../plots/signal/coherent/raw_yield_2d.pdf", width: 70%), caption: [Coherent raw yield, the number of ULS pairs in the mass window after the nominal selection, in bins of $y_(K K)$ and $p_T^(K K)$.]) <fig:coh_raw_2d>

==== Mass Fit Without the Track-Momentum Requirement <sec:coh_diff_fit>

The ULS mass spectrum is fitted from the $K K$ threshold, $2 m_K$, to $1.2 thin "GeV"\/c^2$ in 40 bins of $5.3 thin "MeV"\/c^2$, with a binned Poisson likelihood.
The model is
$ f(M) = N_"sig" thin V(M - M_phi.alt; sigma, Gamma) + B(q), wide q = M - 2 m_K, $
where $V$ is a Voigtian, a Breit-Wigner of width $Gamma$ convolved with a Gaussian of width $sigma$ and normalized to unit area, and $N_"sig"$ is the number of signal pairs.
The width is fixed to the PDG value, $Gamma = 4.249 thin "MeV"\/c^2$, and $sigma$ is the mass resolution.
Four background shapes are used:
$ B(q) = B_0 thin q^a e^(-b q), wide B_0 sqrt(q) thin (1 + a q), wide B_0 thin q^a, wide B_0 (1 + a q). $
The first three vanish at threshold; the linear shape does not.

The fit proceeds in two steps:
+ All coherent candidates are fitted together with $N_"sig"$, $M_phi.alt$, $sigma$, $B_0$, and the shape parameters free, integrating the model over each bin.
+ In each $p_T^(K K)$ or $y_(K K)$ bin, $M_phi.alt$, $sigma$, and the shape parameters are fixed to the values of the first step, and only $N_"sig"$ and $B_0$ are free.

The yield is the fitted signal inside the mass window,
$ S_"win" = N_"sig" integral_(1.00)^(1.04) V(M - M_phi.alt; sigma, Gamma) dif M, $
which covers the same mass range as $N_"win"$.
Its uncertainty is $S_"win"$ times the relative uncertainty of $N_"sig"$.
Varying the bin width between 1 and $7 thin "MeV"\/c^2$ changes $S_"win"$ by much less than its statistical uncertainty.

The fit assumes that:
- the $phi.alt$ line shape is a Voigtian with the PDG width;
- $M_phi.alt$, $sigma$, and the background shape do not depend on $p_T^(K K)$ or $y_(K K)$ within the coherent region, so only the signal and background normalizations differ between bins;
- signal and background add without interference;
- the background is a smooth function of $q$; no like-sign subtraction is made.

We use $q^a e^(-b q)$ as the nominal background shape, since it describes the spectrum of all candidates best; the other three shapes are alternatives.
The RMS of $S_"win"$ across the four background shapes is taken as the background-shape systematic.

==== Yields <sec:coh_diff_yields>

@tab:coh_diff_yields lists $N_"win"$, $S_"win"$ for each background shape, and the mean and RMS of $S_"win"$ across the four shapes in each bin.
@fig:coh_diff_nominal shows the nominal fits; the fits with the other three shapes are in @sec:app_coh_diff_fits.

#figure(
  kind: table,
  text(9pt, table(columns: (1.3fr, 0.5fr, 1fr, 1fr, 1fr, 1fr, 0.6fr, 0.5fr), align: (left, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], [], table.cell(colspan: 4, align: center)[$S_"win"$ for each background shape], table.cell(colspan: 2, align: center)[Across shapes],
      [Bin], [$N_"win"$], [$bold(q^a e^(-b q))$ *(nominal)*], [$sqrt(q)(1 + a q)$], [$q^a$], [$B_0 (1 + a q)$], [Mean], [RMS],
    ),
    table.hline(),
    table.cell(colspan: 8)[$p_T^(K K)$ [MeV/$c$]],
    [$[0, 30)$], [11], [$bold(9.9 plus.minus 3.2)$], [$9.3 plus.minus 3.2$], [$9.7 plus.minus 3.2$], [$9.8 plus.minus 3.3$], [9.6], [0.2],
    [$[30, 50)$], [17], [$bold(14.2 plus.minus 4.0)$], [$13.2 plus.minus 4.0$], [$14.1 plus.minus 4.1$], [$14.3 plus.minus 4.1$], [14.0], [0.4],
    [$[50, 70)$], [20], [$bold(16.6 plus.minus 4.3)$], [$15.4 plus.minus 4.2$], [$16.3 plus.minus 4.3$], [$16.5 plus.minus 4.3$], [16.2], [0.4],
    [$[70, 100)$], [6], [$bold(3.5 plus.minus 2.3)$], [$2.4 plus.minus 2.2$], [$3.1 plus.minus 2.3$], [$3.3 plus.minus 2.3$], [3.1], [0.4],
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 8)[$y_(K K)$],
    [$[-0.5, -0.25)$], [12], [$bold(10.6 plus.minus 3.4)$], [$10.0 plus.minus 3.4$], [$10.4 plus.minus 3.4$], [$10.5 plus.minus 3.4$], [10.4], [0.3],
    [$[-0.25, 0.25)$], [19], [$bold(13.5 plus.minus 4.0)$], [$11.5 plus.minus 4.0$], [$12.7 plus.minus 4.1$], [$12.9 plus.minus 4.1$], [12.7], [0.7],
    [$[0.25, 0.5)$], [23], [$bold(20.3 plus.minus 4.7)$], [$19.4 plus.minus 4.7$], [$20.3 plus.minus 4.7$], [$20.5 plus.minus 4.7$], [20.1], [0.4],
    table.hline(stroke: 0.5pt),
    [All], [54], [$bold(44.6 plus.minus 7.9)$], [$41.0 plus.minus 7.6$], [$43.6 plus.minus 7.7$], [$44.3 plus.minus 8.2$], [43.4], [1.4],
    table.hline(),
  )),
  caption: [Uncorrected coherent yields: $N_"win"$, and $S_"win"$ without the track-momentum requirement for each background shape, with the mean and RMS of $S_"win"$ across the four background shapes in each bin; the RMS is the background-shape systematic. The nominal shape, $q^a e^(-b q)$, is in bold. The row "All" is the first fit step.],
) <tab:coh_diff_yields>

#figure(
  kind: image,
  block(width: 80%, table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/signal/coherent/differential/mass_all_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt0_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt1_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt2_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_pt3_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y0_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y1_notrackpt_exppower.pdf", width: 100%),
    image("../../plots/signal/coherent/differential/mass_y2_notrackpt_exppower.pdf", width: 100%),
  )),
  caption: [Nominal fits ($q^a e^(-b q)$ background) without the track-momentum requirement. Left to right, top to bottom: all candidates; $p_T^(K K)$ in $[0, 30)$, $[30, 50)$, $[50, 70)$, $[70, 100) thin "MeV"\/c$; $y_(K K)$ in $[-0.5, -0.25)$, $[-0.25, 0.25)$, $[0.25, 0.5)$.],
) <fig:coh_diff_nominal>



== Incoherent Candidates <sec:incoh_selection>

=== Selection

@tab:incoh_selection lists the nominal incoherent selection, and @tab:incoh_cutflow gives the cumulative ULS pair counts.
The event, vertex, and track-quality requirements and the rapidity interval are those of the coherent selection, and there is no track-momentum requirement beyond the preselection.
The higher parent $p_T$ shifts the daughter momenta upward, where the TPC response bands approach each other, so the PID is chosen in a separate study (@sec:incoh_pid, @sec:incoh_electron).
@fig:incoh_nm1_pt and @fig:incoh_nm1_y show the $N-1$ distributions of the pair requirements.

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [BBC veto; $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [ULS; $0.3 < p_T^(K K) < 0.9 thin "GeV"\/c$; $abs(y_(K K)) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 10$; $chi^2_(pi pi) >= 15$; no electron or proton rejection],
    [Track momentum], [No requirement beyond the preselection],
    [Mass window], [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$],
    table.hline(),
  ),
  caption: [Nominal incoherent selection.],
) <tab:incoh_selection>

#figure(
  kind: table,
  [#include "../../plots/signal/incoherent/cutflow.typ"],
  caption: [Cumulative ULS pair counts for the incoherent selection.],
) <tab:incoh_cutflow>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/nm1_pair_pt.pdf", width: 100%), caption: [$N-1$ distribution of $p_T^(K K)$ for incoherent candidates.]) <fig:incoh_nm1_pt>],
  [#figure(image("../../plots/signal/incoherent/nm1_pair_y.pdf", width: 100%), caption: [$N-1$ distribution of $y_(K K)$ for incoherent candidates.]) <fig:incoh_nm1_y>],
)

=== Kaon Identification <sec:incoh_pid>

The PID requirements are chosen from the ULS mass-window pairs that pass all nominal requirements except the PID.
Their single-track $n sigma$ and pair $chi^2$ distributions are shown in @fig:incoh_nsig_k to @fig:incoh_chi2_pp, before and after the nominal PID; the error bars of the single-track distributions account for the correlation of the two tracks of a pair.
The corrected kaon response contains a concentration near zero, together with a broad population away from the kaon expectation; the pion, electron, and proton hypotheses show how these candidates populate the other response bands.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_kaon.pdf", width: 100%), caption: [$n sigma_K^"corr"$ of tracks in incoherent mass-window pairs, before and after the nominal PID.]) <fig:incoh_nsig_k>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_electron.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_e$.]) <fig:incoh_nsig_e>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_pion.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_pi$.]) <fig:incoh_nsig_pi>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_proton.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_p$.]) <fig:incoh_nsig_p>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_kk_full.pdf", width: 100%), caption: [$chi^2_(K K)$ of incoherent mass-window pairs, before and after the nominal PID.]) <fig:incoh_chi2_kk>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_ee_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(e e)$.]) <fig:incoh_chi2_ee>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_pipi_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(pi pi)$.]) <fig:incoh_chi2_pipi>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_pp_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(p p)$.]) <fig:incoh_chi2_pp>],
)

@fig:incoh_kaon_plane shows the corrected kaon response of track 1 against that of track 2.
The central population lies near the origin, separated from the broad population at negative $n sigma_K^"corr"$.
The requirement
$ chi^2_(K K) = (n sigma_(K,1)^"corr")^2 + (n sigma_(K,2)^"corr")^2 <= 10 $
selects a circle of radius $sqrt(10)$ around the kaon expectation, which retains the central population without extending far into the surrounding tails.
@tab:incoh_kaon_choice compares nearby boundaries: tightening to 8 removes 9 mass-window pairs, while loosening to 15 adds 8 mass-window pairs and 52 pairs outside the window.
We therefore use $chi^2_(K K) <= 10$.

#figure(
  image("../../plots/signal/incoherent/pid_study/figures/nsigma_kaon_pair.pdf", width: 100%),
  caption: [$n sigma_(K,1)^"corr"$ versus $n sigma_(K,2)^"corr"$ for incoherent mass-window pairs before PID, with circles at $chi^2_(K K) = 10$ (solid) and 15 (dashed).],
) <fig:incoh_kaon_plane>

#figure(
  kind: table,
  table(columns: (1.2fr, 1fr, 1fr, 1fr), align: (left, right, right, right), stroke: none,
    table.hline(),
    table.header([Kaon requirement], [All masses], [Mass window], [Outside window]),
    table.hline(),
    [$chi^2_(K K) <= 8$], [461], [269], [192],
    [$chi^2_(K K) <= 10$], [488], [278], [210],
    [$chi^2_(K K) <= 15$], [548], [286], [262],
    table.hline(),
  ),
  caption: [ULS pair counts for three kaon requirements, without pion or electron rejection.],
) <tab:incoh_kaon_choice>

All mass-window pairs already satisfy $chi^2_(pi pi) >= 15$; this mild pion requirement is kept for background control and removes 3 pairs above the mass window.

=== Electron Rejection <sec:incoh_electron>

At the larger daughter momenta of the incoherent sample, a kaon-compatible TPC response can also overlap the electron hypothesis.
@fig:incoh_electron_plane shows $chi^2_(K K)$ versus $chi^2_(e e)$ in the mass window; some candidates that pass the kaon requirement would fail one of the electron requirements
$ chi^2_(e e) >= 10, wide chi^2_(e e) >= 2 chi^2_(K K). $ <eq:electron_cuts>
The mass spectrum retains a clear enhancement near the $phi.alt$ mass without electron rejection (@fig:incoh_mass_ecut).
Applying both electron requirements removes 11 of the 278 mass-window pairs, $(4.0 plus.minus 1.2)%$, including pairs in the $phi.alt$ peak (@fig:incoh_mass_erej).
Since the $phi.alt$ is close to the $K K$ threshold, electron pairs reconstructed under the kaon mass hypothesis can also populate this region.
We therefore test with TOF-identified kaons whether this loss is expected from the kaon $dif E slash dif x$ response itself.

#figure(
  image("../../plots/signal/incoherent/pid_study/figures/kk_vs_ee.pdf", width: 100%),
  caption: [$chi^2_(K K)$ versus $chi^2_(e e)$ in the incoherent mass window before PID, with the kaon requirement (vertical line) and the electron requirements of @eq:electron_cuts.],
) <fig:incoh_electron_plane>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/mass_electron_cuts.pdf", width: 100%), caption: [Incoherent mass spectrum with and without the electron requirements.]) <fig:incoh_mass_ecut>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/mass_rejected_electron.pdf", width: 100%), caption: [Mass spectrum of the pairs removed by the electron requirements.]) <fig:incoh_mass_erej>],
)

==== Prediction from TOF-Identified Kaons <sec:incoh_tof_pool>

The prediction asks how often true kaons with the measured daughter momenta would fail the electron requirements.
It uses kaon candidates from the peripheral sample (@sec:nsigk_tof) with $0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$, $N_"hits" >= 20$, and $0.1 <= p < 1.0 thin "GeV"\/c$, without any TPC $n sigma$ requirement: 5.2 million tracks, binned by charge and in $0.01 thin "GeV"\/c$ of momentum.
Their $n sigma_K$ is corrected in the same way as for the UPC candidates.

For each mass-window pair, one donor track is drawn for each daughter, matched in charge and momentum bin.
A donor supplies its measured $(n sigma_K^"corr", n sigma_e, n sigma_pi)$ together, which preserves their correlations and the measured response tails; the two daughters are drawn independently.
For each pair, 4000 donor pairs are drawn.
Among the draws that pass the preselection $chi^2_(K K) < 100$ and the nominal kaon and pion requirements, the fraction that fails either electron requirement gives the rejection probability of pair $i$ and the expected number of rejected pairs,
$ P_i^"loss" = N_i^"rejected" / N_i^"accepted", wide N_"predicted"^"rejected" = sum_i P_i^"loss". $
Pairs with fewer than 30 kaon donors in either daughter's momentum bin, or fewer than 30 accepted draws, are excluded from both the data and the prediction.

The pool covers 249 of the 278 mass-window pairs.
In this common sample the electron requirements reject 11 pairs, against 13.0 predicted: a loss of $(4.4 plus.minus 1.3)%$ in data and $(5.2 plus.minus 1.2)%$ predicted.
The prediction uncertainty includes the spread of the measured momenta and the finite number of draws.
The dependence on pair $p_T$ also agrees: nearly all of the rejection occurs at $0.7 < p_T^(K K) < 0.9 thin "GeV"\/c$ (@tab:incoh_tof_loss, @fig:incoh_tof_loss).

#figure(
  kind: table,
  table(columns: (1.3fr, 1fr, 1fr, 1fr), align: (left, right, right, right), stroke: none,
    table.hline(),
    table.header([$p_T^(K K)$ [GeV/$c$]], [Covered pairs], [Observed loss], [Predicted loss]),
    table.hline(),
    [$0.3$--$0.5$], [49 / 70], [0], [0.00],
    [$0.5$--$0.7$], [112 / 120], [1], [1.30],
    [$0.7$--$0.9$], [88 / 88], [10], [11.71],
    table.hline(stroke: 0.5pt),
    [Full interval], [249 / 278], [11], [13.01],
    table.hline(),
  ),
  caption: [Observed and predicted electron-requirement losses, in pairs, for the mass-window pairs covered by the TOF-identified kaons.],
) <tab:incoh_tof_loss>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/tof_electron_loss.pdf", width: 100%), caption: [Electron-requirement loss versus $p_T^(K K)$ for data, the TOF-kaon prediction, and generated $phi.alt$ decays.]) <fig:incoh_tof_loss>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/tof_ee_response.pdf", width: 100%), caption: [Measured and predicted $chi^2_(e e)$ distributions of the covered mass-window pairs.]) <fig:incoh_tof_ee>],
)

As a kinematic cross-check, 2 million $phi.alt -> K^+ K^-$ decays are generated with the parent $(p_T, y)$ drawn jointly from the 278 mass-window pairs before electron rejection (including any background in the window), a Breit-Wigner mass restricted to the mass window, a uniform parent azimuth, and a $sin^2 theta$ decay distribution about the beam axis in the $phi.alt$ rest frame, as in the embedding.
The daughters receive donor responses at their generated momenta and charges.
Unlike the prediction above, which uses the measured daughter momenta, this check generates new daughter momenta from the parent kinematics; its loss, evaluated in the part of the generated sample covered by the TOF-identified kaons, is shown with the data and the prediction in @fig:incoh_tof_loss.

The transfer assumes that charge- and momentum-matched TOF-identified kaons represent the TPC response of the decay kaons.
The agreement with the observed loss, including its concentration at high pair $p_T$, supports kaon-response overlap as the explanation for the removed candidates in the $phi.alt$ peak.
We therefore apply no electron rejection.

The loss grows with $p_T^(K K)$ as the daughters reach the momentum range where the kaon and electron responses overlap: in $0.7 < p_T^(K K) < 0.9 thin "GeV"\/c$ the prediction from the measured daughters gives $(13.3 plus.minus 3.1)%$ and the generated decays $13.1%$.
This rising loss sets the upper limit $p_T^(K K) < 0.9 thin "GeV"\/c$ of the incoherent region (@eq:pt_regions).

=== Mass Spectrum and Raw Yield

@fig:incoh_mass shows the mass spectrum after the nominal incoherent selection.
The number of ULS pairs in the mass window is the incoherent raw yield,
$ N_"raw"^"incoh" = 278. $ <eq:nraw_incoh>
@fig:incoh_pair_pt, @fig:incoh_pair_y, and @fig:incoh_pair_phi show the pair distributions of the mass-window pairs; their track distributions are collected in @sec:app_incoh.

#figure(image("../../plots/signal/incoherent/mass.pdf", width: 75%), caption: [Invariant-mass spectrum after the nominal incoherent selection.]) <fig:incoh_mass>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pair_pt.pdf", width: 100%), caption: [$p_T^(K K)$ of the incoherent mass-window pairs.]) <fig:incoh_pair_pt>],
  [#figure(image("../../plots/signal/incoherent/pair_rapidity.pdf", width: 100%), caption: [$y_(K K)$ of the incoherent mass-window pairs.]) <fig:incoh_pair_y>],
  [#figure(image("../../plots/signal/incoherent/pair_phi.pdf", width: 100%), caption: [Pair azimuth of the incoherent mass-window pairs.]) <fig:incoh_pair_phi>],
)

=== Uncorrected Differential Yields <sec:incoh_diff>

The incoherent candidates are divided into seven bins of $p_T^(K K)$ with edges $0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9 thin "GeV"\/c$ and five bins of $y_(K K)$ of width 0.2 between $-0.5$ and $0.5$.
There is no track-momentum requirement, and the pairs outside the mass window constrain the background, so the yield in each bin is extracted from a fit of signal plus background to the mass spectrum, as for the coherent candidates.
@fig:incoh_raw_2d shows the number of mass-window pairs, $N_"win"$, in each cell of $y_(K K)$ and $p_T^(K K)$ after the nominal selection.

#figure(image("../../plots/signal/incoherent/raw_yield_2d.pdf", width: 70%), caption: [Incoherent raw yield, the number of ULS pairs in the mass window after the nominal selection, in bins of $y_(K K)$ and $p_T^(K K)$.]) <fig:incoh_raw_2d>

==== Mass Fit <sec:incoh_diff_fit>

The fit model and procedure are those of @sec:coh_diff_fit: a Voigtian with the PDG width plus one of the four background shapes, fitted from $2 m_K$ to $1.2 thin "GeV"\/c^2$ with a binned Poisson likelihood, first to all incoherent candidates with all parameters free, then in each bin with $M_phi.alt$, $sigma$, and the shape parameters fixed.
The yield is $S_"win"$, the fitted signal inside the mass window.

The incoherent peak is narrower than the coherent one, so the spectrum is fitted in 140 bins of $1.5 thin "MeV"\/c^2$, and in both steps the model is integrated over each bin.
For bins of $2.7 thin "MeV"\/c^2$ and wider, comparable to $sigma$, the fitted $sigma$ is unstable; from $1.5 thin "MeV"\/c^2$ down to $1 thin "MeV"\/c^2$ it is stable.
Over the whole range from 1 to $5.3 thin "MeV"\/c^2$, $S_"win"$ changes by much less than its statistical uncertainty.

The assumptions are those of @sec:coh_diff_fit, with the mass shapes common to all bins of the incoherent region.
All four background shapes describe the spectrum of all candidates equally well; as for the coherent candidates, $q^a e^(-b q)$ is the nominal shape, and the RMS of $S_"win"$ across the four shapes is taken as the background-shape systematic.

==== Yields <sec:incoh_diff_yields>

@tab:incoh_diff_yields lists $N_"win"$, $S_"win"$ for each background shape, and the mean and RMS of $S_"win"$ across the four shapes in each bin.
@fig:incoh_diff_nominal_pt and @fig:incoh_diff_nominal_y show the nominal fits; the fits with the other three shapes are in @sec:app_incoh_diff_fits.

#figure(
  kind: table,
  text(9pt, table(columns: (1.3fr, 0.5fr, 1fr, 1fr, 1fr, 1fr, 0.6fr, 0.5fr), align: (left, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], [], table.cell(colspan: 4, align: center)[$S_"win"$ for each background shape], table.cell(colspan: 2, align: center)[Across shapes],
      [Bin], [$N_"win"$], [$bold(q^a e^(-b q))$ *(nominal)*], [$sqrt(q)(1 + a q)$], [$q^a$], [$B_0 (1 + a q)$], [Mean], [RMS],
    ),
    table.hline(),
    table.cell(colspan: 8)[$p_T^(K K)$ [GeV/$c$]],
    [$[0.300, 0.425)$], [40], [$bold(36.4 plus.minus 6.3)$], [$36.4 plus.minus 6.3$], [$36.5 plus.minus 6.3$], [$36.7 plus.minus 6.3$], [36.5], [0.1],
    [$[0.425, 0.525)$], [48], [$bold(44.3 plus.minus 6.8)$], [$44.1 plus.minus 6.8$], [$44.1 plus.minus 6.8$], [$44.1 plus.minus 6.8$], [44.2], [0.1],
    [$[0.525, 0.600)$], [42], [$bold(40.0 plus.minus 6.7)$], [$39.6 plus.minus 6.7$], [$39.3 plus.minus 6.7$], [$39.0 plus.minus 6.6$], [39.5], [0.4],
    [$[0.600, 0.675)$], [44], [$bold(41.5 plus.minus 6.7)$], [$41.4 plus.minus 6.7$], [$41.5 plus.minus 6.7$], [$41.6 plus.minus 6.7$], [41.5], [0.1],
    [$[0.675, 0.750)$], [41], [$bold(35.1 plus.minus 6.4)$], [$34.7 plus.minus 6.4$], [$34.5 plus.minus 6.4$], [$34.3 plus.minus 6.4$], [34.7], [0.3],
    [$[0.750, 0.825)$], [32], [$bold(27.2 plus.minus 5.4)$], [$27.1 plus.minus 5.4$], [$27.2 plus.minus 5.4$], [$27.3 plus.minus 5.4$], [27.2], [0.1],
    [$[0.825, 0.900)$], [31], [$bold(27.0 plus.minus 5.5)$], [$26.9 plus.minus 5.5$], [$26.9 plus.minus 5.5$], [$26.9 plus.minus 5.5$], [26.9], [0.1],
    table.hline(stroke: 0.5pt),
    table.cell(colspan: 8)[$y_(K K)$],
    [$[-0.5, -0.3)$], [62], [$bold(57.0 plus.minus 7.9)$], [$56.7 plus.minus 7.9$], [$56.5 plus.minus 7.9$], [$56.4 plus.minus 7.9$], [56.7], [0.2],
    [$[-0.3, -0.1)$], [51], [$bold(46.2 plus.minus 7.1)$], [$45.9 plus.minus 7.1$], [$45.7 plus.minus 7.1$], [$45.6 plus.minus 7.1$], [45.9], [0.2],
    [$[-0.1, 0.1)$], [49], [$bold(44.4 plus.minus 6.9)$], [$44.3 plus.minus 6.9$], [$44.4 plus.minus 6.9$], [$44.6 plus.minus 6.9$], [44.4], [0.1],
    [$[0.1, 0.3)$], [54], [$bold(49.0 plus.minus 7.4)$], [$48.7 plus.minus 7.4$], [$48.5 plus.minus 7.4$], [$48.5 plus.minus 7.3$], [48.7], [0.2],
    [$[0.3, 0.5)$], [62], [$bold(55.2 plus.minus 7.8)$], [$54.9 plus.minus 7.8$], [$54.9 plus.minus 7.8$], [$55.1 plus.minus 7.8$], [55.0], [0.1],
    table.hline(stroke: 0.5pt),
    [All], [278], [$bold(251.6 plus.minus 18.0)$], [$250.3 plus.minus 16.6$], [$249.8 plus.minus 17.3$], [$249.9 plus.minus 17.4$], [250.4], [0.7],
    table.hline(),
  )),
  caption: [Uncorrected incoherent yields: $N_"win"$, and $S_"win"$ for each background shape, with the mean and RMS of $S_"win"$ across the four background shapes in each bin; the RMS is the background-shape systematic. The nominal shape, $q^a e^(-b q)$, is in bold. The row "All" is the first fit step.],
) <tab:incoh_diff_yields>

#figure(
  kind: image,
  block(width: 80%, table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/signal/incoherent/differential/mass_all_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt0_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt1_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt2_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt3_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt4_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt5_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_pt6_exppower.pdf", width: 100%),
  )),
  caption: [Nominal fits ($q^a e^(-b q)$ background) of the incoherent candidates. Left to right, top to bottom: all candidates; $p_T^(K K)$ in $[0.300, 0.425)$, $[0.425, 0.525)$, $[0.525, 0.600)$, $[0.600, 0.675)$, $[0.675, 0.750)$, $[0.750, 0.825)$, $[0.825, 0.900) thin "GeV"\/c$.],
) <fig:incoh_diff_nominal_pt>

#figure(
  kind: image,
  block(width: 80%, table(
    columns: (1fr, 1fr),
    stroke: none,
    inset: 1pt,
    image("../../plots/signal/incoherent/differential/mass_y0_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y1_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y2_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y3_exppower.pdf", width: 100%),
    image("../../plots/signal/incoherent/differential/mass_y4_exppower.pdf", width: 100%),
  )),
  caption: [Same as @fig:incoh_diff_nominal_pt for $y_(K K)$ in $[-0.5, -0.3)$, $[-0.3, -0.1)$, $[-0.1, 0.1)$, $[0.1, 0.3)$, $[0.3, 0.5)$.],
) <fig:incoh_diff_nominal_y>

== Summary of the Uncorrected Differential Yields <sec:diff_summary>

@fig:diff_yield_pt and @fig:diff_yield_y compare the nominal coherent (@tab:coh_diff_yields) and incoherent (@tab:incoh_diff_yields) yields, divided by the bin width.
The yields are not corrected for acceptance or efficiency.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/differential_yields/yield_pt.pdf", width: 100%), caption: [Uncorrected $dif S_"win" slash dif p_T^(K K)$ of the coherent and incoherent candidates from the nominal fits. Error bars are statistical; boxes are the RMS across the four background shapes.]) <fig:diff_yield_pt>],
  [#figure(image("../../plots/signal/differential_yields/yield_y.pdf", width: 100%), caption: [Same as @fig:diff_yield_pt for $dif S_"win" slash dif y_(K K)$.]) <fig:diff_yield_y>],
)
