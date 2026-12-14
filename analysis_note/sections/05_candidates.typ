= Candidate Selection <sec:candidates>
This section combines the event selection (@sec:event_selection) with the track requirements of @sec:tracks to select $phi.alt$ candidates in three ranges of pair transverse momentum.
The cutflow tables start from the preselected ULS pairs of @sec:tracks and count pairs over the full mass range, $M_(K K) < 1.2 thin "GeV"\/c^2$, and in the mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$.
The counts in this section are numbers of pairs without the pileup weight; the yields are extracted in @sec:yields.
An $N-1$ distribution shows one variable with all other nominal requirements applied; no mass-window requirement is applied to these distributions.
In the figures, dashed lines mark the cut values of the plotted variable, or the mass window in mass spectra.
Requirements that were studied and not adopted are described where they arise and are summarized in @sec:cand_alternatives.

== Pair Transverse Momentum Regions <sec:pt_regions>

In coherent production the photon couples to the nucleus as a whole, so the pair $p_T$ is limited by the nuclear size, $p_T^(K K) lt.tilde planck c \/ R_"Au"$; incoherent production on individual nucleons extends to much larger $p_T^(K K)$.
We assign each pair to a single sample using its reconstructed $p_T$,
$ "coherent" & quad p_T^(K K) <= 0.10 thin "GeV"\/c, \
  "intermediate" & quad 0.10 < p_T^(K K) <= 0.30 thin "GeV"\/c, \
  "incoherent" & quad 0.30 < p_T^(K K) < 0.90 thin "GeV"\/c. $ <eq:pt_regions>
The intermediate interval covers the diffractive structure of the coherent spectrum where incoherent production also contributes. We measure their sum there. The combined fit estimates the fraction of each process in the region dominated by the other (@sec:joint_overlap).
The upper limit of the incoherent region is the pair $p_T$ up to which the kaons can be identified by $dif E slash dif x$ alone (@sec:incoh_electron).

@fig:pt_regions shows the pair $p_T$ of the preselected pairs with the event selection of @sec:tracks, before the final kaon identification.
The ULS spectrum has a pronounced coherent peak below $0.1 thin "GeV"\/c$ that is absent in the LS pairs. The nuclear form factor sets the scale of this peak even though pions dominate the sample at this stage.

#figure(image("../../plots/track/qa/pair/pair_pt_regions.pdf", width: 60%), caption: [Pair $p_T$ of preselected ULS and LS pairs with the either-side BBC veto. The arrows mark the two outer regions. The intermediate interval lies between the lines at 0.10 and $0.30 thin "GeV"\/c$. The final veto depends on the region (@sec:event_selection).]) <fig:pt_regions>

== Coherent Candidates <sec:coh_selection>

=== Selection

@tab:coh_selection lists the nominal coherent selection, and @tab:coh_cutflow gives the cumulative ULS pair counts.
The pair and kaon-identification requirements are motivated in @sec:coh_pair and @sec:coh_pid; a requirement on the track transverse momentum was studied and is not applied (@sec:coh_trackpt).
@fig:coh_nm1_vz and @fig:coh_nm1_vr show the $N-1$ distributions of the vertex coordinates: the pairs are spread over the whole $V_z$ window, and the $V_r$ requirement cuts into the tail of the distribution, not into its core.

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [BBC veto (either side); $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [ULS; $p_T^(K K) <= 0.1 thin "GeV"\/c$; $abs(y_(K K)) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 15$],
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

The pair-rapidity window is chosen from the mass spectra in four signed-rapidity intervals (@fig:coh_rap_0 to @fig:coh_rap_3), with all other nominal requirements applied.
Mass-window pairs occur only in the three inner intervals, $-0.5 <= y_(K K) <= 0.5$; the interval $0.5 < y_(K K) <= 1$ contains none.
The full rapidity distribution (@fig:coh_rapidity_full) shows that no mass-window pair lies at $abs(y_(K K)) > 0.5$ on either side.
This is where the acceptance ends: the kaons of a coherent $phi.alt$ have $p_T approx 0.13 thin "GeV"\/c$, and for a $phi.alt$ at $abs(y) = 0.5$ they are at $abs(eta) approx 1.5$, the edge of the TPC.
We therefore use $abs(y_(K K)) < 0.5$, and the same interval for the incoherent sample, so that both cross sections refer to the same rapidity range.
The distribution of the mass-window pairs inside the interval is not symmetric, with more pairs at positive rapidity; it is compared with the embedding in @sec:mc_validation and is within the statistical uncertainty of $dif sigma \/ dif y$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_pair_pt.pdf", width: 100%), caption: [$N-1$ distribution of $p_T^(K K)$ for coherent candidates.]) <fig:coh_nm1_pair_pt>],
  [#figure(image("../../plots/signal/coherent_rap_range/pair_rapidity.pdf", width: 100%), caption: [Pair rapidity inside and outside the mass window, without the rapidity requirement.]) <fig:coh_rapidity_full>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin0.pdf", width: 100%), caption: [ULS mass spectrum for $-0.5 <= y_(K K) < -0.25$, without the rapidity requirement.]) <fig:coh_rap_0>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin1.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $abs(y_(K K)) <= 0.25$.]) <fig:coh_rap_1>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin2.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.25 < y_(K K) <= 0.5$.]) <fig:coh_rap_2>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin3.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.5 < y_(K K) <= 1$.]) <fig:coh_rap_3>],
)

=== Kaon Identification <sec:coh_pid>

In the coherent region the decay kaons have momenta below about $0.3 thin "GeV"\/c$ (@fig:coh_track_p), where the kaon and pion $dif E slash dif x$ bands are well separated (@fig:dedx_p).
A loose requirement, $chi^2_(K K) <= 15$, is therefore applied; the second reason for a loose value is the uncertain calibration of $n sigma_K$ below $0.2 thin "GeV"\/c$ (@sec:nsigk_tof).
@fig:coh_nm1_pid shows its $N-1$ distribution.
The requirement removes 6 of the 60 pairs in the mass window (@tab:coh_cutflow).
None of the six is close to the requirement: no pair in the mass window has $15 < chi^2_(K K) <= 60$, so they are not kaon pairs that just failed, and the efficiency of the requirement for kaon pairs is taken as 1 (@sec:pid_coh).

#figure(image("../../plots/signal/coherent/nm1_pid.pdf", width: 60%), caption: [$N-1$ distribution of $chi^2_(K K)$ for coherent candidates.]) <fig:coh_nm1_pid>

=== Track Transverse Momentum: Considered, Not Applied <sec:coh_trackpt>

The pair $p_T^(K K)$ is the magnitude of the vector sum of the two track transverse momenta, so a low pair $p_T$ does not imply that each track has low $p_T$.
@fig:coh_nm1_trackpt shows the larger of the two track transverse momenta, and @fig:coh_mass_trackpt the mass spectrum with and without the requirement $p_T <= 0.20 thin "GeV"\/c$ for both tracks.
For nearly back-to-back tracks the track transverse momentum is correlated with $M_(K K)$: the requirement removes 65 of the 72 pairs outside the mass window and none of the 54 pairs inside.

The requirement is not applied.
It would remove the pairs outside the window that determine the background under the peak (@sec:yield_sideband), and it would sculpt the mass spectrum at the upper edge of the window, which the embedding would then have to reproduce.
It gains nothing in the window itself.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_track_pt_max.pdf", width: 100%), caption: [Larger track $p_T$ of the coherent candidates; the dashed line marks the requirement that was considered.]) <fig:coh_nm1_trackpt>],
  [#figure(image("../../plots/signal/coherent/mass_track_pt_selection.pdf", width: 100%), caption: [Coherent mass spectrum with the nominal selection and with the track-$p_T$ requirement that is not applied.]) <fig:coh_mass_trackpt>],
)

=== Mass Spectrum and Pair Count

@fig:coh_mass shows the mass spectrum after the nominal coherent selection.
The number of ULS pairs in the mass window is
$ N_"win"^"coh" = 54, $ <eq:nraw_coh>
with no like-sign pair in the window.
This is a number of pairs, not a yield: it contains the background under the peak and the out-of-time pairs, which are removed in @sec:yields.
@fig:coh_pair_pt, @fig:coh_pair_y, and @fig:coh_pair_phi show the pair distributions of the mass-window pairs: the $p_T$ distribution falls within the region, and the azimuth shows no structure, as expected without a detector effect that depends on the direction of the pair.
Their track distributions are collected in @sec:app_coh.

#figure(image("../../plots/signal/coherent/mass.pdf", width: 75%), caption: [Invariant-mass spectrum after the nominal coherent selection.]) <fig:coh_mass>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/pair_pt.pdf", width: 100%), caption: [$p_T^(K K)$ of the coherent mass-window pairs.]) <fig:coh_pair_pt>],
  [#figure(image("../../plots/signal/coherent/pair_rapidity.pdf", width: 100%), caption: [$y_(K K)$ of the coherent mass-window pairs.]) <fig:coh_pair_y>],
  [#figure(image("../../plots/signal/coherent/pair_phi.pdf", width: 100%), caption: [Pair azimuth of the coherent mass-window pairs.]) <fig:coh_pair_phi>],
)

== Incoherent Candidates <sec:incoh_selection>

=== Selection

@tab:incoh_selection lists the nominal incoherent selection, and @tab:incoh_cutflow gives the cumulative ULS pair counts.
The vertex and track-quality requirements and the rapidity interval are those of the coherent selection; the BBC veto is the both-sides veto (@sec:event_selection, @sec:bbc_incoh).
The higher parent $p_T$ shifts the daughter momenta upward, where the TPC response bands approach each other, so the PID is chosen in a separate study (@sec:incoh_pid, @sec:incoh_electron).
@fig:incoh_nm1_pt and @fig:incoh_nm1_y show the $N-1$ distributions of the pair requirements; neither limit cuts into a structure of the distribution.

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [BBC veto (both sides); $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [ULS; $0.3 < p_T^(K K) < 0.9 thin "GeV"\/c$; $abs(y_(K K)) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 10$; $chi^2_(pi pi) >= 15$; no electron or proton rejection],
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
@tab:incoh_kaon_choice compares nearby boundaries: tightening to 8 removes 10 mass-window pairs, while loosening to 15 adds 9 mass-window pairs and 71 pairs outside the window.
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
    [$chi^2_(K K) <= 8$], [714], [402], [312],
    [$chi^2_(K K) <= 10$], [757], [412], [345],
    [$chi^2_(K K) <= 15$], [837], [421], [416],
    table.hline(),
  ),
  caption: [ULS pair counts for three kaon requirements, without pion or electron rejection.],
) <tab:incoh_kaon_choice>

All mass-window pairs already satisfy $chi^2_(pi pi) >= 15$.
The requirement removes only 3 pairs, all above the mass window, which are compatible with two pions; it is kept so that a pion pair cannot enter the pairs outside the window that determine the background.
Its value is not critical, since it acts on three pairs.

=== Electron Rejection <sec:incoh_electron>

At the larger daughter momenta of the incoherent sample, a kaon-compatible TPC response can also overlap the electron hypothesis.
@fig:incoh_electron_plane shows $chi^2_(K K)$ versus $chi^2_(e e)$ in the mass window; some candidates that pass the kaon requirement would fail one of the electron requirements
$ chi^2_(e e) >= 10, wide chi^2_(e e) >= 2 chi^2_(K K). $ <eq:electron_cuts>
The first asks that the pair is not compatible with two electrons, the second that the kaon hypothesis describes it at least twice as well as the electron hypothesis.
The mass spectrum retains a clear enhancement near the $phi.alt$ mass without electron rejection (@fig:incoh_mass_ecut).
Applying both electron requirements removes 18 of the 412 mass-window pairs, $(4.4 plus.minus 1.0)%$, including pairs in the $phi.alt$ peak (@fig:incoh_mass_erej).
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
These tracks are called donors below.
This study was made with the 70--80% class and a slightly wider $m^2$ window than the calibration of @sec:nsigk_tof; the identification efficiency of @sec:pid_incoh uses the same method with the larger 60--80% sample.

For each mass-window pair, one donor track is drawn for each daughter, matched in charge and momentum bin.
A donor supplies its measured $(n sigma_K^"corr", n sigma_e, n sigma_pi)$ together, which preserves their correlations and the measured response tails; the two daughters are drawn independently.
For each pair, 4000 donor pairs are drawn.
Among the draws that pass the preselection $chi^2_(K K) < 100$ and the nominal kaon and pion requirements, the fraction that fails either electron requirement gives the rejection probability of pair $i$ and the expected number of rejected pairs,
$ P_i^"loss" = N_i^"rejected" / N_i^"accepted", wide N_"predicted"^"rejected" = sum_i P_i^"loss". $
Pairs with fewer than 30 kaon donors in either daughter's momentum bin, or fewer than 30 accepted draws, are excluded from both the data and the prediction.

The donor sample covers 375 of the 412 mass-window pairs.
In this common sample the electron requirements reject 18 pairs, against 19.9 predicted: a loss of $(4.8 plus.minus 1.1)%$ in data and $(5.3 plus.minus 0.9)%$ predicted.
The prediction uncertainty includes the spread of the measured momenta and the finite number of draws.
The dependence on pair $p_T$ also agrees: nearly all of the rejection occurs at $0.7 < p_T^(K K) < 0.9 thin "GeV"\/c$ (@tab:incoh_tof_loss, @fig:incoh_tof_loss).
The whole $chi^2_(e e)$ distribution of the covered pairs, not only the part below the requirements, follows the prediction (@fig:incoh_tof_ee).

#figure(
  kind: table,
  table(columns: (1.3fr, 1fr, 1fr, 1fr), align: (left, right, right, right), stroke: none,
    table.hline(),
    table.header([$p_T^(K K)$ [GeV/$c$]], [Covered pairs], [Observed loss], [Predicted loss]),
    table.hline(),
    [$0.3$--$0.5$], [67 / 96], [0], [0.00],
    [$0.5$--$0.7$], [181 / 189], [1], [2.15],
    [$0.7$--$0.9$], [127 / 127], [17], [17.79],
    table.hline(stroke: 0.5pt),
    [Full interval], [375 / 412], [18], [19.93],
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

As a kinematic cross-check, 2 million $phi.alt -> K^+ K^-$ decays are generated with the parent $(p_T, y)$ drawn jointly from the 412 mass-window pairs before electron rejection (including any background in the window), a Breit-Wigner mass restricted to the mass window, a uniform parent azimuth, and a $sin^2 theta$ decay distribution about the beam axis in the $phi.alt$ rest frame, as in the embedding.
The daughters receive donor responses at their generated momenta and charges.
Unlike the prediction above, which uses the measured daughter momenta, this check generates new daughter momenta from the parent kinematics; its loss, evaluated in the part of the generated sample covered by the TOF-identified kaons, is shown with the data and the prediction in @fig:incoh_tof_loss.

The transfer assumes that charge- and momentum-matched TOF-identified kaons represent the TPC response of the decay kaons.
The agreement with the observed loss, including its concentration at high pair $p_T$, supports kaon-response overlap as the explanation for the removed candidates in the $phi.alt$ peak.
We therefore apply no electron rejection: it would remove genuine kaon pairs at a rate that would itself have to be corrected, with no gain in purity that the sideband subtraction does not already provide.

The loss grows with $p_T^(K K)$ as the daughters reach the momentum range where the kaon and electron responses overlap: in $0.7 < p_T^(K K) < 0.9 thin "GeV"\/c$ the loss is $(13.4 plus.minus 3.0)%$ in data, the prediction from the measured daughters gives $(14.0 plus.minus 2.5)%$, and the generated decays $14.4%$.
This overlap sets the upper limit of the incoherent region (@eq:pt_regions).
At 0.7 to $0.9 thin "GeV"\/c$ already 13% of genuine kaon pairs cannot be told from electron pairs by $dif E slash dif x$, and the fraction keeps rising with the daughter momenta.
Above $0.9 thin "GeV"\/c$ a contamination by electron pairs could be neither rejected nor excluded, so the measurement ends there.

=== Mass Spectrum and Pair Count

@fig:incoh_mass shows the mass spectrum after the nominal incoherent selection.
The number of ULS pairs in the mass window is
$ N_"win"^"incoh" = 412, $ <eq:nraw_incoh>
with 9 like-sign pairs in the window.
The like-sign pairs are not subtracted separately: the subtraction of @sec:yields, which uses the unlike-sign pairs outside the window, removes every contribution that does not peak at the $phi.alt$ mass.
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

== Intermediate Candidates <sec:intermediate_selection>

We apply the requirements in @tab:incoh_selection to the intermediate interval of @eq:pt_regions. The two samples share the both-sides BBC veto and the kaon and pion identification cuts. We impose no additional single-track $p_T$ cut.
The fit range contains 101 ULS and six LS pairs. Of these, 25 ULS and no LS pairs lie in the mass window.

We divide the sample at $p_T=0.20 thin "GeV"\/c$. The equal widths in pair $p_T$ give 12 and 13 mass-window pairs, sufficient to measure two yields with a shared sideband ratio (@sec:yield_intermediate). The bins are $(0.10,0.20]$ and $(0.20,0.30] thin "GeV"\/c$, with $0.20 thin "GeV"\/c$ in the lower bin. Both integrate over $abs(y)<0.5$.
The efficiency and migration correction uses these same $p_T$ bins. The corresponding $p_T^2$ widths are 0.03 and $0.05 thin ("GeV"\/c)^2$.

== Summary of the Selection and Its Reasons <sec:cand_reasons>

@tab:cand_reasons summarizes the selections and the corrections for their efficiencies.

#figure(
  kind: table,
  text(9pt, table(columns: (1.5fr, 2.9fr, 1.3fr), align: (left, left, left), stroke: none,
    table.hline(),
    table.header([Requirement], [Reason], [Corrected by]),
    table.hline(),
    [zdcmb trigger], [Requires mutual neutron emission without a TOF condition on the soft kaons.], [not corrected; part of the definition],
    [Bad runs removed], [Standard run QA of the TPC.], [luminosity of the good runs],
    [$abs(V_z + 5 thin "cm") <= 45 thin "cm"$], [Centered on the luminous region. Out-of-time pairs dominate outside this window.], [$epsilon_(V_z)$ (@sec:vz_nominal)],
    [$V_r <= 5 thin "cm"$], [Removes vertices at the $10 thin "cm"$ limit of the vertex finder. The $3.8 thin "cm"$ beam-pipe ring lies inside this cut (@sec:vz_upclike). The $phi.alt$ candidates agree with the embedding (@fig:mc_vr_coh).], [embedding],
    [$N_"prim" = 2$ in the event], [Selects the exclusive final state and rejects hadronic collisions. Also removes signal events overlapped by another collision.], [embedding and $f_(N_"prim")$ (@sec:nprim)],
    [BBC veto, either side (coherent)], [Rapidity gap on both sides; rejects hadronic collisions. The loss of signal from nuclear breakup is moderate at low $p_T$.], [$epsilon_"BBC" = 0.826$ (@sec:bbc_coh)],
    [BBC veto, both sides (intermediate, incoherent)], [Rejects coincident activity and retains one-sided nuclear breakup.], [@sec:bbc_intermediate, @sec:bbc_incoh],
    [Both tracks $N_"hits" >= 20$], [Matches the vertex finder in data and embedding (@sec:minuit_vertex).], [embedding],
    [Unlike-sign pair], [The mass window contains 0, 0 and 9 LS pairs in order of increasing $p_T$. The sideband subtraction accounts for non-peaking background.], [--],
    [$abs(y_(K K)) < 0.5$], [The acceptance for soft coherent kaons ends there (@sec:coh_pair). All three samples use the same interval.], [embedding],
    [$p_T^(K K) <= 0.1 thin "GeV"\/c$ (coherent)], [Contains the coherent peak.], [embedding and overlap (@sec:joint_overlap)],
    [$0.1 < p_T^(K K) <= 0.3 thin "GeV"\/c$ (intermediate)], [Both production mechanisms contribute to the measured sum.], [embedding],
    [$0.3 < p_T^(K K) < 0.9 thin "GeV"\/c$ (incoherent)], [Above the coherent diffraction pattern and below the onset of large electron contamination (@sec:incoh_electron).], [embedding; overlap],
    [$chi^2_(K K) <= 15$ (coherent)], [Loose: at these momenta the kaon band is isolated.], [$epsilon_"PID" = 1.00_(-0.02)$ (@sec:pid_coh)],
    [$chi^2_(K K) <= 10$, $chi^2_(pi pi) >= 15$ (intermediate, incoherent)], [Contains the kaon population in the $(n sigma_(K,1), n sigma_(K,2))$ plane without reaching into the pion tails.], [identification weight (@sec:pid_incoh)],
    [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$], [About $plus.minus 5$ widths around the peak; counted against the pairs outside for the background.], [embedding (same window)],
    table.hline(),
  )),
  caption: [Selection requirements, their motivation and the efficiency corrections.],
) <tab:cand_reasons>

== Requirements Considered and Not Adopted <sec:cand_alternatives>

@tab:cand_alternatives collects the requirements that were studied and are not part of the nominal selections, with the outcome of each study.
A requirement is adopted only if it removes background that the sideband subtraction cannot handle or if its efficiency for the signal can be measured; none of the requirements below meets either condition.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 3fr), align: (left, left), stroke: none,
    table.hline(),
    table.header([Requirement], [Outcome]),
    table.hline(),
    [Track $p_T <= 0.20 thin "GeV"\/c$, coherent], [Removes 65 of 72 pairs outside the mass window and none inside. Not applied: the pairs outside the window determine the background (@sec:coh_trackpt).],
    [Electron rejection, incoherent], [Removes 18 of the 375 window pairs covered by the prediction, against 19.9 expected from genuine kaon pairs alone. Not applied (@sec:incoh_electron); the overlap of the kaon and electron responses sets the upper limit $p_T^(K K) < 0.9 thin "GeV"\/c$.],
    [Either-side BBC veto, incoherent], [Removes a third of the signal with an efficiency known to 5%. Replaced by the both-sides veto (@sec:bbc_incoh); kept as a variation (@sec:syst_bbc).],
    [Wider rapidity range, coherent], [No pair in the mass window at $abs(y_(K K)) > 0.5$ (@sec:coh_pair).],
    [$chi^2_(K K) <= 8$ or $<= 15$, incoherent], [Compared in @tab:incoh_kaon_choice; kept as variations (@sec:syst_pid).],
    table.hline(),
  )),
  caption: [Selection requirements that were studied and not adopted.],
) <tab:cand_alternatives>
