= Candidate Selection <sec:candidates>

This section combines the event-level cuts (@sec:event_selection) with the track-quality and recentered $dif E slash dif x$ requirements (@sec:tracks) to define the $phi.alt -> K^+ K^-$ candidate samples in our three pair-$p_T$ intervals.
All counts reported in this section are *unweighted* raw pair counts—before applying the out-of-time pileup weight (@sec:pileup) or subtracting non-resonant background (@sec:yields).
Each cutflow table begins from the preselected ULS tuple of @sec:tracks and tracks cumulative counts both across the full tuple mass range ($M_(K K) < 1.20 thin "GeV"\/c^2$) and inside the signal mass window ($1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$).

To illustrate how each individual requirement acts on the sample, we show $N - 1$ distributions—plotting one selection variable after applying all *other* nominal cuts (without restricting to the $1.00$--$1.04 thin "GeV"\/c^2$ mass window unless stated otherwise).
Vertical dashed lines in the figures indicate cut thresholds on kinematic/PID plots or the $1.00$--$1.04 thin "GeV"\/c^2$ signal window on invariant-mass plots.
Alternative cuts that were tested and rejected are explained where they arise and collected for reference in @sec:cand_alternatives.

== Pair Transverse-Momentum Regions <sec:pt_regions>

As introduced in @sec:strategy, coherent photoproduction couples the virtual photon to the entire gold nucleus, confining the pair transverse momentum to $p_T lt.tilde planck c \/ R_"Au"$, whereas incoherent photoproduction scatters off individual nucleons and extends to much higher $p_T$.
We partition reconstructed candidates into three mutually exclusive intervals of pair transverse momentum $p_T$:
$ "coherent region:" & quad p_T <= 0.10 thin "GeV"\/c, \
  "intermediate region:" & quad 0.10 < p_T <= 0.30 thin "GeV"\/c, \
  "incoherent region:" & quad 0.30 < p_T < 0.90 thin "GeV"\/c. $ <eq:pt_regions>
- The *coherent region* ($p_T <= 0.10 thin "GeV"\/c$) captures the coherent peak.
- The *intermediate region* ($0.10 < p_T <= 0.30 thin "GeV"\/c$) spans the coherent diffractive minimum and the rise of incoherent production; here we measure the inclusive sum of both mechanisms without attempting to separate them event by event.
- The *incoherent region* ($0.30 < p_T < 0.90 thin "GeV"\/c$) isolates incoherent photoproduction above the coherent diffraction pattern. Its upper bound at $0.90 thin "GeV"\/c$ is set by TPC particle identification: at higher pair $p_T$, daughter momenta reach the region where the kaon and electron $dif E slash dif x$ bands cross (@sec:incoh_electron).
Small cross-boundary contributions of incoherent production below $0.10 thin "GeV"\/c$ and coherent production above $0.30 thin "GeV"\/c$ are quantified from the 13-point combined fit (@sec:joint_overlap) and assigned as one-sided systematic uncertainties (@sec:syst_overlap).

@fig:pt_regions shows the pair-$p_T$ distribution of preselected ULS and LS pairs passing the coherent event cuts before final kaon PID.
Even though pions still dominate at preselection, the nuclear form factor produces a prominent ULS coherent peak below $0.10 thin "GeV"\/c$ that is completely absent in the LS background.

#figure(image("../../plots/track/qa/pair/pair_pt_regions.pdf", width: 60%), caption: [Pair transverse momentum $p_T$ of preselected ULS and LS pairs passing the either-side BBC veto, $N_"prim" = 2$, and vertex cuts. Vertical lines at $0.10$ and $0.30 thin "GeV"\/c$ separate the coherent, intermediate, and incoherent intervals (final BBC vetoes differ by region; see @sec:event_selection).]) <fig:pt_regions>

== Coherent Candidates <sec:coh_selection>

=== Nominal Selection and Cutflow

@tab:coh_selection summarizes the nominal coherent selection criteria, and @tab:coh_cutflow gives the step-by-step ULS pair cutflow.
The $N - 1$ vertex distributions in @fig:coh_nm1_vz and @fig:coh_nm1_vr confirm that coherent candidates populate the entire longitudinal window $-50 <= V_z <= 40 thin "cm"$ smoothly, while the radial cut $V_r <= 5 thin "cm"$ sits well outside the beam-spot core and trims only the outer reconstruction tail.

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [Either-side BBC veto; $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [Unlike-sign (ULS); $p_T <= 0.10 thin "GeV"\/c$; $abs(y) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 15$ (using recentered $n sigma_K^"corr"$)],
    [Signal window], [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$],
    table.hline(),
  ),
  caption: [Nominal selection criteria for the coherent $phi.alt -> K^+ K^-$ sample.],
) <tab:coh_selection>

#figure(
  kind: table,
  [#include "../../plots/signal/coherent/cutflow.typ"],
  caption: [Cumulative unweighted ULS pair counts for the coherent selection across all tuple masses ($M_(K K) < 1.20 thin "GeV"\/c^2$) and inside the signal mass window ($1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$).],
) <tab:coh_cutflow>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_vz.pdf", width: 100%), caption: [$N - 1$ distribution of $V_z$ for coherent candidates.]) <fig:coh_nm1_vz>],
  [#figure(image("../../plots/signal/coherent/nm1_vr.pdf", width: 100%), caption: [$N - 1$ distribution of $V_r$ for coherent candidates.]) <fig:coh_nm1_vr>],
)

=== Pair Transverse Momentum and Rapidity Acceptance <sec:coh_pair>

The cut $p_T <= 0.10 thin "GeV"\/c$ isolates the coherent diffraction peak (@fig:coh_nm1_pair_pt).
To choose the pair-rapidity fiducial range, we inspect the invariant-mass spectrum in slices of signed pair rapidity $y$ with all other coherent cuts applied (@fig:coh_rap_0 to @fig:coh_rap_3) as well as the unwindowed rapidity distribution inside and outside the signal mass window (@fig:coh_rapidity_full):
- Signal-window candidates ($1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$) appear exclusively within $-0.5 <= y <= 0.5$; not a single mass-window pair is reconstructed at $abs(y) > 0.5$ on either side of STAR.
- This sharp cutoff reflects TPC geometry for low-$p_T$ decays: a coherent $phi.alt$ daughter has track $p_T approx 0.13 thin "GeV"\/c$, so when the parent meson reaches $abs(y) = 0.5$, its kaons lie near $abs(eta) approx 1.5$, right at the outer pseudorapidity boundary of the iTPC.

We therefore define the fiducial acceptance as $abs(y) < 0.5$ for *all three* $p_T$ regions so that the coherent, intermediate, and incoherent cross sections refer to an identical rapidity interval.
Within $abs(y) < 0.5$, more coherent candidates appear at $y > 0$ than at $y < 0$; as shown in @sec:mc_eff, this forward--backward asymmetry is an expected consequence of the $-5.4 thin "cm"$ eastward shift of the luminous region combined with the strong $V_z$ sensitivity of soft-kaon acceptance, and the corrected $dif sigma \/ dif y$ is symmetric within uncertainties.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_pair_pt.pdf", width: 100%), caption: [$N - 1$ distribution of pair $p_T$ for coherent candidates.]) <fig:coh_nm1_pair_pt>],
  [#figure(image("../../plots/signal/coherent_rap_range/pair_rapidity.pdf", width: 100%), caption: [Coherent pair rapidity $y$ inside and outside the signal mass window before imposing $abs(y) < 0.5$.]) <fig:coh_rapidity_full>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin0.pdf", width: 100%), caption: [Coherent ULS mass spectrum for $-0.50 <= y < -0.25$.]) <fig:coh_rap_0>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin1.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $-0.25 <= y <= 0.25$.]) <fig:coh_rap_1>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin2.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.25 < y <= 0.50$.]) <fig:coh_rap_2>],
  [#figure(image("../../plots/signal/coherent_rap_range/mass_rapidity_bin3.pdf", width: 100%), caption: [Same as @fig:coh_rap_0 for $0.50 < y <= 1.00$, containing zero mass-window pairs.]) <fig:coh_rap_3>],
)

=== Kaon Identification in the Coherent Region <sec:coh_pid>

Coherent $phi.alt$ daughters have total momenta below $approx 0.30 thin "GeV"\/c$ (@fig:coh_track_p), where the kaon $dif E slash dif x$ band stands far above the pion and electron bands (@fig:dedx_p).
We apply a deliberately loose pair cut, $chi^2_(K K) <= 15$, both because pion contamination is already suppressed at these low momenta and to make the efficiency insensitive to the low-momentum extrapolation of $chevron.l n sigma_K chevron.r (p)$ below $0.20 thin "GeV"\/c$ (@sec:nsigk_tof).
In the $N - 1$ distribution of @fig:coh_nm1_pid, imposing $chi^2_(K K) <= 15$ removes 6 of the 60 mass-window pairs (@tab:coh_cutflow).
Crucially, none of those 6 rejected pairs lies anywhere near the cut boundary—the entire interval $15 < chi^2_(K K) <= 60$ contains *zero* mass-window pairs—confirming that all 6 rejected entries are non-kaon background and that the PID efficiency for genuine coherent kaon pairs is compatible with 100% ($epsilon_"PID"^"coh" = 1.00_(-0.02)$, @sec:pid_coh).

#figure(image("../../plots/signal/coherent/nm1_pid.pdf", width: 60%), caption: [$N - 1$ distribution of recentered $chi^2_(K K)$ for coherent candidates across all tuple masses.]) <fig:coh_nm1_pid>

=== Single-Track $p_T$ Cut: Studied and Rejected <sec:coh_trackpt>

Because pair $p_T = abs(bold(p)_(T,1) + bold(p)_(T,2))$ is the vector sum of the two daughter transverse momenta, two back-to-back high-$p_T$ tracks can still have $p_T <= 0.10 thin "GeV"\/c$.
For a nearly back-to-back pair, however, single-track $p_T$ is tightly correlated with pair invariant mass $M_(K K) approx 2 sqrt(m_K^2 + p^(*2))$.
@fig:coh_nm1_trackpt plots the larger of the two daughter transverse momenta, and @fig:coh_mass_trackpt shows the effect of requiring both daughters to satisfy track $p_T <= 0.20 thin "GeV"\/c$:
- Inside the $1.00$--$1.04 thin "GeV"\/c^2$ signal window, the cut removes *0 out of 54* pairs (zero purity gain).
- Above $1.04 thin "GeV"\/c^2$, it removes *65 out of 72* sideband pairs and artificially carves a kinematic cliff right above the signal peak.

We do *not* apply this cut.
Eliminating the upper mass sideband would destroy our ability to constrain the background under the $phi.alt$ peak (@sec:yield_sideband) and would force the simulation to model a sharp kinematic threshold edge right beside the signal window for no benefit.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/nm1_track_pt_max.pdf", width: 100%), caption: [Larger single-track $p_T$ of the two daughters in coherent candidates; the dashed line marks the $0.20 thin "GeV"\/c$ cut that was tested and rejected.]) <fig:coh_nm1_trackpt>],
  [#figure(image("../../plots/signal/coherent/mass_track_pt_selection.pdf", width: 100%), caption: [Coherent invariant-mass spectrum with the nominal selection versus adding the rejected single-track $p_T <= 0.20 thin "GeV"\/c$ cut.]) <fig:coh_mass_trackpt>],
)

=== Selected Coherent Spectrum and Kinematics

@fig:coh_mass displays the coherent invariant-mass distribution after all nominal cuts.
Inside $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$, we observe
$ N_"win"^"coh" = 54 $ <eq:nraw_coh>
unweighted ULS pairs and *0* LS pairs.
(This count still includes out-of-time pileup pairs and smooth ULS continuum background beneath the peak, both removed in @sec:yields.)
@fig:coh_pair_pt, @fig:coh_pair_y, and @fig:coh_pair_phi show the pair $p_T$, rapidity $y$, and azimuthal angle $phi$ of these 54 mass-window candidates; single-track distributions are shown in @sec:app_coh.

#figure(image("../../plots/signal/coherent/mass.pdf", width: 75%), caption: [Unweighted ULS and LS $K^+ K^-$ invariant-mass spectra after the nominal coherent selection.]) <fig:coh_mass>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/coherent/pair_pt.pdf", width: 100%), caption: [Pair $p_T$ of the 54 coherent mass-window candidates.]) <fig:coh_pair_pt>],
  [#figure(image("../../plots/signal/coherent/pair_rapidity.pdf", width: 100%), caption: [Pair rapidity $y$ of the 54 coherent mass-window candidates.]) <fig:coh_pair_y>],
  [#figure(image("../../plots/signal/coherent/pair_phi.pdf", width: 100%), caption: [Pair azimuthal angle of the 54 coherent mass-window candidates.]) <fig:coh_pair_phi>],
)

== Incoherent Candidates <sec:incoh_selection>

=== Nominal Selection and Cutflow

@tab:incoh_selection lists the nominal incoherent selection ($0.30 < p_T < 0.90 thin "GeV"\/c$), and @tab:incoh_cutflow gives the cumulative ULS counts.
The vertex cuts, track-hit cut, and rapidity acceptance ($abs(y) < 0.5$) match the coherent analysis, while the forward veto switches to the *both-sides* BBC veto (@sec:event_selection, @sec:bbc_incoh).
Because higher pair $p_T$ boosts the daughter kaons to $0.2$--$0.8 thin "GeV"\/c$, where the TPC $dif E slash dif x$ bands draw closer together, the PID selection is tightened based on dedicated purity and TOF donor-pool studies (@sec:incoh_pid, @sec:incoh_electron).
The $N - 1$ distributions of pair $p_T$ and $y$ are smooth across the region boundaries (@fig:incoh_nm1_pt, @fig:incoh_nm1_y).

#figure(
  kind: table,
  table(columns: (1fr, 3fr), align: (left, left), stroke: none,
    table.hline(), table.header([Level], [Requirement]), table.hline(),
    [Event], [Both-sides BBC veto; $N_"prim" = 2$; $abs(V_z + 5 thin "cm") <= 45 thin "cm"$; $V_r <= 5 thin "cm"$],
    [Pair], [Unlike-sign (ULS); $0.30 < p_T < 0.90 thin "GeV"\/c$; $abs(y) < 0.5$],
    [Track quality], [Both tracks: $N_"hits" >= 20$],
    [PID], [$chi^2_(K K) <= 10$; $chi^2_(pi pi) >= 15$; no electron or proton rejection],
    [Signal window], [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$],
    table.hline(),
  ),
  caption: [Nominal selection criteria for the incoherent $phi.alt -> K^+ K^-$ sample.],
) <tab:incoh_selection>

#figure(
  kind: table,
  [#include "../../plots/signal/incoherent/cutflow.typ"],
  caption: [Cumulative unweighted ULS pair counts for the incoherent selection across all tuple masses ($M_(K K) < 1.20 thin "GeV"\/c^2$) and inside the signal mass window ($1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$).],
) <tab:incoh_cutflow>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/nm1_pair_pt.pdf", width: 100%), caption: [$N - 1$ distribution of pair $p_T$ for incoherent candidates.]) <fig:incoh_nm1_pt>],
  [#figure(image("../../plots/signal/incoherent/nm1_pair_y.pdf", width: 100%), caption: [$N - 1$ distribution of pair rapidity $y$ for incoherent candidates.]) <fig:incoh_nm1_y>],
)

=== Kaon Selection and Pion Rejection <sec:incoh_pid>

To optimize PID in the incoherent regime, we inspect all ULS mass-window pairs passing every nominal cut *except* PID.
@fig:incoh_nsig_k through @fig:incoh_chi2_pp display the single-track $n sigma$ pulls (with pair-correlated error bars) and pair $chi^2$ distributions for the $K$, $e$, $pi$, and $p$ hypotheses before and after the nominal PID selection.
In the two-dimensional $(n sigma_(K,1)^"corr", n sigma_(K,2)^"corr")$ plane (@fig:incoh_kaon_plane), genuine kaon pairs form a tight cluster around $(0, 0)$ separated from the dense pion background at negative $n sigma_K^"corr"$.

We select kaon pairs inside a circle of radius $sqrt(10) approx 3.16$:
$ chi^2_(K K) = (n sigma_(K,1)^"corr")^2 + (n sigma_(K,2)^"corr")^2 <= 10. $
@tab:incoh_kaon_choice motivates this threshold by comparing $chi^2_(K K) <= 8$, $10$, and $15$ (with $8$ and $15$ retained as systematic variations in @sec:syst_pid): tightening to $8$ loses 10 mass-window pairs, whereas loosening to $15$ adds only 9 mass-window pairs at the cost of 71 extra sideband background pairs.

We supplement $chi^2_(K K) <= 10$ with an explicit pion-rejection cut, $chi^2_(pi pi) >= 15$.
Every mass-window pair passing $chi^2_(K K) <= 10$ already satisfies $chi^2_(pi pi) >= 15$, while above the mass window it removes 3 pion-compatible pairs (@tab:incoh_cutflow), preventing residual $pi^+ pi^-$ contamination in the upper mass sideband.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_kaon.pdf", width: 100%), caption: [Recentered $n sigma_K^"corr"$ of tracks in incoherent mass-window pairs before and after nominal PID.]) <fig:incoh_nsig_k>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_electron.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_e$.]) <fig:incoh_nsig_e>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_pion.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_pi$.]) <fig:incoh_nsig_pi>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/nsigma_proton.pdf", width: 100%), caption: [Same as @fig:incoh_nsig_k for $n sigma_p$.]) <fig:incoh_nsig_p>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_kk_full.pdf", width: 100%), caption: [Pair $chi^2_(K K)$ of incoherent mass-window candidates before and after nominal PID.]) <fig:incoh_chi2_kk>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_ee_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(e e)$.]) <fig:incoh_chi2_ee>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_pipi_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(pi pi)$.]) <fig:incoh_chi2_pipi>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/chi2_pp_full.pdf", width: 100%), caption: [Same as @fig:incoh_chi2_kk for $chi^2_(p p)$.]) <fig:incoh_chi2_pp>],
)

#figure(
  image("../../plots/signal/incoherent/pid_study/figures/nsigma_kaon_pair.pdf", width: 100%),
  caption: [$n sigma_(K,1)^"corr"$ versus $n sigma_(K,2)^"corr"$ for incoherent mass-window pairs prior to PID cuts, showing the nominal boundary $chi^2_(K K) = 10$ (solid circle) and $chi^2_(K K) = 15$ (dashed circle).],
) <fig:incoh_kaon_plane>

#figure(
  kind: table,
  table(columns: (1.2fr, 1fr, 1fr, 1fr), align: (left, right, right, right), stroke: none,
    table.hline(),
    table.header([Kaon requirement], [All masses], [Mass window], [Outside window]),
    table.hline(),
    [$chi^2_(K K) <= 8$], [714], [402], [312],
    [$chi^2_(K K) <= 10$ (nominal)], [757], [412], [345],
    [$chi^2_(K K) <= 15$], [837], [421], [416],
    table.hline(),
  ),
  caption: [Incoherent ULS pair counts for three $chi^2_(K K)$ thresholds prior to pion or electron rejection.],
) <tab:incoh_kaon_choice>

=== Electron-Band Overlap and the $p_T < 0.90 thin "GeV"\/c$ Upper Bound <sec:incoh_electron>

As daughter momenta approach $0.5$--$0.7 thin "GeV"\/c$, the falling kaon $dif E slash dif x$ band crosses the relativistic electron plateau (@fig:dedx_p).
In the $(chi^2_(e e), chi^2_(K K))$ plane (@fig:incoh_electron_plane), several mass-window candidates passing $chi^2_(K K) <= 10$ also have small $chi^2_(e e)$ and would fail candidate electron-rejection cuts such as
$ chi^2_(e e) >= 10, wide chi^2_(e e) >= 2 chi^2_(K K) $ <eq:electron_cuts>
(which require incompatibility with $e^+ e^-$ and at least a factor-of-two preference for $K^+ K^-$ over $e^+ e^-$).
Imposing @eq:electron_cuts removes 18 of the 412 mass-window candidates—$(4.4 plus.minus 1.0)%$—and the rejected spectrum exhibits a clear peak right at the $phi.alt$ mass (@fig:incoh_mass_ecut, @fig:incoh_mass_erej).
Because low-mass $gamma gamma -> e^+ e^-$ pairs assigned the kaon mass could also reconstruct near $2 m_K$, we test directly whether *genuine* kaons at these momenta fail @eq:electron_cuts at the observed rate.

#figure(
  image("../../plots/signal/incoherent/pid_study/figures/kk_vs_ee.pdf", width: 100%),
  caption: [$chi^2_(K K)$ versus $chi^2_(e e)$ for incoherent mass-window pairs before PID, showing $chi^2_(K K) = 10$ (horizontal/vertical boundary) and the candidate electron-rejection cuts of @eq:electron_cuts.],
) <fig:incoh_electron_plane>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/mass_electron_cuts.pdf", width: 100%), caption: [Incoherent $M_(K K)$ spectrum with and without the candidate electron-rejection cuts of @eq:electron_cuts.]) <fig:incoh_mass_ecut>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/mass_rejected_electron.pdf", width: 100%), caption: [Invariant-mass distribution of the pairs rejected by @eq:electron_cuts, showing a clear $phi.alt$ signal peak.]) <fig:incoh_mass_erej>],
)

==== Data-Driven Test with TOF-Identified Kaon Donors <sec:incoh_tof_pool>

To predict how often genuine $phi.alt -> K^+ K^-$ decays fail @eq:electron_cuts purely from $dif E slash dif x$ band crossing, we build a "donor pool" of real Run-19 kaons identified by TOF without *any* TPC $dif E slash dif x$ cut:
- *Donor pool:* $5.2$ million tracks from 70--80% peripheral events (@sec:nsigk_tof) satisfying $0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$, $N_"hits" >= 20$, and $0.10 <= p < 1.00 thin "GeV"\/c$, partitioned by charge and fine $0.01 thin "GeV"\/c$ momentum bins. Each donor retains its measured triplet $(n sigma_K^"corr", n sigma_e, n sigma_pi)$ simultaneously, preserving exact single-track response tails and inter-hypothesis correlations. (The final PID efficiency map in @sec:pid_incoh uses the same technique on the higher-statistics 60--80% centrality sample.)
- *Pair resampling:* For each of the 412 incoherent mass-window pairs, we draw 4,000 random donor pairs matched in charge and momentum bin to the two measured daughters. Among draws passing tuple preselection ($chi^2_(K K) < 100$ uncorrected) and nominal PID ($chi^2_(K K) <= 10$, $chi^2_(pi pi) >= 15$), the fraction failing either condition in @eq:electron_cuts defines pair $i$'s expected kaon loss probability $P_i^"loss" = N_i^"rejected" \/ N_i^"accepted"$, and summing over covered pairs gives $N_"predicted"^"rejected" = sum_i P_i^"loss"$. (Pairs with fewer than 30 donors in a daughter momentum bin—soft daughters below $0.17 thin "GeV"\/c$—or fewer than 30 accepted draws are excluded equally from both data and prediction.)
- *Independent kinematic cross-check:* We also generate $2 times 10^6$ toy $phi.alt -> K^+ K^-$ decays (sampling parent $(p_T, y)$ from the 412 window candidates, a Breit-Wigner mass inside $1.00$--$1.04 thin "GeV"\/c^2$, uniform azimuth, and a $sin^2 theta$ rest-frame decay angle) and assign TOF donor responses to the generated daughters.

Across the 375 covered mass-window pairs, @eq:electron_cuts rejects *18 pairs in data* versus *19.93 predicted for pure kaons*—$(4.8 plus.minus 1.1)%$ observed versus $(5.3 plus.minus 0.9)%$ predicted (@tab:incoh_tof_loss).
Moreover, the donor prediction reproduces both the steep concentration of losses in $0.70 < p_T < 0.90 thin "GeV"\/c$ (17 observed versus 17.79 predicted; @fig:incoh_tof_loss) and the entire $chi^2_(e e)$ distribution shape (@fig:incoh_tof_ee).

Two analysis decisions follow directly from this result:
- *No electron-rejection cut is applied:* the rejected candidates are genuine $phi.alt -> K^+ K^-$ kaons crossing the electron $dif E slash dif x$ band, while any smooth $e^+ e^-$ continuum is already removed by sideband subtraction.
- *Upper pair-$p_T$ cutoff at $0.90 thin "GeV"\/c$:* in $0.70 < p_T < 0.90 thin "GeV"\/c$, $(13.4 plus.minus 3.0)%$ of genuine kaon pairs already overlap the electron band ($14.0%$ predicted from measured daughters, $14.4%$ from toy decays). Above $p_T = 0.90 thin "GeV"\/c$, $dif E slash dif x$ alone can no longer distinguish $K^+ K^-$ from $e^+ e^-$, fixing the upper boundary of the measurement.

#figure(
  kind: table,
  table(columns: (1.3fr, 1fr, 1fr, 1fr), align: (left, right, right, right), stroke: none,
    table.hline(),
    table.header([Pair $p_T$ [GeV/$c$]], [Covered pairs], [Observed loss], [Predicted kaon loss]),
    table.hline(),
    [$0.30$--$0.50$], [67 / 96], [0], [0.00],
    [$0.50$--$0.70$], [181 / 189], [1], [2.15],
    [$0.70$--$0.90$], [127 / 127], [17], [17.79],
    table.hline(stroke: 0.5pt),
    [Full interval ($0.30$--$0.90$)], [375 / 412], [18], [19.93],
    table.hline(),
  ),
  caption: [Observed versus TOF-donor predicted pair losses under the candidate electron-rejection cuts (@eq:electron_cuts) for incoherent mass-window pairs covered by the TOF kaon pool.],
) <tab:incoh_tof_loss>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/tof_electron_loss.pdf", width: 100%), caption: [Fraction of mass-window pairs rejected by @eq:electron_cuts versus pair $p_T$ in data, TOF-donor resampling, and toy $phi.alt$ decays.]) <fig:incoh_tof_loss>],
  [#figure(image("../../plots/signal/incoherent/pid_study/figures/tof_ee_response.pdf", width: 100%), caption: [Measured versus TOF-donor predicted $chi^2_(e e)$ distribution for the 375 covered mass-window pairs.]) <fig:incoh_tof_ee>],
)

=== Selected Incoherent Spectrum and Kinematics

@fig:incoh_mass shows the final incoherent invariant-mass spectrum.
Inside $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$, we count
$ N_"win"^"incoh" = 412 $ <eq:nraw_incoh>
unweighted ULS pairs alongside 9 LS pairs ($2.2%$).
We do not subtract LS pairs from ULS pairs; instead, ULS sideband subtraction (@sec:yields) directly removes all smooth non-peaking backgrounds (whether combinatorial or exclusive continuum).
Pair kinematic distributions in the signal window are shown in @fig:incoh_pair_pt to @fig:incoh_pair_phi, and single-track distributions in @sec:app_incoh.

#figure(image("../../plots/signal/incoherent/mass.pdf", width: 75%), caption: [Unweighted ULS and LS $K^+ K^-$ invariant-mass spectra after the nominal incoherent selection.]) <fig:incoh_mass>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/signal/incoherent/pair_pt.pdf", width: 100%), caption: [Pair $p_T$ of the 412 incoherent mass-window candidates.]) <fig:incoh_pair_pt>],
  [#figure(image("../../plots/signal/incoherent/pair_rapidity.pdf", width: 100%), caption: [Pair rapidity $y$ of the 412 incoherent mass-window candidates.]) <fig:incoh_pair_y>],
  [#figure(image("../../plots/signal/incoherent/pair_phi.pdf", width: 100%), caption: [Pair azimuthal angle of the 412 incoherent mass-window candidates.]) <fig:incoh_pair_phi>],
)

== Intermediate Candidates <sec:intermediate_selection>

In the intermediate transition interval, $0.10 < p_T <= 0.30 thin "GeV"\/c$, we apply the exact same event, track-quality, and PID selection as in the incoherent analysis (@tab:incoh_selection): the both-sides BBC veto, $N_"prim" = 2$, $abs(V_z + 5 thin "cm") <= 45 thin "cm"$, $V_r <= 5 thin "cm"$, $N_"hits" >= 20$ on both tracks, $abs(y) < 0.5$, $chi^2_(K K) <= 10$, and $chi^2_(pi pi) >= 15$, with no single-track $p_T$ or electron-rejection cut.

Across the mass-fit range ($2 m_K < M_(K K) < 1.20 thin "GeV"\/c^2$), this selection retains 101 unweighted ULS pairs and 6 LS pairs.
Inside the $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ signal window, there are $N_"win"^"int" = 25$ ULS pairs and *0* LS pairs.
We divide the interval at $p_T = 0.20 thin "GeV"\/c$ into two equal-width $p_T$ bins integrated over $abs(y) < 0.5$:
- $(0.10, 0.20] thin "GeV"\/c$ (width $Delta p_T^2 = 0.03 thin ("GeV"\/c)^2$), containing 12 mass-window ULS pairs; and
- $(0.20, 0.30] thin "GeV"\/c$ (width $Delta p_T^2 = 0.05 thin ("GeV"\/c)^2$), containing 13 mass-window ULS pairs.
These counts suffice to extract two differential yields using a shared sideband background ratio (@sec:yield_intermediate) and unfold bin migration across the boundaries (@sec:mc_intermediate_correction).

== Summary of Selection Cuts and Corrections <sec:cand_reasons>

@tab:cand_reasons provides a consolidated reference linking every selection cut across the three samples to its physical motivation and the corresponding efficiency correction.

#figure(
  kind: table,
  text(9pt, table(columns: (1.5fr, 2.9fr, 1.3fr), align: (left, left, left), stroke: none,
    table.hline(),
    table.header([Requirement], [Motivation], [Correction]),
    table.hline(),
    [`zdcmb` trigger], [Selects mutual Coulomb neutron emission ($X n X n$) without requiring TOF hits on soft kaons.], [Part of cross-section definition],
    [Bad runs removed], [Excludes five runs flagged by BES-II TPC quality assurance.], [Good-run luminosity $L_"nominal"$],
    [$abs(V_z + 5 thin "cm") <= 45 thin "cm"$], [Centered on the luminous diamond ($-5.4 thin "cm"$); suppresses out-of-time TPC pileup tails.], [$epsilon_(V_z)$ from data (@sec:vz_nominal)],
    [$V_r <= 5 thin "cm"$], [Removes outer boundary artifacts at $10 thin "cm"$; background-subtracted $V_r$ matches embedding (@fig:mc_vr_coh).], [MC embedding],
    [$N_"prim" = 2$ in event], [Defines central exclusivity and rejects hadronic events; also loses signal to random out-of-time tracks.], [MC embedding $times f_(N_"prim")$ (@sec:nprim)],
    [Either-side BBC veto (coherent)], [Enforces two-sided forward rapidity gaps; nuclear-breakup loss is modest at $p_T <= 0.10 thin "GeV"\/c$.], [$epsilon_"BBC"^"coh" = 0.826$ (@sec:bbc_coh)],
    [Both-sides BBC veto (intermediate, incoherent)], [Rejects two-sided hadronic collisions while retaining one-sided nuclear dissociation at higher $p_T$.], [$epsilon_"BBC"^"int" = 0.975$, $epsilon_"BBC"^"incoh" = 0.955$ (@sec:bbc_intermediate, @sec:bbc_incoh)],
    [Both tracks $N_"hits" >= 20$], [Matches the 20-point `StMinuitVertexFinder` threshold on primary tracks in data and MC (@sec:minuit_vertex).], [MC embedding],
    [Unlike-sign pair], [Selects $K^+ K^-$ charge topology (0, 0, and 9 LS pairs in the coherent, intermediate, and incoherent windows).], [ULS sideband subtraction (@sec:yields)],
    [$abs(y) < 0.5$], [Matches the TPC geometric boundary for soft coherent kaons (@sec:coh_pair); shared across all three regions.], [MC embedding],
    [$p_T <= 0.10 thin "GeV"\/c$ (coherent)], [Isolates the coherent nuclear peak.], [MC unfolding; overlap syst. (@sec:joint_overlap)],
    [$0.10 < p_T <= 0.30 thin "GeV"\/c$ (intermediate)], [Measures the inclusive sum across the coherent--incoherent transition.], [MC unfolding],
    [$0.30 < p_T < 0.90 thin "GeV"\/c$ (incoherent)], [Above coherent diffraction and below unresolvable $K\/e$ $dif E slash dif x$ overlap (@sec:incoh_electron).], [MC bin-by-bin; overlap syst.],
    [$chi^2_(K K) <= 15$ (coherent)], [Wide $3.9 sigma$ circle where low-$p$ kaon $dif E slash dif x$ is isolated from pions.], [$epsilon_"PID"^"coh" = 1.00_(-0.02)$ (@sec:pid_coh)],
    [$chi^2_(K K) <= 10$, $chi^2_(pi pi) >= 15$ (intermediate, incoherent)], [Selects the kaon core ($3.2 sigma$) and prevents pion spillover into the upper mass sideband.], [Per-pair TOF donor weight $w_"PID"$ (@sec:pid_incoh)],
    [$1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$], [Spans $approx plus.minus 5$ natural widths around $m_(phi.alt)$; outer masses form the background sideband.], [MC embedding (identical window)],
    table.hline(),
  )),
  caption: [Summary of nominal selection requirements, physical motivations, and efficiency treatments.],
) <tab:cand_reasons>

== Candidate Cuts Studied and Not Adopted <sec:cand_alternatives>

We adopt an extra cut only if it removes background that ULS sideband subtraction cannot handle *and* its signal efficiency can be calibrated reliably.
@tab:cand_alternatives summarizes the candidate requirements that were investigated and excluded from the nominal analysis (several of which remain as systematic variations).

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 3fr), align: (left, left), stroke: none,
    table.hline(),
    table.header([Studied requirement], [Finding and decision]),
    table.hline(),
    [Single-track $p_T <= 0.20 thin "GeV"\/c$ (coherent)], [Removes 65 of 72 sideband pairs and 0 of 54 signal-window pairs, sculpting the mass threshold and starving the background fit. Rejected (@sec:coh_trackpt).],
    [Electron rejection (incoherent)], [Removes 18 of 375 covered window pairs versus 19.9 predicted for pure TOF kaons crossing the electron band. Rejected; overlap instead fixes the upper limit $p_T < 0.90 thin "GeV"\/c$ (@sec:incoh_electron).],
    [Either-side BBC veto (intermediate, incoherent)], [Discards ~21% (intermediate) and ~35% (incoherent) of signal due to one-sided target breakup. Replaced by both-sides veto; kept as a systematic cross-check (@sec:syst_bbc).],
    [Wider rapidity acceptance (coherent)], [Zero mass-window candidates exist at $abs(y) > 0.5$ (@sec:coh_pair).],
    [$chi^2_(K K) <= 8$ or $<= 15$ (intermediate, incoherent)], [Inferior purity/efficiency trade-off (@tab:incoh_kaon_choice); retained as systematic cut variations (@sec:syst_pid).],
    table.hline(),
  )),
  caption: [Candidate selection cuts investigated and excluded from the nominal analysis.],
) <tab:cand_alternatives>
