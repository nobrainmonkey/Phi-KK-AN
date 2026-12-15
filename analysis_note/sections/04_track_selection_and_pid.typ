= Track Selection and Particle Identification <sec:tracks>

After the event selection of @sec:event_selection, every surviving event contains a single reconstructed primary vertex with exactly two primary tracks in an otherwise quiet TPC.
Because this low-multiplicity topology is already clean, we keep track-quality cuts minimal: we apply only a single requirement on the number of TPC fit points, avoiding extra cuts on distance of closest approach (DCA), single-track pseudorapidity, or number of $dif E slash dif x$ hits.
The tracks are already constrained to the primary vertex by the vertex finder, geometric acceptance is defined cleanly at the pair level ($abs(y) < 0.5$), and every unnecessary single-track cut would discard soft kaons near threshold and introduce extra reliance on the MC simulation.
Single-track quality and kinematic distributions for the final selected candidates are documented in @sec:app_tracks.

== Particle-Identification Variables and Tuple Preselection

Because soft decay kaons rarely reach the TOF barrel, particle identification relies entirely on specific ionization energy loss ($dif E slash dif x$) in the TPC gas.
For track $i in {1, 2}$ and mass hypothesis $X in {e, pi, K, p}$, STAR defines the normalized $dif E slash dif x$ pull as
$ n sigma_X^((i)) = 1 / sigma_(dif E slash dif x) ln (dif E slash dif x)_"meas"^((i)) / (dif E slash dif x)_X^((i)), $ <eq:nsigma>
where $(dif E slash dif x)_X^((i))$ is the Bichsel theoretical expectation for species $X$ at the track's momentum and $sigma_(dif E slash dif x)$ is the track's expected fractional $dif E slash dif x$ resolution (typically 7--8%).
To test how well a two-track pair matches the hypothesis that *both* daughters belong to species $X$, we form the joint pair variable
$ chi^2_(X X) = (n sigma_X^((1)))^2 + (n sigma_X^((2)))^2, $ <eq:chi2_pair>
evaluated for the kaon ($chi^2_(K K)$), pion ($chi^2_(pi pi)$), electron ($chi^2_(e e)$), and proton ($chi^2_(p p)$) hypotheses.

All candidate studies start from a skimmed pair tuple built from the `MuDst` files with the following loose preselection:
- `zdcmb` trigger (`700001`), excluding the five BES-II bad runs (@tab:bad_run_lumi);
- a primary vertex with exactly two associated primary tracks;
- loose compatibility with the two-kaon hypothesis, $chi^2_(K K) < 100$ (@eq:chi2_pair), evaluated using the *uncorrected* `MuDst` values of $n sigma_K$ prior to the recalibration in @sec:nsigk_tof;
- single-track transverse momentum below $1.0 thin "GeV"\/c$ for each track, and pair transverse momentum $p_T < 1.0 thin "GeV"\/c$;
- two-kaon invariant mass $M_(K K) < 1.20 thin "GeV"\/c^2$ (assigning the charged-kaon mass $m_K$ to both tracks); and
- no TOF matching requirement.

Opposite-charge pairs form the unlike-sign (ULS) signal sample, while same-charge pairs form the like-sign (LS) control sample retained to monitor combinatorial and multi-body backgrounds.
Unless noted otherwise, the track QA plots in this section additionally apply the coherent-style event cuts from @sec:event_selection: the either-side BBC veto, $N_"prim" = 2$, and $abs(V_z + 5 thin "cm") <= 45 thin "cm"$.

== Track Quality and Vertex Reconstruction

=== Primary-Vertex Finder Requirements <sec:minuit_vertex>

In STAR production `SL23e`, primary vertices are reconstructed with the Minuit vertex finder (`StMinuitVertexFinder`), which minimizes the distances of closest approach of TPC *global tracks* (helices fitted using TPC pad-row hits alone, before any vertex constraint).
Only global tracks passing `StMinuitVertexFinder::accept()` can seed or join a primary vertex:
```cpp
bool StMinuitVertexFinder::accept(StTrack* track) const
{
  return (track &&
          track->flag() >= 0 &&
          track->fitTraits().numberOfFitPoints() >= mMinNumberOfFitPointsOnTrack &&
          !track->topologyMap().trackFtpc() &&
          finite(track->length()) &&
          track->geometry()->helix().valid());
}
```
The thresholds configured in the `Calibrations/tracker/PrimaryVertexCuts` database table for Run-19 Au+Au are listed in @tab:minuit_cuts.

#figure(
  table(
    columns: 3,
    align: (left, center, left),
    stroke: none,
    table.hline(),
    table.header([Parameter], [Value], [Meaning in vertex reconstruction]),
    table.hline(stroke: 0.5pt),
    [`MinNumberOfFitPointsOnTrack`], [20], [Global track must have $N_"fit"^"glob" >= 20$ TPC fit points],
    [`RImpactMax`], [6 cm], [Transverse DCA of global helix to beamline $< 6 thin "cm"$],
    [`DcaZMax`], [6 cm], [Longitudinal $z$ at closest approach within $6 thin "cm"$ of vertex seed],
    [`MinTrack`], [2], [At least two accepted global tracks required to form a vertex],
    [`ZMin`, `ZMax`], [$-200$, $205$ cm], [Longitudinal search range along $z$],
    [`MinTrackPt`], [0], [No minimum $p_T$ cut applied],
    [`MinFracOfPossFitPointsOnTrack`], [0], [No $N_"fit" \/ N_"poss"$ ratio cut applied],
    table.hline(),
  ),
  caption: [Configuration of `StMinuitVertexFinder` for the Run-19 Au+Au `SL23e` production.],
) <tab:minuit_cuts>

To avoid confusion between STAR data structures, we distinguish four hit-count definitions:
- $N_"fit"^"glob"$: number of TPC pad-row points used in the *global* helix fit (without the vertex);
- $N_"fit"$: number of fit points on the *primary* track after refitting the helix with the reconstructed primary vertex included as an extra point (`StUPCTrack::getNhitsFit()` in the MC reader);
- $N_"hits" equiv N_"fit" - 1$: number of *TPC pad-row* fit points on the primary track, excluding the vertex point itself; and
- $N_"poss"$: maximum number of TPC pad-row points geometrically crossed by the track trajectory.

Because every selected vertex has exactly two tracks (`MinTrack = 2`), *both* tracks already had to satisfy $N_"fit"^"glob" >= 20$ to reconstruct the vertex in the first place.
Adding the primary vertex during the primary-track refit shifts the threshold to a sharp step at $N_"fit" = 21$ (@fig:nhitsfit_lin, @fig:nhitsfit_log); the ~1% tail below $N_"fit" = 21$ consists of tracks from which outlier pad-row hits were dropped during the vertex-constrained refit.
We therefore require on both primary tracks
$ N_"hits" >= 20 quad ("equivalently," thick N_"fit" >= 21), $ <eq:nhits_cut>
matching the vertex finder's own 20-point threshold on the final refitted primary tracks in both data and MC embedding (@tab:coh_cutflow).

Importantly, `StMinuitVertexFinder` imposes *no explicit minimum track $p_T$ cut* (`MinTrackPt = 0`).
The low-$p_T$ acceptance floor arises solely from track curvature and energy loss preventing the softest kaons from traversing 20 TPC pad rows, a geometric effect modeled directly in the detector simulation.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/track/qa/track/track_nhitsfit.pdf", width: 100%), caption: [Primary-track fit points $N_"fit"$ (including the vertex point) for ULS and LS preselected pairs.]) <fig:nhitsfit_lin>],
  [#figure(image("../../plots/track/qa/track/track_nhitsfit_log.pdf", width: 100%), caption: [Same as @fig:nhitsfit_lin on a logarithmic vertical scale, showing the small refit tail below $N_"fit" = 21$.]) <fig:nhitsfit_log>],
)

=== Role of the iTPC Upgrade <sec:itpc>

Two changes in Run 19 make exclusive $phi.alt -> K^+ K^-$ reconstruction possible with `StMinuitVertexFinder`:
- *More inner pad rows:* The iTPC upgrade replaced 13 inner pad rows with 40 continuous rows, raising the maximum possible TPC points per track from 45 to 72. In our sample, $N_"fit"$ extends up to 72 (@fig:nhitsfit_lin), $N_"poss"$ exhibits clear peaks corresponding to tracks exiting through the endcaps after traversing the inner sector and tracks traversing the full radial TPC (@fig:nhitsposs), and virtually every track registers iTPC hits (@fig:itpc_rows). Forward tracks at large $abs(eta)$ or low-$p_T$ curling tracks that exit before reaching the outer TPC sectors easily accumulate 20 inner-sector hits (producing the step at 20 in @fig:itpc_rows), whereas with only 13 inner rows in pre-2019 runs they were lost. Consequently, $N_"hits" >= 20$ is a gentle quality cut despite being higher than the 15-hit cut used in older STAR UPC analyses.
- *Two-track vertexing enabled:* While `MinNumberOfFitPointsOnTrack = 20` was already standard in earlier heavy-ion productions (2012, 2014, and 2018), `MinTrack` had previously been set to 5, which prevented `StMinuitVertexFinder` from reconstructing exclusive two-prong UPC vertices. Lowering `MinTrack` to 2 in `SL23e` allows direct primary-vertex reconstruction for two-kaon final states.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/track/qa/track/track_nhitsposs.pdf", width: 100%), caption: [Number of possible TPC points $N_"poss"$ for primary tracks in ULS and LS pairs.]) <fig:nhitsposs>],
  [#figure(image("../../plots/track/qa/track/track_itpc_rows.pdf", width: 100%), caption: [Number of hit iTPC pad rows per primary track.]) <fig:itpc_rows>],
)

== Particle Identification and $dif E slash dif x$ Calibration

@fig:dedx_p shows the measured TPC $dif E slash dif x$ versus track momentum $p$ for all preselected tracks, overlaid with the Bichsel reference curves (extracted from tracks with $abs(n sigma_X) < 0.3$).
Below $p approx 0.7 thin "GeV"\/c$, the $1\/beta^2$ rise of ionization loss separates kaons cleanly from pions; above $p approx 1.0 thin "GeV"\/c$, the two bands merge.

Even with good low-momentum separation, the preselected tuple is overwhelmingly dominated by pions from $rho^0 -> pi^+ pi^-$ and continuum $pi^+ pi^-$ photoproduction.
Because the tuple preselection $chi^2_(K K) < 100$ only restricts single tracks to $abs(n sigma_K) < 10$ (@fig:nsigk_p), most low-momentum pions pass into the tuple: $n sigma_pi$ peaks sharply at zero (@fig:nsig_1d_pi), whereas $n sigma_K$ is swamped by a large pion peak at negative values (@fig:nsig_1d_k).
Inspecting the genuine kaon band in @fig:nsigk_p reveals an important calibration feature: at low momentum, the kaon band is systematically shifted above $n sigma_K = 0$ by more than $+1 sigma$.
Before applying tight $chi^2_(K K)$ cuts (@sec:candidates), we measure and remove this momentum-dependent offset.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/track/qa/track2d/track_p_dedx_expected_all.pdf", width: 100%), caption: [Measured TPC $dif E slash dif x$ versus track momentum $p$ for preselected tracks, with Bichsel reference curves for $e$, $pi$, $K$, and $p$.]) <fig:dedx_p>],
  [#figure(image("../../plots/track/qa/track2d/track_p_nsigma_kaon_all.pdf", width: 100%), caption: [Uncorrected $n sigma_K$ versus track momentum $p$ for the same preselected tracks.]) <fig:nsigk_p>],
  [#figure(image("../../plots/track/qa/track/track_nsigma_kaon.pdf", width: 100%), caption: [One-dimensional distribution of uncorrected $n sigma_K$ in ULS and LS preselected pairs.]) <fig:nsig_1d_k>],
  [#figure(image("../../plots/track/qa/track/track_nsigma_pion.pdf", width: 100%), caption: [One-dimensional distribution of $n sigma_pi$ for the same tracks, dominated by pions centered at zero.]) <fig:nsig_1d_pi>],
)

=== Recentering $n sigma_K$ Using TOF-Identified Kaons <sec:nsigk_tof>

To measure the $n sigma_K$ offset without biasing $dif E slash dif x$, we need a large, pure kaon sample identified independently by Time of Flight.
The UPC $phi.alt$ sample itself has too few tracks and almost no TOF coverage below $0.2 thin "GeV"\/c$.
We therefore extract TOF-identified kaons from *peripheral hadronic Au+Au collisions* (70--80% centrality) recorded by the same `zdcmb` trigger in the same Run-19 dataset.
Choosing the most peripheral centrality bin keeps the TPC track occupancy as close as possible to the empty-detector UPC environment while providing high kaon statistics above $p approx 0.2 thin "GeV"\/c$.

Tracks in this peripheral calibration sample must satisfy:
- 70--80% centrality via `StRefMultCorr` (`getCentralityBin9() == 0`), bad runs excluded, primary vertex within $abs(V_z) < 50 thin "cm"$ and $V_r < 2 thin "cm"$;
- primary tracks from the highest-ranked vertex with $N_"hits" >= 20$ and $N_"hits" \/ N_"poss" > 0.52$;
- a valid TOF hit with $beta < 1$ and TOF squared mass $0.22 < m^2 < 0.27 thin "GeV"^2\/c^4$, where $m^2 = p^2 (1\/beta^2 - 1)$ (skimmed from a kaon tuple spanning $0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$); and
- loose pre-filtering $abs(n sigma_K) < 5$ to exclude gross mismatches during the Gaussian fit.

The TOF $m^2$ distribution cleanly resolves pions, kaons ($m_K^2 = 0.244 thin "GeV"^2\/c^4$), and protons (@fig:tof_m2_all), and the window $0.22 < m^2 < 0.27 thin "GeV"^2\/c^4$ isolates a pure kaon band across momentum (@fig:tof_m2_kaon, @fig:tof_nsigk_p).
We slice the selected kaons into $0.10 thin "GeV"\/c$-wide momentum bins from $0.10$ to $2.50 thin "GeV"\/c$ and fit the $n sigma_K$ distribution in each bin with a Gaussian over $[-5, 5]$ (@fig:tof_nsigk_fits shows the first 15 bins covering $0.10 <= p < 1.60 thin "GeV"\/c$, which encompass all $phi.alt$ daughter momenta; above $1.6 thin "GeV"\/c$, pion spillover in TOF $m^2$ pulls the mean upward).

As shown in @fig:tof_nsigk_mean, the fitted mean $chevron.l n sigma_K chevron.r (p)$ is positive everywhere and rises to $+1.56 plus.minus 0.06$ in the lowest bin ($0.10$--$0.20 thin "GeV"\/c$).
We recenter every track's kaon pull according to
$ n sigma_K^"corr" = n sigma_K - chevron.l n sigma_K chevron.r (p), $ <eq:nsigk_corr>
linearly interpolating $chevron.l n sigma_K chevron.r (p)$ between bin centers and clamping it constant below the first bin center ($p <= 0.15 thin "GeV"\/c$) and above the last.
*Convention:* From @sec:candidates onward, $n sigma_K^"corr"$ is used for all kaon PID cuts, and $chi^2_(K K) = (n sigma_(K,1)^"corr")^2 + (n sigma_(K,2)^"corr")^2$ always denotes the recentered pair value unless explicitly marked "uncorrected."

The main limitation of this TOF calibration lies below $p = 0.20 thin "GeV"\/c$: because kaons below $approx 0.17 thin "GeV"\/c$ fail to reach the TOF (@fig:tof_nsigk_p), the $0.10$--$0.20 thin "GeV"\/c$ bin contains only 283 kaons clustered near $0.18$--$0.20 thin "GeV"\/c$ (compared with $>10^5$ kaons per bin above $0.20 thin "GeV"\/c$).
For coherent $phi.alt$ daughters—most of which lie below $0.20 thin "GeV"\/c$ (@fig:coh_track_p)—clamping the correction below $0.15 thin "GeV"\/c$ is an extrapolation.
We accommodate this by choosing a wide selection cut $chi^2_(K K) <= 15$ (radius $3.9 sigma$) in the coherent region, so a residual shift of a few tenths of a $sigma$ moves essentially zero genuine kaon pairs across the boundary, as verified directly on coherent $phi.alt$ data in @sec:pid_coh.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/track/PID/track_m2_all.pdf", width: 100%), caption: [TOF squared mass $m^2$ for all TOF-matched primary tracks in 70--80% peripheral Au+Au events.]) <fig:tof_m2_all>],
  [#figure(image("../../plots/track/PID/track_m2.pdf", width: 100%), caption: [TOF $m^2$ distribution of tracks in the peripheral kaon calibration tuple ($0.22 < m^2 < 0.28 thin "GeV"^2\/c^4$).]) <fig:tof_m2_kaon>],
  [#figure(image("../../plots/track/PID/track_p_nsigma_kaon.pdf", width: 100%), caption: [Uncorrected $n sigma_K$ versus momentum $p$ for TOF-selected kaons before applying $abs(n sigma_K) < 5$.]) <fig:tof_nsigk_p>],
  [#figure(image("../../plots/track/PID/nsigmakaon_mean_vs_p.pdf", width: 100%), caption: [Fitted Gaussian mean $chevron.l n sigma_K chevron.r (p)$ of TOF-identified kaons versus momentum.]) <fig:tof_nsigk_mean>],
)

#figure(
  kind: image,
  table(
    columns: (1fr, 1fr, 1fr),
    stroke: none,
    inset: 2pt,
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_00.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_01.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_02.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_03.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_04.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_05.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_06.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_07.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_08.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_09.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_10.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_11.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_12.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_13.pdf", width: 100%),
    image("../../plots/track/PID/fits/nsigmakaon_fit_pbin_14.pdf", width: 100%),
  ),
  caption: [Uncorrected $n sigma_K$ distributions of TOF-identified kaons in $0.10 thin "GeV"\/c$ momentum bins from $0.10$ to $1.60 thin "GeV"\/c$, overlaid with the Gaussian fits (red) used to build @fig:tof_nsigk_mean.],
) <fig:tof_nsigk_fits>

=== In-Situ Cross-Check with UPC $phi.alt -> K^+ K^-$ Decays <sec:nsigk_phi>

To verify that the $dif E slash dif x$ shift measured in 70--80% peripheral collisions applies accurately to exclusive two-track UPC events, we cross-check $chevron.l n sigma_K chevron.r (p)$ directly using tag-and-probe $phi.alt -> K^+ K^-$ candidates in the UPC tuple:
- *Event and pair selection:* either-side BBC veto, $N_"prim" = 2$, $abs(V_z + 5 thin "cm") <= 45 thin "cm"$, $V_r <= 5 thin "cm"$, $abs(y) < 0.5$, $p_T < 1.0 thin "GeV"\/c$, and loose uncorrected $abs(n sigma_K) <= 5$ on both tracks.
- *Tag-and-probe condition:* one track (the *tag*) must reject the pion hypothesis via $abs(n sigma_pi) >= 3$, allowing the opposite track (the *probe*) to enter the $n sigma_K$ measurement without any pion-rejection bias on its own $dif E slash dif x$.
- *Background subtraction:* non-$phi.alt$ background under the signal window ($1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$) is modeled using probe tracks from the upper mass sideband ($1.06 < M_(K K) < 1.10 thin "GeV"\/c^2$), normalized to the expected window background from a Voigtian-plus-linear fit to the tag-and-probe mass spectrum (@fig:phi_probe_mass). In each probe momentum bin, we fit the window $n sigma_K$ distribution via binned Poisson maximum likelihood as a Gaussian signal plus the fixed scaled sideband template.

As shown in @fig:phi_nsigk_mean, the in-situ $phi.alt$ kaon means track the TOF calibration curve closely across momentum.
Four of the five momentum bins agree within statistical errors; in the $0.20$--$0.30 thin "GeV"\/c$ bin, the UPC $phi.alt$ probes lie $0.28$ units higher ($1.57 plus.minus 0.09$ versus $1.29$, a $3 sigma$ statistical difference).
A $0.3$-unit offset in a single bin is small compared with our pair acceptance circles of radius $sqrt(15) = 3.9$ (coherent) and $sqrt(10) = 3.2$ (intermediate and incoherent), and any residual effect on selection efficiency is absorbed by our data-driven PID efficiency calibrations (@sec:pid_eff).
Because the peripheral TOF sample provides orders-of-magnitude higher precision and extends smoothly to $1.0 thin "GeV"\/c$, we adopt the TOF calibration (@eq:nsigk_corr) as nominal.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/track/PID/phi/mass.pdf", width: 100%), caption: [Invariant mass $M_(K K)$ of UPC tag-and-probe pairs with Voigtian-plus-linear fit; dashed lines mark the signal window ($1.00$--$1.04 thin "GeV"\/c^2$) and sideband ($1.06$--$1.10 thin "GeV"\/c^2$).]) <fig:phi_probe_mass>],
  [#figure(image("../../plots/track/PID/phi/mean_vs_p.pdf", width: 100%), caption: [Fitted mean $n sigma_K$ of in-situ UPC $phi.alt -> K^+ K^-$ decay kaons compared with the 70--80% peripheral TOF kaon calibration.]) <fig:phi_nsigk_mean>],
)
