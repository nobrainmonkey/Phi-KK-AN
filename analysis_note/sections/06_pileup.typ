= Out-of-Time Pileup Correction <sec:pileup>

Because no TOF hit can be required on soft $phi.alt -> K^+ K^-$ daughters, a portion of our selected two-track vertices originates from UPC photoproduction in neighboring RHIC bunch crossings rather than the crossing that fired the `zdcmb` trigger.
This section explains the physical mechanism of out-of-time TPC pileup (@sec:pileup_problem), demonstrates its presence in data (@sec:pileup_evidence), calibrates two independent fast timing detectors—TOF and ZDC—on high-statistics $rho^0 -> pi^+ pi^-$ events (@sec:pileup_clocks), extracts the in-time probability as a function of vertex position (@sec:pileup_method) and TPC drift-half topology (@sec:pileup_topology), defines the per-pair weight applied to $phi.alt$ candidates (@sec:pileup_weight), and validates the closure and systematic uncertainty of the procedure (@sec:pileup_closure).

== Origin of Out-of-Time Pileup in the TPC <sec:pileup_problem>

In the STAR TPC, ionization electrons drift up to $210 thin "cm"$ from the central membrane ($z = 0$) to the East and West readout endcaps at a velocity of $v_"drift" approx 5.45 thin "cm"\/upright(mu)"s"$.
Each TPC readout frame therefore integrates roughly $40 thin upright(mu)"s"$ of beam activity—spanning about 375 RHIC bunch crossings spaced by $107 thin "ns"$.

- *How an out-of-time pair reconstructs:* The TPC reconstructs the longitudinal coordinate $z$ of every space point from its electron arrival time relative to the hardware trigger. If an exclusive two-track event occurs at time offset $Delta t$ before or after the triggered bunch crossing, all its hits in a given TPC half shift uniformly along $z$ by $Delta z = plus.minus v_"drift" Delta t$ ($approx 0.58 thin "cm"$ per bunch crossing), with *opposite signs* in the East ($z < 0$) and West ($z > 0$) drift volumes. When both daughters stay inside the same half of the TPC, the entire vertex translates rigidly along $z$ while preserving exact transverse momenta, opening angle, and invariant mass $M_(K K)$. Such a pair is a genuine photoproduced $phi.alt -> K^+ K^-$ meson reconstructed at a displaced $V_z$, and it passes every offline cut whenever its shifted vertex lands inside $-50 <= V_z <= 40 thin "cm"$.
- *Why fast-detector vetoes cannot be applied directly to $phi.alt$:* Standard STAR UPC analyses eliminate out-of-time tracks by requiring TOF hits, since the TOF reads out a single bunch crossing. For $phi.alt -> K^+ K^-$, however, 0 of the 60 pre-PID coherent mass-window pairs have a TOF-matched track (kaons below $0.3 thin "GeV"\/c$ curl up inside $r = 2.1 thin "m"$), and only 102 of the 412 incoherent mass-window pairs have at least one TOF match (23 have two). Requiring a TOF match would destroy 100% of the coherent signal and 75% of the incoherent signal, leaving statistical subtraction as the only viable path.
- *Why out-of-time UPC pileup reaches 12--18% even at $3 thin "kHz"$ ZDC rates:* At $chevron.l R_"ZDC" chevron.r = 3.1 thin "kHz"$, the mean spacing between `zdcmb` triggers is $approx 320 thin upright(mu)"s"$, so fewer than $0.13$ `zdcmb`-class events overlap a $40 thin upright(mu)"s"$ TPC frame. However, an *in-time* pair must be accompanied by mutual $X n X n$ Coulomb dissociation to fire the trigger—a condition satisfied by only a small percentage of total photoproduction. An *out-of-time* pair riding into an already-triggered TPC frame needs *no* neutron emission at all (`0n0n`, `Xn0n`, or `Xnpn`). Enhancing the inclusive photoproduction rate by the inverse $X n X n$ breakup probability across $approx 375$ bunch crossings produces an out-of-time admixture of 12--18% inside the fiducial vertex window.

=== $rho^0 -> pi^+ pi^-$ Calibration Samples

To measure this admixture precisely, we use exclusive $rho^0 -> pi^+ pi^-$ events recorded by the same `zdcmb` trigger.
The $rho^0$ shares the exact same photoproduction mechanism, provides 700 (incoherent) to 4,000 (coherent) times more pairs than the $phi.alt$, and decays into faster pions ($p^* approx 360 thin "MeV"\/c$) that readily reach the TOF barrel.

Each $phi.alt$ analysis pipeline builds its own $rho^0$ calibration map using the BBC veto of that region (either-side veto for coherent; both-sides veto shared by intermediate and incoherent), together with $N_"prim" = 2$, $V_r <= 5 thin "cm"$, $N_"hits" >= 20$ on both tracks, $abs(n sigma_pi) < 3$, $0.60 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, $abs(y_(pi pi)) < 1.0$, $p_T^(pi pi) < 0.90 thin "GeV"\/c$, and $abs(V_z) <= 100 thin "cm"$ (evaluating the final weight map inside $abs(V_z + 5 thin "cm") <= 45 thin "cm"$).
For the initial diagnostic plots in @sec:pileup_evidence, we use a common geometric reference sample with the either-side BBC veto, $p_T^(pi pi) < 1.0 thin "GeV"\/c$, $abs(V_z) <= 100 thin "cm"$, and *both* pions restricted to central TOF acceptance ($abs(eta) < 0.5$, track $p_T > 0.20 thin "GeV"\/c$) so that TOF matching efficiency is independent of $V_z$.

== Experimental Evidence for Out-of-Time Pairs <sec:pileup_evidence>

Three direct signatures demonstrate out-of-time photoproduction in our data:
- *Anomalously broad $phi.alt$ $V_z$ distributions:* @fig:pileup_phi_width compares the unweighted $V_z$ profile of coherent and incoherent $phi.alt$ mass-window candidates across $abs(V_z) <= 100 thin "cm"$ against in-time (TOF-matched) $rho^0$ events. Gaussian fits give widths of $33 plus.minus 3 thin "cm"$ (coherent $phi.alt$) and $24 plus.minus 1 thin "cm"$ (incoherent $phi.alt$), compared with $22 thin "cm"$ for in-time $rho^0$. Because soft-kaon TPC acceptance drops sharply toward large $abs(V_z)$ (@fig:mc_eff_vz_coh), genuine in-time $phi.alt$ vertices must be *narrower* than $rho^0$ vertices; the broader observed width comes from drift-shifted out-of-time pairs.
- *Longitudinal plateau in TOF-unmatched $rho^0$ pairs:* Splitting the central-acceptance $rho^0$ sample into pairs with at least one TOF hit (guaranteed in time) versus pairs with zero TOF hits reveals a flat out-of-time plateau extending across the full $plus.minus 100 thin "cm"$ TPC length in the unmatched sample (@fig:pileup_tof_vz). Normalized to unity in the central core ($abs(V_z + 5 thin "cm") < 20 thin "cm"$), the unmatched-to-matched ratio climbs to $approx 5$ at the edges of our $plus.minus 45 thin "cm"$ vertex window and reaches $approx 50$ at $abs(V_z) = 100 thin "cm"$ (@fig:pileup_tof_ratio).
- *Persistence across collision rates:* Comparing the unmatched-to-matched ratio against $R_"ZDC"$ (@fig:pileup_rate, @fig:pileup_rate_tail) shows a constant core ratio (reflecting geometric/detector TOF inefficiency of in-time pions), while in the outer tails ($abs(V_z + 5 thin "cm") > 50 thin "cm"$) the unmatched population exceeds the matched tail by a factor of 9 to 26 at every luminosity point. (Because the matched tail fraction itself narrows slightly at high $R_"ZDC"$ from rate-dependent effects, ZDC timing in @sec:pileup_clocks provides the definitive proof that the plateau originates from out-of-time crossings.)

#figure(image("../../plots/pileup/pileup_phi_vz_width.pdf", width: 65%), caption: [Unweighted $V_z$ distributions ($abs(V_z) <= 100 thin "cm"$) of coherent (61 pairs) and incoherent (440 pairs) $phi.alt$ mass-window candidates compared with in-time TOF-matched $rho^0$ pairs, each normalized to unit area.]) <fig:pileup_phi_width>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_rho_vz_tof.pdf", width: 100%), caption: [$V_z$ distributions of $rho^0$ pairs with $>= 1$ TOF match versus 0 TOF matches (both tracks inside central TOF acceptance), normalized at $abs(V_z + 5 thin "cm") < 20 thin "cm"$.]) <fig:pileup_tof_vz>],
  [#figure(image("../../plots/pileup/pileup_rho_vz_ratio.pdf", width: 100%), caption: [Ratio of TOF-unmatched to TOF-matched $rho^0$ distributions from @fig:pileup_tof_vz versus $V_z$.]) <fig:pileup_tof_ratio>],
  [#figure(image("../../plots/pileup/pileup_rate_ratio.pdf", width: 100%), caption: [Ratio of unmatched to TOF-matched $rho^0$ pairs versus ZDC coincidence rate $R_"ZDC"$ in the vertex core ($abs(V_z + 5 thin "cm") < 20 thin "cm"$) and outer tails ($> 50 thin "cm"$).]) <fig:pileup_rate>],
  [#figure(image("../../plots/pileup/pileup_rate_tail_fraction.pdf", width: 100%), caption: [Ratio of tail pairs ($> 50 thin "cm"$) to core pairs ($< 20 thin "cm"$) versus $R_"ZDC"$ for TOF-matched and unmatched $rho^0$ candidates.]) <fig:pileup_rate_tail>],
)

== Two Fast Clocks: TOF and ZDC Timing Vertex <sec:pileup_clocks>

To measure the true in-time fraction among *all* TPC pairs (including those without TOF hits), we need a second fast timing reference independent of both the TPC and the TOF: the *ZDC timing vertex*.

- *ZDC vertex measurement:* The East--West arrival-time difference of the forward neutrons that fire the `zdcmb` trigger measures the longitudinal position $z_"ZDC"$ of the *triggered* collision on a bunch-crossing timescale. We consider $z_"ZDC"$ valid whenever it differs from the tuple sentinel value (`-999`) and lies within $plus.minus 1500$ raw timing units (@fig:pileup_zdc_raw). Valid ZDC vertices are recorded for 30% of coherent-selection $rho^0$ pairs and 25% of incoherent-selection $rho^0$ pairs, at nearly identical rates for TOF-matched and TOF-unmatched pairs (29% vs. 32% in coherent; 24% vs. 27% in incoherent). Measuring the in-time fraction on the valid-$z_"ZDC"$ subset and applying it to all pairs is a mild assumption verified by our closure tests (@sec:pileup_closure).
- *Diagonal correlation versus out-of-time horizontal band:* Plotting raw $z_"ZDC"$ against TPC $V_z$ for TOF-matched $rho^0$ pairs yields a tight diagonal band (@fig:pileup_zdc_tof), confirming that the TPC pair and the ZDC neutrons come from the same collision. For TOF-unmatched $rho^0$ pairs (@fig:pileup_zdc_notof), a second prominent *horizontal* band appears: $z_"ZDC"$ remains centered in the luminous region of the triggered event while the out-of-time TPC vertex reconstructs uniformly across $V_z$.
- *Linear ZDC calibration and matching residual:* Fitting the mean raw $z_"ZDC"$ versus TPC $V_z$ on in-time (TOF-matched) coherent-selection $rho^0$ pairs (@fig:pileup_zdc_calib) gives
  $ z_"ZDC" = -66.6 + 8.49 thin V_z quad (V_z "in cm"), $
  defining the calibrated ZDC vertex $V_(z,"ZDC") = (z_"ZDC" + 66.6) \/ 8.49$ and the vertex residual $Delta V_z = V_(z,"ZDC") - V_z$. On TOF-matched pairs, $Delta V_z$ has a Gaussian core of width $sigma = 11.4 thin "cm"$ plus non-Gaussian timing tails (@fig:pileup_residual). We say a pair *follows the ZDC vertex* if $abs(Delta V_z) <= 2 sigma = 22.7 thin "cm"$. (Repeating the calibration with the both-sides BBC veto for the intermediate and incoherent analyses yields $z_"ZDC" = -66.4 + 8.38 thin V_z$, $sigma = 11.7 thin "cm"$, and a $plus.minus 2 sigma$ matching window of $plus.minus 23.4 thin "cm"$.)

#figure(image("../../plots/pileup/pileup_zdc_vertex_raw_coherent.pdf", width: 60%), caption: [Raw ZDC timing vertex distribution $z_"ZDC"$ for TOF-matched and TOF-unmatched $rho^0$ pairs in the coherent-veto control sample.]) <fig:pileup_zdc_raw>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_zdc_vs_vz_tof_coherent.pdf", width: 100%), caption: [Raw ZDC vertex $z_"ZDC"$ versus TPC $V_z$ for in-time (TOF-matched) $rho^0$ pairs.]) <fig:pileup_zdc_tof>],
  [#figure(image("../../plots/pileup/pileup_zdc_vs_vz_notof_coherent.pdf", width: 100%), caption: [Same as @fig:pileup_zdc_tof for TOF-unmatched $rho^0$ pairs, showing both the in-time diagonal and the horizontal out-of-time pileup band.]) <fig:pileup_zdc_notof>],
  [#figure(image("../../plots/pileup/pileup_zdc_calibration_coherent.pdf", width: 100%), caption: [Profile of mean raw $z_"ZDC"$ versus TPC $V_z$ for TOF-matched $rho^0$ pairs with linear calibration fit.]) <fig:pileup_zdc_calib>],
  [#figure(image("../../plots/pileup/pileup_zdc_residual_coherent.pdf", width: 100%), caption: [Residual $V_(z,"ZDC") - V_z$ for TOF-matched $rho^0$ pairs, showing the fitted Gaussian core and $plus.minus 2 sigma$ matching window.]) <fig:pileup_residual>],
)

== Extracting the In-Time Fraction <sec:pileup_method>

Because the $plus.minus 2 sigma$ ZDC residual window is $approx 46 thin "cm"$ wide and ZDC timing has non-Gaussian tails, we cannot simply equate "inside $plus.minus 2 sigma$" with "in time."
Instead, in every $5 thin "cm"$ bin of distance from the luminous center, $abs(V_z + 5 thin "cm")$, we measure three ZDC-window pass rates:
- *True in-time pass rate ($f_"TOF"$):* Because of non-Gaussian ZDC timing tails, only $approx 70%$ of genuine in-time pairs fall inside $abs(Delta V_z) <= 2 sigma$. We measure $f_"TOF"$ directly in each $V_z$ bin using all TOF-matched $rho^0$ pairs.
- *Accidental coincidence pass rate ($f_"chance"$):* An unrelated out-of-time pair reconstructed near the middle of the TPC often happens to lie within $plus.minus 23 thin "cm"$ of the triggered event's ZDC vertex purely by chance ($approx 48%$ near $V_z = -5 thin "cm"$, dropping to $approx 20%$ near the window edges). We measure $f_"chance"$ via event mixing: each pair is paired with 20 randomly drawn ZDC vertices from *other* TOF-matched events, creating an exact uncorrelated out-of-time reference (@fig:pileup_residual_classes).
- *Observed sample pass rate ($f_"pairs"$):* Measured on all $rho^0$ pairs of the given topology class with a valid ZDC vertex (regardless of TOF matching).

Since the observed pass rate is the linear mixture $f_"pairs" = f_"in time" thin f_"TOF" + (1 - f_"in time") thin f_"chance"$, solving for the true in-time fraction gives
$ f_"in time" = (f_"pairs" - f_"chance") / (f_"TOF" - f_"chance"). $ <eq:intime>
For example, for same-half pairs in $40 < abs(V_z + 5 thin "cm") <= 45 thin "cm"$ (@tab:pileup_bins), $f_"pairs" = 0.427$, $f_"chance" = 0.202$, and $f_"TOF" = 0.708$, giving $f_"in time" = (0.427 - 0.202)\/(0.708 - 0.202) = 0.444$—whereas a naive ratio $f_"pairs" \/ f_"TOF" = 0.60$ would severely overestimate the in-time fraction by counting accidental overlaps.
@fig:pileup_pass_same, @fig:pileup_pass_other, and @fig:pileup_fraction show the pass rates and extracted in-time fractions across $abs(V_z + 5 thin "cm")$, and @tab:pileup_bins tabulates the numerical values for both BBC veto selections.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_zdc_residual_classes_coherent.pdf", width: 100%), caption: [ZDC residual distributions in $30 < abs(V_z + 5 thin "cm") < 45 thin "cm"$ for in-time (TOF-matched) pairs, all same-half pairs, and event-mixed uncorrelated pairs, with the $plus.minus 2 sigma$ window.]) <fig:pileup_residual_classes>],
  [#figure(image("../../plots/pileup/pileup_pass_rates_samehalf_coherent.pdf", width: 100%), caption: [ZDC-window pass rates $f_"TOF"$, $f_"pairs"$, and $f_"chance"$ versus $abs(V_z + 5 thin "cm")$ for same-half $rho^0$ pairs.]) <fig:pileup_pass_same>],
  [#figure(image("../../plots/pileup/pileup_pass_rates_other_coherent.pdf", width: 100%), caption: [Same as @fig:pileup_pass_same for opposite-half or membrane-crossing $rho^0$ pairs.]) <fig:pileup_pass_other>],
  [#figure(image("../../plots/pileup/pileup_in_time_fraction_coherent.pdf", width: 100%), caption: [Extracted in-time fraction $f_"in time"$ versus $abs(V_z + 5 thin "cm")$ (coherent BBC veto) for same-half pairs (the pileup weight map), opposite-half/membrane-crossing pairs (closure check, shaded band), and all pairs combined.]) <fig:pileup_fraction>],
)

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.1fr, 0.75fr, 0.7fr, 0.7fr, 0.7fr, 1.3fr, 0.75fr, 1.3fr), align: (left, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], table.cell(colspan: 5, align: center)[Coherent map (either-side BBC veto)], table.cell(colspan: 2, align: center)[Intermediate & incoherent map],
      [$abs(V_z + 5)$ [cm]], [Pairs], [$f_"pairs"$], [$f_"chance"$], [$f_"TOF"$], [$f_"in time"^"same half"$], [Pairs], [$f_"in time"^"same half"$],
    ),
    table.hline(),
    [0--5], [7391], [0.702], [0.485], [0.718], [$0.930 plus.minus 0.031$], [8197], [$0.934 plus.minus 0.030$],
    [5--10], [6991], [0.699], [0.471], [0.727], [$0.889 plus.minus 0.028$], [7733], [$0.903 plus.minus 0.028$],
    [10--15], [5923], [0.685], [0.447], [0.722], [$0.867 plus.minus 0.028$], [6562], [$0.875 plus.minus 0.028$],
    [15--20], [4843], [0.678], [0.415], [0.730], [$0.836 plus.minus 0.027$], [5400], [$0.849 plus.minus 0.027$],
    [20--25], [3722], [0.651], [0.373], [0.724], [$0.793 plus.minus 0.027$], [4086], [$0.803 plus.minus 0.028$],
    [25--30], [2852], [0.615], [0.335], [0.716], [$0.735 plus.minus 0.029$], [3148], [$0.738 plus.minus 0.029$],
    [30--35], [2198], [0.558], [0.288], [0.712], [$0.637 plus.minus 0.029$], [2406], [$0.649 plus.minus 0.030$],
    [35--40], [1667], [0.479], [0.241], [0.683], [$0.537 plus.minus 0.032$], [1821], [$0.549 plus.minus 0.031$],
    [40--45], [1319], [0.427], [0.202], [0.708], [$0.444 plus.minus 0.030$], [1444], [$0.467 plus.minus 0.031$],
    table.hline(),
  )),
  caption: [Measured pass rates and extracted in-time fractions $f_"in time"^"same half"$ of same-half $rho^0$ pairs in $5 thin "cm"$ bins of $abs(V_z + 5 thin "cm")$ for the coherent selection (either-side BBC veto) and for the intermediate/incoherent selection (both-sides BBC veto). These in-time fractions serve directly as the per-pair pileup weights $w$.],
) <tab:pileup_bins>

== Track Drift Topology: Which Pairs Can Survive Out of Time <sec:pileup_topology>

Because electrons in the East ($z < 0$) and West ($z > 0$) halves of the TPC drift in *opposite* directions toward the two endcaps, out-of-time timing offsets affect three track topologies very differently:
+ *Track crossing the central membrane ($z = 0$):* An out-of-time track crossing $z = 0$ has its East and West segments shifted in opposite $z$ directions (already split by $1.2 thin "cm"$ for a single bunch crossing), breaking the helix into disconnected segments that fail single-track reconstruction.
+ *One track entirely in East, one entirely in West ("opposite-half" pair):* An out-of-time collision shifts the East track and West track in opposite $z$ directions by $2 v_"drift" abs(Delta t)$, preventing the two helices from intersecting at a common primary vertex.
+ *Both tracks confined to the same TPC half ("same-half" pair):* Both helices shift by the exact same vector $Delta z$, preserving their common vertex at a displaced $V_z$.

Consequently, *only same-half pairs can survive vertex reconstruction out of time*.
@fig:pileup_fraction confirms this geometric prediction directly in data: pairs with a membrane-crossing track or tracks in opposite halves exhibit $f_"in time" approx 0.90$--$1.00$ across every $V_z$ bin, whereas same-half pairs carry the entire out-of-time dilution, dropping from $f_"in time" = 0.93$ at the luminous center to $0.44$--$0.47$ at the window boundaries (@tab:pileup_bins).

== Per-Pair Pileup Weight Assignment <sec:pileup_weight>

Because in-time and out-of-time same-half pairs are indistinguishable event by event, we assign every data candidate pair (both ULS and LS, inside and outside the signal mass window) a statistical weight equal to its probability of being in time:
$ w = cases(f_"in time"^"same half" (abs(V_z + 5 thin "cm")) & "if both tracks lie in the same TPC half,", 1 & "otherwise,") $ <eq:pileup_weight>
evaluated in the nine $5 thin "cm"$ bins of @tab:pileup_bins.
All signal yields in @sec:yields are formed from sums of these weights.
MC embedding requires no pileup weight because only a single in-time $phi.alt$ is embedded per event, and the fiducial vertex fraction $epsilon_(V_z)$ is measured using pure in-time (TOF-matched) di-pions (@sec:vz_eff).

Applying $w$ pair by pair—rather than dividing the total yield by a single sample-averaged $rho^0$ factor—is critical because $phi.alt$ decays have a much smaller opening angle than $rho^0$ decays:
- *Higher same-half fraction in $phi.alt$:* In the signal mass window, *91%* of coherent, *72%* of intermediate, and *77%* of incoherent $phi.alt$ pairs are same-half pairs, compared with only *62%* of $rho^0$ pairs. Using a topology-averaged $rho^0$ factor would under-correct the $phi.alt$ pileup by several percent.
- *Strong rapidity dependence:* Near $y approx 0$, daughters frequently enter opposite TPC halves ($w = 1$), whereas at $abs(y) > 0.3$ almost all pairs lie in a single TPC half. Evaluating @eq:pileup_weight on each $phi.alt$ candidate's own topology and $V_z$ transfers only the geometry-independent quantity—the in-time probability of a same-half vertex at a given $V_z$—while respecting the exact $phi.alt$ kinematics (@fig:pileup_weights_coh to @fig:pileup_meanw_incoh_y).

Across the signal mass window, the average pileup weight is $0.82$ in the coherent sample ($18%$ pileup), $0.88$ in the intermediate sample ($22.02$ weighted pairs out of 25 raw pairs, where the 18 same-half pairs average $0.835$ and 7 opposite-half/crossing pairs have $w = 1$; $12%$ pileup), and $0.88$ in the incoherent sample ($362.07$ weighted pairs out of 412 raw pairs; $12%$ pileup).

=== Independence from Pair Kinematics and BBC Veto

Because out-of-time pileup reflects the random rate of background UPC photoproduction overlapping a TPC frame, the same-half map $f_"in time"^"same half" (abs(V_z + 5 thin "cm"))$ is applied independently of pair $p_T$.
Testing this assumption by splitting same-half $rho^0$ pairs in the incoherent-veto control sample into $p_T^(pi pi) < 0.10 thin "GeV"\/c$ versus $0.30 < p_T^(pi pi) < 0.90 thin "GeV"\/c$ (computing $f_"TOF"$ separately for each) yields window-averaged in-time fractions of $0.832 plus.minus 0.011$ and $0.777 plus.minus 0.047$, respectively—consistent within $1.1 sigma$ (with corresponding non-same-half closure values of $0.98 plus.minus 0.01$ and $0.94 plus.minus 0.05$).
The coherent (either-side BBC veto) and intermediate/incoherent (both-sides BBC veto) weight maps also agree closely across all $V_z$ bins (@tab:pileup_bins, @fig:pileup_fraction_incoh).

Alternative pileup treatments were rejected for clear quantitative reasons:
- *Tightening the $V_z$ cut* reduces but cannot eliminate out-of-time pairs (even at $abs(V_z + 5 thin "cm") = 20 thin "cm"$, $16%$ of same-half pairs remain out of time) while discarding scarce coherent signal.
- *Requiring a TOF match* eliminates 100% of coherent and 75% of incoherent $phi.alt$ pairs.
- *Applying a single global $rho^0$ factor* biases both the integrated normalization and the $dif sigma \/ dif y$ shape due to the $phi.alt$/$rho^0$ topology mismatch.
Retaining all candidates with weight $w$ preserves full statistics at the modest cost of replacing $1\/sqrt(N)$ Poisson errors with $sqrt(sum w^2)\/sum w$ and propagating the calibration uncertainty of the weight map.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_phi_weights_coherent.pdf", width: 100%), caption: [Distribution of pileup weights $w$ for the 54 coherent $phi.alt$ mass-window candidates.]) <fig:pileup_weights_coh>],
  [#figure(image("../../plots/pileup/pileup_phi_weights_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_weights_coh for the 412 incoherent $phi.alt$ mass-window candidates.]) <fig:pileup_weights_incoh>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_coherent_pt.pdf", width: 100%), caption: [Mean pileup weight of coherent mass-window pairs across the four analysis $p_T$ bins.]) <fig:pileup_meanw_coh_pt>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_coherent_y.pdf", width: 100%), caption: [Mean pileup weight of coherent mass-window pairs across the three analysis $y$ bins.]) <fig:pileup_meanw_coh_y>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_incoherent_pt.pdf", width: 100%), caption: [Mean pileup weight of incoherent mass-window pairs across the seven analysis $p_T$ bins.]) <fig:pileup_meanw_incoh_pt>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_incoherent_y.pdf", width: 100%), caption: [Mean pileup weight of incoherent mass-window pairs across the five analysis $y$ bins.]) <fig:pileup_meanw_incoh_y>],
  [#figure(image("../../plots/pileup/pileup_in_time_fraction_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_fraction for the both-sides BBC veto calibration used in the intermediate and incoherent analyses.]) <fig:pileup_fraction_incoh>],
)

== Closure Tests, Map Uncertainty, and $phi.alt$ Cross-Check <sec:pileup_closure>

We evaluate the systematic uncertainty and validity of the pileup weight through three tests:

- *Method closure on guaranteed in-time topologies:* Pairs with a membrane-crossing track or tracks in opposite TPC halves must be 100% in time, so @eq:intime should return unity for them. Taking the inverse-variance-weighted average across the nine $V_z$ bins (capping individual bins at $1.0$, which shifts the mean by $<= 0.002$) yields
  $ c = 0.969 plus.minus 0.012 quad "(coherent map)", wide c = 0.968 plus.minus 0.012 quad "(intermediate/incoherent map)", $
  lying $2.5$--$2.6 sigma$ below unity (@fig:pileup_fraction). Rather than rescaling the weights by $1\/c$ to chase a $2.5 sigma$ offset of uncertain origin (e.g. subtle ZDC response differences between TOF-matched and unmatched events), we assign the full yield change under $w -> w \/ c$ as a systematic uncertainty: *2.9%* (coherent), *2.5%* (intermediate), and *2.5%* (incoherent). Varying the ZDC residual matching window between $1.5 sigma$, $2.0 sigma$ (nominal), and $2.5 sigma$ leaves closure essentially unchanged ($c = 0.971$, $0.969$, and $0.966$; @fig:pileup_windows) and shifts the integrated cross sections by $< 0.7%$.
- *Statistical precision of the $rho^0$ map:* Each of the nine $V_z$ bins in @tab:pileup_bins carries a statistical uncertainty from the $rho^0$ control sample. Generating 500 toy weight maps by fluctuating all nine bins independently within their Gaussian errors and recomputing the $phi.alt$ signal yields (@fig:pileup_toys_coh, @fig:pileup_toys_incoh) produces RMS yield variations of *1.25%* (coherent), *1.16%* (intermediate), and *0.99%* (incoherent). Combining the closure and toy-map terms in quadrature gives total sample-wide pileup systematic uncertainties of *3.1%* (coherent), *2.7%* (intermediate), and *2.7%* (incoherent) (@sec:syst_pileup; bin-by-bin checks are shown in @fig:pileup_unc_coh_pt to @fig:pileup_unc_incoh_y).
- *Qualitative $V_z$ check on background-subtracted $phi.alt$ candidates:* Comparing the pileup-weighted, sideband-subtracted $phi.alt$ $V_z$ distributions directly against the raw in-time di-pion luminous profile (@sec:vz_pion, without folding in $V_z$-dependent $phi.alt$ acceptance; @fig:pileup_phi_vz, @fig:pileup_phi_vz_incoh) gives good agreement in the coherent ($chi^2\/"ndf" = 12.3\/8$ weighted vs. $15.4\/8$ unweighted) and incoherent ($6.3\/8$ vs. $6.6\/8$) samples. (A quantitative data-to-MC comparison *including* the $V_z$-dependent $phi.alt$ efficiency is performed in @sec:mc_validation and agrees well.) In the low-statistics intermediate sample (17 signal pairs), $chi^2\/"ndf"$ is $25.1\/8$ weighted ($23.9\/8$ unweighted) only because a single downward statistical fluctuation in $-20 <= V_z < -10 thin "cm"$ (yield $-0.93 plus.minus 0.94$ versus $3.09$ expected) contributes $18.2$ units to $chi^2$ under either weighting.

#figure(image("../../plots/pileup/pileup_closure_windows.pdf", width: 60%), caption: [Mean closure $c$ on guaranteed in-time (opposite-half and membrane-crossing) $rho^0$ pairs for ZDC residual windows of $1.5 sigma$, $2.0 sigma$, and $2.5 sigma$ under both BBC veto modes.]) <fig:pileup_windows>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_toy_yield_coherent.pdf", width: 100%), caption: [Distribution of coherent $phi.alt$ yield across 500 toy pileup maps.]) <fig:pileup_toys_coh>],
  [#figure(image("../../plots/pileup/pileup_toy_yield_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_toys_coh for the incoherent $phi.alt$ yield.]) <fig:pileup_toys_incoh>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_coherent_pt.pdf", width: 100%), caption: [Relative pileup-weight uncertainty on the coherent yield across $p_T$ bins: map statistics, closure, and quadrature total.]) <fig:pileup_unc_coh_pt>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_coherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_pt across coherent $y$ bins.]) <fig:pileup_unc_coh_y>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_incoherent_pt.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_pt across incoherent $p_T$ bins.]) <fig:pileup_unc_incoh_pt>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_incoherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_y across incoherent $y$ bins.]) <fig:pileup_unc_incoh_y>],
  [#figure(image("../../plots/pileup/pileup_phi_vz_coherent.pdf", width: 100%), caption: [Sideband-subtracted coherent $phi.alt$ $V_z$ profile with and without pileup weights (scaled to equal area) overlaid on the in-time di-pion luminous region (before $phi.alt$ $V_z$ efficiency).]) <fig:pileup_phi_vz>],
  [#figure(image("../../plots/pileup/pileup_phi_vz_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_phi_vz for incoherent $phi.alt$ candidates.]) <fig:pileup_phi_vz_incoh>],
)
