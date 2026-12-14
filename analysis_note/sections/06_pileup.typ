= Out-of-Time Pileup Correction <sec:pileup>

This section tells how the out-of-time pileup was found in the $phi.alt$ sample, how it is measured with $rho^0 -> pi^+ pi^-$ using two independent clocks, the TOF and the ZDC, and how each $phi.alt$ pair is corrected for it.
The order is that of the analysis itself: the problem (@sec:pileup_problem), the evidence (@sec:pileup_evidence), the two clocks (@sec:pileup_clocks), the in-time fraction (@sec:pileup_method), the role of the track topology (@sec:pileup_topology), the weight given to each pair (@sec:pileup_weight), and the tests and uncertainty of the method (@sec:pileup_closure).

== The Problem: Our Kaons Never Reach a Fast Detector <sec:pileup_problem>

The TPC is slow.
Ionization electrons drift up to $210 thin "cm"$ at about $5.45 thin "cm"\/upright(mu)"s"$, so a frame of the TPC integrates about $40 thin upright(mu)"s"$, or roughly 375 bunch crossings of $107 thin "ns"$.
Tracks from any collision in that window are recorded together with the triggered event.

*What an out-of-time pair looks like.*
The $z$ coordinate of a hit is computed from its arrival time relative to the trigger.
A collision that happened a time $Delta t$ away from the trigger is therefore reconstructed shifted along $z$ by the drift velocity times $Delta t$, $0.58 thin "cm"$ per bunch crossing.
The two halves of the TPC drift in opposite directions, so the shift has opposite sign in the east and in the west half.
A two-track pair from another crossing is a real photoproduced pair with correct transverse kinematics and a correct invariant mass; it is only reconstructed at the wrong $V_z$, anywhere along the TPC.
It passes every requirement of the selection.

*Why it cannot be vetoed.*
The usual cure is a fast detector that sees only the triggered crossing: one keeps the tracks with a TOF hit.
The coherent decay kaons have $p lt.tilde 0.3 thin "GeV"\/c$ and curl up before the TOF at a radius of $2.1 thin "m"$.
None of the 60 coherent pairs in the mass window before identification has a TOF-matched kaon.
The incoherent kaons are harder, but only 102 of the 412 incoherent pairs in the mass window have a TOF-matched kaon, and 23 have two.
A TOF requirement would remove every coherent pair and three quarters of the incoherent ones; the out-of-time contribution has to be measured and removed statistically.

*Why it matters although the collision rate is low.*
At a mean ZDC coincidence rate of $3.1 thin "kHz"$ there is less than one hadronic collision per TPC frame, and one might expect pileup to be negligible.
It is not, because the two kinds of pairs are not on the same footing.
An in-time pair has to come with the mutual Coulomb excitation that fired the trigger, which accompanies only a small fraction of all photoproduction.
An out-of-time pair needs nothing: any $phi.alt$ or $rho^0$ produced in any of the several hundred crossings inside the drift time can land in the frame, with or without neutrons.
The number of out-of-time pairs per in-time pair therefore scales with the luminosity times the drift window divided by the probability of mutual excitation, and it is of the order of ten to twenty percent.

*The plan.*
The $rho^0$ is the calibration sample: it is produced by the same process, recorded by the same trigger, has 700 (incoherent) to 4000 (coherent) times the statistics, and its pions do reach the TOF.
The steps are: show that the pileup is there; build an in-time reference with the TOF and a tag of the triggered collision with the ZDC; extract the in-time fraction as a function of the vertex position; find which pairs can be out of time at all; and give every $phi.alt$ pair the probability that it is in time.
Each analysis measures the in-time fraction with a $rho^0$ control sample selected with its BBC veto. The intermediate and incoherent selections therefore give the same calibration map.
These $rho^0$ pairs have the event selection of the $phi.alt$ analysis (BBC veto of the sample, $N_"prim" = 2$, $V_r <= 5 thin "cm"$, $N_"hits" >= 20$), $abs(n sigma_pi) < 3$, $0.6 < M_(pi pi) < 0.95 thin "GeV"\/c^2$, $abs(y) < 1$, and $p_T < 0.9 thin "GeV"\/c$; they are taken up to $abs(V_z) = 100 thin "cm"$, and the in-time fraction is counted inside the vertex window.
The evidence of @sec:pileup_evidence uses one $rho^0$ reference sample, with the either-side veto, $abs(V_z) <= 100 thin "cm"$, $p_T < 1 thin "GeV"\/c$, both tracks inside the TOF acceptance, and otherwise the same requirements.

== Evidence <sec:pileup_evidence>

*The $phi.alt$ vertex distribution is too wide.*
@fig:pileup_phi_width compares the $V_z$ of the $phi.alt$ candidates in the mass window, taken over $abs(V_z) <= 100 thin "cm"$ and without the pileup weight, with that of TOF-matched $rho^0$ pairs, which are in time.
A Gaussian fit gives a width of $33 plus.minus 3 thin "cm"$ for the coherent and $24 plus.minus 1 thin "cm"$ for the incoherent candidates, against $22 thin "cm"$ for the in-time $rho^0$.
In-time $phi.alt$ pairs should be narrower than the $rho^0$, not wider: the $phi.alt$ acceptance falls towards large $abs(V_z)$ (@fig:mc_eff_vz_coh).
This was the first sign of the problem.

#figure(image("../../plots/pileup/pileup_phi_vz_width.pdf", width: 65%), caption: [$V_z$ of the coherent and incoherent $phi.alt$ candidates in the mass window (61 and 440 pairs, $abs(V_z) <= 100 thin "cm"$, no pileup weight), compared with TOF-matched $rho^0$ pairs, each normalized to unit area.]) <fig:pileup_phi_width>

*$rho^0$ pairs without a TOF match are much wider.*
The $rho^0$ sample is split by whether a pion has a TOF hit.
Only pairs with both tracks inside the TOF acceptance ($abs(eta) < 0.5$, $p_T > 0.2 thin "GeV"\/c$) are used, so that every track could reach the TOF from any $V_z$ and geometry cannot explain a difference.
TOF-matched pairs are in time; out-of-time pairs can only be in the unmatched sample.
The unmatched pairs have a wider core and a plateau that extends over the whole TPC (@fig:pileup_tof_vz).
Their ratio to the matched pairs, one in the core by construction, rises to about 5 at the edges of the vertex window and to 50 at $abs(V_z) = 100 thin "cm"$ (@fig:pileup_tof_ratio).

*The excess and the collision rate.*
If the plateau is made of pairs from other crossings, it must grow with the collision rate.
In the core the ratio of unmatched to matched pairs is nearly independent of the ZDC coincidence rate: there the unmatched pairs are mostly in-time pairs that missed the TOF, a constant inefficiency.
In the tails ($abs(V_z + 5 thin "cm") > 50 thin "cm"$) the ratio rises by a factor of about three over the range of the data (@fig:pileup_rate).
Most of this rise comes from the matched pairs, not from the plateau: relative to the core, the tail of the matched pairs falls from 7.2% to 3.0% between the lowest and the highest rate, while that of the unmatched pairs stays between 66% and 85% (@fig:pileup_rate_tail).
The rate dependence is therefore not a clean test of the origin of the plateau, which is established with the ZDC in @sec:pileup_clocks.
What the two figures do show is that the plateau is present at every rate: relative to the core, the tails of the unmatched pairs are nine to twenty-six times more populated than those of the matched pairs.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_rho_vz_tof.pdf", width: 100%), caption: [$V_z$ of $rho^0$ pairs with at least one TOF-matched track and with none, both tracks inside the TOF acceptance, each normalized to its pairs at $abs(V_z + 5 thin "cm") < 20 thin "cm"$.]) <fig:pileup_tof_vz>],
  [#figure(image("../../plots/pileup/pileup_rho_vz_ratio.pdf", width: 100%), caption: [Ratio of the two distributions of @fig:pileup_tof_vz, unmatched over TOF-matched.]) <fig:pileup_tof_ratio>],
  [#figure(image("../../plots/pileup/pileup_rate_ratio.pdf", width: 100%), caption: [Unmatched over TOF-matched $rho^0$ pairs against the ZDC coincidence rate, in the core ($abs(V_z + 5 thin "cm") < 20 thin "cm"$) and in the tails ($> 50 thin "cm"$).]) <fig:pileup_rate>],
  [#figure(image("../../plots/pileup/pileup_rate_tail_fraction.pdf", width: 100%), caption: [Tail pairs over core pairs against the ZDC coincidence rate for TOF-matched and unmatched pairs.]) <fig:pileup_rate_tail>],
)

== Two Clocks: the TOF and the ZDC <sec:pileup_clocks>

The evidence above uses the TOF to say that a pair is in time.
To measure how many of all pairs, with or without a TOF hit, are in time, a second clock is required that does not depend on the TOF: the ZDC.

*The ZDC vertex.*
The neutrons that fire the trigger arrive at the two ZDCs with a time difference that depends on where along the beam the collision happened.
The east--west time difference therefore gives the $z$ position of the collision _that fired the trigger_, independently of the TPC.
A ZDC vertex is called valid when it is not the placeholder value of the tuple ($-999$) and lies within $plus.minus 1500$ raw units.
A valid ZDC vertex is available for 30% of the $rho^0$ pairs of the coherent analysis and 25% of those of the incoherent analysis, nearly equally for pairs with and without a TOF match: 29% and 32% in the coherent, 24% and 27% in the incoherent sample (@fig:pileup_zdc_raw).
The in-time fraction is measured with the pairs that have a valid ZDC vertex; that it holds for all pairs is an assumption.

*In-time pairs follow the ZDC vertex; out-of-time pairs do not.*
@fig:pileup_zdc_tof and @fig:pileup_zdc_notof show the ZDC vertex against the TPC $V_z$ of the pair.
For TOF-matched pairs the points lie on a diagonal: the TPC and the ZDC measure the same collision.
For pairs without a TOF match there is the same diagonal and, in addition, a horizontal band: the ZDC vertex is in the luminous region while the pair is anywhere in $V_z$.
These pairs did not come from the collision that fired the trigger.

#figure(image("../../plots/pileup/pileup_zdc_vertex_raw_coherent.pdf", width: 60%), caption: [ZDC timing vertex, in its raw units, of TOF-matched and unmatched $rho^0$ pairs.]) <fig:pileup_zdc_raw>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_zdc_vs_vz_tof_coherent.pdf", width: 100%), caption: [ZDC vertex against the TPC $V_z$ for TOF-matched $rho^0$ pairs.]) <fig:pileup_zdc_tof>],
  [#figure(image("../../plots/pileup/pileup_zdc_vs_vz_notof_coherent.pdf", width: 100%), caption: [Same as @fig:pileup_zdc_tof for pairs without a TOF match: the diagonal of the in-time pairs and the horizontal band of the out-of-time pairs.]) <fig:pileup_zdc_notof>],
)

*Calibration.*
The ZDC vertex is in raw timing units.
It is calibrated against the TPC with the TOF-matched pairs, which are in time: the profile of @fig:pileup_zdc_tof is fitted with a straight line (@fig:pileup_zdc_calib),
$ z_"ZDC" = -66.6 + 8.49 thin V_z quad [V_z "in cm"], $
so that the calibrated ZDC vertex is $(z_"ZDC" + 66.6) \/ 8.49$.
The residual of a pair is its calibrated ZDC vertex minus its TPC $V_z$.
For TOF-matched pairs it has a Gaussian core of width $sigma = 11.4 thin "cm"$ and non-Gaussian tails (@fig:pileup_residual).
A pair is said to _follow_ the ZDC vertex when its residual is within $plus.minus 2 sigma$, $22.7 thin "cm"$.
The Gaussian is fitted to the core only; in-time pairs in the tails fail this definition, and this is accounted for below by the pass rate of the TOF-matched pairs.
The figures of this and the next subsection show the $rho^0$ sample of the coherent analysis.
That of the incoherent analysis has its own calibration, $z_"ZDC" = -66.4 + 8.38 thin V_z$, with $sigma = 11.7 thin "cm"$ and a window of $plus.minus 23.4 thin "cm"$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_zdc_calibration_coherent.pdf", width: 100%), caption: [Mean ZDC vertex of TOF-matched $rho^0$ pairs against the TPC $V_z$, with the fitted calibration line.]) <fig:pileup_zdc_calib>],
  [#figure(image("../../plots/pileup/pileup_zdc_residual_coherent.pdf", width: 100%), caption: [Calibrated ZDC vertex minus TPC $V_z$ for TOF-matched $rho^0$ pairs, with the Gaussian core and the $plus.minus 2 sigma$ window.]) <fig:pileup_residual>],
)

== The In-Time Fraction <sec:pileup_method>

A pair that follows the ZDC vertex is not necessarily in time, and a pair that does not follow is not necessarily out of time.
Two effects have to be removed.
- _In-time pairs do not always follow._ The ZDC timing has tails, so only about 70% of in-time pairs are inside the window. This pass rate, $f_"TOF"$, is measured with all TOF-matched pairs of the $V_z$ bin, whatever their topology.
- _Out-of-time pairs sometimes follow by chance._ The ZDC vertex of the triggered collision lies somewhere in the luminous region, and an unrelated pair near the center of the TPC is often within $23 thin "cm"$ of it. This chance rate, $f_"chance"$, is measured by giving each pair the ZDC vertex of _another_ event, drawn 20 times at random from the TOF-matched pairs of the whole sample: by construction the pair and the ZDC vertex are then unrelated, exactly as for an out-of-time pair.

@fig:pileup_residual_classes shows the three residual distributions at $30 < abs(V_z + 5 thin "cm") < 45 thin "cm"$ for same-half pairs, the pairs with both tracks in one half of the TPC: neither track crosses the central membrane, and the two tracks are not one in each half (why this class matters is the subject of @sec:pileup_topology).
The TOF-matched pairs peak inside the window.
The pairs given the ZDC vertex of another event are spread over about $plus.minus 100 thin "cm"$ with two bumps at about $plus.minus 40 thin "cm"$, because a random ZDC vertex lies near the center of the luminous region, 30 to $45 thin "cm"$ from a pair of this bin.
The pairs under study lie in between.

In a bin of $abs(V_z + 5 thin "cm")$ the observed pass rate of all pairs of a class that have a valid ZDC vertex, TOF-matched or not, is a mixture of the two,
$ f_"pairs" = x thin f_"TOF" + (1 - x) thin f_"chance", $
with $x$ the in-time fraction, so that
$ x = f_"in time" = (f_"pairs" - f_"chance") / (f_"TOF" - f_"chance"). $ <eq:intime>
@fig:pileup_pass_same and @fig:pileup_pass_other show the three pass rates and @tab:pileup_bins lists them.
As an example, for same-half pairs at 40 to $45 thin "cm"$: $(0.427 - 0.202) \/ (0.708 - 0.202) = 0.44$.
The naive ratio $f_"pairs" \/ f_"TOF" = 0.60$ would count the chance agreements as in time.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_zdc_residual_classes_coherent.pdf", width: 100%), caption: [Residual at $30 < abs(V_z + 5 thin "cm") < 45 thin "cm"$ for TOF-matched pairs, for same-half pairs, and for same-half pairs given the ZDC vertex of another event, with the window.]) <fig:pileup_residual_classes>],
  [#figure(image("../../plots/pileup/pileup_pass_rates_samehalf_coherent.pdf", width: 100%), caption: [Pass rates $f_"TOF"$, $f_"pairs"$, and $f_"chance"$ against $abs(V_z + 5 thin "cm")$ for pairs with both tracks in one half of the TPC.]) <fig:pileup_pass_same>],
  [#figure(image("../../plots/pileup/pileup_pass_rates_other_coherent.pdf", width: 100%), caption: [Same as @fig:pileup_pass_same for pairs with a membrane-crossing track or one track in each half.]) <fig:pileup_pass_other>],
  [#figure(image("../../plots/pileup/pileup_in_time_fraction_coherent.pdf", width: 100%), caption: [In-time fraction of $rho^0$ pairs against $abs(V_z + 5 thin "cm")$: same-half pairs (the pileup weight), the other pairs, and all pairs. The band is the error-weighted mean of the other pairs, the closure of the method.]) <fig:pileup_fraction>],
)

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.1fr, 0.75fr, 0.7fr, 0.7fr, 0.7fr, 1.3fr, 0.75fr, 1.3fr), align: (left, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], table.cell(colspan: 5, align: center)[Coherent analysis], table.cell(colspan: 2, align: center)[Incoherent analysis],
      [$abs(V_z + 5)$ [cm]], [Pairs], [$f_"pairs"$], [$f_"chance"$], [$f_"TOF"$], [In-time fraction], [Pairs], [In-time fraction],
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
  caption: [Pass rates and in-time fraction of same-half $rho^0$ pairs in bins of $abs(V_z + 5 thin "cm")$ for the map of the coherent analysis, and the pairs and in-time fraction of the map of the incoherent analysis. The columns of in-time fractions are the pileup weights.],
) <tab:pileup_bins>

*Why the distance from the luminous center.*
In-time vertices follow the luminous region, which peaks at $V_z approx -5 thin "cm"$; out-of-time vertices are displaced by an amount that depends on their time and are spread over the whole TPC.
The in-time fraction therefore falls with the distance from the center of the luminous region, and this is also why the vertex window of the analysis is centered there (@sec:event_selection).

== Topology: Which Pairs Can Be Out of Time <sec:pileup_topology>

The opposite drift directions of the two halves of the TPC give a strong handle that costs nothing.
- _A track that crosses the central membrane_ is torn apart at $z = 0$ when it is out of time: its two parts move in opposite directions, by $1.2 thin "cm"$ already for one crossing, and it is not reconstructed as one track.
- _A pair with one track in each half_ has its two tracks displaced in opposite directions, so they no longer meet at a common vertex.
- _A pair with both tracks in the same half_ moves as a whole and survives at a wrong $V_z$.
Only same-half pairs can be out of time.

The measurement confirms this.
The pairs of the first two kinds have an in-time fraction close to one in every bin of $V_z$ (between 0.90 and 1.00), while the same-half pairs carry all of the loss: 7% out of time at the center and more than half at the edge of the vertex window (@fig:pileup_fraction, @tab:pileup_bins).
This is also a test of the method, used in @sec:pileup_closure: for pairs that must be in time, @eq:intime has to return one.

== The Weight of a Pair <sec:pileup_weight>

Nobody can say which pairs are out of time, only how many.
Every data pair is given the probability that it is in time,
$ w = cases(f_"in time"^"same half" (abs(V_z + 5 thin "cm")) & "both tracks in the same TPC half", 1 & "otherwise") $ <eq:pileup_weight>
in $5 thin "cm"$ bins of $abs(V_z + 5 thin "cm")$ inside the vertex window, and all yields of the following sections are sums of these weights.
The embedding needs no change: it contains no out-of-time $phi.alt$, and the fraction of the in-time luminous region inside the vertex window, $epsilon_(V_z)$, is measured with in-time di-pions (@sec:vz_eff).

*Why a weight per pair and not one factor.*
A single correction factor taken from all $rho^0$ pairs would depend on their mixture of topologies.
The two kaons of a $phi.alt$ leave nearly together, so 91% of the coherent, 72% of the intermediate and 77% of the incoherent $phi.alt$ pairs in the mass window are same-half pairs, against 62% of the $rho^0$ pairs.
A factor measured on all $rho^0$ pairs would under-correct the $phi.alt$.
The mixture also changes with rapidity: at central rapidity the kaons often go into opposite halves and the pair is safe, while at $abs(y) > 0.3$ almost every pair is same-half.
The weight of @eq:pileup_weight uses only what does transfer from the $rho^0$ to the $phi.alt$, the in-time fraction of a same-half pair at a given vertex position, and takes the topology and the vertex of each $phi.alt$ pair from the pair itself.

@fig:pileup_weights_coh and @fig:pileup_weights_incoh show the weights of the coherent and incoherent $phi.alt$ pairs in the mass window. The means are 0.82 and 0.88, respectively. In the intermediate sample, the 18 same-half pairs have a mean weight of 0.835. The other seven pairs have unit weight, giving 22.02 weighted pairs in the window.
@fig:pileup_meanw_coh_pt, @fig:pileup_meanw_coh_y, @fig:pileup_meanw_incoh_pt, and @fig:pileup_meanw_incoh_y show the mean weight in the coherent and incoherent analysis bins.

*A map without a kinematic axis, measured with pions.*
Pileup is a property of the event: a TPC frame that holds, besides the triggered collision, a pair from another crossing.
The map is therefore taken to be the same for all pairs of a sample, whatever their kinematics, and is applied without a kinematic axis; this is the default of the method and an assumption.
It is measured with pions over $p_T < 0.9 thin "GeV"\/c$, where about two thirds of the same-half pairs in the vertex window have $p_T < 0.1 thin "GeV"\/c$.
A split of these pairs is compatible with it: in the $rho^0$ sample of the incoherent analysis, the pair-weighted mean in-time fraction of same-half pairs in the window is $0.832 plus.minus 0.011$ for $p_T < 0.1 thin "GeV"\/c$ and $0.777 plus.minus 0.047$ for $0.3 < p_T < 0.9 thin "GeV"\/c$, each class with its own $f_"TOF"$, 1.1 standard deviations apart; the closure (@sec:pileup_closure) of the high-$p_T$ class is also lower, $0.94 plus.minus 0.05$ against $0.98 plus.minus 0.01$.
No uncertainty is assigned for the kinematics.
The maps for the two BBC selections agree (@fig:pileup_fraction_incoh); as both use all pairs up to $p_T = 0.9 thin "GeV"\/c$, this tests the veto, not the kinematics.
Whether a map measured with pions holds for kaons is tested with the $phi.alt$ candidates themselves in @sec:pileup_closure.

*Alternatives that were considered.*
- _A tighter vertex window._ It does not remove the out-of-time pairs, it only reduces them: at $abs(V_z + 5 thin "cm") = 20 thin "cm"$ one same-half pair in six is still out of time. The remainder would have to be subtracted anyway, and signal would be lost.
- _A TOF match on one track._ This is how the control samples of this note are made in time. For the $phi.alt$ it would keep no coherent pair and a quarter of the incoherent ones (@sec:pileup_problem).
- _One factor from the $rho^0$._ Under-corrects, as explained above.
The weight keeps every pair.
Its price is a larger relative statistical uncertainty, $sqrt(sum w^2) \/ sum w$ in place of $1 \/ sqrt(N)$, and the systematic uncertainty of the map.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_phi_weights_coherent.pdf", width: 100%), caption: [Pileup weights of the coherent $phi.alt$ pairs in the mass window.]) <fig:pileup_weights_coh>],
  [#figure(image("../../plots/pileup/pileup_phi_weights_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_weights_coh for the incoherent pairs.]) <fig:pileup_weights_incoh>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_coherent_pt.pdf", width: 100%), caption: [Mean pileup weight of the coherent pairs in the mass window in bins of $p_T$.]) <fig:pileup_meanw_coh_pt>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_coherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_meanw_coh_pt in bins of $y$.]) <fig:pileup_meanw_coh_y>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_incoherent_pt.pdf", width: 100%), caption: [Same as @fig:pileup_meanw_coh_pt for the incoherent sample.]) <fig:pileup_meanw_incoh_pt>],
  [#figure(image("../../plots/pileup/pileup_mean_weight_incoherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_meanw_coh_y for the incoherent sample.]) <fig:pileup_meanw_incoh_y>],
  [#figure(image("../../plots/pileup/pileup_in_time_fraction_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_fraction for the incoherent analysis, whose $rho^0$ sample uses the both-sides BBC veto.]) <fig:pileup_fraction_incoh>],
)

== Closure, Uncertainty, and Checks <sec:pileup_closure>

*Closure of the method.*
Pairs with a membrane-crossing track or with one track in each half must be in time, so @eq:intime should give one for them.
Their error-weighted mean over the $V_z$ bins, with each bin limited to at most one (which lowers the mean by at most 0.002), is
$ c = 0.969 plus.minus 0.012 thick "(coherent map)", wide c = 0.968 plus.minus 0.012 thick "(incoherent map)", $
$2.5$ and $2.6 sigma$ below one (@fig:pileup_fraction).
We do not know whether this is a fluctuation or a small bias of the method, for example from a difference in the ZDC response between pairs with and without a TOF match.
If the method reads low by the same factor for the same-half pairs, the true weights are $w \/ c$.
The yields recomputed with $w \/ c$ change by 2.9% (coherent), 2.5% (intermediate) and 2.5% (incoherent).
This is taken as an uncertainty and no correction is applied: correcting would mean trusting a $2.5 sigma$ to $2.6 sigma$ effect of unknown origin.
The closure does not depend on the definition of "follows": $c = 0.971$, $0.969$, and $0.966$ for windows of $1.5$, $2$, and $2.5 sigma$ (@fig:pileup_windows), and the integrated cross sections move by less than 0.7% between these windows and nominal.

#figure(image("../../plots/pileup/pileup_closure_windows.pdf", width: 60%), caption: [Closure of the method, the mean in-time fraction of the pairs that must be in time, for matching windows of 1.5, 2, and $2.5 sigma$ and for each BBC veto.]) <fig:pileup_windows>

*Statistics of the map.*
Each bin of the map has a statistical error from the $rho^0$ pairs it uses.
500 toy maps are generated with every bin moved independently within its error, and the yields are recomputed with each (@fig:pileup_toys_coh, @fig:pileup_toys_incoh); the RMS is 1.25% (coherent), 1.16% (intermediate) and 0.99% (incoherent) of the yield.

Adding these terms in quadrature gives 3.1%, 2.7% and 2.7%, respectively (@sec:syst_pileup). These sample-wide values apply to every bin. @fig:pileup_unc_coh_pt, @fig:pileup_unc_coh_y, @fig:pileup_unc_incoh_pt and @fig:pileup_unc_incoh_y show the binwise checks.

*Check with the $phi.alt$ candidates.*
The map is measured with pions and applied to kaons.
If the weight is right, the $V_z$ distribution of the weighted, sideband-subtracted $phi.alt$ candidates is that of in-time pairs.
It is compared with the in-time luminous region of @sec:vz_pion, without the efficiency against $V_z$ folded in.
The $phi.alt$ efficiency falls towards the edges of the vertex window (@fig:mc_eff_vz_coh), so in-time $phi.alt$ pairs are expected to be somewhat narrower than this reference, and the comparison is qualitative.
@fig:pileup_phi_vz and @fig:pileup_phi_vz_incoh show the comparison with and without the weight: $chi^2\/"ndf" = 12.3\/8$ and $15.4\/8$ for the coherent, $6.3\/8$ and $6.6\/8$ for the incoherent sample.
These two weighted distributions are compatible with the luminous region.
The intermediate sample gives $chi^2\/"ndf" = 25.1\/8$ with weights and $23.9\/8$ without them. The interval $-20 <= V_z < -10 thin "cm"$ contributes 18.2 to the weighted $chi^2$. Its sideband-subtracted yield is $-0.93 plus.minus 0.94$ pairs, compared with 3.09 expected from the normalized luminous region. The deficit is present with either weighting. With sparse counts and no efficiency folded into the reference, we use this comparison only as a diagnostic.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/pileup/pileup_toy_yield_coherent.pdf", width: 100%), caption: [Coherent yield recomputed with each of the 500 toy maps.]) <fig:pileup_toys_coh>],
  [#figure(image("../../plots/pileup/pileup_toy_yield_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_toys_coh for the incoherent sample.]) <fig:pileup_toys_incoh>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_coherent_pt.pdf", width: 100%), caption: [Relative uncertainty of the coherent yield from the pileup weight in bins of $p_T$: statistics of the map, closure of the method, and their sum in quadrature.]) <fig:pileup_unc_coh_pt>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_coherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_pt in bins of $y$.]) <fig:pileup_unc_coh_y>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_incoherent_pt.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_pt for the incoherent sample.]) <fig:pileup_unc_incoh_pt>],
  [#figure(image("../../plots/pileup/pileup_uncertainty_incoherent_y.pdf", width: 100%), caption: [Same as @fig:pileup_unc_coh_y for the incoherent sample.]) <fig:pileup_unc_incoh_y>],
  [#figure(image("../../plots/pileup/pileup_phi_vz_coherent.pdf", width: 100%), caption: [$V_z$ of the sideband-subtracted coherent $phi.alt$ candidates with and without the pileup weight (the latter scaled to the same total), compared with the in-time luminous region of the di-pions, without the $phi.alt$ efficiency against $V_z$.]) <fig:pileup_phi_vz>],
  [#figure(image("../../plots/pileup/pileup_phi_vz_incoherent.pdf", width: 100%), caption: [Same as @fig:pileup_phi_vz for the incoherent candidates.]) <fig:pileup_phi_vz_incoh>],
)

== Summary of the Correction

- The out-of-time contribution in the mass window is about 18% in the coherent sample and 12% in the intermediate and incoherent samples.
- It is removed by a weight per pair: the in-time fraction of same-half $rho^0$ pairs at the vertex position of the pair, and one for the other topologies.
- The in-time fraction is measured with the ZDC vertex, with the TOF-matched pairs as the in-time reference and a ZDC vertex from another event as the chance reference.
- Its uncertainty is 3.1% (coherent) and 2.7% (intermediate and incoherent), dominated by the closure of the method on pairs that must be in time.
