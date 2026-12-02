#set page(paper: "a4", margin: 2cm)
#set text(size: 10pt)
#set par(justify: true)
#set heading(numbering: "1.")
#show figure.caption: set text(size: 9pt)

#align(center)[
  #text(size: 15pt, weight: "bold")[Is electron rejection needed for the incoherent $phi.alt -> K^+ K^-$ sample? \ Is $N_"prim" = 2$?]
  #v(2pt)
  Study in `data_analysis/PID/incoherent/PIDElectron/`, 2026-11-29
]

= Answer

*Electron rejection: no. $N_"prim" = 2$: keep it* (@sec:nprim).

Without electron rejection, the signal-to-background ratio in the mass window is above 4 in every pair-$p_T$ and rapidity bin with $N_"prim" = 2$, and above 2 in every bin without the $N_"prim"$ cut.
With $N_"prim" = 2$, electron rejection does not improve the statistical significance of any bin. Without the $N_"prim"$ cut the nominal background estimate shows a small gain, which disappears when the threshold region is left out of the background fit.
The pairs the cut removes in and above the mass window are the number expected from real kaons.
Its cost is a PID efficiency that falls to 0.79 in the highest $p_T$ bin and to 0.62 in one $(p_T, y)$ cell, against a flat 0.99 without it.

The one place where the cut removes something that is not a kaon is the $K K$ threshold, $M_(K K) < 1.00 "GeV"\/c^2$, in events with more than two primary tracks. That region is outside the mass window, and those events are removed by $N_"prim" = 2$.

= What the note says

Sec. 5.3.3 (`05_signal_extraction.typ`, "Electron Rejection") applies
$ chi^2_(e e) >= 10, quad chi^2_(e e) >= 2 chi^2_(K K) $
to the 278 mass-window pairs and finds that 11 are removed, $(4.0 plus.minus 1.2)%$, including pairs in the $phi.alt$ peak.
TOF-identified kaons at the measured daughter momenta predict 13.0 removed pairs in the covered sample, against 11 observed, with the same concentration at $0.7 < p_T^(K K) < 0.9 "GeV"\/c$.
The note concludes that the loss is the kaon response overlapping the electron band, and: "We therefore apply no electron rejection."
The rising loss is also what sets the upper limit $p_T^(K K) < 0.9 "GeV"\/c$ of the incoherent region.

This study repeats that test with the new 60--80% TOF kaon sample, adds the sidebands and the case without $N_"prim" = 2$, and asks the remaining question: is the cut needed for the signal-to-background ratio?

= Method

Four cases of the incoherent data selection: $N_"prim" = 2$ or no $N_"prim"$ cut, each with and without electron rejection.
Everything else is the nominal selection of `data_analysis/skim_intime.C`, and every pair carries its pileup weight $w$.

- *Background and signal.* As in `yield_2d.C`: the weighted mass spectrum of all pairs of a case is fitted with a Voigtian plus $q^a e^(-b q)$; $R = B_"win" \/ B_"out"$ comes from the fitted background. In each bin, $B = R dot W_"out"$ and $S = W_"win" - B$.
- *Cross-check of $B$.* The same with a fit of $M_(K K) > 1.00 "GeV"\/c^2$ only and the sideband above the window only, which does not use the threshold region.
- *Are the removed pairs kaons?* For each data pair, the probability that two real kaons of its two momenta fail the electron cuts is $1 - P_e (p_1, p_2) \/ P_"nom" (p_1, p_2)$, from the two TOF-kaon maps. Its sum is the number of removed pairs expected from kaons alone.

= Signal to background

#figure(image("data_mass/mass_four_cases.pdf", width: 100%), caption: [Mass spectra of the four cases with the fit (red), its background (blue) and the like-sign pairs (grey).])

#figure(
  kind: table,
  table(columns: (1.6fr, 1fr, 1fr, 1fr, 1fr), align: (left, right, right, right, right), stroke: none,
    table.hline(),
    table.header([], table.cell(colspan: 2, align: center)[$N_"prim" = 2$], table.cell(colspan: 2, align: center)[no $N_"prim"$ cut]),
    [All bins], [no $e$ rej.], [$e$ rej.], [no $e$ rej.], [$e$ rej.],
    table.hline(stroke: 0.5pt),
    [Pairs in the window], [278], [267], [334], [323],
    [$W_"win"$], [241.3], [232.8], [289.1], [280.6],
    [$B$], [25.5], [21.7], [52.9], [35.9],
    [$S$], [$215.9 plus.minus 14.7$], [$211.1 plus.minus 14.5$], [$236.3 plus.minus 16.2$], [$244.7 plus.minus 15.9$],
    [$S\/B$], [8.5], [9.7], [4.5], [6.8],
    [$S\/sigma_S$], [14.7], [14.6], [14.5], [15.4],
    [Like-sign pairs in the window], [8], [7], [22], [18],
    table.hline(stroke: 0.5pt),
    [$S\/B$, upper sideband only], [11.9], [12.4], [7.8], [8.4],
    table.hline(),
  ),
  caption: [All incoherent bins together. $S$ and $B$ are pileup-weighted and not corrected for efficiency.],
) <tab:total>

#figure(
  kind: table,
  table(columns: (1.5fr, 1fr, 1fr, 1fr, 1fr, 0.2fr, 1fr, 1fr, 1fr, 1fr), align: (left, right, right, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header([], table.cell(colspan: 4, align: center)[$S\/B$], [], table.cell(colspan: 4, align: center)[$S\/sigma_S$]),
    [], table.cell(colspan: 2, align: center)[$N_"prim" = 2$], table.cell(colspan: 2, align: center)[no cut], [], table.cell(colspan: 2, align: center)[$N_"prim" = 2$], table.cell(colspan: 2, align: center)[no cut],
    [$p_T^(K K)$ [GeV/$c$]], [no], [$e$ rej.], [no], [$e$ rej.], [], [no], [$e$ rej.], [no], [$e$ rej.],
    table.hline(stroke: 0.5pt),
    [0.300--0.425], [9.8], [10.6], [4.7], [6.5], [], [5.6], [5.7], [5.3], [5.6],
    [0.425--0.525], [10.6], [11.5], [6.1], [8.1], [], [6.2], [6.3], [6.5], [6.8],
    [0.525--0.600], [7.6], [8.5], [5.1], [6.9], [], [5.6], [5.7], [5.8], [6.1],
    [0.600--0.675], [11.0], [12.9], [5.9], [9.1], [], [6.0], [6.1], [6.1], [6.4],
    [0.675--0.750], [9.4], [11.5], [4.6], [7.9], [], [5.7], [5.6], [5.6], [5.9],
    [0.750--0.825], [7.3], [7.8], [3.6], [6.2], [], [4.9], [4.7], [4.9], [5.2],
    [0.825--0.900], [4.9], [6.2], [2.2], [3.7], [], [4.5], [4.3], [4.1], [4.4],
    table.hline(stroke: 0.5pt),
    [$y_(K K)$], [], [], [], [], [], [], [], [], [],
    [$-0.5$ to $-0.3$], [10.5], [11.1], [4.4], [6.8], [], [7.1], [6.7], [6.9], [7.1],
    [$-0.3$ to $-0.1$], [9.7], [10.8], [4.8], [6.8], [], [6.4], [6.5], [6.1], [6.5],
    [$-0.1$ to $0.1$], [9.9], [11.1], [6.0], [8.2], [], [6.2], [6.3], [6.4], [6.7],
    [$0.1$ to $0.3$], [6.8], [8.1], [4.1], [6.1], [], [6.3], [6.4], [6.2], [6.7],
    [$0.3$ to $0.5$], [7.0], [8.7], [3.8], [6.5], [], [6.8], [6.8], [6.8], [7.4],
    table.hline(),
  ),
  caption: [$S\/B$ in the mass window and the statistical significance $S\/sigma_S$ per analysis bin, for the four cases.],
) <tab:bins>

#figure(image("data_mass/s_over_b.pdf", width: 100%), caption: [$S\/B$ per pair-$p_T$ bin and per rapidity bin.])

- With $N_"prim" = 2$ the lowest $S\/B$ is 4.9 (highest $p_T$ bin) without electron rejection and 6.2 with it. The significance $S\/sigma_S$ is unchanged within 0.1 in the lower bins and slightly lower with rejection in the three highest $p_T$ bins.
- Without the $N_"prim"$ cut the lowest $S\/B$ is 2.2 without rejection and 3.7 with it, and $S\/sigma_S$ rises from 14.5 to 15.4 for all bins together.
- The like-sign pairs account for a quarter to a third of $B$. Most of the background under the peak is opposite-sign.
- With the upper sideband only, electron rejection hardly changes $S\/B$ in either sample (@tab:total), and the significance without the $N_"prim"$ cut is 15.9 without rejection and 15.8 with it. The apparent gain in that sample therefore comes from the threshold region changing the fitted background shape, not from background removed under the peak (next section).

= Bin-by-bin mass fits

The same question with a mass fit in every bin, following `yield_1d.C`: the fit of all pairs of a case fixes the mass, the resolution and the background shape; in each bin only the signal yield and the background normalization are free. $S$ and $B$ are the fitted signal and background in the mass window. All 52 fits converge.

#figure(
  kind: table,
  table(columns: (1.5fr, 1fr, 1fr, 1fr, 1fr, 0.2fr, 1.3fr, 1.3fr, 1.3fr, 1.3fr), align: (left, right, right, right, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header([], table.cell(colspan: 4, align: center)[$S\/B$ (bin fit)], [], table.cell(colspan: 4, align: center)[$S$ (bin fit)]),
    [], table.cell(colspan: 2, align: center)[$N_"prim" = 2$], table.cell(colspan: 2, align: center)[no cut], [], table.cell(colspan: 2, align: center)[$N_"prim" = 2$], table.cell(colspan: 2, align: center)[no cut],
    [$p_T^(K K)$ [GeV/$c$]], [no], [$e$ rej.], [no], [$e$ rej.], [], [no], [$e$ rej.], [no], [$e$ rej.],
    table.hline(stroke: 0.5pt),
    [0.300--0.425], [10.5], [11.2], [5.3], [7.1], [], [$31.1 plus.minus 5.4$], [$31.2 plus.minus 5.4$], [$32.3 plus.minus 5.7$], [$33.3 plus.minus 5.6$],
    [0.425--0.525], [11.6], [12.6], [6.2], [8.3], [], [$39.5 plus.minus 6.1$], [$39.8 plus.minus 6.1$], [$45.2 plus.minus 6.7$], [$46.7 plus.minus 6.8$],
    [0.525--0.600], [9.3], [10.7], [6.0], [8.4], [], [$34.2 plus.minus 5.8$], [$34.8 plus.minus 5.8$], [$37.8 plus.minus 6.1$], [$40.0 plus.minus 6.2$],
    [0.600--0.675], [12.7], [15.1], [6.6], [9.9], [], [$35.5 plus.minus 5.7$], [$36.0 plus.minus 5.8$], [$39.9 plus.minus 6.3$], [$41.1 plus.minus 6.3$],
    [0.675--0.750], [9.3], [10.6], [4.3], [7.1], [], [$31.9 plus.minus 5.7$], [$29.3 plus.minus 5.4$], [$32.7 plus.minus 6.1$], [$32.8 plus.minus 5.8$],
    [0.750--0.825], [7.3], [7.9], [3.7], [6.1], [], [$24.5 plus.minus 4.9$], [$22.8 plus.minus 4.7$], [$29.0 plus.minus 5.6$], [$28.8 plus.minus 5.5$],
    [0.825--0.900], [5.6], [7.0], [2.7], [4.1], [], [$23.0 plus.minus 4.7$], [$20.5 plus.minus 4.5$], [$24.9 plus.minus 5.2$], [$23.6 plus.minus 4.9$],
    table.hline(stroke: 0.5pt),
    [$y_(K K)$], [], [], [], [], [], [], [], [], [],
    [$-0.5$ to $-0.3$], [11.7], [12.3], [4.5], [6.9], [], [$47.7 plus.minus 6.6$], [$42.7 plus.minus 6.2$], [$51.5 plus.minus 7.3$], [$49.8 plus.minus 7.0$],
    [$-0.3$ to $-0.1$], [10.3], [11.7], [5.0], [7.1], [], [$41.0 plus.minus 6.3$], [$41.5 plus.minus 6.3$], [$41.7 plus.minus 6.5$], [$43.7 plus.minus 6.6$],
    [$-0.1$ to $0.1$], [10.5], [11.7], [6.3], [8.6], [], [$39.8 plus.minus 6.3$], [$40.0 plus.minus 6.3$], [$45.5 plus.minus 6.9$], [$46.8 plus.minus 6.9$],
    [$0.1$ to $0.3$], [7.7], [9.4], [4.7], [6.9], [], [$43.8 plus.minus 6.6$], [$44.9 plus.minus 6.7$], [$47.2 plus.minus 7.0$], [$49.9 plus.minus 7.1$],
    [$0.3$ to $0.5$], [7.6], [9.2], [4.1], [6.8], [], [$47.5 plus.minus 6.7$], [$45.3 plus.minus 6.5$], [$55.4 plus.minus 7.6$], [$55.8 plus.minus 7.4$],
    table.hline(),
  ),
  caption: [$S\/B$ and the fitted signal in the mass window from the bin-by-bin mass fits. Not corrected for efficiency.],
) <tab:binfits>

#figure(image("bin_fits/s_over_b_bin_fits.pdf", width: 100%), caption: [$S\/B$ from the bin-by-bin fits.])

- The bin fits give the same picture as the sideband estimate of @tab:bins: the lowest $S\/B$ is 5.6 with $N_"prim" = 2$ and 2.7 without the cut, both without electron rejection.
- The uncertainty of the fitted signal is the same with and without rejection in every bin, within 0.4 pairs.
- With $N_"prim" = 2$, the fitted signal in the three highest $p_T$ bins is lower with rejection, as expected from the kaon loss (@tab:cost).

The fits of every bin are shown in @fig:fits0 to @fig:fits3.

#figure(image("bin_fits/fits_nprim2_noErej.pdf", width: 100%), caption: [Bin fits, $N_"prim" = 2$, no electron rejection (nominal).]) <fig:fits0>
#figure(image("bin_fits/fits_nprim2_Erej.pdf", width: 100%), caption: [Bin fits, $N_"prim" = 2$, electron rejection.]) <fig:fits1>
#figure(image("bin_fits/fits_anyNprim_noErej.pdf", width: 100%), caption: [Bin fits, no $N_"prim"$ cut, no electron rejection.]) <fig:fits2>
#figure(image("bin_fits/fits_anyNprim_Erej.pdf", width: 100%), caption: [Bin fits, no $N_"prim"$ cut, electron rejection.]) <fig:fits3>

= What the cut removes

#figure(
  kind: table,
  table(columns: (1.4fr, 1.6fr, 0.8fr, 0.8fr, 1.4fr), align: (left, left, right, right, right), stroke: none,
    table.hline(),
    table.header([Events], [$M_(K K)$ [GeV/$c^2$]], [Pairs], [Removed], [Expected from kaons]),
    table.hline(stroke: 0.5pt),
    [$N_"prim" = 2$], [below 1.00], [9], [2], [$0.5 plus.minus 0.6$],
    [], [1.00--1.04 (window)], [278], [11], [$13.1 plus.minus 1.9$],
    [], [1.04--1.20], [198], [16], [$16.5 plus.minus 2.4$],
    table.hline(stroke: 0.5pt),
    [$N_"prim" > 2$], [below 1.00], [15], [12], [$3.5 plus.minus 1.1$],
    [], [1.00--1.04 (window)], [56], [0], [$2.6 plus.minus 1.1$],
    [], [1.04--1.20], [118], [21], [$18.5 plus.minus 2.3$],
    table.hline(),
  ),
  caption: [Pairs removed by the electron cuts (raw counts), and the number expected if every pair were a real kaon pair. The uncertainty is the expected fluctuation of the observed count.],
) <tab:removed>

#figure(image("data_mass/removed_pairs.pdf", width: 100%), caption: [Mass of the removed pairs with the expectation from real kaons.])

- In the window and above it, the removed pairs agree with the kaon expectation in both event classes. The cut removes $phi.alt$ signal and $K^+ K^-$ continuum at the rate real kaons fail it. This confirms the note with the larger, cleaned TOF sample and extends it to the sideband.
- The expected loss is larger above the window (8%) than in it (5%) because higher mass means faster daughters. That, and not electron removal, is why $S\/B$ rises slightly with the cut.
- At the threshold in $N_"prim" > 2$ events, 12 of 15 pairs are removed against 3.5 expected. This is the electron-like component the note anticipates near the $K K$ threshold. It sits below the window.

= What the cut costs

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("plots/pid_pass_map.pdf", width: 100%), caption: [$P(p_1, p_2)$ with the electron cuts. The hole is the $K\/e$ $dif E \/ dif x$ crossing.])],
  [#figure(image("plots/pid_eff_pt_y.pdf", width: 100%), caption: [PID efficiency with the electron cuts in the analysis cells.])],
)

#figure(
  kind: table,
  table(columns: (1.5fr, 1fr, 1fr, 0.2fr, 1.3fr, 1.3fr), align: (left, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header([], table.cell(colspan: 2, align: center)[$epsilon_"PID"$], [], table.cell(colspan: 2, align: center)[$S \/ epsilon_"PID"$, $N_"prim" = 2$]),
    [$p_T^(K K)$ [GeV/$c$]], [no $e$ rej.], [$e$ rej.], [], [no $e$ rej.], [$e$ rej.],
    table.hline(stroke: 0.5pt),
    [0.300--0.425], [0.991], [0.991], [], [$31.2 plus.minus 5.6$], [$31.4 plus.minus 5.5$],
    [0.425--0.525], [0.991], [0.991], [], [$39.4 plus.minus 6.3$], [$39.6 plus.minus 6.3$],
    [0.525--0.600], [0.991], [0.991], [], [$31.9 plus.minus 5.7$], [$32.3 plus.minus 5.7$],
    [0.600--0.675], [0.991], [0.984], [], [$34.8 plus.minus 5.8$], [$35.4 plus.minus 5.8$],
    [0.675--0.750], [0.990], [0.952], [], [$33.3 plus.minus 5.8$], [$33.3 plus.minus 5.9$],
    [0.750--0.825], [0.989], [0.887], [], [$25.4 plus.minus 5.2$], [$26.2 plus.minus 5.6$],
    [0.825--0.900], [0.989], [0.788], [], [$22.0 plus.minus 4.9$], [$24.8 plus.minus 5.8$],
    table.hline(stroke: 0.5pt),
    [All], [0.991], [0.953], [], [$217.9 plus.minus 14.9$], [$223.2 plus.minus 15.4$],
    table.hline(),
  ),
  caption: [PID efficiency from the MC with TOF kaon donors, and the sideband-subtracted yield corrected for it. The two yield columns share most of their pairs.],
) <tab:cost>

- The PID-corrected yields agree, as they must if the removed pairs are kaons. The cut changes nothing in the result and makes the statistical error slightly larger in the two highest $p_T$ bins.
- Without rejection the PID correction is 1%, flat, and insensitive to the model. With rejection it is up to 21% in a $p_T$ bin and 38% in a cell, and it depends on how well the map describes the edge of the $K\/e$ crossing, on the $p_T$ shape inside the bin, and on the difference in $dif E \/ dif x$ hits between donors and daughters. That would become a leading systematic for no gain.

= The $N_"prim" = 2$ requirement <sec:nprim>

Decision, 2026-11-29: *keep $N_"prim" = 2$.*

== What it means

The BBC veto requires rapidity gaps at $3.3 < abs(eta) < 5$; $N_"prim" = 2$ requires no other charged particle in the central region. Together they define the exclusive final state: a $phi.alt$ and nothing else, apart from the neutrons that fire the trigger. Without the cut the sample is a $phi.alt$ on a two-track vertex with anything else allowed in the TPC.

== Nuclear breakup is not vetoed by it

Incoherent production breaks the nucleus up, and the selection must accept that. The struck nucleon receives about the pair $p_T$, 0.3--0.9 GeV/$c$, in the rest frame of a nucleus at beam rapidity 5.4. That shifts its rapidity by at most about 0.85, so knocked-out nucleons and evaporation neutrons stay at rapidity 4.5 and above: in the ZDC, or near the beam. They cannot make primary tracks in the TPC. Breakup is seen by the ZDC and possibly the BBC, not by $N_"prim"$.

== What it removes

Two populations:

- *Random extra vertices* (pileup, other collisions of the crossing). A pure efficiency loss, in the embedding: the incoherent efficiency without the cut is higher by a flat factor $1\/0.867$ in every $p_T$ bin, and the $rho^0$ data fix the data-to-MC factor to 1.5%.
- *Pairs inside events with central activity.* Incoherent $rho^0$ lose 6.4% more than coherent $rho^0$. The study in `plots/events/n_prim_cut/` (TOF-matched $rho^0$, like-sign subtracted) shows what these are (@tab:rho_tof): among the incoherent pairs failing the cut, 13.6% have five or more extra in-time TOF hits, against 1.3% for coherent pairs. Five in-time particles at $abs(eta) < 0.9$ cannot come from nuclear breakup; these are pairs inside multi-particle events. Removing them is the definition of the measurement, not a loss.

#figure(
  kind: table,
  table(columns: (2.6fr, 1fr, 1fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([$rho^0 -> pi^+ pi^-$, at least one TOF-matched pion], [Coherent], [Incoherent]),
    table.hline(stroke: 0.5pt),
    [Pairs failing $N_"prim" = 2$], [14.1%], [20.5%],
    [of those: at most 1 extra in-time TOF hit], [89.8%], [64.2%],
    [of those: 5 or more extra in-time TOF hits], [1.3%], [13.6%],
    table.hline(),
  ),
  caption: [From `extra_vertex_tof_coh.pdf` and `extra_vertex_tof_incoh.pdf`.],
) <tab:rho_tof>

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../../../plots/events/n_prim_cut/extra_vertex_tof_coh.pdf", width: 100%), caption: [Extra in-time TOF hits, coherent $rho^0$, passing and failing $N_"prim" = 2$.])],
  [#figure(image("../../../../plots/events/n_prim_cut/extra_vertex_tof_incoh.pdf", width: 100%), caption: [The same for incoherent $rho^0$.])],
)

== What the $phi.alt$ data say

#figure(
  kind: table,
  table(columns: (2.2fr, 1.2fr, 1.2fr), align: (left, right, right), stroke: none,
    table.hline(),
    table.header([No electron rejection], [Events kept, $N_"prim" = 2$], [Events removed, $N_"prim" > 2$]),
    table.hline(stroke: 0.5pt),
    [$W_"win"$], [241.3], [47.8],
    [$B$, nominal and upper sideband], [25.5, 18.7], [27.4, 14.1],
    [$S$], [216--223], [20--34],
    [$S\/B$], [8.5--12], [0.7--2.4],
    table.hline(),
  ),
  caption: [The incoherent $phi.alt$ sample split by the cut. The removed events are the difference of the cases without and with $N_"prim" = 2$.],
) <tab:nprim_split>

- The removed events hold 20--34 signal pairs. A 13.3% random veto of the kept signal predicts 33. The $phi.alt$ that the cut costs are mostly the random-veto ones, which the efficiency restores.
- They bring as much background as the whole nominal sample, and the electron-like pairs at the $K K$ threshold (@tab:removed).
- Dropping the cut gains nothing: $S\/sigma_S$ is 14.7 with it and 14.5 without.

== To state with the result

The incoherent cross section is for a $phi.alt$ with no other charged particle in the TPC acceptance and no BBC activity. The 6.4% should be quoted with it.

Open point, outside this study: a breakup-related loss of genuine incoherent events could come from the BBC veto, if the struck nucleon dissociates and its products reach $3.3 < abs(eta) < 5$. Whether $epsilon_"BBC" = 0.826$ holds for the incoherent $p_T$ range was not checked here.

= Conclusion

Keep the selection of the note: $N_"prim" = 2$ and no electron rejection.

- $S\/B$ is good in every bin without electron rejection.
- The electron cut removes kaons at the kaon rate, in the peak and in the continuum.
- It would replace a flat 1% PID correction with a steep, model-dependent one.
- $N_"prim" = 2$ defines the exclusive final state. It does not veto nuclear breakup, its random-veto loss is a known efficiency, and the events it removes have $S\/B$ near 1.

= Limits of this study

- $B$ in the sideband tables is from one background shape. For the nominal sample the four shapes of `yield_2d.C` give $S = 213.8$--$215.9$ with the full fit range and $211.5$--$222.6$ with the upper sideband only: the upper-sideband estimate depends on the shape, and the full range is the stable one.
- The no-$N_"prim"$ cases are shown for $S\/B$. Two caveats for their yields: the pileup weight was measured on events with $N_"prim" = 2$ (the $rho^0$ file contains only those) and is assumed to hold for events with more tracks; and the existing efficiency histograms require $N_"prim" = 2$. The efficiency without the cut can be computed from the minitree: it is higher by a flat factor $1\/0.867$, and the data ratio of $S$ with and without the cut is 0.868 with the upper-sideband background and 0.914 with the nominal one.
- The expectation from kaons assumes the TOF kaon donors describe the daughters at the same momentum. Above 0.5 GeV/$c$ the donor boxes contain about 0.25% non-kaons.
- The statistics of the removed pairs are small: 11 in the window.

= Files

All in `data_analysis/PID/incoherent/PIDElectron/`.

#table(columns: (1.3fr, 3fr), stroke: none, align: (left, left),
  table.hline(),
  [`PIDPoss.C`], [TOF kaon boxes and the map $P(p_1, p_2)$ with the electron cuts],
  [`PIDMCTree.C`], [friend tree `pid_friend.root` for the MC minitree],
  [`PIDEffPlot.C`], [PID efficiency with the electron cuts against $p_T$, $y$ and in 2-D],
  [`ElectronData.C`], [this study on data: four cases, $S\/B$, removed pairs, corrected yields],
  [`data_mass/`], [its plots, `ElectronData.txt` with every number, `ElectronData.root`],
  [`ElectronBinFits.C`], [the mass fit in every $p_T$ and $y$ bin for the four cases],
  [`bin_fits/`], [its plots, `ElectronBinFits.txt` with every fit, `ElectronBinFits.root`],
  table.hline(),
)
