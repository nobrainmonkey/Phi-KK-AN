#set page(paper: "us-letter", margin: (x: 2.0cm, y: 1.5cm), numbering: "1")
#set text(size: 10.5pt)
#set par(justify: true)
#set figure(gap: 0.5em)
#show figure.caption: set text(size: 9.5pt)
#show table: it => block(breakable: false, it)
#show heading.where(level: 1): set text(size: 14pt)
#show heading.where(level: 2): set text(size: 12pt)
#show heading: set block(above: 1.1em, below: 0.6em)
#set ref(supplement: "Fig.")
#let fig(file, cap, w: 100%) = figure(image("fig/" + file, width: w), caption: cap)
#let n(l) = ref(l, supplement: none)

#align(center)[
  #text(size: 18pt, weight: "bold")[BBC and ZDC checks]
  #v(0.2em)
  Xihe Han, 21 December 2026
]
#v(0.4em)

STAR Run-19 Au+Au at 200 GeV, #sym.phi #sym.arrow K#super[+]K#super[#sym.minus] and #sym.rho#super[0] #sym.arrow #sym.pi#super[+]#sym.pi#super[#sym.minus], ZDC minimum-bias trigger.

= Part 1. BBC mode 2 for the intermediate and incoherent #sym.phi

*Mode 1* rejects an event if BBC East *or* West fired. *Mode 2* rejects it only if East *and* West both fired.
The coherent result keeps mode 1 with its own efficiency, 0.826.
The regions are coherent $p_T <= 0.1$, intermediate $0.1$--$0.3$ and incoherent $0.3$--$0.9$ GeV/$c$, all at $|y| < 0.5$.

+ *Mode 1 removes real #sym.phi, and more of them at higher $p_T$.* A flat coherent efficiency does not correct for this. The incoherent yield comes out 17--21% too low and the intermediate yield 5--8% too low (Figs. #n(<eff>)--#n(<mass>)). The $p_T$ shape inside the incoherent region comes out wrong as well (@shape).
+ *The extra hits in incoherent events come from the breakup of the struck nucleus.* Every event has some breakup, coherent ones included, because the trigger requires it (@zdc). Incoherent events add hits, mainly on the side of the struck nucleus (Figs. #n(<rap>)--#n(<struck>)).
+ *These events are not hadronic collisions.* The other side stays quiet. Hadronic collisions fire both sides, and mode 2 still rejects those (Figs. #n(<map>)--#n(<pat>)). The hits are not accidental or beam-gas either (@rate).

== 1. Mode 1 needs a $p_T$-dependent correction, mode 2 hardly any

#fig("fig1_efficiency_vs_pt.pdf", w: 76%, [Veto efficiency against pair $p_T$. The dashed line is what a flat coherent efficiency assumes. In mode 1 the data fall well below it. In mode 2 the #sym.rho#super[0] points stay within 2% of it and the #sym.phi points within 1.8#sym.sigma. #sym.rho#super[0]: pairs passing and failing the veto are fitted together with one Söding shape, so the background is removed.]) <eff>

#fig("fig2_undercorrection.pdf", w: 76%, [Left: the yield after correcting every region with the flat coherent efficiency, divided by the yield without any veto. A correct efficiency gives 1. Right: the incoherent #sym.phi cross section for each treatment. Only mode 1 with the flat efficiency stands apart. The errors are statistical and strongly correlated, because the same #sym.phi enter every point.]) <under>

#fig("fig3_phi_mass_by_pattern.pdf", w: 90%, [What mode 1 throws away. Events with only one BBC side fired contain a clean #sym.phi peak, with 31% of all incoherent #sym.phi. Points are raw pairs; the yields are weighted for pileup and background-subtracted.]) <mass>

*The $p_T$ shape inside the incoherent region.* In mode 1 the #sym.rho#super[0] efficiency keeps falling between 0.3 and 0.9 GeV/$c$ (@shape). The slope is $-0.35 plus.minus 0.07$ per GeV/$c$ for $|y| < 1$ and $-0.25 plus.minus 0.09$ for $|y| < 0.5$. Across background models and mass ranges the trend is 3.7--4.9#sym.sigma for $|y| < 1$ and 1.8--2.9#sym.sigma for $|y| < 0.5$. In mode 2 the slope is $-0.01 plus.minus 0.03$.

With the flat coherent efficiency, mode 1 is 12% too low at 0.35 GeV/$c$ and 26% too low at 0.8 GeV/$c$ ($|y| < 0.5$). No single number can repair this, not even the average of the region. The slope $b$ of $dif sigma\/dif t prop e^(-b|t|)$ would come out too large by $0.31 plus.minus 0.12$ (GeV/$c$)#super[#sym.minus;2], as large as the statistical error on $b$, 0.29. In mode 2 the shift is $0.00 plus.minus 0.03$.

#fig("fig4_pt_shape_incoherent.pdf", w: 78%, [Left: #sym.rho#super[0] efficiency inside the incoherent region with straight-line fits. Right: the incoherent yield corrected with the flat coherent efficiency, divided by the yield without a veto. The #sym.phi points are too few to show the shape: their own slope is $-0.01 plus.minus 0.18$ per GeV/$c$, which agrees with a constant and with the #sym.rho#super[0] slope (1.2#sym.sigma).]) <shape>

== 2. The BBC signal is nuclear breakup

*Breakup that every event has.* The trigger needs neutrons in both ZDCs, so both nuclei are broken up in every event. In coherent events this is done by extra photons exchanged in the same collision. The BBC hits follow the neutrons on the same side in all samples (@zdc). This shows that the hits are breakup, but not which kind. This common part is the 17% loss of the coherent sample.

#fig("fig5_same_side_neutrons.pdf", w: 78%, [Probability that a BBC side fires against the neutron signal in the ZDC. It rises steeply with neutrons on the same side and changes little with neutrons on the other side, for all #sym.rho#super[0] samples and for the #sym.phi.]) <zdc>

*Breakup that only incoherent events have.* Incoherent production also excites the struck nucleus, so its extra hits must appear on the side that nucleus moves toward. At $y > 0$ this is more often West, because low-energy photons are more abundant. The data show it in three ways:
- The fired side follows the pair rapidity in incoherent events and not in coherent ones (@rap). The change of (West only #sym.minus East only) between $y < 0$ and $y > 0$ is $0.003 plus.minus 0.003$ for coherent, $0.090 plus.minus 0.007$ for intermediate and $0.179 plus.minus 0.008$ for incoherent #sym.rho#super[0]. For incoherent #sym.phi it is $0.21 plus.minus 0.06$ (3.9#sym.sigma).
- At the same number of neutrons, the struck side fires more often than in coherent events (@struck, left). With one neutron it fires in $10.3 plus.minus 1.0$% of incoherent events, the other side in $4.0 plus.minus 0.4$%, and either side of coherent events in $2.8 plus.minus 0.1$%.
- The struck side fires more often as $p_T$ grows, while the other side stays close to the coherent level (@struck, right). This is why the mode 1 efficiency falls with $p_T$.

The ZDC confirms the side. In incoherent events 72% of the struck sides have a signal above five neutrons, against 54% of the other sides. In coherent events both are 47%.

#fig("fig6_fired_side_follows_target.pdf", w: 90%, [Which side fires against the pair rapidity, shown to $|y| < 1$. Coherent production has no preferred side. West fires about twice as often as East there, which sets the offset between the curves.]) <rap>

#fig("fig7_struck_side.pdf", w: 86%, [The struck side is the side the pair moves toward, for $0.5 < |y| < 1$. East and West are averaged. Left: unlike- minus like-sign counts. Right: the #sym.rho#super[0] background is removed by the fit. The tag is right more often than not, but not always, so some of the struck-side hits appear on the other side.]) <struck>

== 3. The events are not hadronic

#fig("fig8_other_side_quiet.pdf", w: 94%, [BBC East against BBC West signal, in percent of events. Bins are factors of two, labelled by their lower edge. Hadronic Au+Au collisions with an identified kaon, from the same ZDC trigger, fill the region where both sides fire. They have no BBC requirement and no $N_"prim"$ cut; the #sym.rho#super[0] and #sym.phi events have $N_"prim" = 2$. Incoherent events lie along the two axes: one side has a small signal and the other is quiet. These are raw counts; @pat has the background removed.]) <map>

#fig("fig9_bbc_patterns.pdf", w: 62%, [Share of events by BBC pattern. From coherent to incoherent, 14 points leave "neither" and 12 of them go to "only one side". If the extra activity were hadronic they would go to "both sides".]) <pat>

*How much hadronic background can mode 2 let through?* In p+p collisions at 200 GeV both BBCs fire in $87 plus.minus 8$% of non-singly diffractive events with a TPC track (STAR, PRL 91, 172302). So even a single nucleon--nucleon collision usually fires both sides. Both sides fire in $2.9 plus.minus 1.1$% of the incoherent #sym.phi. Even if all of these were hadronic, only about 0.5% of the #sym.phi kept by mode 2 would be hadronic, or 0.8% with the p+p value one sigma lower. Two sides firing independently already predict 3.1%, so there is no sign of a hadronic component.

== 4. The BBC signal is not accidental or beam-gas

#fig("fig10_not_accidental_not_beamgas.pdf", w: 84%, [Left: pass fraction against the ZDC coincidence rate. Accidental hits would lower it as the rate rises. None of the six samples shows a significant slope; the largest is 2.1#sym.sigma. These are unlike- minus like-sign counts, so they lie below the fitted values of @eff. Right: beam-gas events also fire only one side, but they would be spread evenly along $z$. Events with one side fired have the same vertex shape as events with neither. The trigger also needs a signal in both ZDCs, and a gas nucleus at rest sends no neutrons to the second one.]) <rate>

== Numbers

#table(columns: (auto, 1fr, 1fr, 1fr), align: (left, center, center, center), inset: 5pt, stroke: 0.4pt,
  [*Veto efficiency*], [*Coherent*], [*Intermediate*], [*Incoherent*],
  [Mode 1, #sym.rho#super[0] fit], [$0.823 plus.minus 0.003$], [$0.757 plus.minus 0.011$], [$0.685 plus.minus 0.015$],
  [Mode 1, #sym.phi], [$0.84 plus.minus 0.06$], [$0.81 plus.minus 0.11$], [$0.662 plus.minus 0.027$],
  [Mode 1, analysis chain], [$0.826 plus.minus 0.004$], [$0.786 plus.minus 0.034$], [$0.653 plus.minus 0.032$],
  [Mode 2, #sym.rho#super[0] fit], [$0.993 plus.minus 0.001$], [$0.978 plus.minus 0.005$], [$0.977 plus.minus 0.007$],
  [Mode 2, #sym.phi], [$1.00_(-0.03)$], [$0.96 plus.minus 0.05$], [$0.971 plus.minus 0.011$],
  [Mode 2, analysis chain], [$0.992 plus.minus 0.001$], [$0.975 plus.minus 0.027$], [$0.955 plus.minus 0.018$],
)

#text(size: 9.5pt)[The #sym.phi values use one sideband ratio for all BBC patterns. The analysis note lets each selection have its own and finds 0.663 (mode 1) and 0.983 (mode 2) for incoherent #sym.phi.]

== Limits of Part 1

- *Mode 1 with its own efficiency agrees with mode 2 on the integrated yield* (incoherent: 0.266 against 0.263 mb). What fails is the flat efficiency. Mode 2 is still the better choice for incoherent #sym.phi: the correction is 2--5% instead of about 50%, it shows no $p_T$ dependence, its efficiency is known to 2% instead of 5%, and it keeps 412 instead of 278 candidates.
- *Mode 2 is not perfectly flat either.* The flat coherent value would still leave the incoherent yield 2--4% low, so each region uses its own mode 2 efficiency.
- *The intermediate loss and the incoherent $p_T$ shape rest on #sym.rho#super[0].* The #sym.phi sample is too small to show either on its own.
- *The #sym.rho#super[0] samples in Figs. #n(<zdc>), #n(<rap>), #n(<struck>) (left), #n(<map>) and #n(<rate>) still contain background.* About 45% of the unlike- minus like-sign pairs in the incoherent region and 30% in the intermediate region are not #sym.rho#super[0], and they may carry part of the trends. The #sym.phi points and the fits with the background removed show the same.
- *The incoherent result includes #sym.phi production with nucleon dissociation.* Mode 2 keeps these events and does not separate them. Mode 1 would remove only the ones that reach a BBC.

#pagebreak()
= Part 2. The $A_2$ modulation with BBC, ZDC and pileup

$A_2 = 2 chevron.l cos 2 Delta phi chevron.r$, where $Delta phi$ is the transverse angle between $bold(p)_1 + bold(p)_2$ and $bold(p)_1 - bold(p)_2$ of the two decay tracks.
In coherent production either nucleus can emit the photon. The interference of the two cases gives $A_2 > 0$ at low $p_T$, and it is stronger at smaller impact parameter $b$.

+ *The #sym.rho#super[0] $A_2$ follows the impact parameter.* The BBC mode changes it by only 0.005. It rises with the number of ZDC neutrons (3#sym.sigma). Pileup #sym.rho#super[0], which need no neutrons and come from larger $b$, have an $A_2$ three times smaller (@ip).
+ *The coherent #sym.phi sample is too small to show $A_2$.* A 3#sym.sigma result needs 13--15 times more #sym.phi (@coh).
+ *The incoherent #sym.phi show no significant $A_2$.* The raw value is negative because of the acceptance. After the correction it is $+0.08 plus.minus 0.08 "(stat.)" plus.minus 0.04 "(syst.)"$ (@inc).

== 5. #sym.rho#super[0]: BBC, ZDC and pileup

The sample is $0.65 < M < 0.90$ GeV/$c^2$, $p_T < 0.06$ GeV/$c$, $|y| < 1$, at least one pion in TOF, like-sign pairs subtracted. The values are raw. The method is checked against STAR: with $|y| < 0.5$ and mode 1 we find $+0.286 plus.minus 0.008$, and the published value is $0.292 plus.minus 0.004 plus.minus 0.004$ (arXiv:2204.01625).

#fig("fig17_a2_bbc_zdc.pdf", w: 84%, [#sym.rho#super[0] $A_2$ for (a) the BBC veto choices, (b) the ZDC signal, (c) triggered events and pileup against $p_T$, (d) the median $b$ of a simple two-source model. The dotted line in (a) and (b) is the mode 2 average.]) <ip>

#table(columns: (1.6fr, auto, auto, auto), align: (left, right, center, center), inset: 5pt, stroke: 0.4pt,
  [*Sample*], [*#sym.rho#super[0]*], [*$A_2$*], [*Fraction with $p_T < 0.02$*],
  [BBC mode 1 (neither side fired)], [45,810], [$+0.288 plus.minus 0.006$], [$0.078 plus.minus 0.001$],
  [BBC mode 2], [55,033], [$+0.293 plus.minus 0.006$], [$0.078 plus.minus 0.001$],
  [only one BBC side fired], [9,223], [$+0.319 plus.minus 0.015$], [$0.076 plus.minus 0.003$],
  [ZDC: one neutron on each side], [4,585], [$+0.248 plus.minus 0.021$], [$0.083 plus.minus 0.004$],
  [ZDC: one, and two or more], [21,714], [$+0.277 plus.minus 0.009$], [$0.082 plus.minus 0.002$],
  [ZDC: two or more on both sides], [28,734], [$+0.313 plus.minus 0.008$], [$0.074 plus.minus 0.002$],
  [pileup, no neutrons required], [6,781], [$+0.100 plus.minus 0.017$], [$0.156 plus.minus 0.004$],
)

*BBC.* Events with one side fired lie 1.9#sym.sigma above events with neither (2.7#sym.sigma for $|y| < 0.5$). Part of this comes from their larger number of neutrons: at the same ZDC class the difference is 1.4#sym.sigma. This is a hint only.

*ZDC.* One neutron gives an ADC near 125, two give 275, and the classes are split at 200. The probability that all three classes share one $A_2$ is 0.1%. The rise survives moving the split to 170 or 230, and pileup left in the TOF-matched sample shifts $A_2$ by less than 0.002. For $|y| < 0.5$ alone, the difference between the first and the last class is 1.7#sym.sigma. The effect is small because the trigger already requires neutrons on both sides: the published median $b$ is 19 fm for one neutron on each side and 18 fm for any number (nucl-th/0205031).

*Pileup.* These #sym.rho#super[0] come from other bunch crossings. They are selected with no TOF hit on either pion and $|V_z + 5 "cm"| > 70$ cm; about 2% of them are in time. Their $A_2$ is more than 10#sym.sigma below that of the triggered events. Three other explanations were tested:
- _Momentum smearing._ Smearing the triggered pairs enough to bring $A_2$ near 0.10 raises the ratio of yields at 0.06--0.10 and below 0.06 GeV/$c$ from 0.42 to above 0.6. The pileup sample has 0.38.
- _The drift shift._ $A_2$ is $0.105 plus.minus 0.028$, $0.075 plus.minus 0.033$ and $0.114 plus.minus 0.029$ for $|V_z + 5 "cm"|$ of 70--90, 90--110 and above 110 cm.
- _The missing TOF hits._ Inside $|V_z + 5 "cm"| < 45$ cm, pairs without TOF were separated with the ZDC vertex. The in-time part has $+0.23 plus.minus 0.04$, the out-of-time part $+0.09 plus.minus 0.07$. The fractions below 0.02 GeV/$c$ are $0.081 plus.minus 0.009$ and $0.147 plus.minus 0.015$, as in the triggered and pileup samples.

*Model.* The intensity is $1 - v J_0 (p_T b) + v J_2 (p_T b) cos 2 Delta phi$, with $v$ from the two photon fluxes, averaged over $b$ with the photon flux, no hadronic overlap and neutron emission probabilities that fall as $1\/b^2$. It gives $+0.106$ for pileup and the right order of the ZDC classes, but its triggered values are 0.07--0.09 too low, because the nuclei are treated as points. It is used for the trend only. ALICE sees the same trend in Pb+Pb: $0.028 plus.minus 0.011$ with no neutrons (49 fm), $0.14 plus.minus 0.04$ with neutrons on one side (22.5 fm) and $0.25 plus.minus 0.06$ on both sides (18 fm) (arXiv:2405.14525, statistical errors).

== 6. Coherent #sym.phi

The #sym.phi values are corrected with MC templates that contain the acceptance and the resolution.
The correction is large even here, because the kaons have only about 0.13 GeV/$c$: a true $A_2$ of 0 would appear as $-0.29$ and a true $+0.29$ as $-0.07$.

#fig("fig15_a2_coherent.pdf", [Coherent region, $|y| < 0.5$, mode 1. (a) #sym.rho#super[0] angle distribution. (b) $A_2$ against $p_T$. (c) The 35 #sym.phi agree with both $A_2 = 0$ and the #sym.rho#super[0] value.]) <coh>

#table(columns: (1.6fr, auto, auto, auto), align: (left, right, center, center), inset: 5pt, stroke: 0.4pt,
  [*#sym.phi selection*], [*#sym.phi*], [*Corrected $A_2$*], [*Expected from #sym.rho#super[0]*],
  [$p_T < 0.06$ GeV/$c$, mode 1], [35], [$+0.18_(-0.32)^(+0.28)$], [0.29],
  [$p_T < 0.10$ GeV/$c$, mode 1], [47], [$+0.14_(-0.27)^(+0.24)$], [0.23],
  [$p_T < 0.10$ GeV/$c$, mode 2], [55], [$+0.26_(-0.24)^(+0.21)$], [0.23],
)

The error cannot be much smaller than $sqrt(2\/N)$, which is 0.21 for 47 #sym.phi, so the number of #sym.phi is the limit. The 47 #sym.phi give $+0.09$ to $+0.15$ for 2 to 18 angle bins or none. A 3#sym.sigma result needs about 450 #sym.phi below 0.06 GeV/$c$ or 650--700 below 0.10. None of the 64 coherent candidates (mode 2) has a kaon in TOF.

== 7. Incoherent #sym.phi

*The raw $A_2$ is acceptance.* When the kaons line up with the #sym.phi $p_T$, one of them is soft and often lost. An MC without interference gives the same negative value as the data (@inc). The correction is $A_2 = (r - w)\/(1 - r w\/2)$, with $r$ the raw value and $w$ the second harmonic of the pair efficiency.

#fig("fig11_a2_incoherent.pdf", w: 74%, [Incoherent #sym.phi. (a) Raw $A_2$ and the MC without interference. (b) Pair efficiency against the angle. (c) Corrected $A_2$; the band is the 0.3--0.9 GeV/$c$ average. (d) Raw and corrected values for different BBC and TOF selections.]) <inc>

*Mixed events are not a safe correction here.* For $0.5 < p_T < 0.9$ GeV/$c$ the MC efficiency gives $+0.07 plus.minus 0.09$ and mixed events from the same $p_T$ bin give $+0.22 plus.minus 0.10$ on the same #sym.phi (@mix). On MC with a true $A_2$ of $+0.03$, mixed events return $+0.16$ without TOF. Kaons from one $p_T$ bin have similar momenta, so mixing rarely makes the soft and hard pairs that line up with the #sym.phi $p_T$.

#fig("fig13_a2_both_methods.png", w: 66%, [The two corrections for $0.5 < p_T < 0.9$ GeV/$c$: (a) raw yield, (b) MC efficiency, (c) mixed events, (d) what each method returns on MC with a true $A_2$ of $+0.03$.]) <mix>

*With both kaons in TOF* 41 #sym.phi remain in this range. The raw value is $-0.50 plus.minus 0.22$ and the MC efficiency gives $+0.14 plus.minus 0.25 "(stat.)" plus.minus 0.11 "(syst.)"$. The MC has no TOF matching, so the matching efficiency is taken from data. Without it the result would be $-0.35$.

== Limits of Part 2

- *The ZDC trend is evidence, not proof.* It is 3#sym.sigma for $|y| < 1$ and weaker for $|y| < 0.5$.
- *The #sym.rho#super[0] values are not corrected for acceptance.* The effect is small at $p_T < 0.06$ GeV/$c$, and the ZDC and BBC classes share the same acceptance.
- *The incoherent correction depends on the #sym.phi polarisation.* With both kaons in TOF this changes the result by 0.06.
