= Event Selection <sec:event_selection>

UPCs are characterized by large impact parameters, which strongly suppress direct hadronic interactions between the two nuclei.
In photon-induced vector-meson production, the exchanged photon is colorless and the interaction with the target proceeds through a color-singlet exchange.
Consequently, no color connection is established between the two beam nuclei, suppressing particle production between the centrally produced vector meson and the outgoing nuclear remnants.
This gives rise to large rapidity gaps on either side of the produced $phi.alt$ meson.

We exploit this topology to suppress hadronic Au+Au backgrounds.
The rapidity-gap requirement is implemented through a veto on forward charged-particle activity in the Beam-Beam Counters (BBCs), while the exclusive nature of the final state is further selected using low central-event multiplicity requirements.

== Vertex Selection

The reconstructed primary vertex is used to identify the collision location and to ensure that selected events originate within the nominal STAR interaction region.
Since the geometrical acceptance and tracking performance of the TPC depend on the vertex position, particularly along the beam direction, events reconstructed far from the detector center may exhibit reduced or non-uniform tracking efficiency.
Vertex-quality requirements are therefore applied to define a well-controlled collision region and to suppress poorly reconstructed or non-collision vertices before the remaining event-level selections are imposed.

For this analysis, we require the reconstructed event vertex to satisfy
$ abs(V_z + 5 thin "cm") <= 45 thin "cm", wide V_r <= 5 thin "cm", $ <eq:vz_cut>
where $V_r = sqrt(V_x^2 + V_y^2)$ is the transverse vertex position.
The $V_z$ window, $-50 <= V_z <= 40 thin "cm"$, is centered on the luminous region rather than on the TPC center.
The longitudinal collision point is set by the relative timing of the two beams and does not coincide with the central membrane at $z = 0$: the $V_z$ fits of @sec:vz_upclike and @sec:vz_pion place the center of the luminous region at $mu approx -5.4 thin "cm"$, on the east side.
Writing the requirement as $abs(V_z + 5 thin "cm")$ makes it symmetric about the collision point, so in-time vertices are lost equally in both tails.
The distance from the luminous center is also what sets the out-of-time pileup: pairs from other bunch crossings within the TPC drift time are reconstructed at shifted $V_z$, and their share grows with $abs(V_z + 5 thin "cm")$ until it dominates the two-track sample outside the window (@sec:pileup).
The radial requirement restricts the vertex to the beam region.
The integrated luminosity is determined using the ZDC-based luminosity measurement, whose longitudinal acceptance is not restricted in the same way.
The $V_z$ window therefore introduces a fiducial acceptance: the fraction of in-time vertices inside the window is measured in @sec:vz_nominal, and the $V_z$-dependent vertex reconstruction and tracking efficiency inside it is evaluated with embedding.

== BBC Veto

The BBCs are forward scintillator detectors located on the east and west sides of STAR, approximately $3.7 thin "m"$ from the interaction point.
The small (inner) BBC tiles are available in this dataset and cover the pseudorapidity range $3.3 < abs(eta) < 5.0$.
The BBCs are therefore sensitive to charged-particle production in the forward region.
In this analysis, BBC activity is used as a veto to select the large rapidity gaps characteristic of UPC events and to suppress backgrounds from hadronic Au+Au collisions.

In past STAR UPC triggers, the BBC-veto online trigger was utilized for rapidity gap enforcement with the small BBC tiles.
For each of the 16 PMTs that read the 18 small tiles of a given side, a BBC hit was defined by:
$ "ADC"_"PMT" > 20 $ <eq:bbc_adc>
together with the timing requirement
$ 100 <= "TDC"_"PMT" <= 2300. $ <eq:bbc_tdc>
The qualifying PMT ADC signals (those with a BBC hit) were summed separately in the East and West,
$ S_"East" equiv sum_(e in "hits") "ADC"_e, quad S_"West" equiv sum_(w in "hits") "ADC"_w, $ <eq:bbc_adc_sum>
and the UPC-Main online veto threshold was 50 ADC channels on each side,
$ S_"East" <= 50 quad and quad S_"West" <= 50. $ <eq:bbc_adc_sum_cut>

The zdcmb trigger used in this analysis does not require this veto, but the BBC conditions are still evaluated at Level 0 and recorded with every event.
The online BBC veto decision is obtained directly from the Level-0 trigger information stored in `StTriggerData`.
For the Run-19 trigger configuration, the East and West BBC conditions correspond to global DSM bits 17 and 18, respectively.
Since `lastDSM(1)` contains global trigger bits 16--31, these correspond to bits 1 and 2 of the returned 16-bit word.
The quantities are extracted as
$ #raw("bbcEast") = (#raw("lastDSM(1)") ">>" 1) thick \& thick 1,
  wide
  #raw("bbcWest") = (#raw("lastDSM(1)") ">>" 2) thick \& thick 1. $ <eq:bbc_dsm_bits>
A value of one indicates that the corresponding BBC activity condition fired, i.e. that the small-tile BBC signal exceeded the online veto threshold on that side.

Two vetoes are built from these bits:
$ "either-side veto:" & quad #raw("bbcEast") = 0 thick "and" thick #raw("bbcWest") = 0, \
  "both-sides veto:" & quad "not" (#raw("bbcEast") = 1 thick "and" thick #raw("bbcWest") = 1). $ <eq:bbc_dsm_veto>
The either-side veto is the online UPC requirement applied offline: an event is rejected when either side fired.
The both-sides veto rejects an event only when both sides fired.

The coherent sample uses the either-side veto. The intermediate and incoherent samples use the both-sides veto.
The reason is the origin of the BBC signals in photoproduction events, studied with $rho^0 -> pi^+ pi^-$ in @sec:bbc_incoh:
- a BBC side fires when the nucleus on that side breaks up into many neutrons, independently of the other side and of the collision rate, so the signal comes from the event itself and not from a second collision;
- this loss grows with the pair $p_T$: the either-side veto removes 17% of the $rho^0$ at $p_T < 0.1 thin "GeV"\/c$ and almost half at $0.9 thin "GeV"\/c$, while the both-sides veto removes 1 to 5%;
- a hadronic collision fires both sides together, and no such excess over the product of the two single-side rates is seen.
For the coherent sample the either-side loss is moderate and is measured precisely ($epsilon_"BBC" = 0.826 plus.minus 0.004$, @sec:bbc_coh).
For the incoherent sample it would be a 35% correction known to 5% that cannot be measured in bins of $p_T$; the both-sides veto keeps the rejection of two-sided activity with a correction of 4.5% (@sec:bbc_incoh).
The intermediate sample uses an efficiency measured in its own $p_T$ interval (@sec:bbc_intermediate).
Both samples that accept one-sided activity include $phi.alt$ production accompanied by nucleon dissociation.

== Event Multiplicity Selection

To select events consistent with the exclusive two-track final state of $phi.alt -> K^+ K^-$, an event-multiplicity requirement is applied in addition to the BBC veto.
The corresponding selections are:

- The vertex of the pair must have exactly two primary tracks, the two tracks of the pair.
- The event must contain exactly two primary tracks in total, $N_"prim" = 2$, where $N_"prim"$ counts the primary tracks of all reconstructed vertices of the event, not only those of the pair vertex, with no quality requirement on the tracks.

These requirements select events with a single two-track primary vertex and suppress events containing additional charged-particle activity, as expected from hadronic interactions or pileup.
The second requirement is much stronger than the first: an event with a two-track vertex often has further vertices, and only a quarter of the pairs that pass the BBC veto are in an event with no other primary track (@tab:coh_cutflow).

The requirement on the whole event defines the measured process as exclusive in the TPC: a $phi.alt$ produced together with other charged particles in the acceptance is not part of the signal.
Good events are also lost when an unrelated collision adds primary tracks; this random loss is corrected (@sec:nprim).
