= Event Selection <sec:event_selection>

In photoproduction, both the incoming virtual photon and the Pomeron-like exchange with the target carry no net color charge.
Unlike hadronic Au+Au collisions—which create color strings stretched between the colliding nuclei and fill the detector with hundreds of particles—photoproduction leaves large forward rapidity gaps on one or both sides of the centrally produced $phi.alt$ meson.
Because the `zdcmb` trigger records all mutual-neutron events including hadronic collisions, we isolate exclusive $phi.alt -> K^+ K^-$ photoproduction offline through three event-level requirements:
- a fiducial primary-vertex window around the beam interaction region,
- a forward rapidity-gap veto using the Beam-Beam Counters (BBCs), and
- an exclusivity requirement of exactly two reconstructed primary tracks in the entire TPC event.

== Primary-Vertex Selection

The reconstructed primary vertex locates the collision inside STAR.
Restricting events to the central interaction zone keeps the pair within well-understood TPC geometric acceptance and removes secondary interactions in outer detector structures as well as distant out-of-time pileup vertices.

We require the pair's primary vertex $(V_x, V_y, V_z)$ to satisfy
$ abs(V_z + 5 thin "cm") <= 45 thin "cm", wide V_r <= 5 thin "cm", $ <eq:vz_cut>
where $V_r = sqrt(V_x^2 + V_y^2)$ is the radial distance from the detector axis.
Two features motivate this window:
- *Centering on the luminous region rather than $z = 0$.* The longitudinal collision profile is set by RHIC beam timing rather than the TPC central membrane at $z = 0$. Fits to in-time UPC events place the center of the luminous diamond at $V_z approx -5.4 thin "cm"$ on the east side (@sec:vz_upclike, @sec:vz_pion). Centering the $plus.minus 45 thin "cm"$ window at $V_z = -5 thin "cm"$ (spanning $-50 <= V_z <= 40 thin "cm"$) cuts symmetrically into both tails of the true collision profile and matches the symmetry axis of out-of-time pileup, whose fraction grows rapidly with $abs(V_z + 5 thin "cm")$ and dominates outside this range (@sec:pileup).
- *Radial confinement and fiducial efficiency.* The cut $V_r <= 5 thin "cm"$ removes pathological vertices pushed to the $10 thin "cm"$ outer boundary of the vertex finder (@sec:vz_upclike). Because the ZDC luminosity measurement integrates over the full longitudinal collision diamond without a $V_z$ cut, imposing @eq:vz_cut removes the outer tails of genuine in-time collisions. We measure the fraction of the in-time luminous region contained inside $-50 <= V_z <= 40 thin "cm"$ directly from data as $epsilon_(V_z)$ (@sec:vz_nominal), while the $V_z$-dependent tracking and vertex-finding efficiency *within* that window is accounted for by MC embedding (@sec:mc).

== BBC Forward Veto

The Beam-Beam Counters are annular scintillator arrays mounted on the east and west faces of STAR at $z approx plus.minus 3.7 thin "m"$ from the nominal interaction point.
In Run 19, the inner (small) BBC tiles are active and span $3.3 < abs(eta) < 5.0$, detecting forward charged particles between the TPC acceptance ($abs(eta) lt.tilde 1.5$) and the ZDC beam-rapidity region.

In previous STAR UPC triggers, an online BBC rapidity-gap veto was enforced using the 16 photomultiplier tubes (PMTs) reading out the 18 small tiles on each side.
An individual PMT registers a valid in-time hit when its pulse height and timing satisfy
$ "ADC"_"PMT" > 20 $ <eq:bbc_adc>
and
$ 100 <= "TDC"_"PMT" <= 2300. $ <eq:bbc_tdc>
Summing the ADC values of all qualifying PMTs separately on the East and West sides,
$ S_"East" equiv sum_(e in "hits") "ADC"_e, quad S_"West" equiv sum_(w in "hits") "ADC"_w, $ <eq:bbc_adc_sum>
the standard STAR UPC-Main online veto required both sums to stay at or below 50 ADC counts:
$ S_"East" <= 50 quad and quad S_"West" <= 50. $ <eq:bbc_adc_sum_cut>

Although the `zdcmb` trigger does not apply this veto online, the Level-0 trigger electronics still evaluate both thresholds on every event and store the result in `StTriggerData`.
In the Run-19 trigger cabling, the East and West small-tile activity flags occupy global Data Storage and Manipulation (DSM) bits 17 and 18.
Because the 16-bit word `lastDSM(1)` holds global DSM bits 16--31, we read the two flags from bits 1 and 2 of `lastDSM(1)`:
$ #raw("bbcEast") = (#raw("lastDSM(1)") ">>" 1) thick \& thick 1,
  wide
  #raw("bbcWest") = (#raw("lastDSM(1)") ">>" 2) thick \& thick 1. $ <eq:bbc_dsm_bits>
Here a bit value of `1` means that the small-tile ADC sum on that side exceeded 50 counts ($S > 50$).

From these two bits we define two offline veto modes:
$ "either-side veto:" & quad #raw("bbcEast") = 0 thick "and" thick #raw("bbcWest") = 0, \
  "both-sides veto:" & quad "not" (#raw("bbcEast") = 1 thick "and" thick #raw("bbcWest") = 1). $ <eq:bbc_dsm_veto>
The *either-side veto* reproduces the traditional online UPC rapidity-gap condition, rejecting an event whenever East *or* West fires.
The *both-sides veto* rejects an event only when East *and* West fire simultaneously, thereby retaining events with one-sided forward activity.

We apply the *either-side veto* to the coherent sample ($p_T <= 0.10 thin "GeV"\/c$) and the *both-sides veto* to the intermediate ($0.10 < p_T <= 0.30 thin "GeV"\/c$) and incoherent ($0.30 < p_T < 0.90 thin "GeV"\/c$) samples.
A dedicated study using $rho^0 -> pi^+ pi^-$ events (@sec:bbc_incoh) motivates this split:
- *Forward nuclear breakup fires one BBC side.* In a genuine photoproduction event, electromagnetic or incoherent target breakup into multiple nucleons/fragments often deposits charged fragments into the BBC on the breakup side. This firing probability is independent of the ZDC collision rate (ruling out random pileup) and independent between East and West.
- *Breakup activity grows steeply with pair $p_T$.* An either-side veto removes only 17.4% of coherent $rho^0$ events below $0.10 thin "GeV"\/c$, where $epsilon_"BBC"^"coh" = 0.826 plus.minus 0.004$ is measured precisely (@sec:bbc_coh). Across $0.30 < p_T < 0.90 thin "GeV"\/c$, however, incoherent target breakup causes the either-side veto to discard 35--48% of signal events, requiring a large $p_T$-dependent correction that cannot be fitted reliably bin by bin.
- *Hadronic collisions fire both BBCs together.* Hadronic Au+Au collisions produce particles on both sides simultaneously, whereas in incoherent photoproduction both BBCs fire in coincidence only $(3.8$--$4.5)%$ of the time (consistent with the product of independent East and West breakup probabilities). Switching to the both-sides veto above $0.10 thin "GeV"\/c$ still suppresses two-sided hadronic backgrounds while keeping the signal efficiency high: $epsilon_"BBC"^"int" = 0.975 plus.minus 0.027$ (@sec:bbc_intermediate) and $epsilon_"BBC"^"incoh" = 0.955 plus.minus 0.018$ (@sec:bbc_incoh_eff). Because one-sided forward activity is retained, the intermediate and incoherent cross sections include incoherent photoproduction accompanied by nucleon dissociation.

== Event Multiplicity Selection

To isolate exclusive $phi.alt -> K^+ K^-$ decays in the central barrel, we impose two primary-track multiplicity cuts:
- *Vertex multiplicity:* The reconstructed primary vertex of the candidate pair must have exactly two associated primary tracks (the two kaon candidates themselves).
- *Total event multiplicity:* The entire event must contain no other primary tracks on any additional reconstructed vertex, $N_"prim" = 2$, where $N_"prim"$ sums all primary tracks across every vertex found in the event prior to any track-quality cuts.

Requiring $N_"prim" = 2$ across the whole event is much stricter than requiring a two-track vertex alone: because out-of-time collisions during the $40 thin upright(mu)"s"$ TPC drift window frequently reconstruct as separate vertices elsewhere along $z$, roughly three quarters of two-track vertices passing the BBC veto sit in events with $N_"prim" > 2$ (@tab:coh_cutflow).

Physically, the $N_"prim" = 2$ requirement serves two roles that are treated differently in the corrections:
- First, it *defines* the measurement as exclusive inside the TPC acceptance: inelastic events that produce additional in-time charged tracks alongside the $phi.alt$ in the central barrel are excluded by definition.
- Second, it accidentally rejects genuine exclusive $phi.alt$ events whenever an unrelated out-of-time collision adds primary tracks to the same TPC readout frame. Most of this random pileup loss (~13--14%) is automatically simulated by embedding MC $phi.alt$ decays into real zero-bias TPC frames, and the small residual difference between data and zero-bias embedding is corrected by the scale factor $f_(N_"prim")$ (@sec:nprim).
