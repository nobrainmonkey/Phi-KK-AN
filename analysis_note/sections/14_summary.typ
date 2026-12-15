#pagebreak(weak: true)
= Summary and Open Points <sec:summary>

Using the Run-19 STAR Au+Au `zdcmb` dataset at $sqrt(s_(N N)) = 200 thin "GeV"$ ($L_"nominal" = 12.6759 thin upright(mu)"b"^(-1)$) enabled by the full iTPC upgrade, we have measured exclusive $phi.alt -> K^+ K^-$ photoproduction accompanied by mutual forward neutron emission ($X n X n$) at mid-rapidity ($abs(y) < 0.5$, over the Breit-Wigner mass interval $2 m_K <= m <= m_(phi.alt) + 5 Gamma_(phi.alt)$) across three contiguous intervals of pair transverse momentum:
$ sigma_"coh" (p_T <= 0.10 thin "GeV"\/c) &= 1.006 plus.minus 0.168 "(stat)" thin ""^(+0.078)_(-0.077) "(syst)" thin "mb", \
  sigma_"int" (0.10 < p_T <= 0.30 thin "GeV"\/c) &= 0.1476 plus.minus 0.0473 "(stat)" plus.minus 0.0175 "(syst)" thin "mb", \
  sigma_"incoh" (0.30 < p_T < 0.90 thin "GeV"\/c) &= 0.263 plus.minus 0.018 "(stat)" plus.minus 0.020 "(syst)" thin "mb". $
Differential spectra in $p_T$, $p_T^2$ (13 bins total), and $y$ (coherent and incoherent) are tabulated in @sec:xsec.

A joint 13-point fit to $dif sigma \/ dif p_T^2$ combining a Woods-Saxon nuclear form factor (with low-$p_T$ interference parameters anchored to Run-19 coherent $rho^0$) and an exponential incoherent nucleon spectrum (@sec:joint_fit) yields
$ R_"WS" &= 6.98 plus.minus 0.77 "(stat)" plus.minus 0.79 "(syst)" plus.minus 0.08 thin (c, s) thin "fm", \
  b &= 3.33 plus.minus 0.29 "(stat)" plus.minus 0.24 "(syst)" thin ("GeV"\/c)^(-2), $
while comparison with the bSat dipole model at $W_(gamma N) = 14.3 thin "GeV"$ (@sec:theory) places the measured coherent and incoherent integrated cross sections $22%$ ($1.0 sigma$) and $28%$ ($approx 2.1 sigma$) above the model curves.

- *Integrated precision:* The coherent and intermediate measurements are statistics-limited ($38.7$ and $17.0$ signal pairs; $16.7%$ and $32.1%$ statistical vs. $7.8%$ and $11.9%$ systematic), whereas the incoherent measurement ($319.9$ signal pairs) reaches balanced statistical ($6.9%$) and systematic ($7.5%$) precision. Across all three integrals, the $N_"prim" = 2$ exclusivity scale contributes $4.1%$, joined by yield extraction ($3.3%$, $5.9%$), mass window ($2.2%$, $7.9%$), pileup weighting ($3.1%$, $2.7%$), and radial vertex recalibration ($2.8%$ coherent, $3.9%$ incoherent).
- *Differential precision:* Per-bin systematic uncertainties (@tab:syst_pt) peak at $""^(+19.9)_(-19.8)%$ in the $30$--$50 thin "MeV"\/c$ coherent $p_T$ bin (driven by 2-D vs. unfolded migration treatment), $18.5%$ and $12.0%$ in the two intermediate bins, and $13.3%$ in the highest incoherent $p_T$ bin ($825$--$900 thin "MeV"\/c$, where `nhits25` contributes $9.31%$).

== Open Items <sec:open_points>

- *External global STAR scale uncertainties:* Standard Run-19 global tracking-efficiency (especially for $100$--$200 thin "MeV"\/c$ iTPC kaons) and ZDC luminosity uncertainties remain to be added to the final publication budget.
- *BBC veto alignment in $f_(N_"prim")$ data control:* Because the skimmed coherent $rho^0$ control tuple enforces the either-side BBC veto, all three regions share $1 - ell_"data" = 0.8592$ while only $ell_"emb"$ switches to the both-sides veto in the intermediate and incoherent chains (@sec:nprim; covered within the $4.1%$ full cut-removal systematic).
- *Intermediate diagnostic features:* In the intermediate $rho^0$ BBC efficiency fit, sparse rejected counts push $Gamma_rho$ against its $220 thin "MeV"\/c^2$ upper bound without biasing the signal yield (@sec:bbc_intermediate); in the unweighted-efficiency intermediate $phi.alt$ $V_z$ diagnostic, a single downward Poisson bin ($-20 <= V_z < -10 thin "cm"$) drives $chi^2\/"ndf" = 25.1\/8$ (@sec:pileup_closure).
- *Incoherent nucleon dissociation:* Retaining one-sided BBC activity above $0.10 thin "GeV"\/c$ includes incoherent $phi.alt$ production accompanied by target nucleon dissociation without separating elastic-nucleon from dissociative-nucleon channels.
- *Off-diagonal statistical covariances:* While $sigma_"int"$ uses the full $2 times 2$ covariance, both $sigma_"coh"$ and the 13-point $dif sigma \/ dif p_T^2$ fit use diagonal bin errors (neglecting unfolding migration covariances and inter-bin shared-$R$ off-diagonal terms in the fit, @sec:joint_model).
- *bSat theory documentation:* Literature citations for the private-communication bSat curves and explicit confirmation that the coherent theory curve includes the $X n X n$ mutual-neutron flux condition are pending (@sec:theory).
- *Generated rapidity profile and polarization:* MC embedding assumes a flat rapidity distribution across $abs(y) < 0.5$ (unconstrained by current data statistics, @sec:syst_generated) and SCHC $sin^2 theta$ transverse polarization (@sec:syst_fixed).
- *Relative region normalizations in the 13-point fit:* In the parameter refits (@sec:joint_syst), `vr3` dominates the assigned $R_"WS"$ systematic ($0.722 thin "fm"$, while `nhits25` shifts $R_"WS"$ by $+1.07 thin "fm"$ at grey-zone ratio $1.25$), and independent region-to-region $epsilon_"BBC"$ scale uncertainties are not varied separately across the three $p_T$ intervals.
