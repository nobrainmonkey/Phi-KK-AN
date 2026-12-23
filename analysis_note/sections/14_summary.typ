#pagebreak(weak: true)
= Summary <sec:summary>

Using the Run-19 STAR Au+Au `zdcmb` dataset at $sqrt(s_(N N)) = 200 thin "GeV"$ ($L_"nominal" = 12.6759 thin upright(mu)"b"^(-1)$) enabled by the full iTPC upgrade, we have measured exclusive $phi.alt -> K^+ K^-$ photoproduction accompanied by mutual forward neutron emission ($X n X n$) at mid-rapidity ($abs(y) < 0.5$, over the Breit-Wigner mass interval $2 m_K <= m <= m_(phi.alt) + 5 Gamma_(phi.alt)$) across three contiguous intervals of pair transverse momentum:
$ sigma_"coh" (p_T <= 0.10 thin "GeV"\/c) &= 1.008 plus.minus 0.168 "(stat)" thin ""^(+0.080)_(-0.079) "(syst)" thin "mb", \
  sigma_"int" (0.10 < p_T <= 0.30 thin "GeV"\/c) &= 0.1480 plus.minus 0.0475 "(stat)" plus.minus 0.0177 "(syst)" thin "mb", \
  sigma_"incoh" (0.30 < p_T < 0.90 thin "GeV"\/c) &= 0.264 plus.minus 0.018 "(stat)" plus.minus 0.020 "(syst)" thin "mb". $
An additional 11.2% normalization uncertainty is common to all three cross sections (@sec:syst_fixed). Differential spectra in $p_T$, $p_T^2$ (13 bins total), and $y$ (coherent and incoherent) are tabulated in @sec:xsec.

A joint 13-point fit to $dif sigma \/ dif p_T^2$ combining a Woods-Saxon nuclear form factor (with low-$p_T$ interference parameters anchored to Run-19 coherent $rho^0$) and an exponential incoherent nucleon spectrum (@sec:joint_fit) yields
$ R_"WS" &= 6.98 plus.minus 0.77 "(stat)" plus.minus 0.79 "(syst)" plus.minus 0.08 thin (c, s) thin "fm", \
  b &= 3.33 plus.minus 0.29 "(stat)" plus.minus 0.24 "(syst)" thin ("GeV"\/c)^(-2). $

- *Integrated precision:* The coherent and intermediate measurements are statistics-limited ($38.7$ and $17.0$ signal pairs; $16.7%$ and $32.1%$ statistical vs. $7.9%$ and $12.0%$ systematic), whereas the incoherent measurement ($319.9$ signal pairs) reaches balanced statistical ($6.9%$) and systematic ($7.7%$) precision. Across all three integrals, the $N_"prim" = 2$ exclusivity scale contributes $4.38%$, joined by yield extraction ($3.3%$, $5.9%$), mass window ($2.2%$, $7.9%$), pileup weighting ($3.1%$, $2.7%$), and radial vertex recalibration ($2.8%$ coherent, $3.9%$ incoherent).
- *Differential precision:* Per-bin systematic uncertainties (@tab:syst_pt) peak at $""^(+20.0)_(-19.9)%$ in the $30$--$50 thin "MeV"\/c$ coherent $p_T$ bin (driven by 2-D vs. unfolded migration treatment), $18.5%$ and $12.1%$ in the two intermediate bins, and $13.4%$ in the highest incoherent $p_T$ bin ($825$--$900 thin "MeV"\/c$, where `nhits25` contributes $9.31%$).

The incoherent spectrum falls more slowly than expected for scattering on an intact proton. The measured shape favours a contribution from nucleon dissociation and is better described by bSat with fluctuating nucleons than with smooth nucleons (@fig:final_incoherent).

After subtracting the fitted incoherent contribution at low $p_T$, we obtain $S_"coh" = 0.312 plus.minus 0.053 "(stat)" plus.minus 0.025 "(syst)" thin ""^(+0.066)_(-0.035) "(reference)"$ relative to the impulse approximation (@fig:final_suppression). The common tracking and luminosity scale adds $plus.minus 0.035$ to $S_"coh"$ (@sec:syst_fixed). After division by the quantum Glauber suppression factor, the $phi.alt$ result is compatible with the trend observed for $J\/psi$.
