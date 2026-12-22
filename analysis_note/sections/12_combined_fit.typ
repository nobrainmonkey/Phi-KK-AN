= Combined 13-Point Fit of $dif sigma \/ dif p_T^2$ <sec:joint_fit>

To characterize the nuclear coherent form factor and nucleon incoherent slope simultaneously across the full momentum range $0 <= p_T < 0.90 thin "GeV"\/c$, we fit the sum of coherent and incoherent cross-section models jointly to all *13 measured $dif sigma \/ dif p_T^2$ points*: the 4 coherent bins (@tab:xsec_coh), 2 inclusive intermediate bins (@tab:xsec_mid), and 7 incoherent bins (@tab:xsec_incoh).
Including the two intermediate bins anchors the diffractive transition between $0.01$ and $0.09 thin ("GeV"\/c)^2$, while the fitted sub-components determine the cross-boundary overlap uncertainties assigned in the coherent and incoherent regions (@sec:syst_overlap).

== Two-Component Model and Bin-Integrated Fitting <sec:joint_model>

Writing $t equiv p_T^2 approx abs(t_"min" - t_"phys")$ for squared transverse momentum, we parameterize the total differential cross section as
$ (dif sigma) / (dif t) = A_"coh" thin abs(F_"WS" (t; R_"WS", a))^2 thin [1 - c thin e^(-t \/ (2 s^2))] + (dif sigma_"incoh") / (dif t). $ <eq:joint_model>

- *Coherent nuclear form factor:* $F_"WS" (t; R_"WS", a)$ is the normalized Fourier--Bessel transform ($F_"WS" (0) = 1$, integrated numerically) of a spherical Woods-Saxon nuclear density profile:
  $ rho(r) = rho_0 / (1 + e^((r - R_"WS") \/ a)), wide F_"WS" (t) = (integral_0^infinity r thin rho(r) thin sin(kappa r) dif r) / (kappa integral_0^infinity r^2 rho(r) dif r), wide kappa = sqrt(t) / (planck c). $ <eq:ws>
  Here the skin diffuseness is fixed to the standard gold value $a = 0.535 thin "fm"$, while the Woods-Saxon half-density radius $R_"WS"$ (distinct from the nuclear RMS radius) and forward scale $A_"coh"$ float freely.
- *Low-$p_T$ destructive interference:* Because either gold nucleus can emit the photon while the other acts as target, and negative-parity vector-meson amplitudes from the two oppositely moving nuclei carry opposite signs as $p_T -> 0$, coherent production is suppressed at very small $t$ by $1 - c thin e^(-t \/ (2 s^2))$. Because four coherent bins cannot constrain $(c, s)$ independently, we fix them to our Run-19 coherent $rho^0$ measurement, $c = 0.914 plus.minus 0.007$ and $s = 20.5 thin "MeV"\/c$ (@sec:mc_shape_coh). (Omitting interference by setting $c = 0$ degrades $chi^2\/"ndf"$ from $3.01\/9$ to $5.55\/9$ and pulls $R_"WS"$ down to $6.03 plus.minus 0.57 thin "fm"$ because an unsuppressed peak mimics a broader momentum slope.)
- *Incoherent nucleon component:* We fit two standard functional forms for nucleon scattering:
  $ (dif sigma_"incoh") / (dif t) = A_"incoh" thin e^(-b t) wide "(nominal exponential)", wide (dif sigma_"incoh") / (dif t) = A_"incoh" / (1 + t \/ Q_0^2)^4 wide "(dipole)". $ <eq:joint_incoh>
- *Bin-averaged $chi^2$ minimization:* In every bin $[t_"low", t_"high"]$, the data point is compared against the *exact bin-averaged integral* $1 \/ (t_"high" - t_"low") integral_(t_"low")^(t_"high") (dif sigma \/ dif t) thin dif t$ rather than the midpoint value—essential near the sharp first Woods-Saxon diffractive minimum inside $(0.01, 0.09] thin ("GeV"\/c)^2$. Four parameters float freely: $(A_"coh", R_"WS", A_"incoh", b)$ (or $Q_0^2$). The fit minimizes $chi^2$ using diagonal statistical errors on the 13 points (neglecting unfolding and shared-$R$ off-diagonal covariances, including the $+0.226$ intermediate correlation), while holding the 11-point intermediate unfolding prior (@sec:mc_shape_intermediate) strictly fixed to prevent circularity.

== Fit Parameters and Comparison with the 11-Point Reference <sec:joint_results>

@tab:joint_fit lists the 13-point fit parameters for both incoherent parameterizations, and @fig:joint_fit and @fig:joint_fit_lin display the fitted curves on logarithmic and linear scales.
Both models yield an excellent fit ($chi^2\/"ndf" = 3.01\/9$ exponential, $4.81\/9$ dipole); in the two intermediate bins, the nominal bin-averaged predictions ($2.502$ and $1.101 thin "mb"/("GeV"\/c)^2$) agree with the measured cross sections within $+0.67$ and $-0.74$ statistical standard deviations.

#figure(
  kind: table,
  table(columns: (1.4fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Parameter], [Exponential (nominal)], [Dipole]),
    table.hline(),
    [$R_"WS"$ [fm]], [$6.980 plus.minus 0.770$], [$7.025 plus.minus 0.736$],
    [Incoherent shape], [$b = 3.33 plus.minus 0.29 thin ("GeV"\/c)^(-2)$], [$Q_0^2 = 0.84 plus.minus 0.10 thin ("GeV"\/c)^2$],
    [$A_"coh"$ [mb/(GeV/$c$)$""^2$]], [$419 plus.minus 103$], [$422 plus.minus 100$],
    [$A_"incoh"$ [mb/(GeV/$c$)$""^2$]], [$1.28 plus.minus 0.16$], [$1.52 plus.minus 0.23$],
    [$chi^2\/"ndf"$], [$3.01\/9$], [$4.81\/9$],
    table.hline(),
  ),
  caption: [Parameters of the 13-point combined fit to $dif sigma \/ dif p_T^2$ for exponential and dipole incoherent forms (statistical uncertainties only).],
) <tab:joint_fit>

Including systematic (@sec:joint_syst) and interference-parameter (@sec:joint_band) uncertainties, the nominal exponential fit gives
$ R_"WS" &= 6.98 plus.minus 0.77 "(stat)" plus.minus 0.79 "(syst)" plus.minus 0.08 thin (c, s) thin "fm", \
  b &= 3.33 plus.minus 0.29 "(stat)" plus.minus 0.24 "(syst)" thin ("GeV"\/c)^(-2). $ <eq:joint_result>
Within each component, scale and slope correlate strongly ($rho(A_"coh", R_"WS") = +0.787$, $rho(A_"incoh", b) = +0.891$), whereas cross-component correlations between coherent and incoherent parameters are below $0.06$.

*Comparison with the frozen 11-point outer-region fit:* The frozen reference used to construct the intermediate prior gives $R_"WS" = 7.204 plus.minus 0.803 thin "fm"$ and $b = 3.395 plus.minus 0.314 thin ("GeV"\/c)^(-2)$ ($chi^2\/"ndf" = 1.87\/7$); relative to that reference, the current 13-point fit shifts $R_"WS"$ by $-0.224 thin "fm"$ and $b$ by $-0.068 thin ("GeV"\/c)^(-2)$ while tightening both statistical errors.

#figure(image("../../results/combined/output/joint_fit.pdf", width: 100%), caption: [Combined 13-point fit to $dif sigma \/ dif p_T^2$ using the nominal exponential (left) and alternative dipole (right) incoherent models, showing total, coherent, and incoherent curves with 68% statistical+$(c,s)$ bands (@sec:joint_band).]) <fig:joint_fit>

#figure(image("../../results/combined/output/joint_fit_linear.pdf", width: 100%), caption: [Nominal 13-point combined fit on linear vertical scales across the coherent, intermediate, and incoherent regions (left to right; fit minimizes bin averages).]) <fig:joint_fit_lin>

== Construction of the 68% Uncertainty Band <sec:joint_band>

To propagate non-linear form-factor correlations into the plotted curves without linearizing near the diffractive zero:
- *Cholesky parameter sampling:* We factor the $4 times 4$ fit covariance matrix as $V = L L^T$ and draw $1,000$ correlated parameter vectors $bold(p) + L bold(z)$ ($bold(z) tilde.op cal(N)(bold(0), I)$), evaluating every sampled curve across the entire $t$ grid so total, coherent, and incoherent bands preserve exact parameter correlations.
- *Propagation of $(c, s)$ uncertainties:* Refitting at $c plus.minus 0.007$ (from the $rho^0$ fit) and $s plus.minus 1.0 thin "MeV"\/c$ (from varying the $rho^0$ fit range) shifts $R_"WS"$ by $0.01$ and $0.08 thin "fm"$ (quoted separately as $plus.minus 0.08 thin "fm"$ in @eq:joint_result) and $b$ by $0.0006 thin ("GeV"\/c)^(-2)$. Each of the $1,000$ draws receives Gaussian perturbations in $(c, s)$ together with their induced parameter shifts, and the plotted band spans the pointwise 16th--84th percentiles (spanning e.g. $-38%$ to $+5%$ and $-16%$ to $+5%$ of the pointwise curve near the two intermediate bin centers; systematic errors on $R_"WS"$ and $b$ are quoted numerically rather than drawn).

== Systematic Uncertainties on $R_"WS"$ and $b$ <sec:joint_syst>

Because point-by-point envelope boxes carry no inter-bin sign information, we evaluate systematic errors on $R_"WS"$ and $b$ by performing *31 full refits* of the exponential model to complete signed variation spectra (@tab:joint_syst, @fig:joint_variations, @fig:joint_variations_b):
- Shared variations (`vr3`, `vz35`, `vz100`, `nhits15`, `nhits25`, `mass_narrow`, `mass_wide`, `signal_template`, `fitmax115`, `pileup_window15`, `pileup_window25`, `@yield`, `@correction`) shift all three regions simultaneously, whereas `fitmax110` and `@correction2d` act on the coherent and incoherent regions, and region-specific PID or $w_(p_T)$ priors vary per applicable region.
- Parameter shifts from track-hit and PID cut variations undergo the Barlow test (@sec:syst_rule); `vr3`, mass-model, method, pileup-window, and $w_(p_T)$ shifts enter at full magnitude; and switching from exponential to dipole contributes $0.045 thin "fm"$ to $R_"WS"$.
- Pure global normalization terms (such as the common $4.38%$ $N_"prim"$ scale, $cal(B)$, and luminosity) are absorbed into $A_"coh"$ and $A_"incoh"$ without altering $R_"WS"$ or $b$ (a diagnostic `no_nprim2` refit shifts $b$ by $+0.094 thin ("GeV"\/c)^(-2)$ at ratio $2.74$, which is not double-counted on top of the normalization assignment; independent region-to-region $epsilon_"BBC"$ scale shifts are not varied in the shape fit, @sec:open_points).

Tightening $V_r <= 3 thin "cm"$ dominates the systematic uncertainty on $R_"WS"$ ($0.722 thin "fm"$ out of $0.786 thin "fm"$ total; `nhits25` shifts $R_"WS"$ by $+1.07 thin "fm"$ at grey-zone Barlow ratio $1.25$), while `nhits25` ($0.208$, ratio $2.28$) and `chi2kk8` ($0.069$, ratio $2.26$) lead the systematic uncertainty on $b$ ($0.243 thin ("GeV"\/c)^(-2)$ total).

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.7fr, 0.9fr, 2.2fr), align: (left, right, right, left), stroke: none,
    table.hline(),
    table.header([Source], [$R_"WS"$ [fm]], [$b$ [(GeV/$c$)$""^(-2)$]], [Treatment in 13-point refit]),
    table.hline(),
    [$N_"prim" = 2$], [0], [0], [common normalization absorbed by amplitudes],
    [Radial vertex $V_r$], [0.722], [0.073], [full shift (`vr3` across all regions)],
    [Longitudinal vertex $V_z$], [0], [0], [diagnostic check],
    [Track hits $N_"hits"$], [0], [0.208], [Barlow test (`nhits25` fails on $b$)],
    [Kaon PID $chi^2_(K K)$], [0], [0.069], [Barlow test (`chi2kk8` fails on $b$)],
    [Pion rejection $chi^2_(pi pi)$], [0], [0], [Barlow test],
    [BBC veto mode], [0], [0], [covered by $epsilon_"BBC"$],
    [Signal mass window], [0.217], [0.053], [full difference],
    [Signal line shape], [0.005], [0.004], [full difference],
    [Mass fit range], [0.117], [0.012], [full difference],
    [Yield extraction method], [0.068], [0.049], [full difference],
    [Migration/efficiency method], [0.167], [0.025], [full difference],
    [Background functional form], [0], [0], [covered by statistical $sigma_R$],
    [Pileup ZDC window], [0.017], [0.003], [full difference ($1.5 sigma, 2.5 sigma$)],
    [Generated $p_T$ shape], [0.005], [0.006], [largest shift across regional priors],
    [Generated $y$ shape], [0], [0], [diagnostic check],
    [Incoherent functional form], [0.045], [--], [dipole vs. exponential fit],
    table.hline(stroke: 0.5pt),
    [*Total systematic*], [*0.786*], [*0.243*], [in quadrature],
    table.hline(),
  )),
  caption: [Systematic uncertainty budget for $R_"WS"$ and $b$ from 31 signed-spectrum refits.],
) <tab:joint_syst>

#figure(image("../../plots/systematics/fit_variations_R.pdf", width: 81%), caption: [Fitted Woods-Saxon radius $R_"WS"$ across all 31 systematic refits compared with the nominal value and $plus.minus 1 sigma$ statistical band. Variations applied identically across all three regions carry a single row label; region-specific variations are labeled `coherent / intermediate / incoherent`, with `-` indicating a region held at nominal.]) <fig:joint_variations>

#figure(image("../../plots/systematics/fit_variations_b.pdf", width: 81%), caption: [Same as @fig:joint_variations for the fitted incoherent slope $b$.]) <fig:joint_variations_b>

== Cross-Region Coherent and Incoherent Admixture <sec:joint_overlap>

Integrating the decomposed coherent and incoherent curves inside each outer region quantifies how much incoherent production leaks into $p_T <= 0.10 thin "GeV"\/c$ and how much higher-order coherent diffraction extends into $0.30 < p_T < 0.90 thin "GeV"\/c$ (@tab:overlap).
Taking the larger of the exponential and dipole predictions per bin defines the one-sided downward overlap systematics in @sec:syst_overlap ($-1.45%$ on $sigma_"coh"$ and $-0.23%$ on $sigma_"incoh"$).

#figure(
  kind: table,
  table(columns: (2fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([Admixture fraction], [Exponential fit], [Dipole fit]),
    table.hline(),
    [Incoherent share inside coherent sample ($p_T <= 0.10$)], [1.22%], [1.45%],
    [#h(1em) across the 4 coherent $p_T$ bins], [0.81, 0.58, 0.84, 2.60%], [0.95, 0.69, 1.00, 3.11%],
    [Coherent share inside incoherent sample ($0.30 < p_T < 0.90$)], [0.220%], [0.225%],
    [#h(1em) inside first incoherent $p_T$ bin ($0.300$--$0.425$)], [0.668%], [0.667%],
    table.hline(),
  ),
  caption: [Fractional contribution of the subdominant production mechanism inside the coherent and incoherent regions from the 13-point combined fit.],
) <tab:overlap>

== Physical Caveats of the Phenomenological Fit

When interpreting $R_"WS"$ and $b$ from @eq:joint_result, four model simplifications should be kept in mind:
- The low-$p_T$ interference parameters $(c, s)$ are anchored to Run-19 coherent $rho^0$ rather than fitted directly to $phi.alt$.
- Incoming virtual-photon transverse momentum is not deconvolved separately from $F_"WS" (t)$, so $R_"WS"$ represents an *effective interaction radius* (convolving gold nuclear matter density, finite $s overline(s)$ dipole size, and photon $k_T$) rather than a bare point-nucleon radius.
- The Woods-Saxon surface diffuseness is fixed at $a = 0.535 thin "fm"$.
- Because the two intermediate bins span $Delta(p_T^2) = 0.03$ and $0.05 thin ("GeV"\/c)^2$, they constrain the integrated cross section across the first diffractive dip rather than resolving its exact pointwise depth.
