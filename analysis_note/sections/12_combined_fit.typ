= Combined Fit of $dif sigma \/ dif p_T^2$ <sec:joint_fit>

We fit the sum of the coherent and incoherent components to all 13 measured points. The intermediate bins constrain the transition between the two components. The fitted fractions in the two outer regions enter their overlap uncertainties (@sec:syst_overlap).

== Model <sec:joint_model>

Writing $t$ for the positive variable $p_T^2 approx abs(t_"physical")$, the fitted function is
$ (dif sigma) / (dif t) = A_"coh" thin abs(F_"WS" (t; R_"WS", a))^2 thin [1 - c thin e^(-t \/ (2 s^2))] + (dif sigma_"incoh") / (dif t). $ <eq:joint_model>

*Coherent part.*
$F_"WS"$ is the form factor of a Woods-Saxon density,
$ rho(r) = rho_0 / (1 + e^((r - R_"WS") \/ a)), wide F_"WS" (t) = (integral r thin rho(r) thin sin(q r) dif r) / (q integral r^2 rho(r) dif r), wide q = sqrt(t) \/ planck c, $ <eq:ws>
normalized to $F_"WS" (0) = 1$ and evaluated numerically.
The half-density radius $R_"WS"$ is free and the diffuseness is fixed, $a = 0.535 thin "fm"$.
$R_"WS"$ is the Woods-Saxon parameter and not an rms radius.

The factor $1 - c thin e^(-t\/(2 s^2))$ describes the suppression of coherent production at very low $p_T$: either nucleus can be the photon source, and the two amplitudes interfere destructively.
The four coherent bins cannot determine $c$ and $s$.
They are fixed to the values measured with coherent $rho^0$ in the same data, $c = 0.914 plus.minus 0.007$ and $s = 20.5 thin "MeV"\/c$ (@sec:mc_shapes), which are also the values with which the coherent embedding is generated.
Setting $c=0$ gives $R_"WS" = 6.03 plus.minus 0.57 thin "fm"$ and $chi^2\/"ndf" = 5.55\/9$. The nominal fit retains the suppression measured with $rho^0$.

*Incoherent part.*
Two shapes are fitted,
$ (dif sigma_"incoh") / (dif t) = A_"inc" thin e^(-b t) wide "(nominal)", wide (dif sigma_"incoh") / (dif t) = A_"inc" / (1 + t \/ Q_0^2)^4 wide "(dipole)". $ <eq:joint_incoh>

*Fit.*
We use the four coherent bins (@tab:xsec_coh), two inclusive intermediate bins (@tab:xsec_mid) and seven incoherent bins (@tab:xsec_incoh). Each enters once. The $chi^2$ uses the diagonal statistical errors. This approximation neglects migration and shared sideband correlations, including the correlation of $+0.226$ between the two intermediate points. The spectrum used for the intermediate response and initial prior comes from the separate 11-point fit to the outer regions (@sec:mc_shape_intermediate). It stays fixed throughout the 13-point fit.

The prediction in each bin is the integral of the model divided by the bin width. This matters near the first minimum of the coherent form factor. In the two intermediate bins the nominal predictions are 2.495 and 1.098 mb/(GeV/$c$)$""^2$. The data differ from these averages by $+0.67$ and $-0.74$ statistical standard deviations.
The free parameters are $A_"coh"$, $R_"WS"$, $A_"inc"$, and $b$ (or $Q_0^2$).

== Results <sec:joint_results>

#figure(
  kind: table,
  table(columns: (1.4fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Exponential (nominal)], [Dipole]),
    table.hline(),
    [$R_"WS"$ [fm]], [$6.980 plus.minus 0.770$], [$7.025 plus.minus 0.736$],
    [Incoherent slope], [$b = 3.33 plus.minus 0.29 thin ("GeV"\/c)^(-2)$], [$Q_0^2 = 0.84 plus.minus 0.10 thin ("GeV"\/c)^2$],
    [$A_"coh"$ [mb/(GeV/$c$)$""^2$]], [$419 plus.minus 103$], [$421 plus.minus 100$],
    [$A_"inc"$ [mb/(GeV/$c$)$""^2$]], [$1.28 plus.minus 0.16$], [$1.52 plus.minus 0.23$],
    [$chi^2\/"ndf"$], [$3.01\/9$], [$4.81\/9$],
    table.hline(),
  ),
  caption: [Results of the combined fit for the two incoherent shapes. Uncertainties are statistical.],
) <tab:joint_fit>

@tab:joint_fit lists the fitted parameters for the two incoherent shapes; @fig:joint_fit shows the fits and @fig:joint_fit_lin the nominal fit on linear scales.
With the exponential incoherent shape,
$ R_"WS" &= 6.98 plus.minus 0.77 "(stat)" plus.minus 0.79 "(syst)" plus.minus 0.08 thin (c, s) thin "fm", \
  b &= 3.33 plus.minus 0.29 "(stat)" plus.minus 0.24 "(syst)" thin ("GeV"\/c)^(-2). $ <eq:joint_result>
The correlations are $+0.787$ between $A_"coh"$ and $R_"WS"$ and $+0.891$ between $A_"inc"$ and $b$. The cross-component correlations are below 0.06 in magnitude.

*Reference fit.* The fit restricted to the eleven outer bins gives $R_"WS"=7.204 plus.minus 0.803 thin "fm"$ and $b=3.395 plus.minus 0.314 thin ("GeV"\/c)^(-2)$ with $chi^2\/"ndf"=1.87\/7$. Adding the two middle bins shifts the radius by $-0.224 thin "fm"$ and the slope by $-0.068 thin ("GeV"\/c)^(-2)$. The fits share eleven measurements, so their uncertainties are correlated.

#figure(image("../../results/combined/output/joint_fit.pdf", width: 100%), caption: [Combined fit of $dif sigma \/ dif p_T^2$ with the exponential (left) and dipole (right) incoherent shape. The bands are the 68% intervals of the fit and of its coherent and incoherent parts (@sec:joint_band).]) <fig:joint_fit>

#figure(image("../../results/combined/output/joint_fit_linear.pdf", width: 100%), caption: [Nominal combined fit on linear scales in the coherent, intermediate and incoherent ranges. The middle panel shows both components on a scale chosen to resolve the data. The fit uses bin averages.]) <fig:joint_fit_lin>

== Uncertainty Band of the Curve <sec:joint_band>

*Statistical band.*
The covariance matrix $V$ of the four free parameters is factored, $V = L L^T$ (Cholesky), and 1000 parameter sets $bold(p) + L bold(z)$ are drawn, with $bold(z)$ a vector of independent standard normal numbers.
The same parameter sets are used at every $p_T^2$.
Every sampled curve is therefore a curve of the model, and the bands of the total, the coherent part, and the incoherent part keep all correlations.
At each $p_T^2$ the band extends from the 16% to the 84% quantile of the sampled curves, so it can be asymmetric.
Near the two intermediate bin centers the band including $c$ and $s$ spans approximately $-38%$ to $+5%$ and $-16%$ to $+5%$ of the central curve. These are pointwise model intervals. The experimental error bars refer to bin averages.

*Uncertainty of $c$ and $s$.*
The two parameters are fixed in the fit but have their own uncertainty: $sigma_c = 0.007$ from the $rho^0$ fit and $sigma_s = 1 thin "MeV"\/c$, the amount by which $s$ moves with the range of the $rho^0$ fit.
The fit is repeated at $c plus.minus sigma_c$ and $s plus.minus sigma_s$, which gives the dependence of every fitted parameter on $c$ and $s$.
$R_"WS"$ moves by $0.01 thin "fm"$ with $c$ and by $0.08 thin "fm"$ with $s$. The combined effect on $b$ is $0.0006 thin ("GeV"\/c)^(-2)$.
In the band every sampled parameter set also receives a random shift of $c$ and $s$ with the corresponding shift of the fitted parameters.
The $plus.minus 0.08 thin "fm"$ on $R_"WS"$ is quoted separately in @eq:joint_result.

The band drawn in the figures is statistical, including $c$ and $s$.
The systematic uncertainty is quoted on $R_"WS"$ and $b$ and is not drawn.

== Systematic Uncertainty of $R_"WS"$ and $b$ <sec:joint_syst>

We perform 31 refits of the exponential model. Each refit keeps all signed bin shifts of a variation together. Common changes act on all applicable regions. The $1.10 thin "GeV"\/c^2$ endpoint and the two-dimensional correction apply only to the outer regions. The $1.15 thin "GeV"\/c^2$ endpoint and the switch of one-dimensional correction apply to all three. We vary the input spectra of the three samples separately and retain the largest parameter shift for that source.

We test the changes of the fitted parameters for the track and PID cuts with the Barlow rule of @sec:syst_rule. For the radial vertex requirement, method, mass-model and input-spectrum tests we take the full shift. For pileup we vary the matching window. The alternative incoherent functional form contributes to the radius only, since $b$ and $Q_0^2$ have different definitions.

The common 4.1% $N_"prim"$ uncertainty changes the normalization. The diagnostic refit without the cut shifts $b$ by $+0.094 thin ("GeV"\/c)^(-2)$ (Barlow ratio 2.75). We retain the normalization assignment and assign no independent shape term from that test. The fitted amplitudes absorb a common scale. Sample-specific efficiency uncertainties enter the cross sections. We do not vary their relative scales independently in the parameter fit.
The result is in @tab:joint_syst, and @fig:joint_variations and @fig:joint_variations_b show the fitted values of every variation.

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.7fr, 0.9fr, 2.2fr), align: (left, right, right, left), stroke: none,
    table.hline(),
    table.header([Source], [$R_"WS"$ [fm]], [$b$ [(GeV/$c$)$""^(-2)$]], [Treatment]),
    table.hline(),
    [$N_"prim" = 2$], [0], [0], [common scale],
    [Vertex $V_r$], [0.722], [0.073], [full difference],
    [Vertex $V_z$], [0], [0], [diagnostic],
    [$N_"hits"$], [0], [0.208], [Barlow],
    [$chi^2_(K K)$], [0], [0.069], [Barlow],
    [$chi^2_(pi pi)$], [0], [0], [Barlow],
    [BBC veto], [0], [0], [efficiency uncertainty],
    [Mass window], [0.217], [0.053], [full difference],
    [Signal shape], [0.005], [0.004], [full difference],
    [Fit range], [0.116], [0.012], [full difference],
    [Yield method], [0.068], [0.049], [full difference],
    [Correction method], [0.166], [0.025], [full difference],
    [Background shape], [0], [0], [covered by $sigma_R$],
    [Pileup window], [0.017], [0.003], [full difference],
    [Generated $p_T$ shape], [0.005], [0.006], [largest shift],
    [Generated $y$ shape], [0], [0], [diagnostic],
    [Incoherent form], [0.045], [--], [dipole versus exponential],
    table.hline(stroke: 0.5pt),
    [*Total*], [*0.785*], [*0.243*], [in quadrature],
    table.hline(),
  )),
  caption: [Systematic uncertainties of $R_"WS"$ and $b$ from refits of every variation.],
) <tab:joint_syst>

The largest contribution to the radius comes from tightening $V_r$ to 3 cm. The pileup map and sideband ratio are recalibrated for that selection (@sec:syst_vr). The 25-hit variation changes $R_"WS"$ by $+1.07 thin "fm"$ with ratio 1.25. It gives the largest contribution to $b$ (ratio 2.28). The tighter kaon selection also contributes to $b$ (ratio 2.26).

#figure(image("../../plots/systematics/fit_variations_R.pdf", width: 81%), caption: [Radius from each refit. The line and band show the nominal value and statistical error. A single label applies to all three regions. Triplets follow increasing $p_T$, with a dash for the nominal selection.]) <fig:joint_variations>

#figure(image("../../plots/systematics/fit_variations_b.pdf", width: 81%), caption: [Same as @fig:joint_variations for the incoherent slope $b$.]) <fig:joint_variations_b>

== Production Fractions in the Outer Regions <sec:joint_overlap>

The fitted components give the fraction of each sample that belongs to the other process: in a coherent bin the integral of the incoherent part over the integral of the total, and in an incoherent bin the integral of the coherent part over the total (@tab:overlap).

#figure(
  kind: table,
  table(columns: (2fr, 1.3fr, 1.3fr), align: (left, center, center), stroke: none,
    table.hline(),
    table.header([], [Exponential], [Dipole]),
    table.hline(),
    [Incoherent part in the coherent sample], [1.22%], [1.45%],
    [#h(1em) per coherent $p_T$ bin], [0.81, 0.58, 0.84, 2.60%], [0.95, 0.69, 1.00, 3.11%],
    [Coherent part in the incoherent sample], [0.220%], [0.226%],
    [#h(1em) first incoherent $p_T$ bin], [0.669%], [0.668%],
    table.hline(),
  ),
  caption: [Contribution of the other process to each sample, from the combined fit.],
) <tab:overlap>

The larger of the two shapes is used as a one-sided systematic uncertainty per $p_T$ bin (@sec:syst_overlap).

== Limits of the Fit

- $c$ and $s$ are taken from $rho^0$ and are not measured with $phi.alt$.
- The transverse momentum of the photon is not folded into the coherent shape, so $R_"WS"$ is an effective size of the source and not a direct measurement of the nuclear radius.
- The diffuseness $a$ is fixed.
- The two intermediate bins integrate over the first minimum. Their widths limit sensitivity to its position and depth.
