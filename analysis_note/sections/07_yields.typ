= Signal Extraction <sec:yields>

In each kinematic bin, the raw signal yield $S$ is defined as the number of in-time $phi.alt -> K^+ K^-$ decays inside the signal mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ after subtracting the non-resonant continuum background.
Every candidate pair enters with its per-pair pileup weight $w$ (@eq:pileup_weight), and we write $W$ for sums of pileup weights ($W_"win" = sum_(i in "win") w_i$ inside the signal window and $W_"out" = sum_(i in "out") w_i$ outside the window within the fit range $2 m_K < M_(K K) < 1.20 thin "GeV"\/c^2$).

== Kinematic Binning

Differential yields are extracted across 13 contiguous $p_T$ bins at $abs(y) < 0.5$, plus rapidity bins in the coherent and incoherent regions:
- *Coherent ($p_T <= 0.10 thin "GeV"\/c$):* four $p_T$ bins with edges $0, 0.030, 0.050, 0.065, 0.100 thin "GeV"\/c$ (equivalently $0, 30, 50, 65, 100 thin "MeV"\/c$), and three $y$ bins with edges $-0.50, -0.25, 0.25, 0.50$.
- *Intermediate ($0.10 < p_T <= 0.30 thin "GeV"\/c$):* two $p_T$ bins, $(0.10, 0.20]$ and $(0.20, 0.30] thin "GeV"\/c$, integrated over $abs(y) < 0.5$ (no separate $y$ binning due to sample size).
- *Incoherent ($0.30 < p_T < 0.90 thin "GeV"\/c$):* seven $p_T$ bins with edges $0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900 thin "GeV"\/c$, and five $y$ bins of width $0.20$ spanning $[-0.50, 0.50)$.
(Standard ROOT histograms in the coherent and incoherent chains use half-open intervals $[p_(T,"low"), p_(T,"high"))$, while the intermediate chain uses $(p_(T,"low"), p_(T,"high")]$; in practice, zero candidates in data or embedding lie on the exact floating-point boundary values $0.10$, $0.20$, or $0.30 thin "GeV"\/c$.)

== Extraction Strategy: Global Sideband Ratio vs. Per-Bin Fits

We extract yields using two complementary methods on the exact same weighted ULS events:
+ *Nominal method — 2-D cell sideband subtraction with a global ratio $R$ (@sec:yield_sideband):* We fit the integrated $M_(K K)$ spectrum of each region once (@sec:yield_fit) to determine the ratio $R = B_"win" \/ B_"out"$ of background inside the signal window to background in the outer mass sideband, then compute $S = W_"win" - R thin W_"out"$ in every $(y, p_T)$ cell and sum over the orthogonal axis.
+ *Systematic cross-check — 1-D invariant-mass fits per bin (@sec:yield_binfit):* We fit the mass spectrum in each 1-D $p_T$ or $y$ bin directly with signal peak parameters and background shape fixed to the region-integrated fit, leaving only signal and background normalizations free. The difference between the two methods defines the yield-method systematic uncertainty (@sec:syst_method).

Why choose global sideband subtraction as nominal rather than per-bin mass fits?
With only $7$--$18$ signal pairs per coherent or intermediate bin, an unconstrained fit in a single bin cannot determine the background shape; even with the shape fixed to the integrated spectrum, a bin fit simply estimates the background normalization from the handful of sideband pairs in that bin.
Global sideband subtraction makes that identical uniform-shape assumption transparently while avoiding likelihood minimization pathologies in nearly empty histograms, guaranteeing that differential yields sum *identically* to the integrated yield, and working cleanly inside two-dimensional $(y, p_T)$ cells where fits cannot converge.

Like-sign pairs are *not* subtracted prior to fitting: the LS distributions are smooth and featureless across mass, with 0, 0, and 9 raw LS pairs inside the coherent, intermediate, and incoherent signal windows (@fig:yield_ls_coh, @fig:yield_ls_incoh), and all smooth continuum backgrounds in the ULS spectrum are removed directly by $R thin W_"out"$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_mass_ls_coherent.pdf", width: 100%), caption: [Pileup-weighted ULS and LS invariant-mass spectra of coherent candidates.]) <fig:yield_ls_coh>],
  [#figure(image("../../plots/yields/yield_mass_ls_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_ls_coh for incoherent candidates.]) <fig:yield_ls_incoh>],
)

== Integrated Invariant-Mass Fits <sec:yield_fit>

For each $p_T$ region, we fit the pileup-weighted ULS invariant-mass spectrum across $2 m_K < M_(K K) < 1.20 thin "GeV"\/c^2$ (using 40 equal bins for the coherent and intermediate samples and 140 bins for the incoherent sample) with a signal-plus-background model:
$ f(M_(K K)) = N_"sig" thin V(M_(K K) - M_(phi.alt); sigma, Gamma_(phi.alt)) + B(q), wide q = M_(K K) - 2 m_K. $ <eq:mass_model>
Here $V$ is a unit-area Voigtian profile—the convolution of a relativistic Breit-Wigner of fixed natural width $Gamma_(phi.alt) = 4.249 thin "MeV"\/c^2$ with a Gaussian detector resolution of width $sigma$—and the free signal parameters are the total signal integral $N_"sig"$, peak position $M_(phi.alt)$, and resolution $sigma$.
Because entries carry non-unit pileup weights $w$, we perform a weighted binned maximum-likelihood fit with $f(M_(K K))$ integrated across each mass bin.
Goodness of fit is reported via the Baker--Cousins likelihood-ratio statistic, $chi^2 = 2 sum_k [f_k - n_k + n_k ln(n_k \/ f_k)]$ summed over all bins (including empty bins, where $n_k ln(n_k\/f_k) -> 0$), with degrees of freedom equal to the number of mass bins minus free parameters.

To test sensitivity to the continuum shape as a function of mass above threshold $q = M_(K K) - 2 m_K$, we evaluate four parameterizations:
$ B(q) = B_0 thin q^a e^(-b q) wide "(nominal)", wide B_0 thin q^a, wide B_0 (1 + a q), wide B_0 sqrt(q) thin (1 + a q). $ <eq:bkg_shapes>
The empirical threshold-times-exponential form $B_0 thin q^a e^(-b q)$ serves as nominal across all three regions.
The fourth form, $B_0 sqrt(q) (1 + a q)$, fixes the threshold turn-on to bare $S$-wave two-kaon phase space ($sqrt(q)$).
That phase-space form is physically valid in the intermediate and incoherent regions, where kaons near threshold already carry sufficient parent boost to reconstruct in the TPC; in the coherent region, however, near-threshold daughters at $p_T <= 0.10 thin "GeV"\/c$ fall below the TPC tracking threshold, suppressing the reconstructed turn-on to $q^a$ with $a approx 1.9$ and degrading the $sqrt(q)$ fit (@tab:yield_fits, @sec:syst_bkg).

@fig:yield_fit_coh and @fig:yield_fit_incoh display the nominal fits in the coherent and incoherent regions, @fig:yield_shapes_coh and @fig:yield_shapes_incoh compare the four background curves against the sideband data, and @tab:yield_fits lists the numerical fit results.
(The intermediate-region fit is presented in @sec:yield_intermediate.)
Notably, the fitted coherent peak sits at $M_(phi.alt) = 1018.1 thin "MeV"\/c^2$ with resolution $sigma = 4.4 thin "MeV"\/c^2$—shifted $1.5 thin "MeV"\/c^2$ below the incoherent peak ($1019.6 thin "MeV"\/c^2$, $sigma = 1.8 thin "MeV"\/c^2$).
As verified with MC embedding in @sec:mc_validation, this downward shift and broader width arise naturally from $dif E slash dif x$ energy loss of very slow coherent kaons in the beam pipe and inner TPC material.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_mass_fit_coherent.pdf", width: 100%), caption: [Pileup-weighted coherent $M_(K K)$ spectrum with nominal Voigtian-plus-$q^a e^(-b q)$ fit; vertical dashed lines mark the $1.00$--$1.04 thin "GeV"\/c^2$ signal window.]) <fig:yield_fit_coh>],
  [#figure(image("../../plots/yields/yield_mass_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_fit_coh for the incoherent sample.]) <fig:yield_fit_incoh>],
  [#figure(image("../../plots/yields/yield_mass_shapes_coherent.pdf", width: 100%), caption: [Zoom on the coherent background outside the signal window (shaded band) comparing the four background parameterizations of @eq:bkg_shapes.]) <fig:yield_shapes_coh>],
  [#figure(image("../../plots/yields/yield_mass_shapes_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_shapes_coh for the incoherent sample.]) <fig:yield_shapes_incoh>],
)

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.9fr, 1fr, 0.8fr, 0.9fr, 1fr, 0.8fr), align: (left, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], table.cell(colspan: 3, align: center)[Coherent], table.cell(colspan: 3, align: center)[Incoherent],
      [Background model], [$chi^2\/"ndf"$], [$S_"win"^"fit"$], [$R$], [$chi^2\/"ndf"$], [$S_"win"^"fit"$], [$R$],
    ),
    table.hline(),
    [$B_0 thin q^a e^(-b q)$ (nominal)], [39.7/34], [$37.5 plus.minus 12.5$], [0.0870], [118.7/134], [$324.3 plus.minus 18.9$], [0.1364],
    [$B_0 thin q^a$], [43.3/35], [$36.2 plus.minus 6.5$], [0.1178], [119.0/135], [$322.9 plus.minus 18.8$], [0.1403],
    [$B_0 (1 + a q)$], [46.1/35], [$37.7 plus.minus 12.5$], [0.0976], [121.7/135], [$323.7 plus.minus 18.6$], [0.1350],
    [$B_0 sqrt(q) thin (1 + a q)$], [42.8/35], [$34.4 plus.minus 6.5$], [0.1498], [118.7/135], [$323.3 plus.minus 18.4$], [0.1392],
    table.hline(),
  )),
  caption: [Integrated weighted mass-fit results in the coherent and incoherent regions across the four background models: Baker--Cousins $chi^2\/"ndf"$, Voigtian signal integral inside $1.00$--$1.04 thin "GeV"\/c^2$ ($S_"win"^"fit"$), and sideband-to-window background ratio $R$ (@eq:R). (In the coherent sample, near-collinearity among free background parameters inflates the linear-covariance error on $S_"win"^"fit"$ to $plus.minus 12.5$ for two models; these fit-matrix errors are never used downstream, as uncertainties come from @eq:S_err via bootstrap.)],
) <tab:yield_fits>

== Sideband Background Subtraction and Bootstrap Uncertainty <sec:yield_sideband>

From the nominal integrated mass fit of each region, we compute the global background ratio
$ R = B_"win" / B_"out", $ <eq:R>
where $B_"win" = integral_(1.00)^(1.04) B(q) dif M_(K K)$ is the fitted background inside the signal window and $B_"out" = (integral_(2 m_K)^(1.00) + integral_(1.04)^(1.20)) B(q) dif M_(K K)$ is the fitted background in the sidebands outside the window.
Intuitively, $R$ gives the expected number of background pairs under the $phi.alt$ peak per observed sideband pair: roughly $1\/11$ in the coherent region ($R = 0.0870$), $1\/13$ in the intermediate region ($R = 0.0742$), and $1\/7$ in the incoherent region ($R = 0.1364$).

In every $(y, p_T)$ cell (and in any 1-D projection formed by summing cells), the background-subtracted in-time signal yield is
$ S = W_"win" - R thin W_"out". $ <eq:S>
Because the exact same mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ is required on reconstructed MC embedding pairs (@sec:mc_eff), signal Breit-Wigner tails leaking outside $1.00$--$1.04 thin "GeV"\/c^2$ are automatically corrected in the efficiency.
(A tiny second-order effect—genuine $phi.alt$ tail pairs landing in $W_"out"$ and being multiplied by $-R$ in @eq:S—lowers $S$ by just $0.023%$, $0.085%$, and $0.240%$ in the coherent, intermediate, and incoherent samples, respectively, based on embedded tail fractions of $0.26%$, $1.14%$, and $1.76%$; this negligible bias requires no correction, @sec:syst_signal.)

=== Evaluating $sigma_R$ via Poisson Bootstrap

Linear error propagation from the Minuit covariance matrix fails for $R$ in low-count samples: with only $W_"out" approx 61$ weighted sideband pairs in the coherent region, strong parameter correlations ($abs(rho) > 0.998$ between $B_0$, $a$, and $b$) make linear Taylor expansion yield $sigma_R approx 0.20$—more than double $R$ itself.
Instead, we evaluate $sigma_R$ non-parametrically by *Poisson bootstrap resampling*:
+ Generate 1,000 pseudo-experiments from the selected candidate list by drawing each candidate a $"Poisson"(mu = 1)$ number of times with its pileup weight $w$.
+ Refit the full mass spectrum of each resample with the nominal model (@eq:mass_model) with all parameters free (993/1,000 coherent, 1,000/1,000 intermediate, and 999/1,000 incoherent fits converge) and record $R$.
+ Define $sigma_R$ as half the width of the central 68% quantile interval of the bootstrap $R$ distribution (@fig:yield_bootstrap, @fig:yield_bootstrap_incoh, @tab:R).

Because every bootstrap trial refits the free shape exponents $(a, b)$ to a statistically fluctuated sideband, $sigma_R$ naturally captures the statistical indeterminacy of the background curvature.
Indeed, across all three regions, every physically applicable alternative background shape in @eq:bkg_shapes yields an $R$ value well within $plus.minus 1 sigma_R$ of the nominal $R$ (@tab:yield_fits, @sec:syst_bkg), confirming that the spread among functional forms is purely statistical rather than an independent systematic bias.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_bootstrap_R_coherent.pdf", width: 100%), caption: [Bootstrap distribution of $R$ across 1,000 resamples of the coherent sample, showing the central 68% interval (shaded band), the nominal $R$, and the alternative background models.]) <fig:yield_bootstrap>],
  [#figure(image("../../plots/yields/yield_bootstrap_R_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_bootstrap for the incoherent sample.]) <fig:yield_bootstrap_incoh>],
)

#figure(
  kind: table,
  table(columns: (1.2fr, 1fr, 1.3fr, 1fr, 1.6fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([Region], [Nominal $R$], [68% bootstrap interval], [$sigma_R$], [Total $W_"out" sigma_R$ vs. $S$]),
    table.hline(),
    [Coherent], [0.0870], [0.052--0.117], [0.033], [2.0 of 38.7 pairs],
    [Intermediate], [0.0742], [0.053--0.091], [0.019], [1.3 of 17.0 pairs],
    [Incoherent], [0.1364], [0.103--0.157], [0.027], [8.3 of 319.9 pairs],
    table.hline(),
  ),
  caption: [Nominal sideband background ratio $R$ and its Poisson bootstrap statistical uncertainty $sigma_R$ in each $p_T$ region.],
) <tab:R>

=== Statistical Variance and Coherent/Incoherent Yields

In any bin or cell, the statistical variance of $S = W_"win" - R thin W_"out"$ combines the independent weighted Poisson fluctuations inside and outside the mass window with the uncertainty on $R$:
$ sigma_S^2 = sum_(i in "win") w_i^2 + R^2 sum_(i in "out") w_i^2 + (W_"out" sigma_R)^2. $ <eq:S_err>
Because *all* bins within a region share the exact same global value of $R$, the third term $(W_"out" sigma_R)^2$ is 100% positively correlated across bins; when summing differential bins to form an integrated yield or cross section, this $sigma_R$ component adds *linearly* ($sum_b W_("out",b) sigma_R$) rather than in quadrature (@sec:syst_stat).

@fig:yield_bootstrap_S and @fig:yield_bootstrap_S_incoh verify @eq:S_err directly: across the 1,000 bootstrap trials, the total yield $S$ follows a near-Gaussian distribution with width $6.4$ pairs (coherent) and $20.5$ pairs (incoherent), matching the analytic formula values of $6.4$ and $19.9$ pairs.
@fig:yield_cells through @fig:yield_proj_incoh_y display the 2-D $(y, p_T)$ cell yields and their 1-D projections in the coherent and incoherent regions.
Summing over all cells gives the total in-time, background-subtracted signal yields
$ S_"coh" = 38.7 plus.minus 6.4, wide S_"incoh" = 319.9 plus.minus 19.9, $
extracted from 54 and 412 raw mass-window ULS candidates, respectively.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_bootstrap_S_coherent.pdf", width: 100%), caption: [Bootstrap distribution of the total coherent signal yield $S_"coh"$ overlaid with a Gaussian of identical mean and RMS.]) <fig:yield_bootstrap_S>],
  [#figure(image("../../plots/yields/yield_bootstrap_S_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_bootstrap_S for the total incoherent signal yield $S_"incoh"$.]) <fig:yield_bootstrap_S_incoh>],
)

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_cells_coherent.pdf", width: 100%), caption: [Coherent sideband-subtracted signal yield $S$ across the $3 times 4$ $(y, p_T)$ cells.]) <fig:yield_cells>],
  [#figure(image("../../plots/yields/yield_cells_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_cells across the $5 times 7$ incoherent $(y, p_T)$ cells.]) <fig:yield_cells_incoh>],
  [#figure(image("../../plots/yields/yield_pt_coherent.pdf", width: 100%), caption: [Coherent yield per $p_T$ bin: unsubtracted weighted window sum $W_"win"$, nominal sideband-subtracted yield $S$, and 1-D bin-fit yield $S_"win"^"fit"$.]) <fig:yield_proj>],
  [#figure(image("../../plots/yields/yield_y_coherent.pdf", width: 100%), caption: [Same as @fig:yield_proj projected onto coherent rapidity $y$ bins.]) <fig:yield_proj_y>],
  [#figure(image("../../plots/yields/yield_pt_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_proj across the seven incoherent $p_T$ bins.]) <fig:yield_proj_incoh>],
  [#figure(image("../../plots/yields/yield_y_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_proj_y across the five incoherent rapidity $y$ bins.]) <fig:yield_proj_incoh_y>],
)

== Intermediate-Region Signal Yields <sec:yield_intermediate>

In the intermediate region ($0.10 < p_T <= 0.30 thin "GeV"\/c$), the 101 selected ULS pairs correspond to $90.21$ pileup-weighted pairs across $2 m_K < M_(K K) < 1.20 thin "GeV"\/c^2$ ($22.02$ inside the signal window and $68.19$ in the sideband).
Fitting @eq:mass_model to the full intermediate spectrum (@fig:yield_fit_intermediate) gives $M_(phi.alt) = 1016.82 thin "MeV"\/c^2$ and $sigma = 3.97 thin "MeV"\/c^2$ with $chi^2\/"ndf" = 23.7\/34$.
The fitted background integrals ($B_"win" = 5.01$, $B_"out" = 67.50$) yield a shared sideband ratio of $R = 0.0742 plus.minus 0.0193$ (where the three alternative background models span $R = 0.0614$ to $0.0895$, all within $plus.minus 1 sigma_R$).

@tab:yield_intermediate lists the resulting raw counts, weighted sums, nominal sideband-subtracted yields $S$, and alternative 1-D bin-fit yields $S_"win"^"fit"$ in both intermediate $p_T$ bins and in the combined interval ($S_"int" = 16.96 plus.minus 4.68$).
At fixed $R$, the counting statistical error on $S_"int"$ is $4.49$ pairs, while $W_"out" sigma_R = 1.31$ pairs adds in quadrature to give $4.68$.
Between the two bins, the shared $R$ induces an off-diagonal statistical covariance $"Cov"(S_1, S_2) = W_("out",1) W_("out",2) sigma_R^2 = 0.430 thin "pairs"^2$, which we propagate analytically through the 1-iteration unfolding matrix (@sec:mc_intermediate_correction).

#figure(image("../../plots/intermediate/mass_all.pdf", width: 63%), caption: [Pileup-weighted ULS $M_(K K)$ spectrum in the intermediate region ($0.10 < p_T <= 0.30 thin "GeV"\/c$) with the nominal fit; vertical dashed lines delimit $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$.]) <fig:yield_fit_intermediate>

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.8fr, 0.8fr, 0.8fr, 1.3fr, 1.3fr), align: (left, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header([Pair $p_T$ [GeV/$c$]], [$N_"win"$], [$W_"win"$], [$W_"out"$], [$S$ (nominal)], [$S_"win"^"fit"$]),
    table.hline(),
    [$(0.10, 0.20]$], [12], [10.22], [36.15], [$7.54 plus.minus 3.09$], [$6.76 plus.minus 2.68$],
    [$(0.20, 0.30]$], [13], [11.80], [32.04], [$9.43 plus.minus 3.39$], [$10.06 plus.minus 3.24$],
    table.hline(stroke: 0.5pt),
    [Full interval $(0.10, 0.30]$], [25], [22.02], [68.19], [$16.96 plus.minus 4.68$], [$16.86 plus.minus 4.81$],
    table.hline(),
  )),
  caption: [Intermediate-region raw window counts $N_"win"$, pileup-weighted sums $W_"win"$ and $W_"out"$, nominal sideband-subtracted yields $S$, and alternative mass-fit yields $S_"win"^"fit"$ (@sec:app_intermediate_fits, @fig:yield_fit_intermediate) prior to efficiency correction.],
) <tab:yield_intermediate>

== Alternative Yield Extraction: 1-D Mass Fits per Bin <sec:yield_binfit>

As a systematic cross-check on @eq:S, we fit the weighted invariant-mass histogram of every individual 1-D $p_T$ bin and $y$ bin with @eq:mass_model.
In each bin fit, $M_(phi.alt)$, $sigma$, and the background shape exponents $(a, b)$ are fixed to the region-integrated values, leaving only the signal integral $N_"sig"$ and background scale $B_0$ free.
Integrating the fitted Voigtian across the signal window gives the bin-fit yield:
$ S_"win"^"fit" = N_"sig" integral_(1.00)^(1.04) V(M_(K K) - M_(phi.alt); sigma, Gamma_(phi.alt)) dif M_(K K). $

Representative bin fits are displayed in @fig:yield_binfit_coh and @fig:yield_binfit_incoh, and the complete set of 21 bin fits is compiled in @sec:app_fits.
Across all bins (@fig:yield_proj to @fig:yield_proj_incoh_y, @tab:yield_intermediate), the 1-D fit yields agree well with the nominal sideband yields: summing $S_"win"^"fit"$ across $p_T$ bins gives $37.5$ (coherent), $16.8$ (intermediate), and $324.8$ (incoherent), while summing across $y$ bins gives $37.4$ (coherent) and $324.6$ (incoherent).
Propagating $S_"win"^"fit"$ through the nominal efficiency/unfolding chain shifts the integrated cross sections by $-3.3%$ (coherent), $-5.9%$ (intermediate), and $+1.7%$ (incoherent), which—together with the corresponding per-bin shifts—define the yield-method systematic uncertainty (@sec:syst_method).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_binfit_coherent_pt1.pdf", width: 100%), caption: [1-D mass fit in coherent bin $0.030 <= p_T < 0.050 thin "GeV"\/c$ with peak position, resolution, and background shape fixed to the integrated coherent fit.]) <fig:yield_binfit_coh>],
  [#figure(image("../../plots/yields/yield_binfit_incoherent_pt3.pdf", width: 100%), caption: [Same as @fig:yield_binfit_coh for incoherent bin $0.600 <= p_T < 0.675 thin "GeV"\/c$.]) <fig:yield_binfit_incoh>],
)

== Alternative Signal Line Shape from MC Embedding <sec:yield_template>

Because slow coherent kaons experience asymmetric energy-loss tails and momentum-dependent threshold acceptance, the reconstructed mass peak of embedded coherent $phi.alt$ decays is slightly skewed relative to a symmetric Voigtian (@sec:mc_validation).
To test sensitivity to the analytical Voigtian signal model, we replace $V(M_(K K) - M_(phi.alt); sigma, Gamma_(phi.alt))$ in @eq:mass_model with a fixed histogram template built from the reconstructed $M_(K K)$ distribution of weighted MC embedding events, allowing only the signal normalization and an overall peak shift to float alongside the free background (@fig:yield_template_coh, @fig:yield_template_incoh).

The MC template describes the data at least as well as the Voigtian ($chi^2\/"ndf" = 34.9\/35$ vs. $39.7\/34$ in coherent; $23.8\/35$ vs. $23.7\/34$ in intermediate; $119.0\/135$ vs. $118.7\/134$ in incoherent).
Updating the background ratio $R$ from the template fit shifts the integrated cross sections by $+1.3%$ (coherent), $-1.8%$ (intermediate), and $-0.8%$ (incoherent); these shifts (and their bin-by-bin counterparts) are assigned as the signal-shape systematic uncertainty (@sec:syst_signal).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_template_fit_coherent.pdf", width: 100%), caption: [Peak region of the coherent mass spectrum comparing the nominal Voigtian fit against the MC embedding line-shape template fit.]) <fig:yield_template_coh>],
  [#figure(image("../../plots/yields/yield_template_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_template_coh for the incoherent mass spectrum.]) <fig:yield_template_incoh>],
)
