= Signal Extraction <sec:yields>

The yield is the number of in-time $phi.alt -> K^+ K^-$ pairs in the mass window $1.00 < M_(K K) < 1.04 thin "GeV"\/c^2$ after subtraction of the non-resonant background.
Every pair enters with its pileup weight $w$ (@eq:pileup_weight); sums of weights are written $W$.
The analysis bins are
- coherent: four bins of $p_T$ with edges $0, 30, 50, 65, 100 thin "MeV"\/c$ and three bins of $y$ with edges $-0.5, -0.25, 0.25, 0.5$;
- intermediate: two bins of $p_T$ with edges $100, 200, 300 thin "MeV"\/c$ and a single interval $abs(y)<0.5$;
- incoherent: seven bins of $p_T$ with edges $0.3, 0.425, 0.525, 0.6, 0.675, 0.75, 0.825, 0.9 thin "GeV"\/c$ and five bins of $y$ of width 0.2.

Within the selections of @eq:pt_regions, the coherent and incoherent histograms use $[p_(T,"low"),p_(T,"high"))$. The intermediate bins include the upper edge as specified in @sec:intermediate_selection. The coherent selection includes $p_T=0.10 thin "GeV"\/c$ while its last histogram bin excludes that exact value. No pair in the data or embedding lies exactly at $0.10$, $0.20$ or $0.30 thin "GeV"\/c$.

Two methods are used.
The nominal yields come from a sideband subtraction with one background ratio for the whole sample (@sec:yield_sideband).
The alternative is a mass fit in each bin (@sec:yield_binfit); the difference enters the systematic uncertainty as the yield method.
No like-sign subtraction is made: the like-sign pairs are spread over the mass range without a peak, part of the continuum that the sideband subtraction removes, and the mass window contains no like-sign pair in the coherent or intermediate sample and nine (2% of the unlike-sign pairs) in the incoherent sample (@fig:yield_ls_coh, @fig:yield_ls_incoh).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_mass_ls_coherent.pdf", width: 100%), caption: [Unlike-sign and like-sign mass spectra of the coherent candidates (pileup weighted).]) <fig:yield_ls_coh>],
  [#figure(image("../../plots/yields/yield_mass_ls_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_ls_coh for the incoherent candidates.]) <fig:yield_ls_incoh>],
)

*Why the sideband subtraction is nominal.*
With 7.5 to 17.5 signal pairs per coherent bin such a fit determines nothing about the background: its shape has to be fixed from the fit of all pairs, and what remains free is one normalization, constrained by the handful of pairs outside the window in that bin.
The sideband subtraction makes the same assumption explicitly, that the background has one shape in the whole sample, and has three practical advantages: it needs no minimization in sparsely populated histograms, its yields add up exactly to the total, and it works in the $(y, p_T)$ cells, where a fit is impossible.
The fits in bins are kept as the alternative method.

== Mass Fit of All Pairs <sec:yield_fit>

The weighted mass spectrum of all selected pairs is fitted from the $K K$ threshold, $2 m_K$, to $1.2 thin "GeV"\/c^2$, in 40 mass bins for the coherent and intermediate samples and 140 for the incoherent sample, with
$ f(M) = N_"sig" thin V(M - M_phi.alt; sigma, Gamma) + B(q), wide q = M - 2 m_K. $ <eq:mass_model>
$V$ is a Voigtian of unit area, a Breit-Wigner of width $Gamma$ convolved with a Gaussian of width $sigma$; $Gamma$ is fixed to $4.249 thin "MeV"\/c^2$, and $N_"sig"$, $M_phi.alt$, and $sigma$ are free.
The fit is a binned likelihood fit adapted to weighted entries, with the model integrated over each bin.
The quoted $chi^2$ is the likelihood ratio of Baker and Cousins, $2 sum [f - n + n ln(n \/ f)]$ over all bins of the fit range including the empty ones, with $n$ the weighted content and $f$ the model in a bin; the number of degrees of freedom is the number of bins minus the number of free parameters.
Four background shapes are considered,
$ B(q) = B_0 thin q^a e^(-b q) wide "(nominal)", wide B_0 thin q^a, wide B_0 (1 + a q), wide B_0 sqrt(q) thin (1 + a q). $ <eq:bkg_shapes>
The first is nominal in all three samples.
The last, which fixes the rise at threshold to the two-kaon phase space, is tested in the intermediate and incoherent samples: coherent kaons near threshold are too soft to be reconstructed, so the measured background rises more slowly than $sqrt(q)$, and the $sqrt(q)$ fit of the coherent spectrum is worse than the nominal one (@tab:yield_fits, @sec:syst_bkg).

@fig:yield_fit_coh and @fig:yield_fit_incoh show the nominal fits, @fig:yield_shapes_coh and @fig:yield_shapes_incoh the background of the four shapes against the pairs outside the window, and @tab:yield_fits the results for all shapes.
The fitted peak position is $1018.1 thin "MeV"\/c^2$ for the coherent sample, $1.5 thin "MeV"\/c^2$ below the incoherent one, as expected from the energy loss of the slow kaons (@sec:mc_validation), and the fitted resolution is $4.4$ against $1.8 thin "MeV"\/c^2$.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_mass_fit_coherent.pdf", width: 100%), caption: [Pileup-weighted mass spectrum of the coherent candidates with the nominal fit, its signal and background parts, and the mass window (dashed).]) <fig:yield_fit_coh>],
  [#figure(image("../../plots/yields/yield_mass_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_fit_coh for the incoherent candidates.]) <fig:yield_fit_incoh>],
  [#figure(image("../../plots/yields/yield_mass_shapes_coherent.pdf", width: 100%), caption: [Coherent spectrum outside the mass window, the pairs that constrain the background, with the background part of the fits with the four shapes. The band marks the mass window, where $R$ needs the background.]) <fig:yield_shapes_coh>],
  [#figure(image("../../plots/yields/yield_mass_shapes_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_shapes_coh for the incoherent candidates.]) <fig:yield_shapes_incoh>],
)

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.9fr, 1fr, 0.8fr, 0.9fr, 1fr, 0.8fr), align: (left, right, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header(
      [], table.cell(colspan: 3, align: center)[Coherent], table.cell(colspan: 3, align: center)[Incoherent],
      [Background shape], [$chi^2\/"ndf"$], [$S_"win"^"fit"$], [$R$], [$chi^2\/"ndf"$], [$S_"win"^"fit"$], [$R$],
    ),
    table.hline(),
    [$q^a e^(-b q)$ (nominal)], [39.7/34], [$37.5 plus.minus 12.5$], [0.0870], [118.7/134], [$324.3 plus.minus 18.9$], [0.1364],
    [$q^a$], [43.3/35], [$36.2 plus.minus 6.5$], [0.1178], [119.0/135], [$322.9 plus.minus 18.8$], [0.1403],
    [$B_0 (1 + a q)$], [46.1/35], [$37.7 plus.minus 12.5$], [0.0976], [121.7/135], [$323.7 plus.minus 18.6$], [0.1350],
    [$sqrt(q) thin (1 + a q)$], [42.8/35], [$34.4 plus.minus 6.5$], [0.1498], [118.7/135], [$323.3 plus.minus 18.4$], [0.1392],
    table.hline(),
  )),
  caption: [Fits of the weighted mass spectrum of all selected pairs for the four background shapes: $chi^2$, the fitted signal in the mass window $S_"win"^"fit"$ (the Voigtian of the fit integrated over the window, with the error from the fit covariance), and the sideband ratio $R$ (@eq:R). For the coherent sample the errors of $S_"win"^"fit"$ with the nominal and the linear shape are twice as large as with the others: their background parameters are nearly degenerate (correlations between 0.998 and 1.000 in absolute value), and the signal is correlated with them (0.86 to 0.87). These errors are not used.],
) <tab:yield_fits>

== Sideband Subtraction <sec:yield_sideband>

The $(y, p_T)$ cells contain too few pairs for a fit.
The background in the window is therefore estimated from the pairs outside the window with one ratio taken from the fit of all pairs,
$ R = B_"win" / B_"out", $ <eq:R>
where $B_"win"$ is the integral of the fitted background inside the mass window and $B_"out"$ its integral outside the window and inside the fit range.
In every cell,
$ S = W_"win" - R thin W_"out", $ <eq:S>
with $W_"win"$ and $W_"out"$ the sums of the pileup weights of the pairs inside and outside the window.
The yields in bins of $p_T$ and of $y$ are the sums of the cells over the other variable.
The method assumes that the background has the same mass shape in all cells of a sample.
$R$ is the number of background pairs expected inside the window for each pair found outside it: about one in eleven for the coherent sample, one in thirteen for the intermediate sample and one in seven for the incoherent sample.
The mass window is also applied to the embedded pairs, so the efficiency contains the signal lost outside it.
Embedded signal in the sidebands amounts to 0.26%, 1.14% and 1.76% of the signal in the window for the coherent, intermediate and incoherent samples, respectively. Subtracting this contribution with weight $R$ lowers the yields by 0.023%, 0.085% and 0.240%. We apply no correction for this effect (@sec:syst_signal).

*Uncertainty of $R$.*
The covariance matrix of the fit does not give a usable uncertainty of $R$: the background parameters are poorly constrained (61 weighted pairs outside the window in the coherent sample), and linear propagation gives an uncertainty of about 0.2 on $R = 0.087$, more than twice its value.
The uncertainty is obtained by bootstrap.
The pairs are resampled 1000 times, each pair entering a resample a Poisson-distributed number of times with mean one; the fit is repeated on each resample (993 of the coherent, all 1000 intermediate and 999 of the incoherent fits converge); and $sigma_R$ is half of the interval that contains the central 68% of the $R$ values (@fig:yield_bootstrap, @fig:yield_bootstrap_incoh, @tab:R).
The reason is visible in @tab:yield_fits: the alternative shapes move $R$ between 0.087 and 0.118 for the coherent sample with almost the same $chi^2$ (0.150 for the $sqrt(q)$ shape, which is not used).
The data do not distinguish between these shapes, so the spread between them is a statistical effect, and treating it as a separate systematic uncertainty on top of an underestimated statistical one would misrepresent it.
The bootstrap asks the question directly: how much would $R$ change if the same experiment were repeated?
Each resample is a possible outcome of the experiment, refitted with the nominal shape with all its parameters free, so the freedom of the shape is included.
The resulting distribution of $R$ is close to a Gaussian (@fig:yield_bootstrap, @fig:yield_bootstrap_incoh).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_bootstrap_R_coherent.pdf", width: 100%), caption: [$R$ of the nominal fit on 1000 bootstrap resamples of the coherent pairs, with the central 68% interval (band), the nominal value, and the values of the other shapes.]) <fig:yield_bootstrap>],
  [#figure(image("../../plots/yields/yield_bootstrap_R_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_bootstrap for the incoherent pairs.]) <fig:yield_bootstrap_incoh>],
)

#figure(
  kind: table,
  table(columns: (1.2fr, 1fr, 1.3fr, 1fr, 1.6fr), align: (left, center, center, center, center), stroke: none,
    table.hline(),
    table.header([], [$R$], [68% interval], [$sigma_R$], [$W_"out" sigma_R$]),
    table.hline(),
    [Coherent], [0.0870], [0.052--0.117], [0.033], [2.0 of 38.7 pairs],
    [Intermediate], [0.0742], [0.053--0.091], [0.019], [1.3 of 17.0 pairs],
    [Incoherent], [0.1364], [0.103--0.157], [0.027], [8.3 of 319.9 pairs],
    table.hline(),
  ),
  caption: [Sideband ratio and its bootstrap uncertainty.],
) <tab:R>

The statistical uncertainty of a yield is
$ sigma_S^2 = sum_"win" w^2 + R^2 sum_"out" w^2 + (W_"out" sigma_R)^2. $ <eq:S_err>
The last term is common to all bins, because all bins use the same $R$; in the sum over the bins it is added linearly.
With this term the uncertainty of the background shape is part of the statistical uncertainty: the alternative shapes in use lie within $1 sigma_R$ of the nominal $R$ (@tab:syst_bkg).
The distribution of the yield over the bootstrap resamples is also close to a Gaussian (@fig:yield_bootstrap_S, @fig:yield_bootstrap_S_incoh): its spread is 6.4 pairs for the coherent and 20.5 for the incoherent sample, against the 6.5 and 19.9 of @eq:S_err, which is therefore a faithful description of the statistical uncertainty.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_bootstrap_S_coherent.pdf", width: 100%), caption: [Coherent yield $S$ of each bootstrap resample, with a Gaussian of the same mean and width.]) <fig:yield_bootstrap_S>],
  [#figure(image("../../plots/yields/yield_bootstrap_S_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_bootstrap_S for the incoherent sample.]) <fig:yield_bootstrap_S_incoh>],
)

@fig:yield_cells and @fig:yield_cells_incoh show the yields in the cells, and @fig:yield_proj, @fig:yield_proj_y, @fig:yield_proj_incoh, and @fig:yield_proj_incoh_y their projections.
The total yields in the two outer regions are
$ S_"coh" = 38.7 plus.minus 6.5, wide S_"incoh" = 319.9 plus.minus 19.9, $
from 54 and 412 unlike-sign pairs in the mass window.

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_cells_coherent.pdf", width: 100%), caption: [Coherent yield $S = W_"win" - R W_"out"$ in the cells of pair rapidity and pair $p_T$.]) <fig:yield_cells>],
  [#figure(image("../../plots/yields/yield_cells_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_cells for the incoherent sample.]) <fig:yield_cells_incoh>],
  [#figure(image("../../plots/yields/yield_pt_coherent.pdf", width: 100%), caption: [Coherent pairs per $p_T$ bin: weighted pairs in the window $W_"win"$, sideband yield $S$ (nominal), and yield of the fits in bins.]) <fig:yield_proj>],
  [#figure(image("../../plots/yields/yield_y_coherent.pdf", width: 100%), caption: [Same as @fig:yield_proj in bins of $y$.]) <fig:yield_proj_y>],
  [#figure(image("../../plots/yields/yield_pt_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_proj for the incoherent sample.]) <fig:yield_proj_incoh>],
  [#figure(image("../../plots/yields/yield_y_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_proj_y for the incoherent sample.]) <fig:yield_proj_incoh_y>],
)

== Intermediate Signal <sec:yield_intermediate>

The intermediate sample has 90.21 weighted pairs in the fit range. The fit to @eq:mass_model gives $M_phi.alt = 1016.82 thin "MeV"\/c^2$ and $sigma = 3.97 thin "MeV"\/c^2$, with $chi^2\/"ndf" = 23.7\/34$ (@fig:yield_fit_intermediate). The background integrals are 5.01 in the mass window and 67.50 outside it. Their ratio $R = 0.0742 plus.minus 0.0193$ is common to both $p_T$ bins. The three alternative backgrounds give $R$ between 0.0614 and 0.0895, within the bootstrap uncertainty.

#figure(image("../../plots/intermediate/mass_all.pdf", width: 63%), caption: [Weighted unlike-sign $K^+ K^-$ mass spectrum in $0.10 < p_T <= 0.30 thin "GeV"\/c$ with the nominal fit. Dashed lines delimit the mass window.]) <fig:yield_fit_intermediate>

#figure(
  kind: table,
  text(9.5pt, table(columns: (1.5fr, 0.8fr, 0.8fr, 0.8fr, 1.3fr, 1.3fr), align: (left, right, right, right, right, right), stroke: none,
    table.hline(),
    table.header([$p_T$ [GeV/$c$]], [$N_"win"$], [$W_"win"$], [$W_"out"$], [$S$], [$S_"win"^"fit"$]),
    table.hline(),
    [$(0.10,0.20]$], [12], [10.22], [36.15], [$7.54 plus.minus 3.09$], [$6.76 plus.minus 2.68$],
    [$(0.20,0.30]$], [13], [11.80], [32.04], [$9.43 plus.minus 3.39$], [$10.06 plus.minus 3.24$],
    table.hline(stroke: 0.5pt),
    [Full interval], [25], [22.02], [68.19], [$16.96 plus.minus 4.68$], [$16.86 plus.minus 4.81$],
    table.hline(),
  )),
  caption: [Intermediate yields before efficiency correction. The last column uses the fits of @sec:app_intermediate_fits in the two bins and the fit of @fig:yield_fit_intermediate for the full interval.],
) <tab:yield_intermediate>

The sideband yield in @tab:yield_intermediate has a statistical uncertainty of 4.49 pairs at fixed $R$. The uncertainty on $R$ contributes another 1.31 pairs to the total in quadrature. It induces a covariance $W_("out",1) W_("out",2) sigma_R^2 = 0.430$ pairs squared between the two yields. We propagate this term through the unfolding (@sec:mc_intermediate_correction).

== Fits in Bins <sec:yield_binfit>

As an alternative, the weighted mass spectrum of every $p_T$ bin and every $y$ bin is fitted with @eq:mass_model.
$M_phi.alt$, $sigma$, and the shape parameters of the background are fixed to the values of the fit of all pairs, and only $N_"sig"$ and $B_0$ are free.
The yield is the fitted signal inside the mass window,
$ S_"win"^"fit" = N_"sig" integral_(1.00)^(1.04) V(M - M_phi.alt; sigma, Gamma) dif M. $
The fits assume that the peak position, the resolution, and the background shape do not depend on $p_T$ or $y$ within a sample, and that signal and background add without interference.

@fig:yield_proj, @fig:yield_proj_y, @fig:yield_proj_incoh, and @fig:yield_proj_incoh_y compare the two methods, and @fig:yield_binfit_coh and @fig:yield_binfit_incoh show two of the fits.
The two methods use the same pairs and agree within the statistical uncertainty in each bin. The fitted yields sum to 37.5, 16.8 and 324.8 over the $p_T$ bins in order of increasing pair momentum. The sums over $y$ are 37.4 (coherent) and 324.6 (incoherent).
The integrated cross sections differ by $-3.3%$ (coherent), $-5.9%$ (intermediate) and $+1.7%$ (incoherent), which sets the yield-method uncertainty of each integral. We also compare the two yields in each $p_T$ bin (@sec:syst_method).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_binfit_coherent_pt1.pdf", width: 100%), caption: [Fit of one coherent bin, $30 <= p_T < 50 thin "MeV"\/c$, with the peak position, the resolution, and the background shape fixed to the fit of all pairs.]) <fig:yield_binfit_coh>],
  [#figure(image("../../plots/yields/yield_binfit_incoherent_pt3.pdf", width: 100%), caption: [Same as @fig:yield_binfit_coh for one incoherent bin, $0.600 <= p_T < 0.675 thin "GeV"\/c$.]) <fig:yield_binfit_incoh>],
)

The fits of all bins are shown in @sec:app_fits.

== Signal Shape from the Embedding <sec:yield_template>

The reconstructed mass distribution of the embedded $phi.alt$ is not a Voigtian for the coherent sample (@sec:mc_validation).
As a variation, it replaces the Voigtian in @eq:mass_model as a fixed template with only the yield and the peak position free; the background is fitted as before (@fig:yield_template_coh, @fig:yield_template_incoh).
The template describes the coherent spectrum at least as well as the Voigtian ($chi^2\/"ndf" = 34.9\/35$ against $39.7\/34$; incoherent $119.0\/135$ against $118.7\/134$).
The template changes the sideband yields through $R$. The integrated cross sections shift by $+1.3%$ (coherent), $-1.8%$ (intermediate) and $-0.8%$ (incoherent). The signal-shape test also uses the corresponding shift in each $p_T$ bin (@sec:syst_signal).

#table(
  columns: (1fr, 1fr),
  stroke: none,
  align: top,
  [#figure(image("../../plots/yields/yield_template_fit_coherent.pdf", width: 100%), caption: [Peak region of the coherent mass spectrum fitted with the Voigtian and with the reconstructed mass distribution of the embedding as the signal shape.]) <fig:yield_template_coh>],
  [#figure(image("../../plots/yields/yield_template_fit_incoherent.pdf", width: 100%), caption: [Same as @fig:yield_template_coh for the incoherent sample.]) <fig:yield_template_incoh>],
)
