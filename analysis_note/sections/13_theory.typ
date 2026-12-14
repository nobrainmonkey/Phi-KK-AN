= Comparison with the bSat Model <sec:theory>

The measured $dif sigma \/ dif p_T^2$ is compared with a calculation in the bSat (impact-parameter saturated) dipole model for $phi.alt$ photoproduction on gold at the photon--nucleon energy of mid-rapidity production at RHIC, $W = 14.3 thin "GeV"$.
The calculation provides $dif sigma \/ dif t$ for coherent and for incoherent production, with $t approx p_T^2$; the curves were provided for this comparison as histograms (private communication).

The two curves are not on the same footing:
- the coherent curve includes the photon flux and is compared with the data as provided; whether this flux contains the condition of mutual neutron emission, which the data require, is not documented with the curve and is to be confirmed (@sec:open_points);
- the incoherent curve is the photon--nucleus cross section without the photon flux. It is multiplied by 5.83, the photon flux $n(k_+) + n(k_-)$ for mutual neutron emission, averaged over $abs(y) < 0.5$ (5.92 at $y = 0$). The flux was computed for this analysis with the probability of mutual neutron emission at each impact parameter; a simpler estimate with the flux of a point charge gives 5.1, the difference coming mostly from the probability of neutron emission. This factor is a property of the collision system and not a normalization to the data.

@fig:theory_log and @fig:theory_lin show the comparison.
For the intermediate bins we compare the inclusive measurement with the sum of both components. We integrate each histogram on its own grid, weighting each intersecting bin by its width inside the data bin. For the two $p_T^2$ intervals $lr((0.01, 0.04])$ and $lr((0.04, 0.09])$ (GeV/$c$)$""^2$, the sums are $1.002 + 1.907 = 2.909$ and $0.062 + 1.261 = 1.323$ mb/(GeV/$c$)$""^2$ (coherent plus incoherent). The data minus these averages give residuals of $+0.38$ and $-1.54$ times the respective statistical errors. The coarse theory grid limits interpretation of structure within the bins.

For the coherent and incoherent regions the ratios of the integrated data to their corresponding components are
$ "coherent:" 1.22 plus.minus 0.20 "(stat)" plus.minus 0.09 "(syst)", wide "incoherent:" 1.28 plus.minus 0.09 "(stat)" plus.minus 0.10 "(syst)". $
The data are above the calculation by about 20 to 30%, one standard deviation for the coherent and two for the incoherent cross section.
The integrals of the calculation are sums over its bins.
The coherent curve starts at $t = 10^(-4) thin ("GeV"\/c)^2$ and is extended to $t = 0$ with the value of its first bin, which adds 3.7% to its integral.
The incoherent ratio depends on how the coarse bins are integrated: with a linear interpolation between the bin centers it is 1.19.
The coherent curve does not contain the low-$p_T$ suppression of @eq:joint_model, so it lies above the data in the first bin and below in the following ones.
The incoherent curve is provided in ten logarithmic bins of $t$, of which four cover the measured range; the comparison of the shape is therefore coarse.

#figure(image("../../results/combined/output/final_dpt2_log_theory.pdf", width: 75%), caption: [$dif sigma \/ dif p_T^2$ for all three regions compared with bSat. Black steps show the bin averages of the sum in the intermediate range. The incoherent curve is multiplied by the photon flux factor 5.83.]) <fig:theory_log>

#figure(image("../../results/combined/output/final_dpt2_linear_theory.pdf", width: 100%), caption: [Same as @fig:theory_log on linear scales for the coherent, intermediate and incoherent ranges, from left to right.]) <fig:theory_lin>
