# Checks of the cross-section, systematics, combined-fit and theory sections (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`. The two photon-flux macros read inputs outside the repository
(`~/photon-flux-UPCs`, `~/phi-kk-results/calculation`).

| Macro | Prints | Quoted in the note |
|---|---|---|
| `bsat_ratio.C` | Data / bSat integrated over the measured $p_T^2$ bins with stat. and syst. errors and the significance of the excess; coherent with the first bSat bin extended to $t=0$ (size of the extension), incoherent ×5.83 from the bin contents and from a line through the bin centres; bSat bins overlapping $0.09<t<0.81$ | no longer in the note (old bSat comparison, replaced by sec:final_figures); it gave coherent $1.22\pm0.20\pm0.09$, incoherent $1.28\pm0.09\pm0.10$ |
| `photon_flux_xnxn.C` | $n(k_+)+n(k_-)$ for mutual neutron emission (breakup mode 2) from the flux tables, averaged over $\lvert y\rvert<0.5$ and at $y=0$ | 5.83 (sec:final_xnxn); 5.92 is no longer in the note |
| `photon_flux_point_charge.C` | The same flux with a point-charge photon flux and $P_\mathrm{XnXn}(b)$ | no longer in the note |
| `vr_shift_decomposition.C` | Shift of the cross section under $V_r\le3$ cm split into pairs removed (nominal map and $R$), rebuilt pileup map, refitted $R$, remainder; $R$ nominal and vr3 in units of $\sigma_R$; in-time fraction of the two maps per $\lvert V_z+5\rvert$ bin | tab:syst_vr (incoherent $-0.8,+1.8,+2.9,+0.5$%; coherent $-1.5,+2.8,+3.3,-1.8$%); $R$ 0.107 vs 0.136, one $\sigma_R$; about 1.5% without the $R$ refit; map +1.4 to +3.9 points (sec:syst_vr) |
| `perbin_syst_tests.C` | Systematic uncertainty when the variation tests are applied bin by bin (thresholds 1 and 2), against the same tests on the sum of the $p_T$ bins | incoherent 9 to 18% per $p_T$ bin against 7% integrated (threshold 1) (sec:syst_rule) |
| `nprim_fail_count.C` | $\phi$ candidates of the data tuple with $N_\mathrm{prim}\ne2$ in the event, coherent and incoherent, in and above the mass window (raw $\chi^2_{KK}$, no shift; the chain counts 56 → 54) | none directly: the note quotes the chain count, 2 of 56 (`data_skim/skim.txt` of `no_nprim2` and `nominal`); this macro gives 2 of 53 with the raw $\chi^2_{KK}$ (sec:syst_nprim) |
| `signal_tail_fraction.C` | Embedded signal outside the mass window but in the fit range over the signal in the window, and that times $R$ | 0.26% and 1.8%; 0.02% and 0.24% (sec:syst_signal) |
| `bkg_exponent.C(sample)` | Threshold exponent $a$ of $q^a e^{-bq}$ in the integrated mass fit, data and bootstrap (2000 coherent, 300 incoherent resamples): median, 68% range, fraction with $a<0.5$ | coherent $a=1.9$, 1.4 to 2.9, never below 0.5; incoherent 0.56, 0.28 to 1.07 (sec:syst_bkg) |
| `fit_syst_unassigned.C` | For the combined fit, the Barlow value of every $V_z$ and BBC variation and the full difference of the background shapes, and the totals of $R_\mathrm{WS}$ and $b$ with them added | 0.11 and 0.08 on $b$, 0.09 on $R_\mathrm{WS}$; totals 0.267 on $b$ (note: 0.26) and 0.65 on $R_\mathrm{WS}$ (sec:joint_syst) |
