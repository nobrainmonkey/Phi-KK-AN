# Checks of the Monte Carlo section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`, or `python3 bw_tail_fraction.py`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `bw_tail_fraction.py` | Fraction of the generated fixed-width relativistic Breit–Wigner above $m_0+5\Gamma$, and in 1.0407–1.045 GeV/$c^2$; for comparison, the tail of a $p$-wave mass-dependent width (14%) | 3.2% (sec:mc_generation, sec:xsec); 0.5% (sec:syst_mass) |
| `template_peak_error.C` | The Voigtian and template fits of `draw_validation.C`, with the error of the peak position (MINOS) | coherent peak $1018.1\pm1.6$ MeV/$c^2$ (sec:mc_validation) |
| `template_shift_scan.C` | $-2\ln L$ of the template fit against a fixed mass shift (includes `template_peak_error.C`) | shift $+0.8^{+1.0}_{-1.1}$ MeV/$c^2$ coherent, $+0.2\pm0.2$ incoherent (sec:mc_validation) |
| `coherent_eff_asymmetry.C`, `coherent_eff_asymmetry_fine.C` | Coherent efficiency in generated $y$ bins at $y<0$ and $y>0$, split by generated $V_z$ (coarse and fine $V_z$ bins); efficiency and mean generated $p_T$ of the softer kaon in slices of pair $p_T$ | rapidity asymmetry from the vertex distribution; softer kaon 104 → 91 MeV/$c$ (sec:mc_eff) |
| `incoherent_half_parity.C` | Incoherent pair efficiency of even and odd entries, per MC file (nominal selection, event and $p_T$ weights, no PID weight) | half B $0.66\pm0.12$% below half A; RCF files 2.5 and 2.7% (sec:mc_incoh_correction) |
| `unfolding_toy_rel_errors.C` | Relative statistical error of every unfolded bin against the number of iterations | 18–28%, 24–43%, 42–63% after 1, 3, 10 iterations (sec:mc_iterations) |
| `generated_ranges.C` | Ranges of the generated mass, pair $p_T$ and $y$ in the two embedding minitrees; generated vertex mean and RMS per $\sigma_z$ sample with the number of events in each; span of the ZDC coincidence rate of the good-run zdcmb data | $2m_K$ to $m_0+5\Gamma = 1.040706$ GeV/$c^2$, $p_T$ 0–0.15 and 0–1 GeV/$c$, $\|y\| \le 0.55$, vertex $(-0.33, -0.36, -5.45)$ cm with $\sigma_{x,y} = 0.1$ cm (sec:mc_generation); 14.8/17.8 and 14.7/17.6 million (tab:mc_samples); $1.35 < R < 6.6$ kHz (sec:mc_event_weight) |
