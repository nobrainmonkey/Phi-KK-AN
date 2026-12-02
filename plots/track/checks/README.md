# Checks of the track and PID section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
the plot macros in `plots/track/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `nsigk_phi_vs_tof.C` | Mean $n\sigma_K$ of kaons from $\phi$ decays (`PID/phi/nsigmakaon_phi_mean_vs_p.root`, from `kaon_phi.C`) against the TOF-identified kaons (`PID/nsigmakaon_mean_vs_p.root`, from `kaon_tof.C`) per 0.1 GeV/$c$ momentum bin, with the difference in standard deviations | four of five bins agree; 0.2–0.3 GeV/$c$: $1.57\pm0.09$ against 1.29, three standard deviations, 0.3 units (sec:nsigk_phi) |
| `tof_kaon_low_p.C` | TOF-identified kaons of the calibration ($\lvert n\sigma_K\rvert<5$, $0.22<m^2<0.27$ GeV$^2/c^4$, `data/kaon_mudst.root`) in the first bin, $0.1<p<0.2$ GeV/$c$: count, lowest momentum, counts per 10 MeV/$c$ | TOF kaons start at $p\approx0.17$ GeV/$c$; 283 kaons in the first bin, all near its upper edge (sec:nsigk_tof) |
