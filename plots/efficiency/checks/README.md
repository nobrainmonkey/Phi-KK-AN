# Checks of the data-driven efficiencies (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `pid_map_range.C` | Minimum and maximum of the incoherent PID map $P(p_1,p_2)$ over the boxes with both momenta between 0.17 GeV/$c$ and 0.50, 0.60, 0.64, 0.70 GeV/$c$ | 0.977–0.997 below 0.64 GeV/$c$ (sec:pid_incoh) |
| `pid_mc_kaon_momenta.C` | Selected incoherent embedded pairs with the step-16 weights: fraction that take $P$ from the closest filled box (kaon below 0.17 or at/above 1 GeV/$c$), fraction of kaons above 0.5 and 0.64 GeV/$c$, and the bound from wrongly matched TOF donors | 4.7% and none; 14%; 99% below 0.64; about 0.1% (sec:pid_incoh) |
| `vz_upclike_fits.C` | The double-Gaussian $V_z$ fits of the UPC-like events of `../../events/vz.C` (ULS and ULS $-$ LS, with and without $V_r<3$ cm) without the figures: $\mu_1$, $\sigma_1$, $\mu_2$, $\sigma_2$, $w_2$, $\chi^2$/ndf, $f_\text{narrow}$, $f_\text{both}$, $f_\text{count}$ | tab:vz_fit; $\mu_1\approx-5.4$ cm, $f_\text{narrow}=0.976$–0.982, $\chi^2$/ndf 964/70 and 340/70 (sec:vz_upclike, sec:vz_nominal) |
| `bbc_coherent_counts.C` | Coherent BBC study of `../../events/BBC_veto.C`: ULS, LS and LS/ULS over $0.6<M<1.2$ GeV/$c^2$ for all, passing and rejected events; remnant background $f_p$ of the Söding fit as a fraction of ULS $-$ LS; efficiency in bins of $M_{\pi\pi}$ and $y_{\pi\pi}$ with its $\chi^2$ against the count of the whole window | LS/ULS 1.0%, 0.64%, 2.7%; $f_p$ 5.8%, 4.8%, 10%; LS 750 to 379; $\chi^2=8.4$ (7 bins, 0.809–0.823) and 2.4 (8 bins, 0.814–0.821); window count 0.818, about 0.008 below 0.826 (sec:bbc_coh) |
| `coherent_kaon_momenta.C` | Momenta of the kaons of the coherent $\phi$ candidates in the mass window (nominal data skim): min, 5%, median, 95%, max | 0.108 to 0.299 GeV/$c$: "0.1 to 0.3 GeV/$c$" (sec:pid_coh), "$p\lesssim0.3$ GeV/$c$" (sec:pileup_problem) |
| `pid_kaon_nsigma_pion.C` | Position of the kaon band in $n\sigma_\pi$ of the TOF donor candidates (`../pid_donor_figures.root`) per 10 MeV/$c$ box from 0.40 to 0.50 GeV/$c$ | a kaon is more than 8$\sigma$ above the pion band below 0.50 GeV/$c$ (8.1 in the last box) (sec:pid_incoh) |
