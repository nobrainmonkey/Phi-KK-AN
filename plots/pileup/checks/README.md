# Checks of the pileup section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `phi_tof_match.C` | $\phi$ pairs in the mass window (step-4 selection) with a TOF-matched kaon | 0 of 60 coherent; 102 of 412 incoherent, 23 with two (sec:pileup_problem) |
| `rho_intime_by_pt.C(veto)` | The logic of `step03_pileup_weight.C` for one BBC veto (1 either side, 2 both sides), with the in-time fraction of same-half pairs also for $p_T<0.1$ and $0.3<p_T<0.9$ GeV/$c$ (each with its own $f_\mathrm{TOF}$) and the valid-ZDC-vertex fraction of TOF-matched and unmatched pairs. Its all-$p_T$ rows reproduce the chain map and closure | 0.832 ± 0.011 against 0.777 ± 0.047, closure 0.98 and 0.94 (sec:pileup_weight); valid ZDC vertex 29/32% and 24/27% (sec:pileup_clocks) |
| `phi_same_half_by_y.C` | Same-half fraction of the $\phi$ candidates in the mass window of the nominal data skims, in bins of $\lvert y\rvert$ (0–0.1, 0.1–0.3, 0.3–0.5) | at $\lvert y\rvert>0.3$ almost every pair is same-half: 19/19 coherent, 175/182 incoherent (sec:pileup_weight) |
