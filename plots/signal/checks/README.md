# Checks of the candidate section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `coherent_kaon_momenta.C` | Kaons of the 54 coherent mass-window pairs (`results/coherent/output/nominal/data_skim/skim.root`): fraction with $p<0.2$ GeV/$c$, largest $p$, mean $p_T$; $p^*$, $m_\phi-2m_K$, and $\eta$ of a kaon emitted at 90° in the rest frame of a $\phi$ at $y=0.5$ (PDG masses) | most coherent kaons below 0.2 GeV/$c$ (sec:nsigk_tof); momenta below about 0.3 GeV/$c$ (sec:coh_pid); $p_T\approx0.13$ GeV/$c$ and $\lvert\eta\rvert\approx1.5$ at $\lvert y\rvert=0.5$ (sec:coh_pair); 32 MeV/$c^2$ and 127 MeV/$c$ (sec:strategy, eq:kaon_momentum) |
