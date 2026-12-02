# Checks of the yield section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `mass_fit_chi2.C` | Refit of the coherent mass spectrum with the step-5 model and options: correlation matrix, the $\chi^2$ that ROOT reports after the weighted likelihood fit, and Baker–Cousins, Neyman and Pearson by hand | $\chi^2$ is the Baker–Cousins likelihood ratio (39.7/34); correlations 0.998–1.000 and 0.86–0.87 (sec:yield_fit, tab:yield_fits) |
