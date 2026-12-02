# Checks of the event section (numbers without a figure)

Read-only macros that print numbers quoted in the note without a figure. They read the outputs of
`results/` (or the data tuples in `data/`) and write nothing. Run from this folder:
`root -l -b -q <macro>.C+`.

| Macro | Prints | Quoted in the note |
|---|---|---|
| `vr_ring.C` | Vertices of the UPC-like tree `vz_data` in $|V_z|$ intervals: core ($V_r<1.5$ cm), ring ($3<V_r<5$ cm), and $1.8<V_r<2.4$ cm; $V_r$ spectra at small and large $|V_z|$ | 86, 79, 76, 70 thousand vertices with $3<V_r<5$ cm per 25 cm of $|V_z|$; nothing at 2 cm (sec:vz_upclike) |
| `zdc_rate_range.C` | ZDC coincidence rate of the analyzed zdcmb events (`hAllEventZDCCoincidenceRate` of `data/phi-kk-mudst.root`, good runs): first and last filled 10 Hz bin, fraction of events between 1.5 and 5.0 kHz, $1/R$ at 5.0 and 1.5 kHz | 1.35 and 6.6 kHz, 99.6% between 1.5 and 5.0 kHz, 200–700 µs (sec:dataset) |
