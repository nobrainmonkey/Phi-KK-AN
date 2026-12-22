# Figure audit

## 21 December 2026 — Weighted N_prim factor

The 176-page rewritten note uses 360 distinct PDFs in 362 placements.
The ROOT reruns covered 83 result and supporting PDFs. Their two renders
matched at 125 dpi. Among the note panels, 21 changed and the other 339
retain their previous hashes. The file and producer hashes for all 362
placements match [OUTPUT_CHECKS.tsv](OUTPUT_CHECKS.tsv). All 331 figure
and 45 table links in [the manifest](FIGURE_MANIFEST.md) point to the
pages with the corresponding numbered captions.

The rebuild used the existing per-selection event maps, minitrees, yields,
efficiencies and unfolding products. It refreshed the 80 full-chain factors
and all 86 cross-section outputs, including six intermediate checks that
reuse the nominal factor. The 13-point refits, uncertainty assignments,
final spectra and note panels use these cross sections. The frozen 11-point
prior remains independent of this normalization update.

## 14 December 2026 — Full figure audit

All 331 numbered figures in the [176-page note](main.pdf) were checked against
independent ROOT runs. The 362 panel placements use 360 distinct PDFs. Two
mass-fit panels appear twice. All 360 rendered identically at 125 dpi. The
[manifest](FIGURE_MANIFEST.md) maps each placement to its source and page.
[OUTPUT_CHECKS.tsv](OUTPUT_CHECKS.tsv) records the panel and producer hashes.
All 331 figure and 45 table page links matched their printed captions. All 1,600 PDF and PNG files in this analysis snapshot opened successfully. Opening
a file alone establishes readability only.

## Reproduction

For this check ROOT 6.40.02 read the local data, simulation, minitrees and
theory inputs. The ROOT files are local dependencies. Typst 0.15.1 builds
the note directly from the tracked panels. Run the following from the repository
root to build the note and refresh the index.

```sh
(cd analysis_note && typst compile --root .. main.typ && python3 make_manifest.py)
```

Use a separate working directory with the same input files to reproduce the
plots. Rebuild nominal results from the minitrees. Reuse saved variations only
when the inputs and cuts are unchanged. Run the macros named in the manifest
in their own directories. In particular,

- Run the MC histogram and check fillers before the MC drawing macros. Pass
  `../../data/kaon_mudst.root` to the two kaon TOF macros in `plots/track/`.
- Run `plots/yields/yield_figures.C` for each outer sample with an empty
  bootstrap cache in the independent copy. The accepted resamples matched
  the production counts, 993/1,000 and 999/1,000. The retained weight sums and
  ratios matched the checked-in text files. Some trial fits issued numerical
  warnings. The macro checks the retained counts and intervals against step 5.
- Regenerate the incoherent step 8 BBC panels. Run the 13-point joint fit
  before computing the outer-region admixture uncertainties. Rebuild the
  systematic summaries, final cross sections and the intermediate panels with
  [the systematics driver](../results/run_systematics.sh).

Keep the rebuilt PDFs at the same relative paths under a separate root.
Compare them to the indexed files from the original checkout.

```sh
bash analysis_note/check_figures.sh /path/to/independent/rebuild
```

The checker verifies both indexed SHA-256 values, rejects a comparison with
the same file and checks the rendered pages with Poppler. ROOT timestamps
can change PDF bytes without changing the drawing. Rebuilding the manifest
alone does not test the inputs or regenerate figures.

## Results and supporting checks

- The three nominal directories contain 378 plots and the systematics
  directories contain 14. The two outer nominal chains reproduced 42 text
  reports. After refreshing 128 figures, all 246 outer nominal plots matched.
  Four diagnostic ρ-response files are kept in
  [reference_rho](../results/incoherent/reference_rho/).
- The intermediate chain was rerun from its minitree. The two measured
  points, 13 fit inputs, 31 refits, source totals, final error bands and
  projection integrals were checked in ROOT. The 11-point parameters remain
  fixed in [the reference](../results/combined/reference_11pt/).
- Both bin choices and all three spectra in
  [the intermediate MC tests](../mc_analysis/step3_intermediate/) reproduced
  62 PDFs, 62 PNGs and 16 text reports in a separate run.

## Standalone studies outside the measurement

The following differences are confined to independent studies. Their plots
are excluded from the note and the reported cross sections. The audit leaves
these studies and their local ROOT caches together.

| Area | Comparison | Differences to account for before reuse |
|---|---|---|
| `plots/` outside the note | 460 files opened, 360 reproduced, 357 identical | `events/phi_mass_fit_vr3.{pdf,png}` gives a signal yield of 200.76 versus 187.13 with the current macro defaults at 3 cm. `track/PID/nsigmakaon_compare_merged.pdf` gives 0.93 versus 0.91 for the fitted mean. The remaining 100 files have no active equivalent in the present scripts. |
| `data_analysis/` | 125 files opened, 74 compared, 62 identical | The two `mass_fit_yield/output_1d/<sample>/yield_1d_<sample>.pdf` overlays and their text reports use different 2-D projection errors. Rerunning changes errors by up to 0.16 and 0.24 pairs and preserves the 1-D fits. Eight χ²-fit files differ in labels and two angular plots are data-only snapshots. PID control quantities used in the note matched. |
| `mc_analysis/` outside step 3 | 126 files opened, 102 compared, 66 identical | Rebuilding both step 1 and step 2 with the current 2-D projection errors changes 36 files, with unchanged central yields. These are the PDF and PNG versions of `bin_by_bin*`, `unfolding/{unfolding_pt,unfolding_y,unfolding_diagnostics}` and the step 2 `unfolding/unfolding_slope_compare_{pt,y}`. Regenerate folding, corrections and unfolding together before reuse. Twenty efficiency plots were checked for provenance and readability only. Four `folding_alt` files lack a current producer. |

The unmatched or untested standalone files are outside the guarantee for
the 360 distinct note panels. This inventory covers tracked files at the time
of the audit. It excludes local untracked studies and previews.
