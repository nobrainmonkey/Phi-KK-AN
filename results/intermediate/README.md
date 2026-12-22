# Intermediate pair pT

Run the ROOT chain from this directory. The nominal result uses the sideband yield, BBC mode 2 (reject when East and West both fire), and one unfolding iteration with the Combined exponential response and prior. The two bins are (0.10, 0.20] and (0.20, 0.30] GeV/c at |y| < 0.5. Step 19 divides the corrected cross sections by the pT and squared-pT bin widths separately. These points measure the sum of coherent and incoherent production. There is no overlap term or separate rapidity spectrum.

## Running variations

```sh
./run.sh nominal
./run.sh nhits25
./run_systematics.sh 6
./run_systematics.sh 6 --resume
root -l -b -q systematics.C
```

The batch command without `--resume` rebuilds nominal and all registered variations. The reader library and uncut MC minitree are reused. The job count defaults to six. This batch runs only this directory. The final command rebuilds the systematic tables and bands from finished outputs. Run `../run_systematics.sh --reuse` when all three regions have finished and the 13-point fit and plots need rebuilding.

Use `--resume` after an interruption or to add a new variation when existing inputs, code and cuts are unchanged. It trusts existing completed runs. Logs are in `log_systematics/` and `output/<variation>/log/`. A failed job leaves `.incomplete` in its output folder. The driver stops before updating the review table if any job fails.

Add a named branch to `setCuts` in `cuts.h` and register the name, source and comparison type in `variations.txt`. The two rows starting with @ select alternative methods already in the nominal step 19 file. Use `cut` for a Barlow diagnostic, `full` for a same-data difference, `model` for a model alternative, and `check` for a diagnostic. Compare only identical pT bin edges. Run `./run.sh equal_pt2` separately for the other binning.

## Inputs and interpretation

Step 14 uses the [11-point reference fit](../combined/reference_11pt/README.md).
Its two shape parameter sets are fixed in the macro so the two measured bins
do not enter their own response or unfolding prior.

- The data control tuple for step 09 has the mode 1 BBC veto built in. The embedding uses the requested mode. Step 11 runs before step 09 to supply run/ZDC and generated vertex weights for the pass and fail sums.
- The signal-template test uses the nominal step 16 reconstructed mass before the mass-window cut.
- Run nominal first for template, prior and iteration checks. The three prior checks use matched responses and starting spectra with the same data, one iteration, PID weights and feed-in treatment. Flat and scan minimum use the separate step 18 directories and the corresponding step 16 efficiencies. The dipole rebuilds the MC weights and response with the frozen 11-point dipole parameters. It retains the low-pT interference term. Its last fit parameter is Q0 squared. The step 15 exponential scan is kept as a separate reference.
- The scan minimum uses the same two data bins and has zero fit degrees of freedom. Its uncertainty is conditional on that slope. Iteration checks change only the number of iterations.

## Systematics

The outputs are in `output/systematics/`. The source files in `sources/` retain
the signed variations as complete spectra. The [shared rules](../SYSTEMATICS.md)
apply to the pT bins. Nprim (4.38%), pileup weight, BBC and vertex efficiency,
and branching ratio are common within the region.

| File | Contents |
|---|---|
| `systematics.root`, `systematics.txt` | Integrated tests, assignments, nominal pT and pT² spectra with statistical errors, systematic bands and relative source contributions. The integrated statistical error uses the full step 19 covariance. |
| `pt_summary.tsv` | Differential results, absolute errors and relative contributions for the analysis note. |
| `pt_assignments.txt` | Barlow tests of nhits and PID. Full differences for the mass window, signal template, fitmax115, yield, 1-D correction and dipole prior. Each bin takes the largest eligible contribution per source. |
| `variation_shifts.txt`, `variation_shifts.pdf` | Signed shifts including diagnostic checks. The text file also records accepted bootstrap trials. The ROOT histogram `relative_shifts` stores fractions. |

The 1.10 GeV fit endpoint, alternative mass binnings, flat and best-scan priors,
and iterations 2–4 serve as stability checks. The background-shape checks enter
no additional systematic term because the yield already includes the step 05
uncertainty of the shared ratio R.
