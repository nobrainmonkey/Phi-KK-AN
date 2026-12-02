# Figures: out-of-time pileup correction

All made by `pileup_figures.C` (run from this folder: `root -l -b -q pileup_figures.C`), in the note
style of `../NoteStyle.h` (data: black filled circles; second data set: blue open circles; fit, model
or expectation: red; reference lines and bands: grey). Every number is in `pileup_figures.txt`.

Parts B and C repeat the counting of chain step 3 (`results/<sample>/step03_pileup_weight.C`) with the
nominal cuts, so that every ingredient can be drawn; the macro compares its in-time fractions with the
ones the chain saved (largest difference 0.000000: the same pairs, the same random numbers). Parts D
and E read the data skim and the last chain step. `<s>` = `coherent`, `incoherent`: the two chains
measure their own map, because the rho selection uses the BBC veto of the sample.

Story order: A evidence, B the ZDC vertex (the second clock), C the three pass rates and the in-time
fraction, D topology and the weights of the phi pairs, E uncertainty and check.

| file | macro | what it shows (caption-ready) | numbers worth quoting |
|---|---|---|---|
| **A. Evidence** | | | |
| `pileup_phi_vz_width.pdf` (NEW) | `pileup_figures.C` | $V_z$ of the coherent and incoherent $\phi$ candidates in the mass window, nominal selection but $\lvert V_z\rvert\le100$ cm and no pileup weight, against TOF-matched $\rho^0$ (both tracks in the TOF acceptance); each normalised to unit area. Dashed lines: the vertex window. | Gaussian $\sigma$: coherent $\phi$ $33.3\pm3.2$ cm (61 pairs, rms 33.0), incoherent $\phi$ $24.1\pm0.8$ cm (440 pairs, rms 23.8), TOF-matched $\rho^0$ $22.2\pm0.1$ cm. Outside $\lvert V_z+5\rvert\le45$ cm: 11.5%, 6.4%, 4.6% |
| `pileup_rho_vz_tof.pdf` | same | $V_z$ of $\rho^0\to\pi^+\pi^-$ pairs with at least one TOF-matched track and with none, both tracks inside the TOF acceptance ($\lvert\eta\rvert<0.5$, $p_T>0.2$ GeV/$c$), each normalised to its pairs in $\lvert V_z+5\rvert<20$ cm. Selection: BBC veto (neither side), $N_\text{prim}=2$, $V_r\le5$ cm, $\lvert n\sigma_\pi\rvert<3$, $N_\text{hits}\ge20$, $0.6<M<0.95$ GeV/$c^2$, $p_T^{\pi\pi}<1$ GeV/$c$, $\lvert y\rvert<1$. | 26375 TOF-matched pairs (17871 in the core), 7627 without (2945 in the core) |
| `pileup_rho_vz_ratio.pdf` | same | Ratio of the two distributions (no TOF match over TOF-matched), log scale. | 1 in the core by construction, about 5 at the edges of the window, about 50 at $\lvert V_z\rvert=100$ cm |
| `pileup_rate_ratio.pdf` | same | Pairs without a TOF match over TOF-matched pairs against the ZDC coincidence rate, in the core ($\lvert V_z+5\rvert<20$ cm) and in the tails ($>50$ cm), with straight-line fits. | tails: 1.35, 1.77, 3.50, 4.61 in the four rate bins (1.5–2.5, 2.5–3.0, 3.0–3.5, 3.5–4.5 kHz); core $0.116+0.015R$; tail line $\chi^2$/ndf 14.5/2 (rises, not a straight line) |
| `pileup_rate_tail_fraction.pdf` | same | Tail pairs over core pairs against the ZDC rate, for the two classes, log scale. | TOF-matched 0.072, 0.070, 0.038, 0.030; no TOF 0.66, 0.85, 0.77, 0.77 |
| **B. The ZDC vertex** | | | |
| `pileup_zdc_vertex_raw_<s>.pdf` (NEW) | same | Raw ZDC timing vertex (East–West time difference, raw units of about a mm) of the $\rho^0$ pairs of step 3 that have a valid one, for TOF-matched pairs and pairs without a TOF match, unit area. The two agree: the ZDC vertex belongs to the triggered collision whatever the pair is. | valid ZDC vertex: 30.4% of 222188 pairs (coherent chain), 25.1% of 297530 (incoherent chain); 58.6% / 59.0% of the valid ones are TOF-matched |
| `pileup_zdc_vs_vz_tof_<s>.pdf` (NEW) | same | ZDC vertex against TPC $V_z$ for TOF-matched pairs (in time): one diagonal. Line: the calibration. Log $z$. | – |
| `pileup_zdc_vs_vz_notof_<s>.pdf` (NEW) | same | The same for pairs without a TOF match: the diagonal plus a horizontal band, pairs whose ZDC vertex sits in the luminous region while the TPC vertex is anywhere. | – |
| `pileup_zdc_calibration_<s>.pdf` (NEW) | same | Mean ZDC vertex of the TOF-matched pairs against TPC $V_z$ (5 cm bins inside the window) with the fitted straight line. | coherent chain: ZDC $=-66.6+8.492\,V_z$, $\chi^2$/ndf 19.1/16; incoherent chain: $-66.4+8.381\,V_z$, 16.6/16 |
| `pileup_zdc_residual_<s>.pdf` | same | Calibrated ZDC vertex minus TPC $V_z$ for TOF-matched pairs with $\lvert V_z+5\rvert<20$ cm, with the Gaussian core (fit in $\pm60$ cm) and the $\pm2\sigma$ window that defines "follows". | $\sigma=11.4$ cm, window $\pm22.7$ cm (coherent); $11.7$, $\pm23.4$ cm (incoherent) |
| `pileup_zdc_residual_classes_<s>.pdf` (NEW) | same | The same residual at $30\le\lvert V_z+5\rvert<45$ cm for three samples, unit area: TOF-matched pairs (in time), same-half pairs, and same-half pairs given the ZDC vertex of another event (20 random in-time ZDC vertices per pair: the chance sample). The fraction inside the dashed window is $f_\text{TOF}$, $f_\text{pairs}$, $f_\text{chance}$. | the chance sample has two bumps at about $\pm(30$–$45)$ cm: a random ZDC vertex comes from the centre of the luminous region |
| **C. The in-time fraction** | | | |
| `pileup_pass_rates_samehalf_<s>.pdf` (NEW) | same | The three pass rates against $\lvert V_z+5\rvert$ for same-half pairs: $f_\text{TOF}$ (TOF-matched pairs), $f_\text{pairs}$ (the pairs of the class), $f_\text{chance}$ (random ZDC vertex). The in-time fraction is $(f_\text{pairs}-f_\text{chance})/(f_\text{TOF}-f_\text{chance})$. | table below |
| `pileup_pass_rates_other_<s>.pdf` (NEW) | same | The same for pairs with a membrane-crossing track or one track in each TPC half: $f_\text{pairs}$ sits on $f_\text{TOF}$. | table below |
| `pileup_in_time_fraction_<s>.pdf` | same | In-time fraction of $\rho^0$ pairs ($p_T^{\pi\pi}<0.9$ GeV/$c$) against $\lvert V_z+5\rvert$: same-half pairs (the pileup weight $w$), crossing or opposite-half pairs (must be 1), and all pairs. Band: error-weighted mean of the second class, the closure of the method. | weight 0.93 (0–5 cm) to 0.44 (40–45 cm) coherent, 0.93 to 0.47 incoherent; closure $0.969\pm0.012$ and $0.968\pm0.012$ |
| **D. Topology and weights** | | | |
| `pileup_phi_weights_<s>.pdf` (NEW) | same | Pileup weights of the $\phi$ pairs in the mass window (the bin at 1 holds the crossing / opposite-half pairs). | coherent: 49 of 54 same-half, mean weight 0.816 (same-half 0.797); incoherent: 316 of 412, mean 0.879 (same-half 0.842) |
| `pileup_mean_weight_<s>_pt.pdf`, `..._y.pdf` (NEW) | same | Mean weight of the mass-window pairs per analysis bin; dashed: all bins. One minus the mean weight is the size of the correction in the bin. | coherent $p_T$: 0.833, 0.807, 0.786, 0.853; $y$: 0.776, 0.849, 0.809. Incoherent $p_T$: 0.874, 0.900, 0.878, 0.863, 0.884, 0.895, 0.856; $y$: 0.835, 0.897, 0.903, 0.904, 0.865 |
| **E. Uncertainty and check** | | | |
| `pileup_toy_yield_<s>.pdf` (NEW) | same | Yield $S$ of the whole sample recomputed with each of the 500 toy maps (every bin of the map moved independently within its error, $R$ fixed); line: nominal map; band: $\pm$ RMS. Same seed as the chain. | coherent: $S=38.72$, RMS 0.484 = 1.25%; incoherent: $S=319.92$, RMS 3.16 = 0.99% (identical to the chain) |
| `pileup_closure_windows.pdf` (NEW) | same | Closure of the method (mean in-time fraction of crossing / opposite-half pairs) for matching windows of 1.5, 2 and 2.5 $\sigma$ (chain runs `pileup_window15`, `nominal`, `pileup_window25`), both chains. | coherent $0.971\pm0.012$, $0.969\pm0.012$, $0.966\pm0.014$; incoherent $0.968\pm0.012$, $0.968\pm0.012$, $0.965\pm0.014$ |
| `pileup_uncertainty_<s>_pt.pdf`, `..._y.pdf` | same | Relative uncertainty of the yield from the pileup weight per bin: statistics of the map (toys), closure of the method ($w/c$), and their quadratic sum. | whole sample: coherent 1.25%, 2.87%, 3.13%; incoherent 0.99%, 2.54%, 2.73% |
| `pileup_phi_vz_<s>.pdf` | same | $V_z$ of the sideband-subtracted $\phi$ candidates with the pileup weight and without it (scaled to the same total), against the in-time luminous region of step 7. | $\chi^2$/ndf: coherent 12.3/8 weighted, 15.4/8 unweighted; incoherent 6.3/8 and 6.6/8 |

## The pass rates and the in-time fraction per bin (same-half pairs: the weight)

$f_\text{TOF}$ is measured with all TOF-matched pairs of the bin (the same for every class); $f_\text{chance}$ with 20 random in-time ZDC vertices per pair.

Coherent chain (rho with the either-side veto):

| $\lvert V_z+5\rvert$ [cm] | same-half pairs | TOF pairs | $f_\text{pairs}$ | $f_\text{chance}$ | $f_\text{TOF}$ | in-time fraction | other pairs: $f_\text{pairs}$ | other pairs: in-time |
|---|---|---|---|---|---|---|---|---|
| 0–5 | 7391 | 7881 | 0.702 | 0.485 | 0.718 | $0.930\pm0.031$ | 0.696 | $0.905\pm0.038$ |
| 5–10 | 6991 | 7459 | 0.699 | 0.471 | 0.727 | $0.889\pm0.028$ | 0.730 | $1.000\pm0.035$ |
| 10–15 | 5923 | 6339 | 0.685 | 0.447 | 0.722 | $0.867\pm0.028$ | 0.720 | $0.994\pm0.035$ |
| 15–20 | 4843 | 5247 | 0.678 | 0.415 | 0.730 | $0.836\pm0.027$ | 0.717 | $0.959\pm0.033$ |
| 20–25 | 3722 | 3985 | 0.651 | 0.373 | 0.724 | $0.793\pm0.027$ | 0.713 | $0.969\pm0.033$ |
| 25–30 | 2852 | 2880 | 0.615 | 0.335 | 0.716 | $0.735\pm0.029$ | 0.700 | $0.960\pm0.035$ |
| 30–35 | 2198 | 1986 | 0.558 | 0.288 | 0.712 | $0.637\pm0.029$ | 0.698 | $0.966\pm0.038$ |
| 35–40 | 1667 | 1290 | 0.479 | 0.241 | 0.683 | $0.537\pm0.032$ | 0.685 | $1.000\pm0.046$ |
| 40–45 | 1319 | 843 | 0.427 | 0.202 | 0.708 | $0.444\pm0.030$ | 0.701 | $0.985\pm0.049$ |

Worked example, 40–45 cm: $(0.427-0.202)/(0.708-0.202)=0.444$; the naive $f_\text{pairs}/f_\text{TOF}=0.60$ would count lucky pileup passes as in time.

Incoherent chain (rho with the both-sides veto):

| $\lvert V_z+5\rvert$ [cm] | same-half pairs | TOF pairs | $f_\text{pairs}$ | $f_\text{chance}$ | $f_\text{TOF}$ | in-time fraction | other pairs: in-time |
|---|---|---|---|---|---|---|---|
| 0–5 | 8197 | 8782 | 0.696 | 0.484 | 0.711 | $0.934\pm0.030$ | $0.910\pm0.037$ |
| 5–10 | 7733 | 8324 | 0.692 | 0.470 | 0.716 | $0.903\pm0.028$ | $1.000\pm0.035$ |
| 10–15 | 6562 | 7112 | 0.680 | 0.449 | 0.713 | $0.875\pm0.028$ | $0.985\pm0.034$ |
| 15–20 | 5400 | 5874 | 0.669 | 0.417 | 0.713 | $0.849\pm0.027$ | $0.951\pm0.033$ |
| 20–25 | 4086 | 4410 | 0.650 | 0.380 | 0.716 | $0.803\pm0.028$ | $0.961\pm0.033$ |
| 25–30 | 3148 | 3194 | 0.609 | 0.338 | 0.704 | $0.738\pm0.029$ | $0.964\pm0.036$ |
| 30–35 | 2406 | 2215 | 0.557 | 0.295 | 0.699 | $0.649\pm0.030$ | $0.972\pm0.039$ |
| 35–40 | 1821 | 1429 | 0.488 | 0.251 | 0.683 | $0.549\pm0.031$ | $1.000\pm0.045$ |
| 40–45 | 1444 | 952 | 0.433 | 0.209 | 0.689 | $0.467\pm0.031$ | $0.983\pm0.050$ |

The in-time fraction is limited to the range 0 to 1 (two bins of the other pairs are at the limit 1.000).

## Topology: how many pairs are same-half

| sample | pairs | same-half | fraction |
|---|---|---|---|
| $\rho^0$ of step 3 in the vertex window, coherent chain | 194015 | 119999 | 0.619 |
| $\rho^0$ of step 3 in the vertex window, incoherent chain | 260781 | 159106 | 0.610 |
| coherent $\phi$, mass window | 54 | 49 | 0.907 |
| incoherent $\phi$, mass window | 412 | 316 | 0.767 |

The decay kaons of a $\phi$ go off together, so far more $\phi$ pairs than $\rho^0$ pairs are same-half; this
is why the weight is applied pair by pair and not as one factor measured with $\rho^0$.

Numbers quoted in the note without a figure come from the read-only macros in `checks/` (see `checks/README.md`).
