# Analysis note figure manifest

STAR Run 19, Au+Au at 200 GeV · generated 23 December 2026 by `make_manifest.py`

Look up a figure by its number or Typst label. Each row links to the page of the compiled note, the
declaration in the section file, the ROOT macro that writes the figure, and the PDF files included.
For a figure with several panels the links follow the printed order.

| Coverage | Count |
|---|---:|
| Numbered figures | 333 |
| PDF panel placements | 364 |
| Distinct panel PDFs | 362 |
| ROOT macros | 39 |
| Numbered tables | 45 |
| Panel files missing | 0 |
| Missing producer paths | 0 |
| Panel files older than their macro | 0 |

This manifest records where every figure comes from. It is built from the note sources and from the
`FIGURES.md` tables in `plots/`; it does not rerun the macros. [OUTPUT_CHECKS.tsv](OUTPUT_CHECKS.tsv) has one
row per panel placement with its SHA-256, its producer, and whether the producer was edited after the file was
written. See [Figure audit](FIGURE_AUDIT.md) for the independent ROOT rebuild and rendering checks.

Style: all figures use the look of `plots/events/PlotStyle.h` / `plots/NoteStyle.h`, except the final result
plots of `results/combined/` (cross sections, combined fit) and `plots/final/` (publication), which keep their own.

## Dataset and Trigger

Figure declarations are in [02_dataset_and_trigger.typ](sections/02_dataset_and_trigger.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 1 | [p. 9](main.pdf#page=9) | [fig:run19_zdcmb_rate](sections/02_dataset_and_trigger.typ#L30) | [event_quantities.C](../plots/events/event_quantities.C) | [all_bbc_zdc_coin.pdf](../plots/events/all_bbc_zdc_coin.pdf) |
| 2 | [p. 9](main.pdf#page=9) | [fig:run19_zdcua](sections/02_dataset_and_trigger.typ#L35) | [event_quantities.C](../plots/events/event_quantities.C) | [all_zdc_ua.pdf](../plots/events/all_zdc_ua.pdf) |
| 3 | [p. 10](main.pdf#page=10) | [fig:run19_lumi_vs_zdc_rate](sections/02_dataset_and_trigger.typ#L49) | [lumi_vs_events.C](../plots/events/lumi_vs_events.C) | [zdc_rate_vs_lumi.pdf](../plots/events/zdc_rate_vs_lumi.pdf) |
| 4 | [p. 11](main.pdf#page=11) | [fig:run19_lumi_vs_events](sections/02_dataset_and_trigger.typ#L54) | [lumi_vs_events.C](../plots/events/lumi_vs_events.C) | [lumi_vs_events.pdf](../plots/events/lumi_vs_events.pdf) |

## Track Selection and Particle Identification

Figure declarations are in [04_track_selection_and_pid.typ](sections/04_track_selection_and_pid.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 5 | [p. 17](main.pdf#page=17) | [fig:nhitsfit_lin](sections/04_track_selection_and_pid.typ#L87) | [track_qa.C](../plots/track/track_qa.C) | [track_nhitsfit.pdf](../plots/track/qa/track/track_nhitsfit.pdf) |
| 6 | [p. 17](main.pdf#page=17) | [fig:nhitsfit_log](sections/04_track_selection_and_pid.typ#L88) | [track_qa.C](../plots/track/track_qa.C) | [track_nhitsfit_log.pdf](../plots/track/qa/track/track_nhitsfit_log.pdf) |
| 7 | [p. 18](main.pdf#page=18) | [fig:nhitsposs](sections/04_track_selection_and_pid.typ#L101) | [track_qa.C](../plots/track/track_qa.C) | [track_nhitsposs.pdf](../plots/track/qa/track/track_nhitsposs.pdf) |
| 8 | [p. 18](main.pdf#page=18) | [fig:itpc_rows](sections/04_track_selection_and_pid.typ#L102) | [track_qa.C](../plots/track/track_qa.C) | [track_itpc_rows.pdf](../plots/track/qa/track/track_itpc_rows.pdf) |
| 9 | [p. 19](main.pdf#page=19) | [fig:dedx_p](sections/04_track_selection_and_pid.typ#L119) | [track_qa.C](../plots/track/track_qa.C) | [track_p_dedx_expected_all.pdf](../plots/track/qa/track2d/track_p_dedx_expected_all.pdf) |
| 10 | [p. 19](main.pdf#page=19) | [fig:nsigk_p](sections/04_track_selection_and_pid.typ#L120) | [track_qa.C](../plots/track/track_qa.C) | [track_p_nsigma_kaon_all.pdf](../plots/track/qa/track2d/track_p_nsigma_kaon_all.pdf) |
| 11 | [p. 19](main.pdf#page=19) | [fig:nsig_1d_k](sections/04_track_selection_and_pid.typ#L121) | [track_qa.C](../plots/track/track_qa.C) | [track_nsigma_kaon.pdf](../plots/track/qa/track/track_nsigma_kaon.pdf) |
| 12 | [p. 19](main.pdf#page=19) | [fig:nsig_1d_pi](sections/04_track_selection_and_pid.typ#L122) | [track_qa.C](../plots/track/track_qa.C) | [track_nsigma_pion.pdf](../plots/track/qa/track/track_nsigma_pion.pdf) |
| 13 | [p. 20](main.pdf#page=20) | [fig:tof_m2_all](sections/04_track_selection_and_pid.typ#L155) | [kaon_tof_qa.C](../plots/track/kaon_tof_qa.C) | [track_m2_all.pdf](../plots/track/PID/track_m2_all.pdf) |
| 14 | [p. 20](main.pdf#page=20) | [fig:tof_m2_kaon](sections/04_track_selection_and_pid.typ#L156) | [kaon_tof_qa.C](../plots/track/kaon_tof_qa.C) | [track_m2.pdf](../plots/track/PID/track_m2.pdf) |
| 15 | [p. 21](main.pdf#page=21) | [fig:tof_nsigk_p](sections/04_track_selection_and_pid.typ#L157) | [kaon_tof_qa.C](../plots/track/kaon_tof_qa.C) | [track_p_nsigma_kaon.pdf](../plots/track/PID/track_p_nsigma_kaon.pdf) |
| 16 | [p. 21](main.pdf#page=21) | [fig:tof_nsigk_mean](sections/04_track_selection_and_pid.typ#L158) | [kaon_tof.C](../plots/track/kaon_tof.C) | [nsigmakaon_mean_vs_p.pdf](../plots/track/PID/nsigmakaon_mean_vs_p.pdf) |
| 17 | [p. 22](main.pdf#page=22) | [fig:tof_nsigk_fits](sections/04_track_selection_and_pid.typ#L184) | [kaon_tof.C](../plots/track/kaon_tof.C) | [nsigmakaon_fit_pbin_00.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_00.pdf) · [nsigmakaon_fit_pbin_01.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_01.pdf) · [nsigmakaon_fit_pbin_02.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_02.pdf) · [nsigmakaon_fit_pbin_03.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_03.pdf) · [nsigmakaon_fit_pbin_04.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_04.pdf) · [nsigmakaon_fit_pbin_05.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_05.pdf) · [nsigmakaon_fit_pbin_06.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_06.pdf) · [nsigmakaon_fit_pbin_07.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_07.pdf) · [nsigmakaon_fit_pbin_08.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_08.pdf) · [nsigmakaon_fit_pbin_09.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_09.pdf) · [nsigmakaon_fit_pbin_10.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_10.pdf) · [nsigmakaon_fit_pbin_11.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_11.pdf) · [nsigmakaon_fit_pbin_12.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_12.pdf) · [nsigmakaon_fit_pbin_13.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_13.pdf) · [nsigmakaon_fit_pbin_14.pdf](../plots/track/PID/fits/nsigmakaon_fit_pbin_14.pdf) |
| 18 | [p. 23](main.pdf#page=23) | [fig:phi_probe_mass](sections/04_track_selection_and_pid.typ#L202) | [kaon_phi.C](../plots/track/kaon_phi.C) | [mass.pdf](../plots/track/PID/phi/mass.pdf) |
| 19 | [p. 23](main.pdf#page=23) | [fig:phi_nsigk_mean](sections/04_track_selection_and_pid.typ#L203) | [kaon_phi.C](../plots/track/kaon_phi.C) | [mean_vs_p.pdf](../plots/track/PID/phi/mean_vs_p.pdf) |

## Candidate Selection

Figure declarations are in [05_candidates.typ](sections/05_candidates.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 20 | [p. 25](main.pdf#page=25) | [fig:pt_regions](sections/05_candidates.typ#L26) | [track_qa.C](../plots/track/track_qa.C) | [pair_pt_regions.pdf](../plots/track/qa/pair/pair_pt_regions.pdf) |
| 21 | [p. 26](main.pdf#page=26) | [fig:coh_nm1_vz](sections/05_candidates.typ#L59) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [nm1_vz.pdf](../plots/signal/coherent/nm1_vz.pdf) |
| 22 | [p. 26](main.pdf#page=26) | [fig:coh_nm1_vr](sections/05_candidates.typ#L60) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [nm1_vr.pdf](../plots/signal/coherent/nm1_vr.pdf) |
| 23 | [p. 27](main.pdf#page=27) | [fig:coh_nm1_pair_pt](sections/05_candidates.typ#L77) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [nm1_pair_pt.pdf](../plots/signal/coherent/nm1_pair_pt.pdf) |
| 24 | [p. 27](main.pdf#page=27) | [fig:coh_rapidity_full](sections/05_candidates.typ#L78) | [coherent_rap_range.C](../plots/signal/coherent_rap_range.C) | [pair_rapidity.pdf](../plots/signal/coherent_rap_range/pair_rapidity.pdf) |
| 25 | [p. 27](main.pdf#page=27) | [fig:coh_rap_0](sections/05_candidates.typ#L79) | [coherent_rap_range.C](../plots/signal/coherent_rap_range.C) | [mass_rapidity_bin0.pdf](../plots/signal/coherent_rap_range/mass_rapidity_bin0.pdf) |
| 26 | [p. 27](main.pdf#page=27) | [fig:coh_rap_1](sections/05_candidates.typ#L80) | [coherent_rap_range.C](../plots/signal/coherent_rap_range.C) | [mass_rapidity_bin1.pdf](../plots/signal/coherent_rap_range/mass_rapidity_bin1.pdf) |
| 27 | [p. 28](main.pdf#page=28) | [fig:coh_rap_2](sections/05_candidates.typ#L81) | [coherent_rap_range.C](../plots/signal/coherent_rap_range.C) | [mass_rapidity_bin2.pdf](../plots/signal/coherent_rap_range/mass_rapidity_bin2.pdf) |
| 28 | [p. 28](main.pdf#page=28) | [fig:coh_rap_3](sections/05_candidates.typ#L82) | [coherent_rap_range.C](../plots/signal/coherent_rap_range.C) | [mass_rapidity_bin3.pdf](../plots/signal/coherent_rap_range/mass_rapidity_bin3.pdf) |
| 29 | [p. 28](main.pdf#page=28) | [fig:coh_nm1_pid](sections/05_candidates.typ#L92) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [nm1_pid.pdf](../plots/signal/coherent/nm1_pid.pdf) |
| 30 | [p. 29](main.pdf#page=29) | [fig:coh_nm1_trackpt](sections/05_candidates.typ#L109) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [nm1_track_pt_max.pdf](../plots/signal/coherent/nm1_track_pt_max.pdf) |
| 31 | [p. 29](main.pdf#page=29) | [fig:coh_mass_trackpt](sections/05_candidates.typ#L110) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [mass_track_pt_selection.pdf](../plots/signal/coherent/mass_track_pt_selection.pdf) |
| 32 | [p. 30](main.pdf#page=30) | [fig:coh_mass](sections/05_candidates.typ#L122) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [mass.pdf](../plots/signal/coherent/mass.pdf) |
| 33 | [p. 30](main.pdf#page=30) | [fig:coh_pair_pt](sections/05_candidates.typ#L128) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [pair_pt.pdf](../plots/signal/coherent/pair_pt.pdf) |
| 34 | [p. 30](main.pdf#page=30) | [fig:coh_pair_y](sections/05_candidates.typ#L129) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [pair_rapidity.pdf](../plots/signal/coherent/pair_rapidity.pdf) |
| 35 | [p. 31](main.pdf#page=31) | [fig:coh_pair_phi](sections/05_candidates.typ#L130) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [pair_phi.pdf](../plots/signal/coherent/pair_phi.pdf) |
| 36 | [p. 32](main.pdf#page=32) | [fig:incoh_nm1_pt](sections/05_candidates.typ#L166) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [nm1_pair_pt.pdf](../plots/signal/incoherent/nm1_pair_pt.pdf) |
| 37 | [p. 32](main.pdf#page=32) | [fig:incoh_nm1_y](sections/05_candidates.typ#L167) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [nm1_pair_y.pdf](../plots/signal/incoherent/nm1_pair_y.pdf) |
| 38 | [p. 33](main.pdf#page=33) | [fig:incoh_nsig_k](sections/05_candidates.typ#L187) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [nsigma_kaon.pdf](../plots/signal/incoherent/pid_study/figures/nsigma_kaon.pdf) |
| 39 | [p. 33](main.pdf#page=33) | [fig:incoh_nsig_e](sections/05_candidates.typ#L188) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [nsigma_electron.pdf](../plots/signal/incoherent/pid_study/figures/nsigma_electron.pdf) |
| 40 | [p. 33](main.pdf#page=33) | [fig:incoh_nsig_pi](sections/05_candidates.typ#L189) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [nsigma_pion.pdf](../plots/signal/incoherent/pid_study/figures/nsigma_pion.pdf) |
| 41 | [p. 33](main.pdf#page=33) | [fig:incoh_nsig_p](sections/05_candidates.typ#L190) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [nsigma_proton.pdf](../plots/signal/incoherent/pid_study/figures/nsigma_proton.pdf) |
| 42 | [p. 34](main.pdf#page=34) | [fig:incoh_chi2_kk](sections/05_candidates.typ#L191) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [chi2_kk_full.pdf](../plots/signal/incoherent/pid_study/figures/chi2_kk_full.pdf) |
| 43 | [p. 34](main.pdf#page=34) | [fig:incoh_chi2_ee](sections/05_candidates.typ#L192) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [chi2_ee_full.pdf](../plots/signal/incoherent/pid_study/figures/chi2_ee_full.pdf) |
| 44 | [p. 34](main.pdf#page=34) | [fig:incoh_chi2_pipi](sections/05_candidates.typ#L193) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [chi2_pipi_full.pdf](../plots/signal/incoherent/pid_study/figures/chi2_pipi_full.pdf) |
| 45 | [p. 34](main.pdf#page=34) | [fig:incoh_chi2_pp](sections/05_candidates.typ#L194) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [chi2_pp_full.pdf](../plots/signal/incoherent/pid_study/figures/chi2_pp_full.pdf) |
| 46 | [p. 34](main.pdf#page=34) | [fig:incoh_kaon_plane](sections/05_candidates.typ#L200) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [nsigma_kaon_pair.pdf](../plots/signal/incoherent/pid_study/figures/nsigma_kaon_pair.pdf) |
| 47 | [p. 35](main.pdf#page=35) | [fig:incoh_electron_plane](sections/05_candidates.typ#L228) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [kk_vs_ee.pdf](../plots/signal/incoherent/pid_study/figures/kk_vs_ee.pdf) |
| 48 | [p. 36](main.pdf#page=36) | [fig:incoh_mass_ecut](sections/05_candidates.typ#L234) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [mass_electron_cuts.pdf](../plots/signal/incoherent/pid_study/figures/mass_electron_cuts.pdf) |
| 49 | [p. 36](main.pdf#page=36) | [fig:incoh_mass_erej](sections/05_candidates.typ#L235) | [pid_plots.C](../plots/signal/incoherent/pid_study/pid_plots.C) | [mass_rejected_electron.pdf](../plots/signal/incoherent/pid_study/figures/mass_rejected_electron.pdf) |
| 50 | [p. 37](main.pdf#page=37) | [fig:incoh_tof_loss](sections/05_candidates.typ#L272) | [tof_pool.C](../plots/signal/incoherent/pid_study/tof_pool.C) | [tof_electron_loss.pdf](../plots/signal/incoherent/pid_study/figures/tof_electron_loss.pdf) |
| 51 | [p. 37](main.pdf#page=37) | [fig:incoh_tof_ee](sections/05_candidates.typ#L273) | [tof_pool.C](../plots/signal/incoherent/pid_study/tof_pool.C) | [tof_ee_response.pdf](../plots/signal/incoherent/pid_study/figures/tof_ee_response.pdf) |
| 52 | [p. 38](main.pdf#page=38) | [fig:incoh_mass](sections/05_candidates.typ#L285) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [mass.pdf](../plots/signal/incoherent/mass.pdf) |
| 53 | [p. 38](main.pdf#page=38) | [fig:incoh_pair_pt](sections/05_candidates.typ#L291) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [pair_pt.pdf](../plots/signal/incoherent/pair_pt.pdf) |
| 54 | [p. 38](main.pdf#page=38) | [fig:incoh_pair_y](sections/05_candidates.typ#L292) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [pair_rapidity.pdf](../plots/signal/incoherent/pair_rapidity.pdf) |
| 55 | [p. 39](main.pdf#page=39) | [fig:incoh_pair_phi](sections/05_candidates.typ#L293) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [pair_phi.pdf](../plots/signal/incoherent/pair_phi.pdf) |

## Out-of-Time Pileup Correction

Figure declarations are in [06_pileup.typ](sections/06_pileup.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 56 | [p. 43](main.pdf#page=43) | [fig:pileup_phi_width](sections/06_pileup.typ#L30) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_phi_vz_width.pdf](../plots/pileup/pileup_phi_vz_width.pdf) |
| 57 | [p. 44](main.pdf#page=44) | [fig:pileup_tof_vz](sections/06_pileup.typ#L36) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_rho_vz_tof.pdf](../plots/pileup/pileup_rho_vz_tof.pdf) |
| 58 | [p. 44](main.pdf#page=44) | [fig:pileup_tof_ratio](sections/06_pileup.typ#L37) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_rho_vz_ratio.pdf](../plots/pileup/pileup_rho_vz_ratio.pdf) |
| 59 | [p. 44](main.pdf#page=44) | [fig:pileup_rate](sections/06_pileup.typ#L38) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_rate_ratio.pdf](../plots/pileup/pileup_rate_ratio.pdf) |
| 60 | [p. 44](main.pdf#page=44) | [fig:pileup_rate_tail](sections/06_pileup.typ#L39) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_rate_tail_fraction.pdf](../plots/pileup/pileup_rate_tail_fraction.pdf) |
| 61 | [p. 45](main.pdf#page=45) | [fig:pileup_zdc_raw](sections/06_pileup.typ#L52) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_vertex_raw_coherent.pdf](../plots/pileup/pileup_zdc_vertex_raw_coherent.pdf) |
| 62 | [p. 46](main.pdf#page=46) | [fig:pileup_zdc_tof](sections/06_pileup.typ#L58) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_vs_vz_tof_coherent.pdf](../plots/pileup/pileup_zdc_vs_vz_tof_coherent.pdf) |
| 63 | [p. 46](main.pdf#page=46) | [fig:pileup_zdc_notof](sections/06_pileup.typ#L59) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_vs_vz_notof_coherent.pdf](../plots/pileup/pileup_zdc_vs_vz_notof_coherent.pdf) |
| 64 | [p. 46](main.pdf#page=46) | [fig:pileup_zdc_calib](sections/06_pileup.typ#L60) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_calibration_coherent.pdf](../plots/pileup/pileup_zdc_calibration_coherent.pdf) |
| 65 | [p. 46](main.pdf#page=46) | [fig:pileup_residual](sections/06_pileup.typ#L61) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_residual_coherent.pdf](../plots/pileup/pileup_zdc_residual_coherent.pdf) |
| 66 | [p. 47](main.pdf#page=47) | [fig:pileup_residual_classes](sections/06_pileup.typ#L81) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_zdc_residual_classes_coherent.pdf](../plots/pileup/pileup_zdc_residual_classes_coherent.pdf) |
| 67 | [p. 47](main.pdf#page=47) | [fig:pileup_pass_same](sections/06_pileup.typ#L82) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_pass_rates_samehalf_coherent.pdf](../plots/pileup/pileup_pass_rates_samehalf_coherent.pdf) |
| 68 | [p. 48](main.pdf#page=48) | [fig:pileup_pass_other](sections/06_pileup.typ#L83) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_pass_rates_other_coherent.pdf](../plots/pileup/pileup_pass_rates_other_coherent.pdf) |
| 69 | [p. 48](main.pdf#page=48) | [fig:pileup_fraction](sections/06_pileup.typ#L84) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_in_time_fraction_coherent.pdf](../plots/pileup/pileup_in_time_fraction_coherent.pdf) |
| 70 | [p. 50](main.pdf#page=50) | [fig:pileup_weights_coh](sections/06_pileup.typ#L150) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_phi_weights_coherent.pdf](../plots/pileup/pileup_phi_weights_coherent.pdf) |
| 71 | [p. 50](main.pdf#page=50) | [fig:pileup_weights_incoh](sections/06_pileup.typ#L151) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_phi_weights_incoherent.pdf](../plots/pileup/pileup_phi_weights_incoherent.pdf) |
| 72 | [p. 51](main.pdf#page=51) | [fig:pileup_meanw_coh_pt](sections/06_pileup.typ#L152) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_mean_weight_coherent_pt.pdf](../plots/pileup/pileup_mean_weight_coherent_pt.pdf) |
| 73 | [p. 51](main.pdf#page=51) | [fig:pileup_meanw_coh_y](sections/06_pileup.typ#L153) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_mean_weight_coherent_y.pdf](../plots/pileup/pileup_mean_weight_coherent_y.pdf) |
| 74 | [p. 51](main.pdf#page=51) | [fig:pileup_meanw_incoh_pt](sections/06_pileup.typ#L154) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_mean_weight_incoherent_pt.pdf](../plots/pileup/pileup_mean_weight_incoherent_pt.pdf) |
| 75 | [p. 51](main.pdf#page=51) | [fig:pileup_meanw_incoh_y](sections/06_pileup.typ#L155) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_mean_weight_incoherent_y.pdf](../plots/pileup/pileup_mean_weight_incoherent_y.pdf) |
| 76 | [p. 51](main.pdf#page=51) | [fig:pileup_fraction_incoh](sections/06_pileup.typ#L156) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_in_time_fraction_incoherent.pdf](../plots/pileup/pileup_in_time_fraction_incoherent.pdf) |
| 77 | [p. 53](main.pdf#page=53) | [fig:pileup_windows](sections/06_pileup.typ#L169) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_closure_windows.pdf](../plots/pileup/pileup_closure_windows.pdf) |
| 78 | [p. 53](main.pdf#page=53) | [fig:pileup_toys_coh](sections/06_pileup.typ#L175) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_toy_yield_coherent.pdf](../plots/pileup/pileup_toy_yield_coherent.pdf) |
| 79 | [p. 53](main.pdf#page=53) | [fig:pileup_toys_incoh](sections/06_pileup.typ#L176) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_toy_yield_incoherent.pdf](../plots/pileup/pileup_toy_yield_incoherent.pdf) |
| 80 | [p. 54](main.pdf#page=54) | [fig:pileup_unc_coh_pt](sections/06_pileup.typ#L177) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_uncertainty_coherent_pt.pdf](../plots/pileup/pileup_uncertainty_coherent_pt.pdf) |
| 81 | [p. 54](main.pdf#page=54) | [fig:pileup_unc_coh_y](sections/06_pileup.typ#L178) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_uncertainty_coherent_y.pdf](../plots/pileup/pileup_uncertainty_coherent_y.pdf) |
| 82 | [p. 54](main.pdf#page=54) | [fig:pileup_unc_incoh_pt](sections/06_pileup.typ#L179) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_uncertainty_incoherent_pt.pdf](../plots/pileup/pileup_uncertainty_incoherent_pt.pdf) |
| 83 | [p. 54](main.pdf#page=54) | [fig:pileup_unc_incoh_y](sections/06_pileup.typ#L180) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_uncertainty_incoherent_y.pdf](../plots/pileup/pileup_uncertainty_incoherent_y.pdf) |
| 84 | [p. 55](main.pdf#page=55) | [fig:pileup_phi_vz](sections/06_pileup.typ#L181) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_phi_vz_coherent.pdf](../plots/pileup/pileup_phi_vz_coherent.pdf) |
| 85 | [p. 55](main.pdf#page=55) | [fig:pileup_phi_vz_incoh](sections/06_pileup.typ#L182) | [pileup_figures.C](../plots/pileup/pileup_figures.C) | [pileup_phi_vz_incoherent.pdf](../plots/pileup/pileup_phi_vz_incoherent.pdf) |

## Signal Extraction

Figure declarations are in [07_yields.typ](sections/07_yields.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 86 | [p. 56](main.pdf#page=56) | [fig:yield_ls_coh](sections/07_yields.typ#L30) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_ls_coherent.pdf](../plots/yields/yield_mass_ls_coherent.pdf) |
| 87 | [p. 56](main.pdf#page=56) | [fig:yield_ls_incoh](sections/07_yields.typ#L31) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_ls_incoherent.pdf](../plots/yields/yield_mass_ls_incoherent.pdf) |
| 88 | [p. 58](main.pdf#page=58) | [fig:yield_fit_coh](sections/07_yields.typ#L57) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_fit_coherent.pdf](../plots/yields/yield_mass_fit_coherent.pdf) |
| 89 | [p. 58](main.pdf#page=58) | [fig:yield_fit_incoh](sections/07_yields.typ#L58) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_fit_incoherent.pdf](../plots/yields/yield_mass_fit_incoherent.pdf) |
| 90 | [p. 58](main.pdf#page=58) | [fig:yield_shapes_coh](sections/07_yields.typ#L59) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_shapes_coherent.pdf](../plots/yields/yield_mass_shapes_coherent.pdf) |
| 91 | [p. 58](main.pdf#page=58) | [fig:yield_shapes_incoh](sections/07_yields.typ#L60) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_mass_shapes_incoherent.pdf](../plots/yields/yield_mass_shapes_incoherent.pdf) |
| 92 | [p. 60](main.pdf#page=60) | [fig:yield_bootstrap](sections/07_yields.typ#L108) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_bootstrap_R_coherent.pdf](../plots/yields/yield_bootstrap_R_coherent.pdf) |
| 93 | [p. 60](main.pdf#page=60) | [fig:yield_bootstrap_incoh](sections/07_yields.typ#L109) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_bootstrap_R_incoherent.pdf](../plots/yields/yield_bootstrap_R_incoherent.pdf) |
| 94 | [p. 61](main.pdf#page=61) | [fig:yield_bootstrap_S](sections/07_yields.typ#L142) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_bootstrap_S_coherent.pdf](../plots/yields/yield_bootstrap_S_coherent.pdf) |
| 95 | [p. 61](main.pdf#page=61) | [fig:yield_bootstrap_S_incoh](sections/07_yields.typ#L143) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_bootstrap_S_incoherent.pdf](../plots/yields/yield_bootstrap_S_incoherent.pdf) |
| 96 | [p. 62](main.pdf#page=62) | [fig:yield_cells](sections/07_yields.typ#L150) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_cells_coherent.pdf](../plots/yields/yield_cells_coherent.pdf) |
| 97 | [p. 62](main.pdf#page=62) | [fig:yield_cells_incoh](sections/07_yields.typ#L151) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_cells_incoherent.pdf](../plots/yields/yield_cells_incoherent.pdf) |
| 98 | [p. 62](main.pdf#page=62) | [fig:yield_proj](sections/07_yields.typ#L152) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_pt_coherent.pdf](../plots/yields/yield_pt_coherent.pdf) |
| 99 | [p. 62](main.pdf#page=62) | [fig:yield_proj_y](sections/07_yields.typ#L153) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_y_coherent.pdf](../plots/yields/yield_y_coherent.pdf) |
| 100 | [p. 62](main.pdf#page=62) | [fig:yield_proj_incoh](sections/07_yields.typ#L154) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_pt_incoherent.pdf](../plots/yields/yield_pt_incoherent.pdf) |
| 101 | [p. 62](main.pdf#page=62) | [fig:yield_proj_incoh_y](sections/07_yields.typ#L155) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_y_incoherent.pdf](../plots/yields/yield_y_incoherent.pdf) |
| 102 | [p. 63](main.pdf#page=63) | [fig:yield_fit_intermediate](sections/07_yields.typ#L168) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [mass_all.pdf](../plots/intermediate/mass_all.pdf) |
| 103 | [p. 64](main.pdf#page=64) | [fig:yield_binfit_coh](sections/07_yields.typ#L200) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_coherent_pt1.pdf](../plots/yields/yield_binfit_coherent_pt1.pdf) |
| 104 | [p. 64](main.pdf#page=64) | [fig:yield_binfit_incoh](sections/07_yields.typ#L201) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_incoherent_pt3.pdf](../plots/yields/yield_binfit_incoherent_pt3.pdf) |
| 105 | [p. 65](main.pdf#page=65) | [fig:yield_template_coh](sections/07_yields.typ#L216) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_template_fit_coherent.pdf](../plots/yields/yield_template_fit_coherent.pdf) |
| 106 | [p. 65](main.pdf#page=65) | [fig:yield_template_incoh](sections/07_yields.typ#L217) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_template_fit_incoherent.pdf](../plots/yields/yield_template_fit_incoherent.pdf) |

## Corrections Measured with Data

Figure declarations are in [08_data_efficiencies.typ](sections/08_data_efficiencies.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 107 | [p. 67](main.pdf#page=67) | [fig:Vr_all](sections/08_data_efficiencies.typ#L30) | [vz.C](../plots/events/vz.C) | [vz_vr.pdf](../plots/events/vz_vr.pdf) |
| 108 | [p. 67](main.pdf#page=67) | [fig:Vx_Vy_all](sections/08_data_efficiencies.typ#L31) | [vz.C](../plots/events/vz.C) | [vz_vxvy.pdf](../plots/events/vz_vxvy.pdf) |
| 109 | [p. 67](main.pdf#page=67) | [fig:Vx_Vy_vr3_uls](sections/08_data_efficiencies.typ#L34) | [vz.C](../plots/events/vz.C) | [vz_vxvy_vr3_uls.pdf](../plots/events/vz_vxvy_vr3_uls.pdf) |
| 110 | [p. 68](main.pdf#page=68) | [fig:Vz_all](sections/08_data_efficiencies.typ#L40) | [vz.C](../plots/events/vz.C) | [vz_vz.pdf](../plots/events/vz_vz.pdf) |
| 111 | [p. 68](main.pdf#page=68) | [fig:Vz_vr3](sections/08_data_efficiencies.typ#L41) | [vz.C](../plots/events/vz.C) | [vz_vz_vr3.pdf](../plots/events/vz_vz_vr3.pdf) |
| 112 | [p. 69](main.pdf#page=69) | [fig:Vz_fit_vr3_uls](sections/08_data_efficiencies.typ#L78) | [vz.C](../plots/events/vz.C) | [vz_fit_vr3_uls.pdf](../plots/events/vz_fit_vr3_uls.pdf) |
| 113 | [p. 69](main.pdf#page=69) | [fig:Vz_fit_vr3_sub](sections/08_data_efficiencies.typ#L79) | [vz.C](../plots/events/vz.C) | [vz_fit_vr3_sub.pdf](../plots/events/vz_fit_vr3_sub.pdf) |
| 114 | [p. 70](main.pdf#page=70) | [fig:pion_mass](sections/08_data_efficiencies.typ#L100) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_mass.pdf](../plots/events/vz_pion_mass.pdf) |
| 115 | [p. 71](main.pdf#page=71) | [fig:pion_mass_fit](sections/08_data_efficiencies.typ#L101) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_mass_fit.pdf](../plots/events/vz_pion_mass_fit.pdf) |
| 116 | [p. 72](main.pdf#page=72) | [fig:pion_vr](sections/08_data_efficiencies.typ#L135) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_vr.pdf](../plots/events/vz_pion_vr.pdf) |
| 117 | [p. 72](main.pdf#page=72) | [fig:pion_vxvy](sections/08_data_efficiencies.typ#L136) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_vxvy.pdf](../plots/events/vz_pion_vxvy.pdf) |
| 118 | [p. 72](main.pdf#page=72) | [fig:pion_vz](sections/08_data_efficiencies.typ#L138) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_vz.pdf](../plots/events/vz_pion_vz.pdf) |
| 119 | [p. 73](main.pdf#page=73) | [fig:pion_vz_fit_uls](sections/08_data_efficiencies.typ#L163) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_fit_uls.pdf](../plots/events/vz_pion_fit_uls.pdf) |
| 120 | [p. 73](main.pdf#page=73) | [fig:pion_vz_fit_vr3_sub](sections/08_data_efficiencies.typ#L164) | [vz_pion.C](../plots/events/vz_pion.C) | [vz_pion_fit_vr3_sub.pdf](../plots/events/vz_pion_fit_vr3_sub.pdf) |
| 121 | [p. 74](main.pdf#page=74) | [fig:bbc_pre](sections/08_data_efficiencies.typ#L192) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_pre.pdf](../plots/events/BBC_veto_pre.pdf) |
| 122 | [p. 74](main.pdf#page=74) | [fig:bbc_post](sections/08_data_efficiencies.typ#L193) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_post.pdf](../plots/events/BBC_veto_post.pdf) |
| 123 | [p. 75](main.pdf#page=75) | [fig:bbc_rejected](sections/08_data_efficiencies.typ#L195) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_rejected.pdf](../plots/events/BBC_veto_rejected.pdf) |
| 124 | [p. 76](main.pdf#page=76) | [fig:bbc_compare](sections/08_data_efficiencies.typ#L231) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_compare.pdf](../plots/events/BBC_veto_compare.pdf) |
| 125 | [p. 76](main.pdf#page=76) | [fig:bbc_eff_mass](sections/08_data_efficiencies.typ#L237) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_eff_mass.pdf](../plots/events/BBC_veto_eff_mass.pdf) |
| 126 | [p. 76](main.pdf#page=76) | [fig:bbc_eff_rapidity](sections/08_data_efficiencies.typ#L238) | [BBC_veto.C](../plots/events/BBC_veto.C) | [BBC_veto_eff_rapidity.pdf](../plots/events/BBC_veto_eff_rapidity.pdf) |
| 127 | [p. 77](main.pdf#page=77) | [fig:bbc_phi_pass_coh](sections/08_data_efficiencies.typ#L241) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_phi_pass_vs_pt_coherent.pdf](../plots/efficiency/bbc_phi_pass_vs_pt_coherent.pdf) |
| 128 | [p. 78](main.pdf#page=78) | [fig:bbc_vs_pt](sections/08_data_efficiencies.typ#L276) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_rho_pass_vs_pt.pdf](../plots/efficiency/bbc_rho_pass_vs_pt.pdf) |
| 129 | [p. 78](main.pdf#page=78) | [fig:bbc_vs_rate](sections/08_data_efficiencies.typ#L277) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_rho_pass_vs_rate.pdf](../plots/efficiency/bbc_rho_pass_vs_rate.pdf) |
| 130 | [p. 79](main.pdf#page=79) | [fig:bbc_vs_zdc](sections/08_data_efficiencies.typ#L278) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_fired_vs_zdc_coherent.pdf](../plots/efficiency/bbc_fired_vs_zdc_coherent.pdf) |
| 131 | [p. 79](main.pdf#page=79) | [fig:bbc_vs_zdc_incoh](sections/08_data_efficiencies.typ#L279) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_fired_vs_zdc_incoherent.pdf](../plots/efficiency/bbc_fired_vs_zdc_incoherent.pdf) |
| 132 | [p. 79](main.pdf#page=79) | [fig:bbc_product](sections/08_data_efficiencies.typ#L280) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_both_vs_product.pdf](../plots/efficiency/bbc_both_vs_product.pdf) |
| 133 | [p. 79](main.pdf#page=79) | [fig:bbc_zdc_adc](sections/08_data_efficiencies.typ#L281) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_zdc_adc.pdf](../plots/efficiency/bbc_zdc_adc.pdf) |
| 134 | [p. 80](main.pdf#page=80) | [fig:bbc_phi_pass](sections/08_data_efficiencies.typ#L282) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_phi_pass_vs_pt.pdf](../plots/efficiency/bbc_phi_pass_vs_pt.pdf) |
| 135 | [p. 81](main.pdf#page=81) | [fig:bbc_incoh_pass](sections/08_data_efficiencies.typ#L316) | [step08_bbc_efficiency.C](../results/incoherent/step08_bbc_efficiency.C) | [BBC_veto_post.pdf](../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_post.pdf) |
| 136 | [p. 81](main.pdf#page=81) | [fig:bbc_incoh_rej](sections/08_data_efficiencies.typ#L317) | [step08_bbc_efficiency.C](../results/incoherent/step08_bbc_efficiency.C) | [BBC_veto_rejected.pdf](../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_rejected.pdf) |
| 137 | [p. 81](main.pdf#page=81) | [fig:bbc_incoh_all](sections/08_data_efficiencies.typ#L318) | [step08_bbc_efficiency.C](../results/incoherent/step08_bbc_efficiency.C) | [BBC_veto_pre.pdf](../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_pre.pdf) |
| 138 | [p. 81](main.pdf#page=81) | [fig:bbc_incoh_compare](sections/08_data_efficiencies.typ#L319) | [step08_bbc_efficiency.C](../results/incoherent/step08_bbc_efficiency.C) | [BBC_veto_compare.pdf](../results/incoherent/output/nominal/bbc_efficiency/BBC_veto_compare.pdf) |
| 139 | [p. 82](main.pdf#page=82) | [fig:bbc_rho_mass_coh](sections/08_data_efficiencies.typ#L335) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_rho_mass_coherent.pdf](../plots/efficiency/bbc_rho_mass_coherent.pdf) |
| 140 | [p. 82](main.pdf#page=82) | [fig:bbc_rho_mass_incoh](sections/08_data_efficiencies.typ#L336) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_rho_mass_incoherent.pdf](../plots/efficiency/bbc_rho_mass_incoherent.pdf) |
| 141 | [p. 83](main.pdf#page=83) | [fig:bbc_rho_ls](sections/08_data_efficiencies.typ#L338) | [bbc_study_figures.C](../plots/efficiency/bbc_study_figures.C) | [bbc_rho_ls_fraction_vs_pt.pdf](../plots/efficiency/bbc_rho_ls_fraction_vs_pt.pdf) |
| 142 | [p. 84](main.pdf#page=84) | [fig:bbc_intermediate](sections/08_data_efficiencies.typ#L358) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [bbc_pass.pdf](../plots/intermediate/bbc_pass.pdf) · [bbc_fail.pdf](../plots/intermediate/bbc_fail.pdf) |
| 143 | [p. 85](main.pdf#page=85) | [fig:pid_coh_gap](sections/08_data_efficiencies.typ#L385) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_coherent_chi2.pdf](../plots/efficiency/pid_coherent_chi2.pdf) |
| 144 | [p. 85](main.pdf#page=85) | [fig:pid_coh_fit](sections/08_data_efficiencies.typ#L386) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_coherent_chi2_fit.pdf](../plots/efficiency/pid_coherent_chi2_fit.pdf) |
| 145 | [p. 85](main.pdf#page=85) | [fig:pid_coh_pool_pt](sections/08_data_efficiencies.typ#L387) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_coherent_pool_pt.pdf](../plots/efficiency/pid_coherent_pool_pt.pdf) |
| 146 | [p. 85](main.pdf#page=85) | [fig:pid_coh_pool_y](sections/08_data_efficiencies.typ#L388) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_coherent_pool_y.pdf](../plots/efficiency/pid_coherent_pool_y.pdf) |
| 147 | [p. 87](main.pdf#page=87) | [fig:pid_tof_mean](sections/08_data_efficiencies.typ#L407) | [pid_tof_samples.C](../plots/efficiency/pid_tof_samples.C) | [pid_tof_samples_mean.pdf](../plots/efficiency/pid_tof_samples_mean.pdf) |
| 148 | [p. 87](main.pdf#page=87) | [fig:pid_tof_width](sections/08_data_efficiencies.typ#L408) | [pid_tof_samples.C](../plots/efficiency/pid_tof_samples.C) | [pid_tof_samples_width.pdf](../plots/efficiency/pid_tof_samples_width.pdf) |
| 149 | [p. 87](main.pdf#page=87) | [fig:pid_tof_shape](sections/08_data_efficiencies.typ#L409) | [pid_tof_samples.C](../plots/efficiency/pid_tof_samples.C) | [pid_tof_samples_shape.pdf](../plots/efficiency/pid_tof_samples_shape.pdf) |
| 150 | [p. 87](main.pdf#page=87) | [fig:pid_donor_pi](sections/08_data_efficiencies.typ#L410) | [pid_donor_figures.C](../plots/efficiency/pid_donor_figures.C) | [pid_donor_nsigma_pion.pdf](../plots/efficiency/pid_donor_nsigma_pion.pdf) |
| 151 | [p. 88](main.pdf#page=88) | [fig:pid_donor_k](sections/08_data_efficiencies.typ#L411) | [pid_donor_figures.C](../plots/efficiency/pid_donor_figures.C) | [pid_donor_nsigma_kaon.pdf](../plots/efficiency/pid_donor_nsigma_kaon.pdf) |
| 152 | [p. 88](main.pdf#page=88) | [fig:pid_donors](sections/08_data_efficiencies.typ#L412) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_incoherent_donors.pdf](../plots/efficiency/pid_incoherent_donors.pdf) |
| 153 | [p. 88](main.pdf#page=88) | [fig:pid_map](sections/08_data_efficiencies.typ#L413) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_incoherent_map_zoom.pdf](../plots/efficiency/pid_incoherent_map_zoom.pdf) |
| 154 | [p. 88](main.pdf#page=88) | [fig:pid_eff_pt](sections/08_data_efficiencies.typ#L414) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_incoherent_eff_pt.pdf](../plots/efficiency/pid_incoherent_eff_pt.pdf) |
| 155 | [p. 88](main.pdf#page=88) | [fig:pid_eff_y](sections/08_data_efficiencies.typ#L415) | [pid_figures.C](../plots/efficiency/pid_figures.C) | [pid_incoherent_eff_y.pdf](../plots/efficiency/pid_incoherent_eff_y.pdf) |
| 156 | [p. 90](main.pdf#page=90) | [fig:nprim_extra](sections/08_data_efficiencies.typ#L440) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_extra_primaries.pdf](../plots/efficiency/nprim_extra_primaries.pdf) |
| 157 | [p. 91](main.pdf#page=91) | [fig:nprim_compare](sections/08_data_efficiencies.typ#L445) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_data_vs_embedding.pdf](../plots/efficiency/nprim_data_vs_embedding.pdf) |
| 158 | [p. 91](main.pdf#page=91) | [fig:nprim_dz](sections/08_data_efficiencies.typ#L446) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_vertex_dz.pdf](../plots/efficiency/nprim_vertex_dz.pdf) |
| 159 | [p. 91](main.pdf#page=91) | [fig:nprim_tof](sections/08_data_efficiencies.typ#L447) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_extra_tof.pdf](../plots/efficiency/nprim_extra_tof.pdf) |
| 160 | [p. 91](main.pdf#page=91) | [fig:nprim_extra_incoh](sections/08_data_efficiencies.typ#L448) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_extra_primaries_incoherent.pdf](../plots/efficiency/nprim_extra_primaries_incoherent.pdf) |
| 161 | [p. 91](main.pdf#page=91) | [fig:nprim_dz_incoh](sections/08_data_efficiencies.typ#L449) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_vertex_dz_incoherent.pdf](../plots/efficiency/nprim_vertex_dz_incoherent.pdf) |
| 162 | [p. 91](main.pdf#page=91) | [fig:nprim_tof_incoh](sections/08_data_efficiencies.typ#L450) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_extra_tof_incoherent.pdf](../plots/efficiency/nprim_extra_tof_incoherent.pdf) |
| 163 | [p. 92](main.pdf#page=92) | [fig:nprim_tof_profile](sections/08_data_efficiencies.typ#L451) | [nprim_figures.C](../plots/efficiency/nprim_figures.C) | [nprim_tof_profile.pdf](../plots/efficiency/nprim_tof_profile.pdf) |

## Monte Carlo Embedding: Acceptance, Efficiency, and Unfolding

Figure declarations are in [09_monte_carlo.typ](sections/09_monte_carlo.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 164 | [p. 95](main.pdf#page=95) | [fig:mc_decay_coh](sections/09_monte_carlo.typ#L52) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [decay_angle_coherent.pdf](../plots/mc/decay_angle_coherent.pdf) |
| 165 | [p. 95](main.pdf#page=95) | [fig:mc_decay_incoh](sections/09_monte_carlo.typ#L53) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [decay_angle_incoherent.pdf](../plots/mc/decay_angle_incoherent.pdf) |
| 166 | [p. 97](main.pdf#page=97) | [fig:mc_weight_map](sections/09_monte_carlo.typ#L91) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [run_zdc_weight_coherent.pdf](../plots/mc/run_zdc_weight_coherent.pdf) |
| 167 | [p. 97](main.pdf#page=97) | [fig:mc_weight_closure](sections/09_monte_carlo.typ#L96) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [weight_closure_rate.pdf](../plots/mc/weight_closure_rate.pdf) |
| 168 | [p. 97](main.pdf#page=97) | [fig:mc_weight_closure_fill](sections/09_monte_carlo.typ#L97) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [weight_closure_fill.pdf](../plots/mc/weight_closure_fill.pdf) |
| 169 | [p. 98](main.pdf#page=98) | [fig:mc_weight_closure_run](sections/09_monte_carlo.typ#L98) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [weight_closure_run.pdf](../plots/mc/weight_closure_run.pdf) |
| 170 | [p. 98](main.pdf#page=98) | [fig:mc_weights_misplaced](sections/09_monte_carlo.typ#L99) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [weights_misplaced_coherent.pdf](../plots/mc/weights_misplaced_coherent.pdf) |
| 171 | [p. 98](main.pdf#page=98) | [fig:mc_weights_misplaced_incoh](sections/09_monte_carlo.typ#L100) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [weights_misplaced_incoherent.pdf](../plots/mc/weights_misplaced_incoherent.pdf) |
| 172 | [p. 98](main.pdf#page=98) | [fig:mc_weights_east](sections/09_monte_carlo.typ#L101) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [weights_closure_east_coherent.pdf](../plots/mc/weights_closure_east_coherent.pdf) |
| 173 | [p. 99](main.pdf#page=99) | [fig:mc_weights_west](sections/09_monte_carlo.typ#L102) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [weights_closure_west_coherent.pdf](../plots/mc/weights_closure_west_coherent.pdf) |
| 174 | [p. 99](main.pdf#page=99) | [fig:mc_eff_rate_coh](sections/09_monte_carlo.typ#L103) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_rate_coherent.pdf](../plots/mc/efficiency_rate_coherent.pdf) |
| 175 | [p. 99](main.pdf#page=99) | [fig:mc_eff_rate_incoh](sections/09_monte_carlo.typ#L104) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_rate_incoherent.pdf](../plots/mc/efficiency_rate_incoherent.pdf) |
| 176 | [p. 100](main.pdf#page=100) | [fig:mc_vz_weight](sections/09_monte_carlo.typ#L123) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [vz_generated_coherent.pdf](../plots/mc/vz_generated_coherent.pdf) |
| 177 | [p. 100](main.pdf#page=100) | [fig:mc_vz_weight_fn](sections/09_monte_carlo.typ#L124) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [vz_weight.pdf](../plots/mc/vz_weight.pdf) |
| 178 | [p. 100](main.pdf#page=100) | [fig:mc_vz_closure](sections/09_monte_carlo.typ#L125) | [draw_event_weights.C](../plots/mc/draw_event_weights.C) | [vz_closure.pdf](../plots/mc/vz_closure.pdf) |
| 179 | [p. 100](main.pdf#page=100) | [fig:mc_eff_vz_coh](sections/09_monte_carlo.typ#L126) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_vz_coherent.pdf](../plots/mc/efficiency_vz_coherent.pdf) |
| 180 | [p. 101](main.pdf#page=101) | [fig:mc_eff_vz_incoh](sections/09_monte_carlo.typ#L127) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_vz_incoherent.pdf](../plots/mc/efficiency_vz_incoherent.pdf) |
| 181 | [p. 102](main.pdf#page=102) | [fig:mc_mass_shape](sections/09_monte_carlo.typ#L151) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_generated_coherent.pdf](../plots/mc/mass_generated_coherent.pdf) |
| 182 | [p. 102](main.pdf#page=102) | [fig:mc_mass_shift](sections/09_monte_carlo.typ#L152) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_shift_coherent.pdf](../plots/mc/mass_shift_coherent.pdf) |
| 183 | [p. 102](main.pdf#page=102) | [fig:mc_mass_reco](sections/09_monte_carlo.typ#L153) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_reconstructed_coherent.pdf](../plots/mc/mass_reconstructed_coherent.pdf) |
| 184 | [p. 102](main.pdf#page=102) | [fig:mc_template_fit](sections/09_monte_carlo.typ#L154) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_template_fit_coherent.pdf](../plots/mc/mass_template_fit_coherent.pdf) |
| 185 | [p. 103](main.pdf#page=103) | [fig:mc_smear_coh](sections/09_monte_carlo.typ#L155) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_smearing_scan_coherent.pdf](../plots/mc/mass_smearing_scan_coherent.pdf) |
| 186 | [p. 103](main.pdf#page=103) | [fig:mc_smear_incoh](sections/09_monte_carlo.typ#L156) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_smearing_scan_incoherent.pdf](../plots/mc/mass_smearing_scan_incoherent.pdf) |
| 187 | [p. 103](main.pdf#page=103) | [fig:mc_mass_shift_incoh](sections/09_monte_carlo.typ#L157) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_shift_incoherent.pdf](../plots/mc/mass_shift_incoherent.pdf) |
| 188 | [p. 103](main.pdf#page=103) | [fig:mc_template_fit_incoh](sections/09_monte_carlo.typ#L158) | [draw_validation.C](../plots/mc/draw_validation.C) | [mass_template_fit_incoherent.pdf](../plots/mc/mass_template_fit_incoherent.pdf) |
| 189 | [p. 104](main.pdf#page=104) | [fig:mc_hits_coh](sections/09_monte_carlo.typ#L173) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_nhits_fit_coherent.pdf](../plots/mc/kaon_nhits_fit_coherent.pdf) |
| 190 | [p. 104](main.pdf#page=104) | [fig:mc_dedx_coh](sections/09_monte_carlo.typ#L174) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_nhits_dedx_coherent.pdf](../plots/mc/kaon_nhits_dedx_coherent.pdf) |
| 191 | [p. 105](main.pdf#page=105) | [fig:mc_kaon_pt_coh](sections/09_monte_carlo.typ#L175) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_pt_coherent.pdf](../plots/mc/kaon_pt_coherent.pdf) |
| 192 | [p. 105](main.pdf#page=105) | [fig:mc_kaon_eta_coh](sections/09_monte_carlo.typ#L176) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_eta_coherent.pdf](../plots/mc/kaon_eta_coherent.pdf) |
| 193 | [p. 105](main.pdf#page=105) | [fig:mc_hits_incoh](sections/09_monte_carlo.typ#L177) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_nhits_fit_incoherent.pdf](../plots/mc/kaon_nhits_fit_incoherent.pdf) |
| 194 | [p. 105](main.pdf#page=105) | [fig:mc_dedx_incoh](sections/09_monte_carlo.typ#L178) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_nhits_dedx_incoherent.pdf](../plots/mc/kaon_nhits_dedx_incoherent.pdf) |
| 195 | [p. 105](main.pdf#page=105) | [fig:mc_kaon_pt_incoh](sections/09_monte_carlo.typ#L179) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_pt_incoherent.pdf](../plots/mc/kaon_pt_incoherent.pdf) |
| 196 | [p. 105](main.pdf#page=105) | [fig:mc_kaon_eta_incoh](sections/09_monte_carlo.typ#L180) | [draw_validation.C](../plots/mc/draw_validation.C) | [kaon_eta_incoherent.pdf](../plots/mc/kaon_eta_incoherent.pdf) |
| 197 | [p. 106](main.pdf#page=106) | [fig:mc_minhits_coh](sections/09_monte_carlo.typ#L181) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [min_hits_coherent.pdf](../plots/mc/min_hits_coherent.pdf) |
| 198 | [p. 106](main.pdf#page=106) | [fig:mc_minhits_incoh](sections/09_monte_carlo.typ#L182) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [min_hits_incoherent.pdf](../plots/mc/min_hits_incoherent.pdf) |
| 199 | [p. 106](main.pdf#page=106) | [fig:mc_vr_coh](sections/09_monte_carlo.typ#L183) | [vr_data.C](../plots/mc/vr_data.C) | [vr_data_coherent.pdf](../plots/mc/vr_data_coherent.pdf) |
| 200 | [p. 106](main.pdf#page=106) | [fig:mc_vr_incoh](sections/09_monte_carlo.typ#L184) | [vr_data.C](../plots/mc/vr_data.C) | [vr_data_incoherent.pdf](../plots/mc/vr_data_incoherent.pdf) |
| 201 | [p. 106](main.pdf#page=106) | [fig:mc_zdc_selected](sections/09_monte_carlo.typ#L185) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_rate_coherent.pdf](../plots/mc/zdc_rate_coherent.pdf) |
| 202 | [p. 106](main.pdf#page=106) | [fig:mc_zdc_selected_incoh](sections/09_monte_carlo.typ#L186) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_rate_incoherent.pdf](../plots/mc/zdc_rate_incoherent.pdf) |
| 203 | [p. 107](main.pdf#page=107) | [fig:mc_zdc_east_coh](sections/09_monte_carlo.typ#L187) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_east_coherent.pdf](../plots/mc/zdc_east_coherent.pdf) |
| 204 | [p. 107](main.pdf#page=107) | [fig:mc_zdc_west_coh](sections/09_monte_carlo.typ#L188) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_west_coherent.pdf](../plots/mc/zdc_west_coherent.pdf) |
| 205 | [p. 107](main.pdf#page=107) | [fig:mc_zdc_east_incoh](sections/09_monte_carlo.typ#L189) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_east_incoherent.pdf](../plots/mc/zdc_east_incoherent.pdf) |
| 206 | [p. 107](main.pdf#page=107) | [fig:mc_zdc_west_incoh](sections/09_monte_carlo.typ#L190) | [draw_validation.C](../plots/mc/draw_validation.C) | [zdc_west_incoherent.pdf](../plots/mc/zdc_west_incoherent.pdf) |
| 207 | [p. 107](main.pdf#page=107) | [fig:mc_vz_selected_coh](sections/09_monte_carlo.typ#L191) | [draw_validation.C](../plots/mc/draw_validation.C) | [vz_selected_coherent.pdf](../plots/mc/vz_selected_coherent.pdf) |
| 208 | [p. 107](main.pdf#page=107) | [fig:mc_vz_selected_incoh](sections/09_monte_carlo.typ#L192) | [draw_validation.C](../plots/mc/draw_validation.C) | [vz_selected_incoherent.pdf](../plots/mc/vz_selected_incoherent.pdf) |
| 209 | [p. 109](main.pdf#page=109) | [fig:mc_rho_pt](sections/09_monte_carlo.typ#L220) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_rho_coherent.pdf](../plots/mc/pt_shape_rho_coherent.pdf) |
| 210 | [p. 109](main.pdf#page=109) | [fig:mc_gen_pt_coh](sections/09_monte_carlo.typ#L221) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [generated_pt_coherent.pdf](../plots/mc/generated_pt_coherent.pdf) |
| 211 | [p. 109](main.pdf#page=109) | [fig:mc_coh_scan](sections/09_monte_carlo.typ#L222) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_chi2_coherent.pdf](../plots/mc/pt_shape_chi2_coherent.pdf) |
| 212 | [p. 109](main.pdf#page=109) | [fig:mc_coh_check](sections/09_monte_carlo.typ#L223) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_check_coherent.pdf](../plots/mc/pt_shape_check_coherent.pdf) |
| 213 | [p. 110](main.pdf#page=110) | [fig:mc_incoh_scan](sections/09_monte_carlo.typ#L243) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_chi2_incoherent.pdf](../plots/mc/pt_shape_chi2_incoherent.pdf) |
| 214 | [p. 110](main.pdf#page=110) | [fig:mc_incoh_check](sections/09_monte_carlo.typ#L244) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_incoherent.pdf](../plots/mc/pt_shape_incoherent.pdf) |
| 215 | [p. 110](main.pdf#page=110) | [fig:mc_rho_pt_incoh](sections/09_monte_carlo.typ#L245) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [pt_shape_rho_incoherent.pdf](../plots/mc/pt_shape_rho_incoherent.pdf) |
| 216 | [p. 110](main.pdf#page=110) | [fig:mc_gen_pt_incoh](sections/09_monte_carlo.typ#L246) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [generated_pt_incoherent.pdf](../plots/mc/generated_pt_incoherent.pdf) |
| 217 | [p. 111](main.pdf#page=111) | [fig:mc_prior_intermediate](sections/09_monte_carlo.typ#L259) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [prior_pt.pdf](../plots/intermediate/prior_pt.pdf) |
| 218 | [p. 112](main.pdf#page=112) | [fig:mc_yshape_coh](sections/09_monte_carlo.typ#L271) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [y_shape_coherent.pdf](../plots/mc/y_shape_coherent.pdf) |
| 219 | [p. 112](main.pdf#page=112) | [fig:mc_yshape_incoh](sections/09_monte_carlo.typ#L272) | [draw_shapes.C](../plots/mc/draw_shapes.C) | [y_shape_incoherent.pdf](../plots/mc/y_shape_incoherent.pdf) |
| 220 | [p. 115](main.pdf#page=115) | [fig:mc_eff_costheta_coh](sections/09_monte_carlo.typ#L350) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [decay_angle_efficiency_coherent.pdf](../plots/mc/decay_angle_efficiency_coherent.pdf) |
| 221 | [p. 115](main.pdf#page=115) | [fig:mc_eff_costheta_incoh](sections/09_monte_carlo.typ#L351) | [draw_mc_checks.C](../plots/mc/draw_mc_checks.C) | [decay_angle_efficiency_incoherent.pdf](../plots/mc/decay_angle_efficiency_incoherent.pdf) |
| 222 | [p. 115](main.pdf#page=115) | [fig:mc_eff_coh](sections/09_monte_carlo.typ#L358) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_pt_coherent.pdf](../plots/mc/efficiency_pt_coherent.pdf) |
| 223 | [p. 115](main.pdf#page=115) | [fig:mc_eff_coh_y](sections/09_monte_carlo.typ#L359) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_y_coherent.pdf](../plots/mc/efficiency_y_coherent.pdf) |
| 224 | [p. 115](main.pdf#page=115) | [fig:mc_eff_incoh](sections/09_monte_carlo.typ#L360) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_pt_incoherent.pdf](../plots/mc/efficiency_pt_incoherent.pdf) |
| 225 | [p. 115](main.pdf#page=115) | [fig:mc_eff_incoh_y](sections/09_monte_carlo.typ#L361) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_y_incoherent.pdf](../plots/mc/efficiency_y_incoherent.pdf) |
| 226 | [p. 116](main.pdf#page=116) | [fig:mc_eff2d_coh](sections/09_monte_carlo.typ#L362) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_2d_coherent.pdf](../plots/mc/efficiency_2d_coherent.pdf) |
| 227 | [p. 116](main.pdf#page=116) | [fig:mc_eff2d_incoh](sections/09_monte_carlo.typ#L363) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [efficiency_2d_incoherent.pdf](../plots/mc/efficiency_2d_incoherent.pdf) |
| 228 | [p. 116](main.pdf#page=116) | [fig:mc_closure_coh](sections/09_monte_carlo.typ#L373) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_pt_coherent.pdf](../plots/mc/closure_pt_coherent.pdf) |
| 229 | [p. 116](main.pdf#page=116) | [fig:mc_closure_coh_y](sections/09_monte_carlo.typ#L374) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_y_coherent.pdf](../plots/mc/closure_y_coherent.pdf) |
| 230 | [p. 117](main.pdf#page=117) | [fig:mc_closure_incoh](sections/09_monte_carlo.typ#L375) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_pt_incoherent.pdf](../plots/mc/closure_pt_incoherent.pdf) |
| 231 | [p. 117](main.pdf#page=117) | [fig:mc_closure_incoh_y](sections/09_monte_carlo.typ#L376) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_y_incoherent.pdf](../plots/mc/closure_y_incoherent.pdf) |
| 232 | [p. 118](main.pdf#page=118) | [fig:mc_res_pt_coh](sections/09_monte_carlo.typ#L410) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [resolution_pt_coherent.pdf](../plots/mc/resolution_pt_coherent.pdf) |
| 233 | [p. 118](main.pdf#page=118) | [fig:mc_res_y_coh](sections/09_monte_carlo.typ#L411) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [resolution_y_coherent.pdf](../plots/mc/resolution_y_coherent.pdf) |
| 234 | [p. 118](main.pdf#page=118) | [fig:mc_res_pt_incoh](sections/09_monte_carlo.typ#L412) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [resolution_pt_incoherent.pdf](../plots/mc/resolution_pt_incoherent.pdf) |
| 235 | [p. 118](main.pdf#page=118) | [fig:mc_res_y_incoh](sections/09_monte_carlo.typ#L413) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [resolution_y_incoherent.pdf](../plots/mc/resolution_y_incoherent.pdf) |
| 236 | [p. 119](main.pdf#page=119) | [fig:mc_response](sections/09_monte_carlo.typ#L414) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [migration_pt_coherent.pdf](../plots/mc/migration_pt_coherent.pdf) |
| 237 | [p. 119](main.pdf#page=119) | [fig:mc_response_y_coh](sections/09_monte_carlo.typ#L415) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [migration_y_coherent.pdf](../plots/mc/migration_y_coherent.pdf) |
| 238 | [p. 119](main.pdf#page=119) | [fig:mc_response_incoh](sections/09_monte_carlo.typ#L416) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [migration_pt_incoherent.pdf](../plots/mc/migration_pt_incoherent.pdf) |
| 239 | [p. 119](main.pdf#page=119) | [fig:mc_response_y_incoh](sections/09_monte_carlo.typ#L417) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [migration_y_incoherent.pdf](../plots/mc/migration_y_incoherent.pdf) |
| 240 | [p. 121](main.pdf#page=121) | [fig:mc_unfold_compare](sections/09_monte_carlo.typ#L462) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_pt_coherent.pdf](../plots/mc/unfolding_pt_coherent.pdf) |
| 241 | [p. 121](main.pdf#page=121) | [fig:mc_unfold_y_coh](sections/09_monte_carlo.typ#L463) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_y_coherent.pdf](../plots/mc/unfolding_y_coherent.pdf) |
| 242 | [p. 121](main.pdf#page=121) | [fig:mc_ratio_pt_coh](sections/09_monte_carlo.typ#L464) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_ratio_pt_coherent.pdf](../plots/mc/unfolding_ratio_pt_coherent.pdf) |
| 243 | [p. 121](main.pdf#page=121) | [fig:mc_ratio_y_coh](sections/09_monte_carlo.typ#L465) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_ratio_y_coherent.pdf](../plots/mc/unfolding_ratio_y_coherent.pdf) |
| 244 | [p. 122](main.pdf#page=122) | [fig:mc_errors_pt_coh](sections/09_monte_carlo.typ#L466) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [correction_errors_pt_coherent.pdf](../plots/mc/correction_errors_pt_coherent.pdf) |
| 245 | [p. 122](main.pdf#page=122) | [fig:mc_errors_y_coh](sections/09_monte_carlo.typ#L467) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [correction_errors_y_coherent.pdf](../plots/mc/correction_errors_y_coherent.pdf) |
| 246 | [p. 122](main.pdf#page=122) | [fig:mc_3A_pt](sections/09_monte_carlo.typ#L478) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_3A_pt_coherent.pdf](../plots/mc/closure_3A_pt_coherent.pdf) |
| 247 | [p. 122](main.pdf#page=122) | [fig:mc_3A_y](sections/09_monte_carlo.typ#L479) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_3A_y_coherent.pdf](../plots/mc/closure_3A_y_coherent.pdf) |
| 248 | [p. 123](main.pdf#page=123) | [fig:mc_3B_pt](sections/09_monte_carlo.typ#L495) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_pt_coherent.pdf](../plots/mc/stress_3B_pt_coherent.pdf) |
| 249 | [p. 123](main.pdf#page=123) | [fig:mc_3B_y](sections/09_monte_carlo.typ#L496) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_y_coherent.pdf](../plots/mc/stress_3B_y_coherent.pdf) |
| 250 | [p. 124](main.pdf#page=124) | [fig:mc_3C_pt](sections/09_monte_carlo.typ#L497) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [prior_3C_pt_coherent.pdf](../plots/mc/prior_3C_pt_coherent.pdf) |
| 251 | [p. 124](main.pdf#page=124) | [fig:mc_3C_y](sections/09_monte_carlo.typ#L498) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [prior_3C_y_coherent.pdf](../plots/mc/prior_3C_y_coherent.pdf) |
| 252 | [p. 124](main.pdf#page=124) | [fig:mc_unfold_iter](sections/09_monte_carlo.typ#L499) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_iterations_pt_coherent.pdf](../plots/mc/unfolding_iterations_pt_coherent.pdf) |
| 253 | [p. 124](main.pdf#page=124) | [fig:mc_unfold_iter_y](sections/09_monte_carlo.typ#L500) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_iterations_y_coherent.pdf](../plots/mc/unfolding_iterations_y_coherent.pdf) |
| 254 | [p. 125](main.pdf#page=125) | [fig:mc_toys_bias](sections/09_monte_carlo.typ#L532) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_bias_pt_coherent.pdf](../plots/mc/toys_bias_pt_coherent.pdf) |
| 255 | [p. 125](main.pdf#page=125) | [fig:mc_toys_err](sections/09_monte_carlo.typ#L533) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_error_pt_coherent.pdf](../plots/mc/toys_error_pt_coherent.pdf) |
| 256 | [p. 126](main.pdf#page=126) | [fig:mc_toys_pull](sections/09_monte_carlo.typ#L534) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_pull_pt_coherent.pdf](../plots/mc/toys_pull_pt_coherent.pdf) |
| 257 | [p. 126](main.pdf#page=126) | [fig:mc_toys_cov](sections/09_monte_carlo.typ#L535) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_coverage_pt_coherent.pdf](../plots/mc/toys_coverage_pt_coherent.pdf) |
| 258 | [p. 126](main.pdf#page=126) | [fig:mc_toys_iter](sections/09_monte_carlo.typ#L536) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_bias_iterations_pt_coherent.pdf](../plots/mc/toys_bias_iterations_pt_coherent.pdf) |
| 259 | [p. 126](main.pdf#page=126) | [fig:mc_toys_iter_y](sections/09_monte_carlo.typ#L537) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_bias_iterations_y_coherent.pdf](../plots/mc/toys_bias_iterations_y_coherent.pdf) |
| 260 | [p. 126](main.pdf#page=126) | [fig:mc_toys_bias_y](sections/09_monte_carlo.typ#L538) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_bias_y_coherent.pdf](../plots/mc/toys_bias_y_coherent.pdf) |
| 261 | [p. 126](main.pdf#page=126) | [fig:mc_toys_cov_y](sections/09_monte_carlo.typ#L539) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [toys_coverage_y_coherent.pdf](../plots/mc/toys_coverage_y_coherent.pdf) |
| 262 | [p. 127](main.pdf#page=127) | [fig:mc_refold](sections/09_monte_carlo.typ#L551) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_refolding_pt_coherent.pdf](../plots/mc/unfolding_refolding_pt_coherent.pdf) |
| 263 | [p. 127](main.pdf#page=127) | [fig:mc_refold_y](sections/09_monte_carlo.typ#L552) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_refolding_y_coherent.pdf](../plots/mc/unfolding_refolding_y_coherent.pdf) |
| 264 | [p. 127](main.pdf#page=127) | [fig:mc_unfold_corr](sections/09_monte_carlo.typ#L553) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_correlation_pt_coherent.pdf](../plots/mc/unfolding_correlation_pt_coherent.pdf) |
| 265 | [p. 127](main.pdf#page=127) | [fig:mc_unfold_corr_y](sections/09_monte_carlo.typ#L554) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_correlation_y_coherent.pdf](../plots/mc/unfolding_correlation_y_coherent.pdf) |
| 266 | [p. 129](main.pdf#page=129) | [fig:mc_unfold_compare_incoh](sections/09_monte_carlo.typ#L574) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_pt_incoherent.pdf](../plots/mc/unfolding_pt_incoherent.pdf) |
| 267 | [p. 129](main.pdf#page=129) | [fig:mc_unfold_y_incoh](sections/09_monte_carlo.typ#L575) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_y_incoherent.pdf](../plots/mc/unfolding_y_incoherent.pdf) |
| 268 | [p. 129](main.pdf#page=129) | [fig:mc_ratio_pt_incoh](sections/09_monte_carlo.typ#L576) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_ratio_pt_incoherent.pdf](../plots/mc/unfolding_ratio_pt_incoherent.pdf) |
| 269 | [p. 129](main.pdf#page=129) | [fig:mc_ratio_y_incoh](sections/09_monte_carlo.typ#L577) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_ratio_y_incoherent.pdf](../plots/mc/unfolding_ratio_y_incoherent.pdf) |
| 270 | [p. 129](main.pdf#page=129) | [fig:mc_3A_pt_incoh](sections/09_monte_carlo.typ#L578) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_3A_pt_incoherent.pdf](../plots/mc/closure_3A_pt_incoherent.pdf) |
| 271 | [p. 129](main.pdf#page=129) | [fig:mc_3A_y_incoh](sections/09_monte_carlo.typ#L579) | [draw_efficiency.C](../plots/mc/draw_efficiency.C) | [closure_3A_y_incoherent.pdf](../plots/mc/closure_3A_y_incoherent.pdf) |
| 272 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_low](sections/09_monte_carlo.typ#L580) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_pt_incoherent_low.pdf](../plots/mc/stress_3B_pt_incoherent_low.pdf) |
| 273 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_low_y](sections/09_monte_carlo.typ#L581) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_y_incoherent_low.pdf](../plots/mc/stress_3B_y_incoherent_low.pdf) |
| 274 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_high](sections/09_monte_carlo.typ#L582) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_pt_incoherent_high.pdf](../plots/mc/stress_3B_pt_incoherent_high.pdf) |
| 275 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_high_y](sections/09_monte_carlo.typ#L583) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_y_incoherent_high.pdf](../plots/mc/stress_3B_y_incoherent_high.pdf) |
| 276 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_rho](sections/09_monte_carlo.typ#L584) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_pt_incoherent_rho.pdf](../plots/mc/stress_3B_pt_incoherent_rho.pdf) |
| 277 | [p. 130](main.pdf#page=130) | [fig:mc_3B_incoh_rho_y](sections/09_monte_carlo.typ#L585) | [draw_unfolding_checks.C](../plots/mc/draw_unfolding_checks.C) | [stress_3B_y_incoherent_rho.pdf](../plots/mc/stress_3B_y_incoherent_rho.pdf) |
| 278 | [p. 131](main.pdf#page=131) | [fig:mc_unfold_iter_incoh](sections/09_monte_carlo.typ#L586) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [unfolding_iterations_pt_incoherent.pdf](../plots/mc/unfolding_iterations_pt_incoherent.pdf) |
| 279 | [p. 131](main.pdf#page=131) | [fig:mc_errors_pt_incoh](sections/09_monte_carlo.typ#L587) | [draw_unfolding.C](../plots/mc/draw_unfolding.C) | [correction_errors_pt_incoherent.pdf](../plots/mc/correction_errors_pt_incoherent.pdf) |
| 280 | [p. 132](main.pdf#page=132) | [fig:mc_response_intermediate](sections/09_monte_carlo.typ#L604) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [response_pt.pdf](../plots/intermediate/response_pt.pdf) |
| 281 | [p. 132](main.pdf#page=132) | [fig:mc_eff_intermediate](sections/09_monte_carlo.typ#L605) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [efficiency_pt.pdf](../plots/intermediate/efficiency_pt.pdf) |
| 282 | [p. 132](main.pdf#page=132) | [fig:mc_unfold_intermediate](sections/09_monte_carlo.typ#L608) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [unfolding_pt.pdf](../plots/intermediate/unfolding_pt.pdf) |

## Cross Sections

Figure declarations are in [10_cross_sections.typ](sections/10_cross_sections.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 283 | [p. 138](main.pdf#page=138) | [fig:xsec_dpt](sections/10_cross_sections.typ#L57) | [final_plots.C](../results/combined/final_plots.C) | [final_dpt.pdf](../results/combined/output/final_dpt.pdf) |
| 284 | [p. 138](main.pdf#page=138) | [fig:xsec_dy](sections/10_cross_sections.typ#L59) | [final_plots.C](../results/combined/final_plots.C) | [final_dy.pdf](../results/combined/output/final_dy.pdf) |
| 285 | [p. 138](main.pdf#page=138) | [fig:xsec_dpt2_lin](sections/10_cross_sections.typ#L61) | [final_plots.C](../results/combined/final_plots.C) | [final_dpt2_linear.pdf](../results/combined/output/final_dpt2_linear.pdf) |
| 286 | [p. 139](main.pdf#page=139) | [fig:xsec_dpt2_log](sections/10_cross_sections.typ#L63) | [final_plots.C](../results/combined/final_plots.C) | [final_dpt2_log.pdf](../results/combined/output/final_dpt2_log.pdf) |

## Systematic Uncertainties

Figure declarations are in [11_systematics.typ](sections/11_systematics.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 287 | [p. 145](main.pdf#page=145) | [fig:syst_sources_coh](sections/11_systematics.typ#L107) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [sources_coherent.pdf](../plots/systematics/sources_coherent.pdf) |
| 288 | [p. 145](main.pdf#page=145) | [fig:syst_sources_incoh](sections/11_systematics.typ#L108) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [sources_incoherent.pdf](../plots/systematics/sources_incoherent.pdf) |
| 289 | [p. 145](main.pdf#page=145) | [fig:syst_variations](sections/11_systematics.typ#L109) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [variations_coherent.pdf](../plots/systematics/variations_coherent.pdf) |
| 290 | [p. 145](main.pdf#page=145) | [fig:syst_variations_incoh](sections/11_systematics.typ#L110) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [variations_incoherent.pdf](../plots/systematics/variations_incoherent.pdf) |
| 291 | [p. 146](main.pdf#page=146) | [fig:syst_unc_pt_coh](sections/11_systematics.typ#L111) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [uncertainty_pt_coherent.pdf](../plots/systematics/uncertainty_pt_coherent.pdf) |
| 292 | [p. 146](main.pdf#page=146) | [fig:syst_unc_y_coh](sections/11_systematics.typ#L112) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [uncertainty_y_coherent.pdf](../plots/systematics/uncertainty_y_coherent.pdf) |
| 293 | [p. 146](main.pdf#page=146) | [fig:syst_unc_pt_incoh](sections/11_systematics.typ#L113) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [uncertainty_pt_incoherent.pdf](../plots/systematics/uncertainty_pt_incoherent.pdf) |
| 294 | [p. 146](main.pdf#page=146) | [fig:syst_unc_y_incoh](sections/11_systematics.typ#L114) | [draw_systematics.C](../plots/systematics/draw_systematics.C) | [uncertainty_y_incoherent.pdf](../plots/systematics/uncertainty_y_incoherent.pdf) |

## Combined 13-Point Fit of $dif sigma \/ dif p_T^2$

Figure declarations are in [12_combined_fit.typ](sections/12_combined_fit.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 295 | [p. 154](main.pdf#page=154) | [fig:joint_fit](sections/12_combined_fit.typ#L47) | [joint_fit.C](../results/combined/joint_fit.C) | [joint_fit.pdf](../results/combined/output/joint_fit.pdf) |
| 296 | [p. 154](main.pdf#page=154) | [fig:joint_fit_lin](sections/12_combined_fit.typ#L49) | [joint_fit.C](../results/combined/joint_fit.C) | [joint_fit_linear.pdf](../results/combined/output/joint_fit_linear.pdf) |
| 297 | [p. 157](main.pdf#page=157) | [fig:joint_variations](sections/12_combined_fit.typ#L96) | [draw_fit_variations.C](../plots/systematics/draw_fit_variations.C) | [fit_variations_R.pdf](../plots/systematics/fit_variations_R.pdf) |
| 298 | [p. 157](main.pdf#page=157) | [fig:joint_variations_b](sections/12_combined_fit.typ#L98) | [draw_fit_variations.C](../plots/systematics/draw_fit_variations.C) | [fit_variations_b.pdf](../plots/systematics/fit_variations_b.pdf) |

## Final Figures

Figure declarations are in [13_final_figures.typ](sections/13_final_figures.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 299 | [p. 160](main.pdf#page=160) | [fig:final_mass](sections/13_final_figures.typ#L37) | [fig1_mass.C](../plots/final/fig1_mass.C) | [fig1_mass.pdf](../plots/final/fig1_mass.pdf) |
| 300 | [p. 160](main.pdf#page=160) | [fig:final_spectrum](sections/13_final_figures.typ#L38) | [fig2_spectrum.C](../plots/final/fig2_spectrum.C) | [fig2_spectrum.pdf](../plots/final/fig2_spectrum.pdf) |
| 301 | [p. 161](main.pdf#page=161) | [fig:final_incoherent](sections/13_final_figures.typ#L46) | [fig3_incoherent.C](../plots/final/fig3_incoherent.C) | [fig3_incoherent.pdf](../plots/final/fig3_incoherent.pdf) |
| 302 | [p. 162](main.pdf#page=162) | [fig:final_suppression](sections/13_final_figures.typ#L48) | [fig4_suppression.C](../plots/final/fig4_suppression.C) | [fig4_suppression.pdf](../plots/final/fig4_suppression.pdf) |

## Single-Track Distributions of Selected Candidates

Figure declarations are in [A_candidate_tracks.typ](sections/A_candidate_tracks.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 303 | [p. 164](main.pdf#page=164) | [fig:coh_track_pt](sections/A_candidate_tracks.typ#L12) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_pt.pdf](../plots/signal/coherent/track_pt.pdf) |
| 304 | [p. 164](main.pdf#page=164) | [fig:coh_track_p](sections/A_candidate_tracks.typ#L13) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_p.pdf](../plots/signal/coherent/track_p.pdf) |
| 305 | [p. 164](main.pdf#page=164) | [fig:coh_track_eta](sections/A_candidate_tracks.typ#L14) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_eta.pdf](../plots/signal/coherent/track_eta.pdf) |
| 306 | [p. 164](main.pdf#page=164) | [fig:coh_track_phi](sections/A_candidate_tracks.typ#L15) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_phi.pdf](../plots/signal/coherent/track_phi.pdf) |
| 307 | [p. 165](main.pdf#page=165) | [fig:coh_track_nhits](sections/A_candidate_tracks.typ#L16) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nhits.pdf](../plots/signal/coherent/track_nhits.pdf) |
| 308 | [p. 165](main.pdf#page=165) | [fig:coh_track_nhitsdedx](sections/A_candidate_tracks.typ#L17) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nhitsdedx.pdf](../plots/signal/coherent/track_nhitsdedx.pdf) |
| 309 | [p. 165](main.pdf#page=165) | [fig:coh_track_dca](sections/A_candidate_tracks.typ#L18) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_dca.pdf](../plots/signal/coherent/track_dca.pdf) |
| 310 | [p. 165](main.pdf#page=165) | [fig:coh_track_nsigpi](sections/A_candidate_tracks.typ#L19) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nsigma_pion.pdf](../plots/signal/coherent/track_nsigma_pion.pdf) |
| 311 | [p. 165](main.pdf#page=165) | [fig:coh_track_nsigk](sections/A_candidate_tracks.typ#L20) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nsigma_kaon.pdf](../plots/signal/coherent/track_nsigma_kaon.pdf) |
| 312 | [p. 165](main.pdf#page=165) | [fig:coh_track_nsigk_corr](sections/A_candidate_tracks.typ#L21) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nsigma_kaon_corrected.pdf](../plots/signal/coherent/track_nsigma_kaon_corrected.pdf) |
| 313 | [p. 166](main.pdf#page=166) | [fig:coh_track_nsige](sections/A_candidate_tracks.typ#L22) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nsigma_electron.pdf](../plots/signal/coherent/track_nsigma_electron.pdf) |
| 314 | [p. 166](main.pdf#page=166) | [fig:coh_track_nsigp](sections/A_candidate_tracks.typ#L23) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_nsigma_proton.pdf](../plots/signal/coherent/track_nsigma_proton.pdf) |
| 315 | [p. 166](main.pdf#page=166) | [fig:coh_track_dedx](sections/A_candidate_tracks.typ#L26) | [coherent_yield.C](../plots/signal/coherent_yield.C) | [track_p_dedx.pdf](../plots/signal/coherent/track_p_dedx.pdf) |
| 316 | [p. 167](main.pdf#page=167) | [fig:incoh_track_pt](sections/A_candidate_tracks.typ#L34) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_pt.pdf](../plots/signal/incoherent/track_pt.pdf) |
| 317 | [p. 167](main.pdf#page=167) | [fig:incoh_track_p](sections/A_candidate_tracks.typ#L35) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_p.pdf](../plots/signal/incoherent/track_p.pdf) |
| 318 | [p. 167](main.pdf#page=167) | [fig:incoh_track_eta](sections/A_candidate_tracks.typ#L36) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_eta.pdf](../plots/signal/incoherent/track_eta.pdf) |
| 319 | [p. 167](main.pdf#page=167) | [fig:incoh_track_phi](sections/A_candidate_tracks.typ#L37) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_phi.pdf](../plots/signal/incoherent/track_phi.pdf) |
| 320 | [p. 167](main.pdf#page=167) | [fig:incoh_track_nhits](sections/A_candidate_tracks.typ#L38) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nhits.pdf](../plots/signal/incoherent/track_nhits.pdf) |
| 321 | [p. 167](main.pdf#page=167) | [fig:incoh_track_nhitsdedx](sections/A_candidate_tracks.typ#L39) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nhitsdedx.pdf](../plots/signal/incoherent/track_nhitsdedx.pdf) |
| 322 | [p. 168](main.pdf#page=168) | [fig:incoh_track_dca](sections/A_candidate_tracks.typ#L40) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_dca.pdf](../plots/signal/incoherent/track_dca.pdf) |
| 323 | [p. 168](main.pdf#page=168) | [fig:incoh_track_nsigpi](sections/A_candidate_tracks.typ#L41) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nsigma_pion.pdf](../plots/signal/incoherent/track_nsigma_pion.pdf) |
| 324 | [p. 168](main.pdf#page=168) | [fig:incoh_track_nsigk](sections/A_candidate_tracks.typ#L42) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nsigma_kaon.pdf](../plots/signal/incoherent/track_nsigma_kaon.pdf) |
| 325 | [p. 168](main.pdf#page=168) | [fig:incoh_track_nsigk_corr](sections/A_candidate_tracks.typ#L43) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nsigma_kaon_corrected.pdf](../plots/signal/incoherent/track_nsigma_kaon_corrected.pdf) |
| 326 | [p. 168](main.pdf#page=168) | [fig:incoh_track_nsige](sections/A_candidate_tracks.typ#L44) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nsigma_electron.pdf](../plots/signal/incoherent/track_nsigma_electron.pdf) |
| 327 | [p. 168](main.pdf#page=168) | [fig:incoh_track_nsigp](sections/A_candidate_tracks.typ#L45) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_nsigma_proton.pdf](../plots/signal/incoherent/track_nsigma_proton.pdf) |
| 328 | [p. 169](main.pdf#page=169) | [fig:incoh_track_dedx](sections/A_candidate_tracks.typ#L48) | [incoherent_yield.C](../plots/signal/incoherent/incoherent_yield.C) | [track_p_dedx.pdf](../plots/signal/incoherent/track_p_dedx.pdf) |

## Invariant-Mass Fits in Differential Analysis Bins

Figure declarations are in [B_mass_fits.typ](sections/B_mass_fits.typ).

| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |
|---:|---:|---|---|---|
| 329 | [p. 170](main.pdf#page=170) | [fig:app_binfit_coh_pt](sections/B_mass_fits.typ#L21) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_coherent_pt0.pdf](../plots/yields/yield_binfit_coherent_pt0.pdf) · [yield_binfit_coherent_pt1.pdf](../plots/yields/yield_binfit_coherent_pt1.pdf) · [yield_binfit_coherent_pt2.pdf](../plots/yields/yield_binfit_coherent_pt2.pdf) · [yield_binfit_coherent_pt3.pdf](../plots/yields/yield_binfit_coherent_pt3.pdf) |
| 330 | [p. 171](main.pdf#page=171) | [fig:app_binfit_coh_y](sections/B_mass_fits.typ#L34) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_coherent_y0.pdf](../plots/yields/yield_binfit_coherent_y0.pdf) · [yield_binfit_coherent_y1.pdf](../plots/yields/yield_binfit_coherent_y1.pdf) · [yield_binfit_coherent_y2.pdf](../plots/yields/yield_binfit_coherent_y2.pdf) |
| 331 | [p. 171](main.pdf#page=171) | [fig:app_binfit_intermediate_pt](sections/B_mass_fits.typ#L48) | [draw_intermediate.C](../plots/intermediate/draw_intermediate.C) | [mass_low.pdf](../plots/intermediate/mass_low.pdf) · [mass_high.pdf](../plots/intermediate/mass_high.pdf) |
| 332 | [p. 173](main.pdf#page=173) | [fig:app_binfit_incoh_pt](sections/B_mass_fits.typ#L67) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_incoherent_pt0.pdf](../plots/yields/yield_binfit_incoherent_pt0.pdf) · [yield_binfit_incoherent_pt1.pdf](../plots/yields/yield_binfit_incoherent_pt1.pdf) · [yield_binfit_incoherent_pt2.pdf](../plots/yields/yield_binfit_incoherent_pt2.pdf) · [yield_binfit_incoherent_pt3.pdf](../plots/yields/yield_binfit_incoherent_pt3.pdf) · [yield_binfit_incoherent_pt4.pdf](../plots/yields/yield_binfit_incoherent_pt4.pdf) · [yield_binfit_incoherent_pt5.pdf](../plots/yields/yield_binfit_incoherent_pt5.pdf) · [yield_binfit_incoherent_pt6.pdf](../plots/yields/yield_binfit_incoherent_pt6.pdf) |
| 333 | [p. 174](main.pdf#page=174) | [fig:app_binfit_incoh_y](sections/B_mass_fits.typ#L82) | [yield_figures.C](../plots/yields/yield_figures.C) | [yield_binfit_incoherent_y0.pdf](../plots/yields/yield_binfit_incoherent_y0.pdf) · [yield_binfit_incoherent_y1.pdf](../plots/yields/yield_binfit_incoherent_y1.pdf) · [yield_binfit_incoherent_y2.pdf](../plots/yields/yield_binfit_incoherent_y2.pdf) · [yield_binfit_incoherent_y3.pdf](../plots/yields/yield_binfit_incoherent_y3.pdf) · [yield_binfit_incoherent_y4.pdf](../plots/yields/yield_binfit_incoherent_y4.pdf) |

## Numbered tables

| Table | Page | Typst label |
|---:|---:|---|
| 1 | [p. 11](main.pdf#page=11) | tab:bad_run_lumi |
| 2 | [p. 16](main.pdf#page=16) | tab:minuit_cuts |
| 3 | [p. 25](main.pdf#page=25) | tab:coh_selection |
| 4 | [p. 26](main.pdf#page=26) | tab:coh_cutflow |
| 5 | [p. 31](main.pdf#page=31) | tab:incoh_selection |
| 6 | [p. 32](main.pdf#page=32) | tab:incoh_cutflow |
| 7 | [p. 35](main.pdf#page=35) | tab:incoh_kaon_choice |
| 8 | [p. 37](main.pdf#page=37) | tab:incoh_tof_loss |
| 9 | [p. 40](main.pdf#page=40) | tab:cand_reasons |
| 10 | [p. 41](main.pdf#page=41) | tab:cand_alternatives |
| 11 | [p. 48](main.pdf#page=48) | tab:pileup_bins |
| 12 | [p. 59](main.pdf#page=59) | tab:yield_fits |
| 13 | [p. 60](main.pdf#page=60) | tab:R |
| 14 | [p. 63](main.pdf#page=63) | tab:yield_intermediate |
| 15 | [p. 69](main.pdf#page=69) | tab:vz_fit |
| 16 | [p. 71](main.pdf#page=71) | tab:pion_mass_fit |
| 17 | [p. 73](main.pdf#page=73) | tab:pion_vz_fit |
| 18 | [p. 75](main.pdf#page=75) | tab:bbc_fit |
| 19 | [p. 77](main.pdf#page=77) | tab:bbc_pass |
| 20 | [p. 80](main.pdf#page=80) | tab:bbc_yields |
| 21 | [p. 94](main.pdf#page=94) | tab:mc_samples |
| 22 | [p. 96](main.pdf#page=96) | tab:mc_weightings |
| 23 | [p. 113](main.pdf#page=113) | tab:mc_cutflow |
| 24 | [p. 114](main.pdf#page=114) | tab:mc_eff |
| 25 | [p. 118](main.pdf#page=118) | tab:mc_purity |
| 26 | [p. 121](main.pdf#page=121) | tab:mc_methods |
| 27 | [p. 125](main.pdf#page=125) | tab:mc_toys |
| 28 | [p. 133](main.pdf#page=133) | tab:mc_correction |
| 29 | [p. 135](main.pdf#page=135) | tab:mc_checks |
| 30 | [p. 136](main.pdf#page=136) | tab:xsec_factors |
| 31 | [p. 139](main.pdf#page=139) | tab:xsec_coh |
| 32 | [p. 140](main.pdf#page=140) | tab:xsec_mid |
| 33 | [p. 140](main.pdf#page=140) | tab:xsec_incoh |
| 34 | [p. 143](main.pdf#page=143) | tab:syst_summary |
| 35 | [p. 144](main.pdf#page=144) | tab:syst_pt |
| 36 | [p. 148](main.pdf#page=148) | tab:syst_vr |
| 37 | [p. 150](main.pdf#page=150) | tab:syst_method |
| 38 | [p. 150](main.pdf#page=150) | tab:syst_bkg |
| 39 | [p. 152](main.pdf#page=152) | tab:syst_regen |
| 40 | [p. 153](main.pdf#page=153) | tab:joint_fit |
| 41 | [p. 156](main.pdf#page=156) | tab:joint_syst |
| 42 | [p. 158](main.pdf#page=158) | tab:overlap |
| 43 | [p. 175](main.pdf#page=175) | tab:var_coh |
| 44 | [p. 176](main.pdf#page=176) | tab:var_mid |
| 45 | [p. 177](main.pdf#page=177) | tab:var_incoh |

## Plot macros not used by the note

These macros in `plots/` write no figure of the current note (superseded studies, helpers, or working plots).

- [plots/efficiency/checks/bbc_coherent_counts.C](../plots/efficiency/checks/bbc_coherent_counts.C)
- [plots/efficiency/checks/coherent_kaon_momenta.C](../plots/efficiency/checks/coherent_kaon_momenta.C)
- [plots/efficiency/checks/pid_kaon_nsigma_pion.C](../plots/efficiency/checks/pid_kaon_nsigma_pion.C)
- [plots/efficiency/checks/pid_map_range.C](../plots/efficiency/checks/pid_map_range.C)
- [plots/efficiency/checks/pid_mc_kaon_momenta.C](../plots/efficiency/checks/pid_mc_kaon_momenta.C)
- [plots/efficiency/checks/vz_upclike_fits.C](../plots/efficiency/checks/vz_upclike_fits.C)
- [plots/events/checks/vr_ring.C](../plots/events/checks/vr_ring.C)
- [plots/events/checks/zdc_rate_range.C](../plots/events/checks/zdc_rate_range.C)
- [plots/events/n_prim_cut/extra_vertex.C](../plots/events/n_prim_cut/extra_vertex.C)
- [plots/events/n_prim_cut/nprim_embed.C](../plots/events/n_prim_cut/nprim_embed.C)
- [plots/events/n_prim_cut/nprim_phi.C](../plots/events/n_prim_cut/nprim_phi.C)
- [plots/events/phi_mass_fit.C](../plots/events/phi_mass_fit.C)
- [plots/events/pile_up/in_time_fraction.C](../plots/events/pile_up/in_time_fraction.C)
- [plots/events/pile_up/phi_vz.C](../plots/events/pile_up/phi_vz.C)
- [plots/events/pile_up/rate_dep.C](../plots/events/pile_up/rate_dep.C)
- [plots/events/pile_up/tof_vz.C](../plots/events/pile_up/tof_vz.C)
- [plots/events/pile_up/weights/closure/phi_vz_closure.C](../plots/events/pile_up/weights/closure/phi_vz_closure.C)
- [plots/events/pile_up/weights/closure/phi_y_closure.C](../plots/events/pile_up/weights/closure/phi_y_closure.C)
- [plots/events/pile_up/weights/pileup_weight.C](../plots/events/pile_up/weights/pileup_weight.C)
- [plots/final/fig5_rapidity.C](../plots/final/fig5_rapidity.C)
- [plots/final/fig6_pileup.C](../plots/final/fig6_pileup.C)
- [plots/final/make_theory/count_impulse.C](../plots/final/make_theory/count_impulse.C)
- [plots/final/make_theory/make_theory.C](../plots/final/make_theory/make_theory.C)
- [plots/final/make_theory/sartre/wave.C](../plots/final/make_theory/sartre/wave.C)
- [plots/mc/checks/coherent_eff_asymmetry.C](../plots/mc/checks/coherent_eff_asymmetry.C)
- [plots/mc/checks/coherent_eff_asymmetry_fine.C](../plots/mc/checks/coherent_eff_asymmetry_fine.C)
- [plots/mc/checks/generated_ranges.C](../plots/mc/checks/generated_ranges.C)
- [plots/mc/checks/incoherent_half_parity.C](../plots/mc/checks/incoherent_half_parity.C)
- [plots/mc/checks/template_peak_error.C](../plots/mc/checks/template_peak_error.C)
- [plots/mc/checks/template_shift_scan.C](../plots/mc/checks/template_shift_scan.C)
- [plots/mc/checks/unfolding_toy_rel_errors.C](../plots/mc/checks/unfolding_toy_rel_errors.C)
- [plots/mc/fill_mc_checks.C](../plots/mc/fill_mc_checks.C)
- [plots/mc/fill_mc_histograms.C](../plots/mc/fill_mc_histograms.C)
- [plots/pileup/checks/phi_same_half_by_y.C](../plots/pileup/checks/phi_same_half_by_y.C)
- [plots/pileup/checks/phi_tof_match.C](../plots/pileup/checks/phi_tof_match.C)
- [plots/pileup/checks/rho_intime_by_pt.C](../plots/pileup/checks/rho_intime_by_pt.C)
- [plots/signal/checks/coherent_kaon_momenta.C](../plots/signal/checks/coherent_kaon_momenta.C)
- [plots/signal/coherent/differential/coherent_differential.C](../plots/signal/coherent/differential/coherent_differential.C)
- [plots/signal/coherent/raw_yield_2d.C](../plots/signal/coherent/raw_yield_2d.C)
- [plots/signal/differential_yields/differential_yields.C](../plots/signal/differential_yields/differential_yields.C)
- [plots/signal/incoherent/differential/incoherent_differential.C](../plots/signal/incoherent/differential/incoherent_differential.C)
- [plots/signal/incoherent/raw_yield_2d.C](../plots/signal/incoherent/raw_yield_2d.C)
- [plots/systematics/checks/bkg_exponent.C](../plots/systematics/checks/bkg_exponent.C)
- [plots/systematics/checks/bsat_ratio.C](../plots/systematics/checks/bsat_ratio.C)
- [plots/systematics/checks/fit_syst_unassigned.C](../plots/systematics/checks/fit_syst_unassigned.C)
- [plots/systematics/checks/nprim_fail_count.C](../plots/systematics/checks/nprim_fail_count.C)
- [plots/systematics/checks/perbin_syst_tests.C](../plots/systematics/checks/perbin_syst_tests.C)
- [plots/systematics/checks/photon_flux_point_charge.C](../plots/systematics/checks/photon_flux_point_charge.C)
- [plots/systematics/checks/photon_flux_xnxn.C](../plots/systematics/checks/photon_flux_xnxn.C)
- [plots/systematics/checks/signal_tail_fraction.C](../plots/systematics/checks/signal_tail_fraction.C)
- [plots/systematics/checks/vr_shift_decomposition.C](../plots/systematics/checks/vr_shift_decomposition.C)
- [plots/track/checks/nsigk_phi_vs_tof.C](../plots/track/checks/nsigk_phi_vs_tof.C)
- [plots/track/checks/tof_kaon_low_p.C](../plots/track/checks/tof_kaon_low_p.C)
- [plots/track/kaon_compare.C](../plots/track/kaon_compare.C)
- [plots/track/track_skim.C](../plots/track/track_skim.C)
- [plots/yields/checks/mass_fit_chi2.C](../plots/yields/checks/mass_fit_chi2.C)
