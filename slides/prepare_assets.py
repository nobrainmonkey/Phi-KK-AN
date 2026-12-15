#!/usr/bin/env python3
"""Convert vector PDF figures and Typst display equations to high-DPI PNGs for PPTX."""

from __future__ import annotations

import concurrent.futures
import hashlib
import os
import subprocess
import tempfile
from pathlib import Path
from PIL import Image, ImageChops

REPO_ROOT = Path(__file__).resolve().parent.parent
SLIDES_DIR = Path(__file__).resolve().parent
FIGS_DIR = SLIDES_DIR / "assets" / "figs"
EQS_DIR = SLIDES_DIR / "assets" / "eqs"

# Complete catalog of vector PDFs referenced across the 60 Main + 30 Backup slides
FIGURES: dict[str, str] = {
    # Sec 1 & 2: Intro, Dataset, Trigger, Luminosity
    "pair_pt_regions": "plots/track/qa/pair/pair_pt_regions.pdf",
    "all_bbc_zdc_coin": "plots/events/all_bbc_zdc_coin.pdf",
    "all_zdc_ua": "plots/events/all_zdc_ua.pdf",
    "zdc_rate_vs_lumi": "plots/events/zdc_rate_vs_lumi.pdf",
    "lumi_vs_events": "plots/events/lumi_vs_events.pdf",

    # Sec 4: Track quality, iTPC, dE/dx & TOF PID recentering
    "track_nhitsfit": "plots/track/qa/track/track_nhitsfit.pdf",
    "track_nhitsfit_log": "plots/track/qa/track/track_nhitsfit_log.pdf",
    "track_nhitsposs": "plots/track/qa/track/track_nhitsposs.pdf",
    "track_itpc_rows": "plots/track/qa/track/track_itpc_rows.pdf",
    "dedx_p_all": "plots/track/qa/track2d/track_p_dedx_expected_all.pdf",
    "nsigk_p_all": "plots/track/qa/track2d/track_p_nsigma_kaon_all.pdf",
    "nsig_1d_k": "plots/track/qa/track/track_nsigma_kaon.pdf",
    "nsig_1d_pi": "plots/track/qa/track/track_nsigma_pion.pdf",
    "tof_m2_all": "plots/track/PID/track_m2_all.pdf",
    "tof_m2_kaon": "plots/track/PID/track_m2.pdf",
    "tof_nsigk_p": "plots/track/PID/track_p_nsigma_kaon.pdf",
    "tof_nsigk_mean": "plots/track/PID/nsigmakaon_mean_vs_p.pdf",
    "phi_probe_mass": "plots/track/PID/phi/mass.pdf",
    "phi_nsigk_mean": "plots/track/PID/phi/mean_vs_p.pdf",
    "tof_fit_00": "plots/track/PID/fits/nsigmakaon_fit_pbin_00.pdf",
    "tof_fit_01": "plots/track/PID/fits/nsigmakaon_fit_pbin_01.pdf",
    "tof_fit_02": "plots/track/PID/fits/nsigmakaon_fit_pbin_02.pdf",
    "tof_fit_03": "plots/track/PID/fits/nsigmakaon_fit_pbin_03.pdf",
    "tof_fit_04": "plots/track/PID/fits/nsigmakaon_fit_pbin_04.pdf",
    "tof_fit_05": "plots/track/PID/fits/nsigmakaon_fit_pbin_05.pdf",
    "tof_fit_06": "plots/track/PID/fits/nsigmakaon_fit_pbin_06.pdf",
    "tof_fit_08": "plots/track/PID/fits/nsigmakaon_fit_pbin_08.pdf",

    # Sec 5: Candidate selection (Coherent, Incoherent, Intermediate)
    "coh_nm1_vz": "plots/signal/coherent/nm1_vz.pdf",
    "coh_nm1_vr": "plots/signal/coherent/nm1_vr.pdf",
    "coh_nm1_pair_pt": "plots/signal/coherent/nm1_pair_pt.pdf",
    "coh_rapidity_full": "plots/signal/coherent_rap_range/pair_rapidity.pdf",
    "coh_rap_0": "plots/signal/coherent_rap_range/mass_rapidity_bin0.pdf",
    "coh_rap_1": "plots/signal/coherent_rap_range/mass_rapidity_bin1.pdf",
    "coh_rap_2": "plots/signal/coherent_rap_range/mass_rapidity_bin2.pdf",
    "coh_rap_3": "plots/signal/coherent_rap_range/mass_rapidity_bin3.pdf",
    "coh_nm1_pid": "plots/signal/coherent/nm1_pid.pdf",
    "coh_nm1_trackpt": "plots/signal/coherent/nm1_track_pt_max.pdf",
    "coh_mass_trackpt": "plots/signal/coherent/mass_track_pt_selection.pdf",
    "coh_mass": "plots/signal/coherent/mass.pdf",
    "coh_pair_pt": "plots/signal/coherent/pair_pt.pdf",
    "coh_pair_y": "plots/signal/coherent/pair_rapidity.pdf",
    "coh_pair_phi": "plots/signal/coherent/pair_phi.pdf",

    "incoh_nm1_pt": "plots/signal/incoherent/nm1_pair_pt.pdf",
    "incoh_nm1_y": "plots/signal/incoherent/nm1_pair_y.pdf",
    "incoh_nsig_k": "plots/signal/incoherent/pid_study/figures/nsigma_kaon.pdf",
    "incoh_nsig_e": "plots/signal/incoherent/pid_study/figures/nsigma_electron.pdf",
    "incoh_nsig_pi": "plots/signal/incoherent/pid_study/figures/nsigma_pion.pdf",
    "incoh_nsig_p": "plots/signal/incoherent/pid_study/figures/nsigma_proton.pdf",
    "incoh_chi2_kk": "plots/signal/incoherent/pid_study/figures/chi2_kk_full.pdf",
    "incoh_chi2_ee": "plots/signal/incoherent/pid_study/figures/chi2_ee_full.pdf",
    "incoh_chi2_pipi": "plots/signal/incoherent/pid_study/figures/chi2_pipi_full.pdf",
    "incoh_chi2_pp": "plots/signal/incoherent/pid_study/figures/chi2_pp_full.pdf",
    "incoh_kaon_plane": "plots/signal/incoherent/pid_study/figures/nsigma_kaon_pair.pdf",
    "incoh_electron_plane": "plots/signal/incoherent/pid_study/figures/kk_vs_ee.pdf",
    "incoh_mass_ecut": "plots/signal/incoherent/pid_study/figures/mass_electron_cuts.pdf",
    "incoh_mass_erej": "plots/signal/incoherent/pid_study/figures/mass_rejected_electron.pdf",
    "incoh_tof_loss": "plots/signal/incoherent/pid_study/figures/tof_electron_loss.pdf",
    "incoh_tof_ee": "plots/signal/incoherent/pid_study/figures/tof_ee_response.pdf",
    "incoh_mass": "plots/signal/incoherent/mass.pdf",
    "incoh_pair_pt": "plots/signal/incoherent/pair_pt.pdf",
    "incoh_pair_y": "plots/signal/incoherent/pair_rapidity.pdf",
    "incoh_pair_phi": "plots/signal/incoherent/pair_phi.pdf",

    # Sec 6: Out-of-time pileup
    "pileup_phi_width": "plots/pileup/pileup_phi_vz_width.pdf",
    "pileup_tof_vz": "plots/pileup/pileup_rho_vz_tof.pdf",
    "pileup_tof_ratio": "plots/pileup/pileup_rho_vz_ratio.pdf",
    "pileup_rate": "plots/pileup/pileup_rate_ratio.pdf",
    "pileup_rate_tail": "plots/pileup/pileup_rate_tail_fraction.pdf",
    "pileup_zdc_tof": "plots/pileup/pileup_zdc_vs_vz_tof_coherent.pdf",
    "pileup_zdc_notof": "plots/pileup/pileup_zdc_vs_vz_notof_coherent.pdf",
    "pileup_zdc_calib": "plots/pileup/pileup_zdc_calibration_coherent.pdf",
    "pileup_residual": "plots/pileup/pileup_zdc_residual_coherent.pdf",
    "pileup_residual_classes": "plots/pileup/pileup_zdc_residual_classes_coherent.pdf",
    "pileup_pass_same": "plots/pileup/pileup_pass_rates_samehalf_coherent.pdf",
    "pileup_fraction": "plots/pileup/pileup_in_time_fraction_coherent.pdf",
    "pileup_fraction_incoh": "plots/pileup/pileup_in_time_fraction_incoherent.pdf",
    "pileup_weights_coh": "plots/pileup/pileup_phi_weights_coherent.pdf",
    "pileup_weights_incoh": "plots/pileup/pileup_phi_weights_incoherent.pdf",
    "pileup_meanw_coh_pt": "plots/pileup/pileup_mean_weight_coherent_pt.pdf",
    "pileup_meanw_coh_y": "plots/pileup/pileup_mean_weight_coherent_y.pdf",
    "pileup_meanw_incoh_pt": "plots/pileup/pileup_mean_weight_incoherent_pt.pdf",
    "pileup_meanw_incoh_y": "plots/pileup/pileup_mean_weight_incoherent_y.pdf",
    "pileup_windows": "plots/pileup/pileup_closure_windows.pdf",
    "pileup_toys_coh": "plots/pileup/pileup_toy_yield_coherent.pdf",
    "pileup_toys_incoh": "plots/pileup/pileup_toy_yield_incoherent.pdf",
    "pileup_unc_coh_pt": "plots/pileup/pileup_uncertainty_coherent_pt.pdf",
    "pileup_unc_coh_y": "plots/pileup/pileup_uncertainty_coherent_y.pdf",
    "pileup_unc_incoh_pt": "plots/pileup/pileup_uncertainty_incoherent_pt.pdf",
    "pileup_unc_incoh_y": "plots/pileup/pileup_uncertainty_incoherent_y.pdf",
    "pileup_phi_vz": "plots/pileup/pileup_phi_vz_coherent.pdf",
    "pileup_phi_vz_incoh": "plots/pileup/pileup_phi_vz_incoherent.pdf",

    # Sec 7: Signal extraction & bootstrap
    "yield_ls_coh": "plots/yields/yield_mass_ls_coherent.pdf",
    "yield_ls_incoh": "plots/yields/yield_mass_ls_incoherent.pdf",
    "yield_fit_coh": "plots/yields/yield_mass_fit_coherent.pdf",
    "yield_fit_incoh": "plots/yields/yield_mass_fit_incoherent.pdf",
    "yield_fit_int": "plots/intermediate/mass_all.pdf",
    "yield_shapes_coh": "plots/yields/yield_mass_shapes_coherent.pdf",
    "yield_shapes_incoh": "plots/yields/yield_mass_shapes_incoherent.pdf",
    "yield_bootstrap_R_coh": "plots/yields/yield_bootstrap_R_coherent.pdf",
    "yield_bootstrap_R_incoh": "plots/yields/yield_bootstrap_R_incoherent.pdf",
    "yield_bootstrap_S_coh": "plots/yields/yield_bootstrap_S_coherent.pdf",
    "yield_bootstrap_S_incoh": "plots/yields/yield_bootstrap_S_incoherent.pdf",
    "yield_cells_coh": "plots/yields/yield_cells_coherent.pdf",
    "yield_cells_incoh": "plots/yields/yield_cells_incoherent.pdf",
    "yield_pt_coh": "plots/yields/yield_pt_coherent.pdf",
    "yield_y_coh": "plots/yields/yield_y_coherent.pdf",
    "yield_pt_incoh": "plots/yields/yield_pt_incoherent.pdf",
    "yield_y_incoh": "plots/yields/yield_y_incoherent.pdf",
    "yield_template_coh": "plots/yields/yield_template_fit_coherent.pdf",
    "yield_template_incoh": "plots/yields/yield_template_fit_incoherent.pdf",

    # Sec 8: Data-driven efficiencies
    "vz_vxvy_all": "plots/events/vz_vxvy.pdf",
    "vz_fit_vr3_uls": "plots/events/vz_fit_vr3_uls.pdf",
    "vz_pion_mass_fit": "plots/events/vz_pion_mass_fit.pdf",
    "vz_pion_vz": "plots/events/vz_pion_vz.pdf",
    "vz_pion_fit_vr3_sub": "plots/events/vz_pion_fit_vr3_sub.pdf",
    "bbc_post_coh": "plots/events/BBC_veto_post.pdf",
    "bbc_rej_coh": "plots/events/BBC_veto_rejected.pdf",
    "bbc_compare_coh": "plots/events/BBC_veto_compare.pdf",
    "bbc_eff_mass": "plots/events/BBC_veto_eff_mass.pdf",
    "bbc_eff_rapidity": "plots/events/BBC_veto_eff_rapidity.pdf",
    "bbc_phi_pass_coh": "plots/efficiency/bbc_phi_pass_vs_pt_coherent.pdf",
    "bbc_vs_pt": "plots/efficiency/bbc_rho_pass_vs_pt.pdf",
    "bbc_vs_rate": "plots/efficiency/bbc_rho_pass_vs_rate.pdf",
    "bbc_vs_zdc_incoh": "plots/efficiency/bbc_fired_vs_zdc_incoherent.pdf",
    "bbc_product": "plots/efficiency/bbc_both_vs_product.pdf",
    "bbc_phi_pass_incoh": "plots/efficiency/bbc_phi_pass_vs_pt.pdf",
    "bbc_incoh_pass": "results/incoherent/output/nominal/bbc_efficiency/BBC_veto_post.pdf",
    "bbc_incoh_rej": "results/incoherent/output/nominal/bbc_efficiency/BBC_veto_rejected.pdf",
    "bbc_rho_mass_incoh": "plots/efficiency/bbc_rho_mass_incoherent.pdf",
    "bbc_rho_ls": "plots/efficiency/bbc_rho_ls_fraction_vs_pt.pdf",
    "bbc_int_pass": "plots/intermediate/bbc_pass.pdf",
    "bbc_int_fail": "plots/intermediate/bbc_fail.pdf",
    "pid_coh_gap": "plots/efficiency/pid_coherent_chi2.pdf",
    "pid_coh_fit": "plots/efficiency/pid_coherent_chi2_fit.pdf",
    "pid_tof_mean": "plots/efficiency/pid_tof_samples_mean.pdf",
    "pid_tof_width": "plots/efficiency/pid_tof_samples_width.pdf",
    "pid_tof_shape": "plots/efficiency/pid_tof_samples_shape.pdf",
    "pid_donor_pi": "plots/efficiency/pid_donor_nsigma_pion.pdf",
    "pid_donors": "plots/efficiency/pid_incoherent_donors.pdf",
    "pid_map": "plots/efficiency/pid_incoherent_map_zoom.pdf",
    "pid_eff_pt": "plots/efficiency/pid_incoherent_eff_pt.pdf",
    "nprim_extra_coh": "plots/efficiency/nprim_extra_primaries.pdf",
    "nprim_extra_incoh": "plots/efficiency/nprim_extra_primaries_incoherent.pdf",
    "nprim_compare": "plots/efficiency/nprim_data_vs_embedding.pdf",
    "nprim_dz": "plots/efficiency/nprim_vertex_dz.pdf",
    "nprim_dz_incoh": "plots/efficiency/nprim_vertex_dz_incoherent.pdf",
    "nprim_tof_incoh": "plots/efficiency/nprim_extra_tof_incoherent.pdf",
    "nprim_tof_profile": "plots/efficiency/nprim_tof_profile.pdf",

    # Sec 9: MC embedding, validation, efficiency & unfolding
    "mc_decay_coh": "plots/mc/decay_angle_coherent.pdf",
    "mc_weight_map": "plots/mc/run_zdc_weight_coherent.pdf",
    "mc_weight_closure_rate": "plots/mc/weight_closure_rate.pdf",
    "mc_weight_closure_fill": "plots/mc/weight_closure_fill.pdf",
    "mc_weight_closure_run": "plots/mc/weight_closure_run.pdf",
    "mc_weights_east": "plots/mc/weights_closure_east_coherent.pdf",
    "mc_weights_west": "plots/mc/weights_closure_west_coherent.pdf",
    "mc_eff_rate_coh": "plots/mc/efficiency_rate_coherent.pdf",
    "mc_vz_weight": "plots/mc/vz_generated_coherent.pdf",
    "mc_eff_vz_coh": "plots/mc/efficiency_vz_coherent.pdf",
    "mc_eff_vz_incoh": "plots/mc/efficiency_vz_incoherent.pdf",
    "mc_mass_reco_coh": "plots/mc/mass_reconstructed_coherent.pdf",
    "mc_mass_shift_coh": "plots/mc/mass_shift_coherent.pdf",
    "mc_template_fit_coh": "plots/mc/mass_template_fit_coherent.pdf",
    "mc_smear_coh": "plots/mc/mass_smearing_scan_coherent.pdf",
    "mc_mass_shift_incoh": "plots/mc/mass_shift_incoherent.pdf",
    "mc_template_fit_incoh": "plots/mc/mass_template_fit_incoherent.pdf",
    "mc_hits_coh": "plots/mc/kaon_nhits_fit_coherent.pdf",
    "mc_kaon_pt_coh": "plots/mc/kaon_pt_coherent.pdf",
    "mc_minhits_coh": "plots/mc/min_hits_coherent.pdf",
    "mc_vr_coh": "plots/mc/vr_data_coherent.pdf",
    "mc_vz_selected_coh": "plots/mc/vz_selected_coherent.pdf",
    "mc_kaon_pt_incoh": "plots/mc/kaon_pt_incoherent.pdf",
    "mc_vr_incoh": "plots/mc/vr_data_incoherent.pdf",
    "mc_vz_selected_incoh": "plots/mc/vz_selected_incoherent.pdf",
    "mc_rho_pt": "plots/mc/pt_shape_rho_coherent.pdf",
    "mc_coh_check": "plots/mc/pt_shape_check_coherent.pdf",
    "mc_incoh_scan": "plots/mc/pt_shape_chi2_incoherent.pdf",
    "mc_incoh_check": "plots/mc/pt_shape_incoherent.pdf",
    "mc_prior_int": "plots/intermediate/prior_pt.pdf",
    "mc_yshape_coh": "plots/mc/y_shape_coherent.pdf",
    "mc_yshape_incoh": "plots/mc/y_shape_incoherent.pdf",
    "mc_eff_costheta_coh": "plots/mc/decay_angle_efficiency_coherent.pdf",
    "mc_eff_costheta_incoh": "plots/mc/decay_angle_efficiency_incoherent.pdf",
    "mc_eff_pt_coh": "plots/mc/efficiency_pt_coherent.pdf",
    "mc_eff_y_coh": "plots/mc/efficiency_y_coherent.pdf",
    "mc_eff_pt_incoh": "plots/mc/efficiency_pt_incoherent.pdf",
    "mc_eff_y_incoh": "plots/mc/efficiency_y_incoherent.pdf",
    "mc_eff2d_coh": "plots/mc/efficiency_2d_coherent.pdf",
    "mc_eff2d_incoh": "plots/mc/efficiency_2d_incoherent.pdf",
    "mc_closure_pt_coh": "plots/mc/closure_pt_coherent.pdf",
    "mc_closure_y_coh": "plots/mc/closure_y_coherent.pdf",
    "mc_closure_pt_incoh": "plots/mc/closure_pt_incoherent.pdf",
    "mc_closure_y_incoh": "plots/mc/closure_y_incoherent.pdf",
    "mc_res_pt_coh": "plots/mc/resolution_pt_coherent.pdf",
    "mc_res_y_coh": "plots/mc/resolution_y_coherent.pdf",
    "mc_res_pt_incoh": "plots/mc/resolution_pt_incoherent.pdf",
    "mc_res_y_incoh": "plots/mc/resolution_y_incoherent.pdf",
    "mc_mig_pt_coh": "plots/mc/migration_pt_coherent.pdf",
    "mc_mig_y_coh": "plots/mc/migration_y_coherent.pdf",
    "mc_mig_pt_incoh": "plots/mc/migration_pt_incoherent.pdf",
    "mc_mig_y_incoh": "plots/mc/migration_y_incoherent.pdf",
    "mc_unfold_pt_coh": "plots/mc/unfolding_pt_coherent.pdf",
    "mc_unfold_y_coh": "plots/mc/unfolding_y_coherent.pdf",
    "mc_3A_pt_coh": "plots/mc/closure_3A_pt_coherent.pdf",
    "mc_3B_pt_coh": "plots/mc/stress_3B_pt_coherent.pdf",
    "mc_3C_pt_coh": "plots/mc/prior_3C_pt_coherent.pdf",
    "mc_iter_pt_coh": "plots/mc/unfolding_iterations_pt_coherent.pdf",
    "mc_toys_bias_coh": "plots/mc/toys_bias_pt_coherent.pdf",
    "mc_toys_err_coh": "plots/mc/toys_error_pt_coherent.pdf",
    "mc_toys_pull_coh": "plots/mc/toys_pull_pt_coherent.pdf",
    "mc_toys_cov_coh": "plots/mc/toys_coverage_pt_coherent.pdf",
    "mc_toys_iter_coh": "plots/mc/toys_bias_iterations_pt_coherent.pdf",
    "mc_refold_pt_coh": "plots/mc/unfolding_refolding_pt_coherent.pdf",
    "mc_refold_y_coh": "plots/mc/unfolding_refolding_y_coherent.pdf",
    "mc_corr_pt_coh": "plots/mc/unfolding_correlation_pt_coherent.pdf",
    "mc_corr_y_coh": "plots/mc/unfolding_correlation_y_coherent.pdf",
    "mc_ratio_pt_incoh": "plots/mc/unfolding_ratio_pt_incoherent.pdf",
    "mc_ratio_y_incoh": "plots/mc/unfolding_ratio_y_incoherent.pdf",
    "mc_3B_y_incoh_low": "plots/mc/stress_3B_y_incoherent_low.pdf",
    "mc_3B_y_incoh_high": "plots/mc/stress_3B_y_incoherent_high.pdf",
    "mc_3B_y_incoh_rho": "plots/mc/stress_3B_y_incoherent_rho.pdf",
    "mc_resp_int": "plots/intermediate/response_pt.pdf",
    "mc_eff_int": "plots/intermediate/efficiency_pt.pdf",
    "mc_unfold_int": "plots/intermediate/unfolding_pt.pdf",

    # Sec 10-13: Cross sections, Systematics, 13-Point Fit, Theory
    "final_dpt": "results/combined/output/final_dpt.pdf",
    "final_dy": "results/combined/output/final_dy.pdf",
    "final_dpt2_lin": "results/combined/output/final_dpt2_linear.pdf",
    "final_dpt2_log": "results/combined/output/final_dpt2_log.pdf",
    "syst_sources_coh": "plots/systematics/sources_coherent.pdf",
    "syst_sources_incoh": "plots/systematics/sources_incoherent.pdf",
    "syst_var_coh": "plots/systematics/variations_coherent.pdf",
    "syst_var_incoh": "plots/systematics/variations_incoherent.pdf",
    "syst_unc_pt_coh": "plots/systematics/uncertainty_pt_coherent.pdf",
    "syst_unc_y_coh": "plots/systematics/uncertainty_y_coherent.pdf",
    "syst_unc_pt_incoh": "plots/systematics/uncertainty_pt_incoherent.pdf",
    "syst_unc_y_incoh": "plots/systematics/uncertainty_y_incoherent.pdf",
    "joint_fit": "results/combined/output/joint_fit.pdf",
    "joint_fit_lin": "results/combined/output/joint_fit_linear.pdf",
    "fit_var_R": "plots/systematics/fit_variations_R.pdf",
    "fit_var_b": "plots/systematics/fit_variations_b.pdf",
    "theory_log": "results/combined/output/final_dpt2_log_theory.pdf",
    "theory_lin": "results/combined/output/final_dpt2_linear_theory.pdf",

    # Appendix A: Single-track QA
    "app_coh_pt": "plots/signal/coherent/track_pt.pdf",
    "app_coh_p": "plots/signal/coherent/track_p.pdf",
    "app_coh_eta": "plots/signal/coherent/track_eta.pdf",
    "app_coh_nhits": "plots/signal/coherent/track_nhits.pdf",
    "app_coh_dca": "plots/signal/coherent/track_dca.pdf",
    "app_coh_dedx": "plots/signal/coherent/track_p_dedx.pdf",
    "app_coh_nsigk": "plots/signal/coherent/track_nsigma_kaon.pdf",
    "app_coh_nsigk_corr": "plots/signal/coherent/track_nsigma_kaon_corrected.pdf",
    "app_coh_nsigpi": "plots/signal/coherent/track_nsigma_pion.pdf",
    "app_coh_nsige": "plots/signal/coherent/track_nsigma_electron.pdf",
    "app_coh_nsigp": "plots/signal/coherent/track_nsigma_proton.pdf",
    "app_incoh_pt": "plots/signal/incoherent/track_pt.pdf",
    "app_incoh_p": "plots/signal/incoherent/track_p.pdf",
    "app_incoh_eta": "plots/signal/incoherent/track_eta.pdf",
    "app_incoh_nhits": "plots/signal/incoherent/track_nhits.pdf",
    "app_incoh_nsigk_corr": "plots/signal/incoherent/track_nsigma_kaon_corrected.pdf",
    "app_incoh_dedx": "plots/signal/incoherent/track_p_dedx.pdf",

    # Appendix B: All 21 differential mass fits
    "binfit_coh_pt0": "plots/yields/yield_binfit_coherent_pt0.pdf",
    "binfit_coh_pt1": "plots/yields/yield_binfit_coherent_pt1.pdf",
    "binfit_coh_pt2": "plots/yields/yield_binfit_coherent_pt2.pdf",
    "binfit_coh_pt3": "plots/yields/yield_binfit_coherent_pt3.pdf",
    "binfit_coh_y0": "plots/yields/yield_binfit_coherent_y0.pdf",
    "binfit_coh_y1": "plots/yields/yield_binfit_coherent_y1.pdf",
    "binfit_coh_y2": "plots/yields/yield_binfit_coherent_y2.pdf",
    "binfit_int_low": "plots/intermediate/mass_low.pdf",
    "binfit_int_high": "plots/intermediate/mass_high.pdf",
    "binfit_incoh_pt0": "plots/yields/yield_binfit_incoherent_pt0.pdf",
    "binfit_incoh_pt1": "plots/yields/yield_binfit_incoherent_pt1.pdf",
    "binfit_incoh_pt2": "plots/yields/yield_binfit_incoherent_pt2.pdf",
    "binfit_incoh_pt3": "plots/yields/yield_binfit_incoherent_pt3.pdf",
    "binfit_incoh_pt4": "plots/yields/yield_binfit_incoherent_pt4.pdf",
    "binfit_incoh_pt5": "plots/yields/yield_binfit_incoherent_pt5.pdf",
    "binfit_incoh_pt6": "plots/yields/yield_binfit_incoherent_pt6.pdf",
    "binfit_incoh_y0": "plots/yields/yield_binfit_incoherent_y0.pdf",
    "binfit_incoh_y1": "plots/yields/yield_binfit_incoherent_y1.pdf",
    "binfit_incoh_y2": "plots/yields/yield_binfit_incoherent_y2.pdf",
    "binfit_incoh_y3": "plots/yields/yield_binfit_incoherent_y3.pdf",
    "binfit_incoh_y4": "plots/yields/yield_binfit_incoherent_y4.pdf",
}

# Display equations rendered with Typst (matching AN symbols 1:1)
EQUATIONS: dict[str, str] = {
    "xsec_master": r'$ sigma_"bin" = N_"corr" / (epsilon_"PID" thin epsilon_(V_z) thin epsilon_"BBC" thin f_(N_"prim") thin L thin cal(B)) $',
    "kaon_pstar": r'$ p^* = sqrt((m_(phi.alt) / 2)^2 - m_K^2) approx 127 thin "MeV"\/c $',
    "vz_cut": r'$ abs(V_z + 5 thin "cm") <= 45 thin "cm", wide V_r = sqrt(V_x^2 + V_y^2) <= 5 thin "cm" $',
    "bbc_veto": r'$ "Either-side:" thick (#raw("bbcEast") = 0 "and" #raw("bbcWest") = 0), wide "Both-sides:" thick "not"(#raw("bbcEast") = 1 "and" #raw("bbcWest") = 1) $',
    "nsigma_chi2": r'$ n sigma_X^((i)) = 1 / sigma_(dif E slash dif x) ln (dif E slash dif x)_"meas"^((i)) / (dif E slash dif x)_X^((i)), wide chi^2_(X X) = (n sigma_X^((1)))^2 + (n sigma_X^((2)))^2 $',
    "pileup_intime": r'$ f_"in time" = (f_"pairs" - f_"chance") / (f_"TOF" - f_"chance"), wide w = cases(f_"in time"^"same half" (abs(V_z + 5 thin "cm")) & "same TPC half,", 1 & "otherwise") $',
    "mass_fit": r'$ f(M_(K K)) = N_"sig" thin V(M_(K K) - M_(phi.alt); sigma, Gamma_(phi.alt)) + B_0 thin q^a e^(-b q), wide q = M_(K K) - 2 m_K $',
    "sideband_yield": r'$ S = W_"win" - R thin W_"out", wide R = B_"win" / B_"out", wide sigma_S^2 = sum_(i in "win") w_i^2 + R^2 sum_(i in "out") w_i^2 + (W_"out" sigma_R)^2 $',
    "soding": r'$ (dif N) / (dif M_(pi pi)) prop lr(|A_rho (sqrt(M_(pi pi) M_rho Gamma_rho)) / (M_(pi pi)^2 - M_rho^2 + i M_rho Gamma_rho) + B_(pi pi) + C_omega e^(i phi_omega) (sqrt(M_(pi pi) M_omega Gamma_(omega -> pi pi))) / (M_(pi pi)^2 - M_omega^2 + i M_omega Gamma_omega)|)^2 + f_p $',
    "fnprim": r'$ f_(N_"prim") = (1 - ell_"data") / (1 - ell_"emb"), wide 1 - ell_"data" = 0.8592 $',
    "mc_weight": r'$ w_"MC" = underbrace(w(r, R_"ZDC") thin w_(V_z)(z_"gen"), "event environment") times underbrace(w_(p_T)(p_T^"gen"), "generated " p_T " prior") times underbrace(w_"PID" (p_(K^+), p_(K^-)), "TOF donor PID") $',
    "coh_pt_prior": r'$ (dif N) / (dif p_T) prop p_T thin e^(-b thin p_T^2) thin [1 - c thin e^(-p_T^2 \/ (2 s^2))], wide D_11: w_(p_T)(p_T^"gen") prop 2 p_T^"gen" thin D_11((p_T^"gen")^2) $',
    "dagostini": r'$ cal(R)_(i j) = (sum_("rec " i, "gen " j) w_"MC") / (sum_("gen " j) w_"MC"), wide T_j^((k+1)) = T_j^((k)) / epsilon_j sum_i cal(R)_(i j) M_i / (sum_l cal(R)_(i l) T_l^((k))) $',
    "stat_corr_barlow": r'$ sigma_"stat,int"^2 = sum_i sigma_("stat",i)^2 - sum_i delta_(R,i)^2 + (sum_i delta_(R,i))^2, wide sigma_Delta = sqrt(abs(sigma_"stat,var"^2 - sigma_"stat,nom"^2)) $',
    "joint_model": r'$ (dif sigma) / (dif t) = A_"coh" thin abs(F_"WS" (t; R_"WS", a))^2 thin [1 - c thin e^(-t \/ (2 s^2))] + A_"incoh" thin e^(-b t) $',
    "woods_saxon": r'$ rho(r) = rho_0 / (1 + e^((r - R_"WS") \/ a)), wide F_"WS" (t) = (integral_0^infinity r thin rho(r) thin sin(kappa r) dif r) / (kappa integral_0^infinity r^2 rho(r) dif r), wide kappa = sqrt(t) / (planck c) $',
}


def _trim_white_margins(im: Image.Image, pad: int = 12, max_dim: int = 1650) -> Image.Image:
    """Trim excess pure-white outer borders and downsample gently if huge."""
    bg = Image.new("RGB", im.size, (255, 255, 255))
    diff = ImageChops.difference(im.convert("RGB"), bg)
    bbox = diff.getbbox()
    if bbox:
        x0 = max(0, bbox[0] - pad)
        y0 = max(0, bbox[1] - pad)
        x1 = min(im.width, bbox[2] + pad)
        y1 = min(im.height, bbox[3] + pad)
        im = im.crop((x0, y0, x1, y1))
    w, h = im.size
    if max(w, h) > max_dim:
        scale = max_dim / float(max(w, h))
        im = im.resize((int(round(w * scale)), int(round(h * scale))), Image.Resampling.LANCZOS)
    return im


def _convert_one_pdf(item: tuple[str, str]) -> tuple[str, tuple[int, int], int]:
    key, rel_path = item
    src = REPO_ROOT / rel_path
    if not src.exists():
        raise FileNotFoundError(f"Missing PDF for '{key}': {src}")
    out_png = FIGS_DIR / f"{key}.png"
    with tempfile.TemporaryDirectory() as td:
        tmp_prefix = Path(td) / key
        subprocess.run(
            ["pdftoppm", "-png", "-r", "210", "-singlefile", str(src), str(tmp_prefix)],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        raw_png = Path(f"{tmp_prefix}.png")
        im = Image.open(raw_png).convert("RGB")
        # Wide 3-panel figures keep higher max_dim so every subpanel stays razor-sharp
        is_wide = any(tag in key for tag in ("final_dpt", "joint_fit", "theory_lin"))
        max_dim = 2200 if is_wide else 1550
        im = _trim_white_margins(im, pad=10, max_dim=max_dim)
        # Quantize lightly to 256-color adaptive PNG only if non-heatmap, or keep crisp optimized RGB?
        # Wait: optimized 256-color PNG with median-cut/FASTOCTREE shrinks line/histogram plots 4x with zero visible difference,
        # while 2D colormaps stay 24-bit RGB!
        is_colormap = any(tag in key for tag in ("dedx", "nsigk_p", "tof_m2", "kaon_plane", "electron_plane", "zdc_tof", "zdc_notof", "pid_map", "weight_map", "eff2d", "mig_", "resp_int", "corr_"))
        if not is_colormap:
            im_out = im.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
            im_out.save(out_png, format="PNG", optimize=True)
        else:
            im.save(out_png, format="PNG", optimize=True)
        size_kb = out_png.stat().st_size // 1024
        return key, im.size, size_kb


def render_equations() -> None:
    EQS_DIR.mkdir(parents=True, exist_ok=True)
    for key, math_code in EQUATIONS.items():
        typ_src = (
            '#set page(width: auto, height: auto, margin: 5pt, fill: none)\n'
            '#set text(font: "New Computer Modern", size: 15pt, fill: rgb("#102A43"))\n'
            '#show math.equation: set text(weight: 400)\n'
            f"{math_code}\n"
        )
        out_png = EQS_DIR / f"{key}.png"
        with tempfile.NamedTemporaryFile("w", suffix=".typ", delete=False) as tf:
            tf.write(typ_src)
            tf_path = Path(tf.name)
        try:
            subprocess.run(
                ["typst", "compile", "--format", "png", "--ppi", "450", str(tf_path), str(out_png)],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            im = Image.open(out_png).convert("RGBA")
            alpha = im.getchannel("A")
            bbox = alpha.getbbox()
            if bbox:
                pad = 8
                im = im.crop((
                    max(0, bbox[0] - pad),
                    max(0, bbox[1] - pad),
                    min(im.width, bbox[2] + pad),
                    min(im.height, bbox[3] + pad),
                ))
                im.save(out_png, format="PNG", optimize=True)
        finally:
            tf_path.unlink(missing_ok=True)
    print(f"Rendered {len(EQUATIONS)} transparent equations into {EQS_DIR}")


def render_figures() -> None:
    FIGS_DIR.mkdir(parents=True, exist_ok=True)
    items = list(FIGURES.items())
    total_kb = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 4)) as ex:
        for key, dims, kb in ex.map(_convert_one_pdf, items):
            total_kb += kb
    print(f"Converted {len(items)} PDF figures into {FIGS_DIR} (total {total_kb / 1024:.2f} MB)")


if __name__ == "__main__":
    render_equations()
    render_figures()
