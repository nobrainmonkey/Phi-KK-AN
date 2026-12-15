#!/usr/bin/env python3
"""Backup Deck (Slides 61–90 / B1–B30): Complete QA, Appendices A–C, Toy Checks & Variation Tables."""

from __future__ import annotations

from pathlib import Path
import csv

from pptx.enum.text import MSO_ANCHOR, PP_ALIGN

from pptx_theme import (
    ACCENT_BLUE,
    AMBER,
    BLUE_TINT,
    CONTENT_H,
    CONTENT_W,
    CONTENT_X,
    CONTENT_Y,
    CRIMSON,
    FOREST,
    NAVY,
    SLATE,
    SOFT_BG,
    TEAL,
    TEXT_DARK,
    WARM_BG,
    add_bullets,
    add_card,
    add_figure_grid,
    add_figure_panel,
    add_styled_table,
    add_textbox,
    new_slide,
)

REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_syst_tsv(rel_path: str) -> list[dict[str, str]]:
    with open(REPO_ROOT / rel_path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_backup(prs) -> None:
    def bslide(bnum: int, topic: str, title: str, an_ref: str = ""):
        return new_slide(
            prs,
            f"Backup B{bnum} · {topic}",
            title,
            an_ref=an_ref,
            pill_color=TEAL,
            is_backup=True,
        )

    # =========================================================================
    # B1 (SLIDE 61): BACKUP INDEX & DIRECTORY
    # =========================================================================
    s = bslide(1, "Directory", "Backup Slides Index (B2–B30): Complete Appendices, QA & Systematic Tables", "AN §4–§12, App. A–C")
    groups = [
        (
            "PID, Candidates & Appendix A (B2–B9)",
            ACCENT_BLUE,
            [
                "**B2:** Peripheral TOF kaon *n*σ_{K} Gaussian fits across momentum slices (§4.3.1)",
                "**B3:** Coherent rapidity-sliced mass spectra proving 0 signal at |*y*| > 0.5 (§5.2.2)",
                "**B4:** Coherent candidate pair kinematics (*p*_{T}, *y*, φ) & rejected track-*p*_{T} check (§5.2)",
                "**B5:** Incoherent multi-species PID pulls (*K*, *e*, π, *p*) & pair χ^{2} distributions (§5.3.2)",
                "**B6:** Incoherent *M*_{KK} with/without candidate electron cuts & *N*−1 kinematics (§5.3.3)",
                "**B7–B8:** **Appendix A (Coherent):** Single-track kinematics, hits, DCA & d*E*/d*x* pulls (54 pairs)",
                "**B9:** **Appendix A (Incoherent):** Single-track kinematics, hits & d*E*/d*x* (412 pairs)",
            ],
        ),
        (
            "Pileup, Appendix B Fits & Data Efficiencies (B10–B20)",
            TEAL,
            [
                "**B10:** Pileup rate dependence & ZDC timing linear calibration (§6.2–6.3)",
                "**B11:** Complete 9-bin numerical pileup pass-rate & weight lookup table (`tab:pileup_bins`)",
                "**B12:** Per-bin mean pileup weights & relative uncertainties across *p*_{T} and *y* (§6.6–6.7)",
                "**B13:** Incoherent bootstrap *R* & *S* distributions and continuum shape table (§7.4, §11.3)",
                "**B14–B16:** **Appendix B:** All 21 differential 1-D invariant-mass fits (13 *p*_{T} + 8 *y* bins)",
                "**B17:** Luminous-region double-Gaussian fits: inclusive vs. pure in-time π^{+}π^{-} (§8.1)",
                "**B18:** BBC veto Söding parameters, stability vs. (*M*_{ππ}, *y*_{ππ}), and incoherent fits (§8.2–8.3)",
                "**B19:** TOF kaon donor centrality equivalence (70–80% vs. 60–80%) & cleaning (§8.5.2)",
                "**B20:** *f*_{Nprim} extra-track diagnostics in incoherent ρ^{0} (in-time inelastic proof, §8.6)",
            ],
        ),
        (
            "MC Closure, Toys, Diff. Syst. & Appendix C (B21–B30)",
            CRIMSON,
            [
                "**B21:** MC event-weighting table (`tab:mc_weightings`) & fill/run/singles closure (§9.2.1)",
                "**B22:** MC incoherent validation: mass shift, template fit, kaon *p*_{T}, *V*_{r}, *V*_{z} (§9.3)",
                "**B23:** Rapidity curvature fits (`1 + ay²`) & incoherent *p*_{T}-slope stress tests on *y* (§9.4.4)",
                "**B24:** Pair *p*_{T} and *y* resolution distributions & rapidity migration matrices (§9.6.1)",
                "**B25:** Coherent unfolding diagnostics: data prior decay, error vs. *k*, refolding & correlations",
                "**B26:** 10,000-toy unfolding table (`tab:mc_toys`) & bias, error/RMS, and pull-width plots (§9.6.5)",
                "**B27:** Complete 20-item MC embedding validation summary matrix (`tab:mc_checks`, §9.7)",
                "**B28:** Complete 21-bin differential systematic uncertainty breakdown (`tab:syst_pt`, §11.3)",
                "**B29–B30:** **Appendix C:** All coherent, incoherent & intermediate variation shifts + 13-pt fit budget",
            ],
        ),
    ]
    cw = (CONTENT_W - 2 * 0.16) / 3.0
    for i, (gtitle, gcol, gitems) in enumerate(groups):
        ix, iy, iw, ih = add_card(
            s, CONTENT_X + i * (cw + 0.16), CONTENT_Y, cw, CONTENT_H,
            title=gtitle, fill=SOFT_BG, accent_left=gcol, title_color=gcol, title_size=11.8,
        )
        add_bullets(s, ix, iy, iw, ih, gitems, font_size=10.0, space_after=4.5, bullet_color=gcol)

    # =========================================================================
    # B2 (SLIDE 62): PERIPHERAL TOF KAON NSIGMA_K GAUSSIAN FITS
    # =========================================================================
    s = bslide(2, "PID Calibration", "Peripheral (70–80%) TOF Kaon nσ_{K} Gaussian Fits Across Momentum Slices", "AN §4.3.1, Figs. 8–12")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("tof_m2_all", "All TOF-matched primary tracks in 70–80% Au+Au (*m*^{2} bands)."),
            ("tof_nsigk_p", "Uncorrected *n*σ_{K} vs. *p* for TOF-selected kaons (0.22 < *m*^{2} < 0.27)."),
            ("tof_fit_00", "0.10–0.20 GeV/*c* (mean +1.56 ± 0.06, 283 kaons)."),
            ("tof_fit_01", "0.20–0.30 GeV/*c* (>10^{5} kaons, mean +1.29)."),
            ("tof_fit_02", "0.30–0.40 GeV/*c* Gaussian fit."),
            ("tof_fit_03", "0.40–0.50 GeV/*c* Gaussian fit."),
            ("tof_fit_05", "0.60–0.70 GeV/*c* Gaussian fit."),
            ("tof_fit_08", "0.90–1.00 GeV/*c* Gaussian fit."),
        ],
        rows=2, cols=4, gap_x=0.09, gap_y=0.09,
    )

    # =========================================================================
    # B3 (SLIDE 63): COHERENT RAPIDITY-SLICED MASS SPECTRA
    # =========================================================================
    s = bslide(3, "Coherent Rapidity Boundary", "Coherent Invariant-Mass Spectra in Rapidity Slices (Zero Pairs at |y| > 0.5)", "AN §5.2.2, Figs. 20–23")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("coh_rap_0", "Coherent *M*_{KK} in −0.50 ≤ *y* < −0.25 (clear φ peak)."),
            ("coh_rap_1", "Coherent *M*_{KK} in −0.25 ≤ *y* ≤ +0.25 (central acceptance dip)."),
            ("coh_rap_2", "Coherent *M*_{KK} in +0.25 < *y* ≤ +0.50 (boosted forward acceptance)."),
            ("coh_rap_3", "Coherent *M*_{KK} in +0.50 < *y* ≤ +1.00: **ZERO mass-window pairs!**"),
        ],
        rows=2, cols=2, gap_x=0.12, gap_y=0.10,
    )

    # =========================================================================
    # B4 (SLIDE 64): COHERENT PAIR KINEMATICS & TRACK-PT STUDY
    # =========================================================================
    s = bslide(4, "Coherent Pair QA", "Coherent Mass-Window Pair Kinematics (54 Pairs) and Rejected Track-p_{T} Distribution", "AN §5.2.4–5.2.5")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("coh_pair_pt", "Pair *p*_{T} of the 54 coherent mass-window candidates."),
            ("coh_pair_y", "Pair rapidity *y* of the 54 coherent mass-window candidates."),
            ("coh_pair_phi", "Pair azimuthal angle φ of the 54 coherent mass-window candidates."),
            ("coh_nm1_trackpt", "Larger single-track *p*_{T} of coherent pairs (dashed: rejected 0.20 GeV/*c* cut)."),
        ],
        rows=2, cols=2, gap_x=0.12, gap_y=0.10,
    )

    # =========================================================================
    # B5 (SLIDE 65): INCOHERENT MULTI-SPECIES PID DISTRIBUTIONS
    # =========================================================================
    s = bslide(5, "Incoherent PID Study", "Incoherent Mass-Window nσ Pulls and Pair χ^{2} Before and After Nominal PID", "AN §5.3.2, Figs. 33–40")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("incoh_nsig_k", "Recentered *n*σ_{K}^{corr} before & after PID."),
            ("incoh_nsig_pi", "Single-track *n*σ_{π} before & after PID."),
            ("incoh_nsig_e", "Single-track *n*σ_{e} before & after PID."),
            ("incoh_nsig_p", "Single-track *n*σ_{p} before & after PID."),
            ("incoh_chi2_kk", "Pair χ^{2}_{KK} (cut at ≤ 10)."),
            ("incoh_chi2_pipi", "Pair χ^{2}_{ππ} (cut at ≥ 15)."),
            ("incoh_chi2_ee", "Pair χ^{2}_{ee} (no cut applied)."),
            ("incoh_chi2_pp", "Pair χ^{2}_{pp} (well separated)."),
        ],
        rows=2, cols=4, gap_x=0.09, gap_y=0.09,
    )

    # =========================================================================
    # B6 (SLIDE 66): INCOHERENT ELECTRON-CUT MASS & N-1 PAIR KINEMATICS
    # =========================================================================
    s = bslide(6, "Incoherent Electron & N−1 QA", "Incoherent M_{KK} With/Without Candidate Electron Cuts and N − 1 Kinematics", "AN §5.3.1, §5.3.3")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("incoh_mass_ecut", "Incoherent *M*_{KK} spectrum with and without candidate electron cuts."),
            ("incoh_pair_phi", "Pair azimuthal angle φ of the 412 incoherent mass-window candidates."),
            ("incoh_nm1_pt", "*N* − 1 pair *p*_{T} distribution for incoherent candidates (0.30–0.90 GeV/*c*)."),
            ("incoh_nm1_y", "*N* − 1 pair rapidity *y* distribution for incoherent candidates (|*y*| < 0.5)."),
        ],
        rows=2, cols=2, gap_x=0.12, gap_y=0.10,
    )

    # =========================================================================
    # B7 (SLIDE 67): APPENDIX A (1/3) — COHERENT SINGLE-TRACK KINEMATICS & QUALITY
    # =========================================================================
    s = bslide(7, "Appendix A · Coherent Tracks (1/2)", "Single-Track Kinematics, Hits, DCA, and dE/dx of Final Coherent Candidates (108 Tracks)", "AN App. A.1 (pp. 108–109)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("app_coh_pt", "Single-track *p*_{T} (clustered around 90–140 MeV/*c*)."),
            ("app_coh_p", "Single-track total momentum *p* (< 0.30 GeV/*c*)."),
            ("app_coh_eta", "Single-track pseudorapidity η (extending across iTPC to ±1.4)."),
            ("app_coh_nhits", "Primary-track TPC fit points *N*_{hits} (≥ 20)."),
            ("app_coh_dca", "Global-track DCA magnitude (naturally confined without DCA cut)."),
            ("app_coh_dedx", "Measured TPC d*E*/d*x* vs. *p* for the 108 coherent daughter kaons."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B8 (SLIDE 68): APPENDIX A (2/3) — COHERENT SINGLE-TRACK DE/DX PULLS
    # =========================================================================
    s = bslide(8, "Appendix A · Coherent Tracks (2/2)", "Single-Track dE/dx Pulls of Final Coherent Candidates: Effect of nσ_{K} Recentering", "AN App. A.1 (p. 109)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("app_coh_nsigk", "Uncorrected *n*σ_{K} (shifted ~+1.5σ above zero)."),
            ("app_coh_nsigk_corr", "Recentered *n*σ_{K}^{corr} (cleanly centered near zero!)."),
            ("app_coh_nsigpi", "Pion pull *n*σ_{π} (far above pion band at +5 to +10σ)."),
            ("app_coh_nsige", "Electron pull *n*σ_{e}."),
            ("app_coh_nsigp", "Proton pull *n*σ_{p}."),
            None,
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 2 * ((CONTENT_W - 0.20) / 3.0 + 0.10), CONTENT_Y + (6.08 - 0.09) / 2.0 + 0.09,
        (CONTENT_W - 0.20) / 3.0, (6.08 - 0.09) / 2.0,
        title="Coherent Single-Track Summary", fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "54 ULS mass-window pairs (**108 tracks**, 0 LS).",
            "Recentering moves the coherent kaon pull peak from ~+1.5σ right back to 0.",
            "Every daughter track sits >4σ above the pion band without needing an explicit χ^{2}_{ππ} cut.",
        ],
        font_size=10.2, space_after=4.0,
    )

    # =========================================================================
    # B9 (SLIDE 69): APPENDIX A (3/3) — INCOHERENT SINGLE-TRACK QA
    # =========================================================================
    s = bslide(9, "Appendix A · Incoherent Tracks", "Single-Track Kinematics, Hits, and dE/dx of Final Incoherent Candidates (824 Tracks)", "AN App. A.2 (pp. 110–111)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("app_incoh_pt", "Single-track *p*_{T} of incoherent mass-window candidates."),
            ("app_incoh_p", "Single-track total momentum *p* (0.15–0.85 GeV/*c*)."),
            ("app_incoh_eta", "Single-track pseudorapidity η."),
            ("app_incoh_nhits", "Primary-track TPC fit points *N*_{hits} (peaking near 50–70 rows)."),
            ("app_incoh_nsigk_corr", "Recentered *n*σ_{K}^{corr} centered cleanly at zero."),
            ("app_incoh_dedx", "Measured TPC d*E*/d*x* vs. *p* for the 824 incoherent daughter tracks."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B10 (SLIDE 70): PILEUP RATE SCALING & ZDC LINEAR CALIBRATION
    # =========================================================================
    s = bslide(10, "Pileup Diagnostics", "Out-of-Time Tail Rate Dependence and ZDC Timing Vertex Calibration", "AN §6.2–6.3, Figs. 52–53, 57–58")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("pileup_rate", "Unmatched / TOF-matched ρ^{0} ratio vs. *R*_{ZDC} in core (<20 cm) & tails (>50 cm)."),
            ("pileup_rate_tail", "Tail-to-core ratio vs. *R*_{ZDC} for TOF-matched and unmatched ρ^{0}."),
            ("pileup_zdc_calib", "Linear calibration `z_ZDC = −66.6 + 8.49 V_z` on TOF-matched ρ^{0}."),
            ("pileup_residual", "Calibrated residual *V*_{z,ZDC} − *V*_{z} (Gaussian core σ = 11.4 cm, ±2σ = ±22.7 cm)."),
        ],
        rows=2, cols=2, gap_x=0.12, gap_y=0.10,
    )

    # =========================================================================
    # B11 (SLIDE 71): COMPLETE PILEUP WEIGHT LOOKUP TABLE
    # =========================================================================
    s = bslide(11, "Pileup Weight Table", "Complete Numerical Pileup Pass Rates and Per-Pair In-Time Weight Lookup Table", "AN Tab. 11, Fig. 69 (pp. 32, 35)")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 7.65, 6.08,
        headers=["|*V*_{z}+5| [cm]", "Coh Pairs", "*f*_{pairs}", "*f*_{chance}", "*f*_{TOF}", "**w (Coherent)**", "Int/Inc Pairs", "**w (Int & Incoh)**"],
        rows=[
            ["0 – 5", "7,391", "0.702", "0.485", "0.718", "**0.930 ± 0.031**", "8,197", "**0.934 ± 0.030**"],
            ["5 – 10", "6,991", "0.699", "0.471", "0.727", "**0.889 ± 0.028**", "7,733", "**0.903 ± 0.028**"],
            ["10 – 15", "5,923", "0.685", "0.447", "0.722", "**0.867 ± 0.028**", "6,562", "**0.875 ± 0.028**"],
            ["15 – 20", "4,843", "0.678", "0.415", "0.730", "**0.836 ± 0.027**", "5,400", "**0.849 ± 0.027**"],
            ["20 – 25", "3,722", "0.651", "0.373", "0.724", "**0.793 ± 0.027**", "4,086", "**0.803 ± 0.028**"],
            ["25 – 30", "2,852", "0.615", "0.335", "0.716", "**0.735 ± 0.029**", "3,148", "**0.738 ± 0.029**"],
            ["30 – 35", "2,198", "0.558", "0.288", "0.712", "**0.637 ± 0.029**", "2,406", "**0.649 ± 0.030**"],
            ["35 – 40", "1,667", "0.479", "0.241", "0.683", "**0.537 ± 0.032**", "1,821", "**0.549 ± 0.031**"],
            ["40 – 45", "1,319", "0.427", "0.202", "0.708", "**0.444 ± 0.030**", "1,444", "**0.467 ± 0.031**"],
        ],
        col_weights=[1.0, 0.85, 0.72, 0.75, 0.72, 1.35, 0.95, 1.35],
        alignments=[PP_ALIGN.CENTER] + [PP_ALIGN.RIGHT] * 7,
        font_size=9.1,
    )
    add_figure_panel(
        s, CONTENT_X + 7.80, CONTENT_Y, 4.63, 4.35,
        "pileup_fraction_incoh",
        caption="In-time fraction *f*_{in time} under the both-sides BBC veto (intermediate & incoherent map): nearly identical to the coherent either-side map.",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 7.80, CONTENT_Y + 4.48, 4.63, 1.60,
        title="Application Rule", fill=SOFT_BG, accent_left=TEAL, title_color=TEAL, pad_y=0.06,
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "Assigned as *w* = *f*_{in time}^{same half}(|*V*_{z} + 5 cm|) when both tracks stay in East (*z* < 0) or both stay in West (*z* > 0), and *w* = 1 otherwise.",
        font_size=9.8, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # =========================================================================
    # B12 (SLIDE 72): PER-BIN PILEUP WEIGHTS & UNCERTAINTIES
    # =========================================================================
    s = bslide(12, "Differential Pileup", "Mean Pileup Weights and Relative Pileup Uncertainties Across p_{T} and y Bins", "AN Figs. 65–68, 72–75")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("pileup_meanw_coh_pt", "Mean coherent pileup weight across *p*_{T} bins."),
            ("pileup_meanw_incoh_pt", "Mean incoherent pileup weight across *p*_{T} bins."),
            ("pileup_meanw_incoh_y", "Mean incoherent pileup weight across *y* (peaks at *y* ≈ 0)."),
            ("pileup_toys_incoh", "Incoherent φ yield across 500 toy pileup maps (RMS 0.99%)."),
            ("pileup_unc_coh_pt", "Coherent pileup uncertainty vs. *p*_{T} (stats, closure, total 3.1%)."),
            ("pileup_unc_coh_y", "Coherent pileup uncertainty vs. *y*."),
            ("pileup_unc_incoh_pt", "Incoherent pileup uncertainty vs. *p*_{T} (total 2.7%)."),
            ("pileup_unc_incoh_y", "Incoherent pileup uncertainty vs. *y*."),
        ],
        rows=2, cols=4, gap_x=0.09, gap_y=0.09,
    )

    # =========================================================================
    # B13 (SLIDE 73): INCOHERENT BOOTSTRAP & CONTINUUM BACKGROUND MODELS
    # =========================================================================
    s = bslide(13, "Bootstrap & Background Shapes", "Incoherent Bootstrap Distributions and Continuum Shape Comparison vs. σ_{R}", "AN §7.4, §11.3, Tab. 38")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 5.50, 3.05,
        headers=["Continuum Model", "Coh *R*", "vs. σ_{R}=0.033", "Incoh *R*", "vs. σ_{R}=0.027"],
        rows=[
            ["**B_{0} q^{a} e^{−bq} (nom.)**", "**0.0870**", "0.0 σ_{R}", "**0.1364**", "0.0 σ_{R}"],
            ["*B*_{0} (1 + *a q*)", "0.0976", "+0.3 σ_{R}", "0.1350", "−0.1 σ_{R}"],
            ["*B*_{0} *q*^{a}", "0.1178", "+0.9 σ_{R}", "0.1403", "+0.1 σ_{R}"],
            ["*B*_{0} √*q* (1 + *a q*)", "0.1498", "+1.9σ_{R} (excl.)", "0.1392", "+0.1 σ_{R}"],
        ],
        col_weights=[1.6, 0.85, 1.15, 0.85, 0.95],
        font_size=9.3,
        highlight_rows={0},
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.18, 5.50, 2.90,
        title="Intermediate Continuum Check & Template Fit",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Intermediate *R* = 0.0742 ± 0.0193:** The three alternative forms give `R = 0.0614, 0.0787, 0.0895` (`−0.7` to `+0.8 σ_R`), all well within 1σ_{R}.",
            "**Zero double-counting:** Because every valid functional form sits within ≤0.9σ_{R} and σ_{R} is included inside the statistical error (added linearly across bins), **0% extra background-form systematic** is added.",
        ],
        font_size=9.8, space_after=3.2, bullet_color=TEAL,
    )
    add_figure_grid(
        s, CONTENT_X + 5.66, CONTENT_Y, 6.77, 6.08,
        [
            ("yield_bootstrap_R_incoh", "Incoherent 1,000-trial bootstrap *R* (68% band 0.103–0.157)."),
            ("yield_bootstrap_S_incoh", "Incoherent bootstrap total yield *S*_{incoh} (RMS 20.5 vs. analytic 19.9)."),
            ("yield_template_incoh", "Incoherent peak: nominal Voigtian vs. MC embedding mass template."),
            ("yield_cells_incoh", "Incoherent sideband-subtracted yield *S* across all 5 × 7 (*y*, *p*_{T}) cells."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B14 (SLIDE 74): APPENDIX B (1/3) — ALL 7 COHERENT DIFFERENTIAL MASS FITS
    # =========================================================================
    s = bslide(14, "Appendix B · Coherent Bin Fits", "1-D Invariant-Mass Fits in All 4 Coherent p_{T} Bins and 3 Coherent y Bins", "AN App. B.1 (pp. 112–113)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("binfit_coh_pt0", "Coherent *p*_{T}: `[0, 30) MeV/c`"),
            ("binfit_coh_pt1", "Coherent *p*_{T}: `[30, 50) MeV/c`"),
            ("binfit_coh_pt2", "Coherent *p*_{T}: `[50, 65) MeV/c`"),
            ("binfit_coh_pt3", "Coherent *p*_{T}: `[65, 100) MeV/c`"),
            ("binfit_coh_y0", "Coherent *y*: `(−0.50, −0.25)`"),
            ("binfit_coh_y1", "Coherent *y*: `[−0.25, +0.25)`"),
            ("binfit_coh_y2", "Coherent *y*: `[+0.25, +0.50)`"),
            ("yield_y_coh", "Coherent *y* summary: *W*_{win}, nominal *S*, and 1-D fit *S*_{win}^{fit}."),
        ],
        rows=2, cols=4, gap_x=0.09, gap_y=0.09,
    )

    # =========================================================================
    # B15 (SLIDE 75): APPENDIX B (2/3) — INTERMEDIATE & INCOHERENT PT BINS 0-3
    # =========================================================================
    s = bslide(15, "Appendix B · Intermediate & Incoh p_T (1/2)", "1-D Invariant-Mass Fits in Both Intermediate Bins and Incoherent p_{T} Bins 1–4", "AN App. B.2–B.3 (pp. 113–114)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("binfit_int_low", "Intermediate *p*_{T}: `(0.10, 0.20] GeV/c` (*S*_{fit} = 6.76 vs. *S* = 7.54)"),
            ("binfit_int_high", "Intermediate *p*_{T}: `(0.20, 0.30] GeV/c` (*S*_{fit} = 10.06 vs. *S* = 9.43)"),
            ("binfit_incoh_pt0", "Incoherent *p*_{T}: `(0.300, 0.425) GeV/c`"),
            ("binfit_incoh_pt1", "Incoherent *p*_{T}: `[0.425, 0.525) GeV/c`"),
            ("binfit_incoh_pt2", "Incoherent *p*_{T}: `[0.525, 0.600) GeV/c`"),
            ("binfit_incoh_pt3", "Incoherent *p*_{T}: `[0.600, 0.675) GeV/c`"),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B16 (SLIDE 76): APPENDIX B (3/3) — INCOHERENT PT BINS 4-6 & ALL 5 Y BINS
    # =========================================================================
    s = bslide(16, "Appendix B · Incoherent p_T (2/2) & y", "1-D Invariant-Mass Fits in Incoherent p_{T} Bins 5–7 and All 5 Incoherent y Bins", "AN App. B.3 (pp. 114–115)")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("binfit_incoh_pt4", "Incoherent *p*_{T}: `[0.675, 0.750) GeV/c`"),
            ("binfit_incoh_pt5", "Incoherent *p*_{T}: `[0.750, 0.825) GeV/c`"),
            ("binfit_incoh_pt6", "Incoherent *p*_{T}: `[0.825, 0.900) GeV/c`"),
            ("binfit_incoh_y0", "Incoherent *y*: `(−0.5, −0.3)`"),
            ("binfit_incoh_y1", "Incoherent *y*: `[−0.3, −0.1)`"),
            ("binfit_incoh_y2", "Incoherent *y*: `[−0.1, +0.1)`"),
            ("binfit_incoh_y3", "Incoherent *y*: `[+0.1, +0.3)`"),
            ("binfit_incoh_y4", "Incoherent *y*: `[+0.3, +0.5)`"),
        ],
        rows=2, cols=4, gap_x=0.09, gap_y=0.09,
    )

    # =========================================================================
    # B17 (SLIDE 77): LUMINOUS-REGION DOUBLE-GAUSSIAN TABLES
    # =========================================================================
    s = bslide(17, "Luminous-Region Tables", "Double-Gaussian V_{z} Fits: Inclusive UPC-Like Events vs. Pure In-Time Coherent π^{+}π^{-}", "AN §8.1, Tabs. 15–17")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 7.15, 3.00,
        headers=["In-Time π^{+}π^{-} Variant", "*V*_{r} Cut", "σ_{1} [cm]", "σ_{2} [cm]", "*w*_{2}", "χ²/ndf", "**f_{both} (ε_{Vz})**", "*f*_{count}"],
        rows=[
            ["ULS", "none", "18.6", "33.3", "0.155", "81 / 57", "**0.9595**", "0.9586"],
            ["ULS − LS (coh nom.)", "none", "18.5", "32.4", "0.169", "79 / 60", "**0.9596**", "0.9592"],
            ["ULS", "< 3 cm", "18.4", "32.2", "0.168", "56 / 48", "**0.9603**", "0.9598"],
            ["ULS − LS", "< 3 cm", "18.5", "32.0", "0.172", "56 / 48", "**0.9603**", "0.9599"],
        ],
        col_weights=[1.55, 0.85, 0.8, 0.8, 0.7, 0.85, 1.1, 0.85],
        font_size=9.2,
        highlight_rows={1},
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 3.16, 7.15, 2.92,
        headers=["Modified Söding Parameter", "Run-19 Control Check", "STAR Published (PRC 96, 054904)"],
        rows=[
            ["*M*_{ρ} [GeV/*c*^{2}]  /  Γ_{ρ} [GeV/*c*^{2}]", "0.7759  /  0.151", "0.7762 ± 0.0006  /  0.156 ± 0.001"],
            ["*B*_{ππ} / *A*_{ρ} [(GeV/*c*^{2})^{−1/2}]", "−0.742", "−0.787"],
            ["*C*_{ω} / *A*_{ρ}  |  φ_{ω} [rad]", "0.295  |  1.33", "0.358  |  1.46 ± 0.11"],
            ["*M*_{ω} [GeV/*c*^{2}]  /  Γ_{ω}^{eff} [MeV/*c*^{2}]", "0.7829  /  15.8", "0.7824 ± 0.0008  /  17 ± 2"],
            ["Fit quality  &  Sample purity", "**χ²/ndf = 85.5 / 86**", "**95.2% pure** in 0.60–0.95 GeV/*c*^{2}"],
        ],
        col_weights=[1.8, 1.4, 1.8],
        font_size=9.1,
        highlight_rows={4},
    )
    add_figure_panel(
        s, CONTENT_X + 7.32, CONTENT_Y, 5.11, 6.08,
        "vz_fit_vr3_uls",
        caption="Contrast: Inclusive UPC-like *V*_{z} without TOF matching (`σ₂ = 124 cm`, `χ²/ndf = 964/70`), where *A*_{2} is swamped by out-of-time pileup (`f_both = 0.719` vs. true in-time `0.960`).",
    )

    # =========================================================================
    # B18 (SLIDE 78): BBC VETO STABILITY & INCOHERENT SODING FITS
    # =========================================================================
    s = bslide(18, "BBC Veto Calibration QA", "BBC Veto Stability Across (M_{ππ}, y_{ππ}), Söding Parameters, and Incoherent Fits", "AN §8.2–8.3, Tabs. 18–19")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 5.55, 2.95,
        headers=["Control or Signal Sample", "Either-Side Veto", "Both-Sides Veto"],
        rows=[
            ["**Coherent ρ^{0}** (*p*_{T} ≤ 0.10, Söding)", "**0.826 ± 0.004**", "0.992 ± 0.001"],
            ["Coherent φ (*p*_{T} ≤ 0.10, sideband)", "0.84 ± 0.06", "1.00 ± 0.01"],
            ["**Intermediate ρ^{0}** (0.10–0.30, Söding)", "0.786 ± 0.034", "**0.975 ± 0.027**"],
            ["**Incoherent ρ^{0}** (0.30–0.90, Söding)", "0.653 ± 0.032", "**0.955 ± 0.018**"],
            ["Incoherent φ (0.30–0.90, sideband)", "0.663 ± 0.028", "0.983 ± 0.011"],
        ],
        col_weights=[2.0, 1.15, 1.15],
        font_size=9.2,
        highlight_rows={0, 2, 3},
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y + 3.08, 5.55, 3.00,
        "bbc_phi_pass_incoh",
        caption="Incoherent φ → K^{+}K^{-} per-bin veto survival vs. *p*_{T} compared with ρ^{0} bands.",
    )
    add_figure_grid(
        s, CONTENT_X + 5.72, CONTENT_Y, 6.71, 6.08,
        [
            ("bbc_eff_mass", "Coherent BBC survival vs. *M*_{ππ} (flat: χ^{2} = 8.4 / 7 bins)."),
            ("bbc_eff_rapidity", "Coherent BBC survival vs. *y*_{ππ} (flat: χ^{2} = 2.4 / 8 bins)."),
            ("bbc_incoh_pass", "Incoherent ρ^{0} passing both-sides BBC veto (Söding fit)."),
            ("bbc_incoh_rej", "Incoherent ρ^{0} rejected by both-sides BBC veto (564 ± 230 signal)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B19 (SLIDE 79): TOF KAON DONOR CENTRALITY EQUIVALENCE & CLEANING
    # =========================================================================
    s = bslide(19, "TOF Donor Pool QA", "Equivalence of 60–80% and 70–80% Centrality TOF Kaon Donors and Mismatch Cleaning", "AN §8.5.2, Figs. 107–112")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("pid_tof_mean", "TOF kaon *n*σ_{K} mean vs. *p*: 60–80% agrees with 70–80% within 0.003!"),
            ("pid_tof_width", "Fitted Gaussian *n*σ_{K} width vs. *p* for 70–80% and 60–80% centrality."),
            ("pid_tof_shape", "Unit-normalized *n*σ_{K} line shapes in 0.30–0.40 GeV/*c* (identical tails)."),
            ("pid_donor_pi", "Donor *n*σ_{π} vs. *p*: low-*p* pion-mismatch box (>8σ from K) removed <0.5 GeV/*c*."),
            ("pid_donors", "Retained TOF kaon donors (17.4M total) vs. 0.2% cleaned mismatches per 10 MeV/*c* bin."),
            None,
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 2 * ((CONTENT_W - 0.20) / 3.0 + 0.10), CONTENT_Y + (6.08 - 0.09) / 2.0 + 0.09,
        (CONTENT_W - 0.20) / 3.0, (6.08 - 0.09) / 2.0,
        title="Why >0.50 GeV/c Is Left Uncleaned", fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "Above 0.50 GeV/*c*, kaon & pion d*E*/d*x* approach each other, so any d*E*/d*x* cleaning would clip genuine kaon tails.",
            "~1,100 accidental TOF mismatches are only **0.4–0.7%** of 165k–304k donors/bin, biasing pair *w*_{PID} by **≤ 0.1%**.",
        ],
        font_size=10.0, space_after=4.0, bullet_color=TEAL,
    )

    # =========================================================================
    # B20 (SLIDE 80): F_NPRIM INCOHERENT RHO IN-TIME INELASTIC DIAGNOSTICS
    # =========================================================================
    s = bslide(20, "Exclusivity Control QA", "Comparison of Extra Primary Tracks in Coherent vs. Incoherent ρ^{0} Control Events", "AN §8.6, Figs. 115–121")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("nprim_extra_coh", "Coherent ρ^{0}: *N*_{prim} − 2 distribution (ℓ_{data} = 14.08% pure pileup)."),
            ("nprim_extra_incoh", "Incoherent ρ^{0}: *N*_{prim} − 2 distribution (ℓ = 20.5% = 14% pileup + 6.5% inelastic)."),
            ("nprim_dz_incoh", "Incoherent ρ^{0} Δ*z*: narrow same-vertex/same-crossing peak atop wide pileup!"),
            ("nprim_tof_incoh", "Incoherent ρ^{0} extra in-time TOF hits: large excess when *N*_{prim} > 2!"),
        ],
        rows=2, cols=2, gap_x=0.12, gap_y=0.10,
    )

    # =========================================================================
    # B21 (SLIDE 81): MC EVENT WEIGHTING SCHEMES & CLOSURE
    # =========================================================================
    s = bslide(21, "MC Event Weighting QA", "Comparison of Five MC Event-Weighting Schemes and Closure on Uncalibrated ZDC Singles", "AN §9.2.1, Tab. 22")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 5.80, 2.85,
        headers=["Event Weighting", "Coh Full Eff. [%]", "Incoh Full Eff. [%]"],
        rows=[
            ["Unweighted zero-bias", "0.8006 (+0.76%)", "21.238 (+0.57%)"],
            ["1-D *w*(*R*_{ZDC})", "0.7972 (+0.33%)", "21.166 (+0.23%)"],
            ["2-D *w*(fill, *R*_{ZDC})", "0.7962 (+0.21%)", "21.137 (+0.09%)"],
            ["1-D *w*(run *r*)", "0.7964 (+0.23%)", "21.152 (+0.16%)"],
            ["**2-D w(r, R_{ZDC}) (nominal)**", "**0.7946 (exact)**", "**21.118 (exact)**"],
        ],
        col_weights=[1.75, 1.35, 1.35],
        font_size=9.3,
        highlight_rows={4},
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y + 2.98, 5.80, 3.10,
        "mc_weight_closure_rate",
        caption="Embedding-to-data ratio vs. *R*_{ZDC} before (open) and after (filled) *w*(*r*, *R*_{ZDC}).",
    )
    add_figure_grid(
        s, CONTENT_X + 5.96, CONTENT_Y, 6.47, 6.08,
        [
            ("mc_weight_closure_fill", "Closure vs. RHIC fill number."),
            ("mc_weight_closure_run", "Closure vs. chronological run index."),
            ("mc_weights_east", "Independent check: ZDC East singles misplacement drops 9.7% → 1.4%!"),
            ("mc_weights_west", "Independent check: ZDC West singles misplacement drops 8.0% → 1.4%!"),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B22 (SLIDE 82): MC INCOHERENT VALIDATION & 2-D EFFICIENCY MAPS
    # =========================================================================
    s = bslide(22, "MC Incoherent Validation", "Incoherent Data-to-Embedding Validation and 2-D (p_{T}, y) Acceptance × Efficiency Maps", "AN §9.3, §9.5")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("mc_mass_shift_incoh", "Incoherent MC *M*_{rec} − *m*_{gen} (shift −0.1, RMS 2.2 MeV/*c*^{2})."),
            ("mc_template_fit_incoh", "Incoherent data fitted with MC mass template (offset +0.2 ± 0.2 MeV/*c*^{2})."),
            ("mc_kaon_pt_incoh", "Incoherent single-kaon *p*_{T}: data vs. weighted MC (χ^{2}/ndf = 24.0/17)."),
            ("mc_vr_incoh", "Incoherent sideband-subtracted uncut *V*_{r} vs. weighted MC."),
            ("mc_eff2d_coh", "2-D coherent efficiency [%] across (*p*_{T}, *y*) cells."),
            ("mc_eff2d_incoh", "2-D incoherent efficiency [%] across (*p*_{T}, *y*) cells (9.4% → 38.2%)."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B23 (SLIDE 83): RAPIDITY CURVATURE & PT-SLOPE PROJECTION STRESS TESTS
    # =========================================================================
    s = bslide(23, "Rapidity & Projection Tests", "Measured dσ/dy Curvature Fits and Incoherent p_{T}-Slope Projection Stress Tests", "AN §9.4.4, §9.6.8")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("mc_yshape_coh", "Coherent dσ/d*y* fit to *N*(1 + *a y*^{2}): *a* = −1.24 ± 2.30 (flat χ^{2}/ndf = 2.3/2)."),
            ("mc_yshape_incoh", "Incoherent dσ/d*y* fit to *N*(1 + *a y*^{2}): *a* = +0.74 ± 0.98 (flat χ^{2}/ndf = 0.65/4)."),
            ("mc_closure_y_coh", "Coherent *y* closure: unadjusted flat *y*^{gen} matches 2.4× efficiency jump (2.4/2)!"),
            ("mc_3B_y_incoh_low", "Incoherent *y* stress test at lower φ slope bound (*b* = 3.08 → +2.8% shift)."),
            ("mc_3B_y_incoh_high", "Incoherent *y* stress test at upper φ slope bound (*b* = 3.71 → −2.9% shift)."),
            ("mc_3B_y_incoh_rho", "Sensitivity check with mismatched ρ^{0} slope (*b* = 3.84 → −4.3% *y* shift)."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B24 (SLIDE 84): MOMENTUM & RAPIDITY RESOLUTION & Y MIGRATION MATRICES
    # =========================================================================
    s = bslide(24, "Resolution & Migration", "Pair Momentum and Rapidity Resolution Distributions and Rapidity Migration Matrices", "AN §9.6.1, Figs. 93–96, 98, 100")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("mc_res_pt_coh", "Coherent pair-*p*_{T} resolution (~12 MeV/*c* vs. 15–35 MeV/*c* bin widths)."),
            ("mc_res_y_coh", "Coherent pair-*y* resolution (0.026; double peak from slow-kaon energy loss)."),
            ("mc_mig_y_coh", "Coherent *y* migration matrix (88–100% diagonal, 72% central-bin purity)."),
            ("mc_res_pt_incoh", "Incoherent pair-*p*_{T} resolution (~10 MeV/*c* vs. 75–125 MeV/*c* bins)."),
            ("mc_res_y_incoh", "Incoherent pair-*y* resolution (narrow Gaussian)."),
            ("mc_mig_y_incoh", "Incoherent *y* migration matrix (98–99% diagonal retention)."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B25 (SLIDE 85): COHERENT UNFOLDING DIAGNOSTICS: ITERATIONS, REFOLDING & CORR
    # =========================================================================
    s = bslide(25, "Unfolding Diagnostics", "Coherent Data Prior Decay, Statistical Error Growth, Refolding, and Bin Correlations", "AN §9.6.4, §9.6.6")
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        [
            ("mc_3C_pt_coh", "Direct data unfolding (*b* = 385 vs. 411): difference drops ≤0.5% at *k* = 3."),
            ("mc_iter_pt_coh", "Coherent *p*_{T} relative stat. error vs. iteration count (dashed *k* = 3)."),
            ("mc_refold_pt_coh", "Refolded 3-iter coherent *p*_{T} vs. measured yields (χ^{2} = 0.5 / 4 bins)."),
            ("mc_refold_y_coh", "Refolded 3-iter coherent *y* vs. measured yields (χ^{2} = 0.0 / 3 bins)."),
            ("mc_corr_pt_coh", "Unfolded coherent *p*_{T} stat. correlation matrix (+0.3 / −0.3 cancel to 2%)."),
            ("mc_corr_y_coh", "Unfolded coherent *y* stat. correlation matrix (nearly diagonal)."),
        ],
        rows=2, cols=3, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # B26 (SLIDE 86): 10,000-TOY UNFOLDING VALIDATION AT DATA STATISTICS
    # =========================================================================
    s = bslide(26, "10,000-Toy Unfolding Proof", "10,000 Poisson Toy Unfolding Experiments at Observed Data Counts (k = 3)", "AN §9.6.5, Tab. 27")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.95,
        headers=["Spectrum (10,000 Toys)", "Mean Bias [%]", "Mean Jacobian Err / RMS", "Pull Width (Own Err)", "Pull Width (Fixed RMS)", "**1σ Coverage [%]**"],
        rows=[
            ["**Coherent *p*_{T}** (39 pairs)", "−0.5, −0.6, −0.2, −0.7", "0.995 – 1.007", "1.05 – 1.24*", "**0.99 – 1.01**", "**66.6 – 67.9**"],
            ["**Coherent *y*** (39 pairs)", "−1.8, −0.2, +0.3", "0.99 – 1.01", "1.06 – 1.38*", "**0.99 – 1.01**", "**67.2 – 67.6**"],
            ["**Incoherent *p*_{T}** (320 pairs)", "−0.2 to −1.0", "0.990 – 0.999", "1.02 – 1.03", "**1.00 – 1.01**", "**66.8 – 67.8**"],
            ["**Incoherent *y*** (320 pairs)", "−0.5 to −0.9", "0.997 – 1.014", "1.00 – 1.02", "**0.99 – 1.00**", "**67.5 – 68.4**"],
        ],
        col_weights=[1.55, 1.4, 1.35, 1.2, 1.25, 1.15],
        font_size=9.1,
    )
    add_figure_grid(
        s, CONTENT_X, CONTENT_Y + 2.08, CONTENT_W, 4.00,
        [
            ("mc_toys_bias_coh", "Coherent *p*_{T} toys: fractional bias (≤ 0.7% everywhere)."),
            ("mc_toys_err_coh", "Mean analytical Jacobian error / ensemble RMS (0.995–1.007)."),
            ("mc_toys_pull_coh", "Pull width: per-toy √*N* correlation (*own) vs. fixed RMS (0.99–1.01)."),
            ("mc_toys_iter_coh", "Toy bias vs. iterations (*b* = 385 truth vs. 411 response → 0.0% at *k*=3)."),
        ],
        rows=1, cols=4, gap_x=0.10,
    )

    # =========================================================================
    # B27 (SLIDE 87): COMPLETE 20-ITEM MC VALIDATION SUMMARY MATRIX
    # =========================================================================
    s = bslide(27, "MC Validation Matrix", "Complete 20-Point Validation and Closure Matrix for MC Embedding and Unfolding", "AN Tab. 29 (p. 87)")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        headers=["Component", "Validation Test", "Quantitative Outcome"],
        rows=[
            ["Event weight *w*(*r*, *R*_{ZDC})", "MC vs. data in *R*_{ZDC}, fill, run & East/West singles", "Exact in (*r*, *R*_{ZDC}); uncalibrated singles misplacement cut 8–10% → 1.4%"],
            ["Post-selection beam rates", "ZDC rates of selected MC pairs vs. data", "Agree: ⟨*R*_{ZDC}⟩ = 3.09 vs. 3.07 ± 0.03 kHz (incoherent)"],
            ["Vertex weight *w*_{Vz}(*z*_{gen})", "Reweighted *z*_{gen} vs. in-time di-pion *f*_{lum}(*z*)", "Closure within 0.8% (coh) & 0.5% (incoh); *n*_{eff} = 0.965*N*"],
            ["Post-selection *V*_{z}", "Reconstructed *V*_{z} of selected pairs vs. data", "χ^{2}/ndf = 24.6/17 (coherent), 19.2/17 (incoherent)"],
            ["Generator decay angle", "Generated cos θ across *p*_{T} and *y* slices", "Matches (3/4)(1 − cos^{2}θ); sub-per-mille precision"],
            ["Mass peak energy-loss shift", "MC mass template fitted to data with free shift", "+0.8^{+1.0}_{−1.1} MeV/*c*^{2} (coherent), +0.2 ± 0.2 MeV/*c*^{2} (incoherent)"],
            ["Mass resolution", "MC template vs. Voigtian & extra smearing scan", "Matches/improves χ^{2} (34.9/35 vs. 39.7/34); minimum at σ_{extra} = 0"],
            ["Daughter kinematics", "Single-kaon *p*_{T} and η vs. data", "χ^{2}/ndf = 8.5/9, 24.0/17 (*p*_{T}); 27.5/18, 7.2/18 (η)"],
            ["TPC fit points *N*_{fit}", "*N*_{fit} shape and low-hit tail down to 15 hits", "Means within 1.5 hits; 0 data pairs (0.03% MC) in 15–19 hit tail"],
            ["Radial vertex *V*_{r}", "Uncut sideband-subtracted *V*_{r} vs. MC", "3–5 cm share: 17 ± 6% vs. 15.9% (coh), 6.1 ± 1.3% vs. 5.3% (incoh)"],
            ["Coherent & incoh *p*_{T} priors", "Slope *b* scan against coherent & incoherent φ data", "Coh *b* = 385^{+96}_{−86} vs. 411 ρ^{0}; Incoh *b* = 3.39 ± 0.32 (χ^{2}/ndf = 1.6/5)"],
            ["Reconstructed 1-D spectra", "Weighted MC vs. sideband yields in *p*_{T} and *y*", "χ^{2}/ndf = 1.0/3, 2.4/2 (coherent); 1.6/6, 0.7/4 (incoherent)"],
            ["Refolding & split-sample", "Refolded χ^{2} & Half-B unfolded with Half-A", "Refold χ^{2} = 0.5/4, 0.0/3; split-sample within 1.5% (coh), 2.3% (int), 1.1% (inc)"],
            ["Coherent prior & 10k toys", "Prior decay vs. *k* & 10,000 Poisson toys", "Prior shift <1% at *k*=3; toy bias ≤1.8%, pull 0.99–1.01, 67–68% 1σ coverage"],
            ["Alternative methods & cuts", "Unfolding vs. 1-D/2-D & 30+ end-to-end variations", "Integrals agree within 0.8% (coh), 1.8% (int), 0.1% (inc); stable across cuts"],
        ],
        col_weights=[1.45, 2.0, 2.55],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.LEFT, PP_ALIGN.LEFT],
        font_size=8.3,
    )

    # =========================================================================
    # B28 (SLIDE 88): COMPLETE 21-BIN DIFFERENTIAL SYSTEMATIC TABLE
    # =========================================================================
    s = bslide(28, "Differential Systematics Table", "Complete Per-Bin Differential Systematic Uncertainties [%] Across All 21 Analysis Bins", "AN Tab. 35 (p. 95)")
    coh_pt = _load_syst_tsv("results/coherent/output/systematics/pt_summary.tsv")
    mid_pt = _load_syst_tsv("results/intermediate/output/systematics/pt_summary.tsv")
    inc_pt = _load_syst_tsv("results/incoherent/output/systematics/pt_summary.tsv")
    coh_y = _load_syst_tsv("results/coherent/output/systematics/y_summary.tsv")
    inc_y = _load_syst_tsv("results/incoherent/output/systematics/y_summary.tsv")

    def fmt_row(tag: str, r: dict[str, str], ov_key: str | None) -> list[str]:
        if "dy" in r:
            bname = f"{tag} y [{float(r['low']):.2f}, {float(r['high']):.2f}]"
        else:
            bname = f"{tag} {int(round(1000*float(r['low'])))}–{int(round(1000*float(r['high'])))}"
        ov = "—" if ov_key is None else f"{float(r[ov_key + '_overlap_down_pct']):.2f}"
        return [
            bname,
            f"{float(r['nhits_up_pct']):.2f}",
            f"{float(r['chi2_kk_up_pct']):.2f}",
            f"{float(r['mass_window_up_pct']):.2f}",
            f"{float(r['signal_shape_up_pct']):.2f}",
            f"{float(r['fit_range_up_pct']):.2f}",
            f"{float(r['yield_method_up_pct']):.2f}",
            f"{float(r['correction_method_up_pct']):.2f}",
            f"{float(r['generated_pt_shape_up_pct']):.2f}",
            ov,
            f"**{float(r['total_up_pct']):.1f}**",
            f"**{float(r['total_down_pct']):.1f}**",
        ]

    syst_rows = (
        [fmt_row("Coh", r, "incoherent") for r in coh_pt]
        + [fmt_row("Int", r, None) for r in mid_pt]
        + [fmt_row("Inc", r, "coherent") for r in inc_pt]
        + [fmt_row("Coh", r, "incoherent") for r in coh_y]
        + [fmt_row("Inc", r, "coherent") for r in inc_y]
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        headers=["Bin (*p*_{T} [MeV/*c*] or *y*)", "Hits", "PID", "Win.", "Sig.", "Range", "Yield", "Corr.", "Prior", "Ovlp↓", "Tot +", "Tot −"],
        rows=syst_rows,
        col_weights=[1.75] + [0.68] * 11,
        alignments=[PP_ALIGN.LEFT] + [PP_ALIGN.RIGHT] * 11,
        font_size=7.7,
        header_font_size=8.0,
        highlight_rows={4, 5},
    )

    # =========================================================================
    # B29 (SLIDE 89): APPENDIX C (1/2) — COHERENT & INCOHERENT VARIATION TABLES
    # =========================================================================
    s = bslide(29, "Appendix C · Coherent & Incoherent Shifts", "Tabulated Integrated Cross-Section Shifts for All Coherent and Incoherent Variations", "AN App. C, Tabs. 43 & 45")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 6.10, 6.08,
        headers=["Coherent Variation", "Δ", "σ_{Δ}", "Ratio / Rule"],
        rows=[
            ["Drop *N*_{prim} = 2 (`no_nprim2`)", "−14.7%", "7.8%", "1.88 (4.1% common)"],
            ["*V*_{r} ≤ 3 cm (`vr3`)", "+2.8%", "7.7%", "0.37 (**2.8% assigned**)"],
            ["|*V*_{z} + 5| ≤ 35 cm (`vz35`)", "−5.8%", "3.0%", "1.90 (1σ count check)"],
            ["|*V*_{z}| ≤ 100 cm (`vz100`)", "−1.7%", "3.7%", "0.46 (pass)"],
            ["*N*_{hits} ≥ 15 / ≥ 25", "0.0 / +9.4%", "0.4 / 16%", "0.07 / 0.59 (pass)"],
            ["χ^{2}_{KK} ≤ 10 / ≤ 20", "−0.4 / 0.0%", "2.1 / 1.3%", "0.19 / 0.03 (pass)"],
            ["No BBC / Both-sides veto", "−2.4 / −1.7%", "5.7 / 5.4%", "0.42 / 0.31 (pass)"],
            ["Window `1.005–1.035` / wide", "**+2.2%** / −0.3%", "—", "full → **2.2%**"],
            ["MC line-shape template", "**+1.3%**", "—", "full → **1.3%**"],
            ["Fit max `1.15` / `1.10 GeV/c²`", "+1.2 / **+1.6%**", "—", "full → **1.6%**"],
            ["1-D per-bin mass fits", "**−3.3%**", "—", "full → **3.3%**"],
            ["1-D / 2-D bin-by-bin", "**−0.8%** / −0.3%", "—", "full → **0.8%**"],
            ["Bkg *q*^{a} / (1 + *aq*)", "−5.1 / −1.8%", "—", "check (in σ_{R})"],
            ["Pileup window 1.5σ / 2.5σ", "0.0 / +0.2%", "—", "check (in closure)"],
            ["Prior slope *b* = 385", "**0.0%**", "—", "full → **0.0%**"],
        ],
        col_weights=[2.15, 0.95, 0.72, 1.35],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.LEFT],
        font_size=7.9,
    )

    add_styled_table(
        s, CONTENT_X + 6.26, CONTENT_Y, 6.17, 6.08,
        headers=["Incoherent Variation", "Δ", "σ_{Δ}", "Ratio / Rule"],
        rows=[
            ["Drop *N*_{prim} = 2 (`no_nprim2`)", "**−4.6%**", "**2.0%**", "**2.28 → 4.1% common**"],
            ["*V*_{r} ≤ 3 cm (`vr3`)", "**+4.4%**", "**2.0%**", "**2.17 → 3.9% Barlow**"],
            ["|*V*_{z}+5| ≤ 35 / |*V*_{z}| ≤ 100", "−0.5 / −1.9%", "1.8 / 1.6%", "0.25 / 1.20 (pass)"],
            ["*N*_{hits} ≥ 15 / ≥ 25", "0.0 / +2.1%", "0.3 / 2.9%", "0.18 / 0.73 (pass)"],
            ["χ^{2}_{KK} ≤ 8 / ≤ 15", "**−2.5%** / +0.6%", "**0.9** / 1.0%", "**2.92 → 2.4% Barlow**"],
            ["χ^{2}_{ππ} ≥ 10 / ≥ 20", "0.0 / 0.0%", "0.0%", "0.00 / 0.01 (pass)"],
            ["No BBC / Either-side veto", "−2.3 / +1.2%", "1.4 / 4.5%", "1.67 / 0.26 (in ε_{BBC})"],
            ["Window `1.005–1.035` / wide", "**+1.7%** / −1.1%", "—", "full → **1.7%**"],
            ["MC line-shape template", "**−0.8%**", "—", "full → **0.8%**"],
            ["Fit max `1.15` / `1.10 GeV/c²`", "**−0.3%** / −0.1%", "—", "full → **0.3%**"],
            ["1-D per-bin mass fits", "**+1.7%**", "—", "full → **1.7%**"],
            ["1-D unfold (3 iter) / 2-D", "**+0.1%** / 0.0%", "—", "full → **0.1%**"],
            ["Bkg √*q* / *q*^{a} / linear", "−0.2 / −0.4 / +0.1%", "—", "check (≤ 0.1σ_{R})"],
            ["Pileup window 1.5σ / 2.5σ", "−0.1 / +0.5%", "—", "check (in closure)"],
            ["Prior slope *b* = 3.08 / 3.71", "**−0.3 / +0.3%**", "—", "full → **0.3%**"],
        ],
        col_weights=[2.15, 0.98, 0.72, 1.35],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.LEFT],
        font_size=7.9,
    )

    # =========================================================================
    # B30 (SLIDE 90): APPENDIX C (2/2) — INTERMEDIATE VARIATIONS & 13-PT FIT BUDGET
    # =========================================================================
    s = bslide(30, "Appendix C · Intermediate & 13-Pt Fit", "Complete Intermediate Variation Shifts [%] and 13-Point Fit Parameter Systematic Budget", "AN Tabs. 41 & 44")
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 7.35, 6.08,
        headers=["Intermediate Variation", "Integral", "Low Bin", "High Bin", "Rule (Ratio)"],
        rows=[
            ["Drop *N*_{prim} = 2", "−5.92%", "−16.00%", "+17.42%", "common **4.1%** (0.40)"],
            ["No BBC / Either-side veto", "+5.16 / −2.10", "+7.84 / −5.50", "−1.05 / +5.77", "pass (0.87 / 0.17)"],
            ["*V*_{z} 35 / *V*_{z} 100 / *V*_{r} ≤ 3", "−1.7 / −1.6 / −4.5", "−1.7 / −2.4 / −12.1", "−1.7 / +0.3 / +13.2", "pass (≤ 0.30)"],
            ["*N*_{hits} ≥ 15 / ≥ 25", "−0.03 / +11.67", "0.00 / +10.60", "−0.10 / +14.14", "pass (0.04 / 0.45)"],
            ["χ^{2}_{KK} 8, 15  &  χ^{2}_{ππ} 10, 20", "−0.42 / +0.80 / 0", "−0.96 / +1.10 / 0", "+0.81 / +0.10 / 0", "pass (0.09 / 0.58)"],
            ["**Narrow / Wide window**", "**−7.88** / +1.33", "**−13.87** / +4.40", "**+6.00** / −5.79", "**full (7.9% int.)**"],
            ["**Fit max 1.15** (1.10 chk)", "**+2.22** (+13.5)", "**+2.38** (+16.5)", "**+1.87** (+6.6)", "**full 1.15**"],
            ["**MC signal template**", "**−1.76%**", "**−1.90%**", "**−1.43%**", "**full (1.8% int.)**"],
            ["Alt. bkg (√*q* / *q*^{a} / lin.)", "−6.8 / −2.0 / +5.7", "−7.3 / −2.2 / +6.2", "−5.5 / −1.6 / +4.6", "check (≤ 0.8σ_{R})"],
            ["Pileup 1.5σ, 2.5σ & binning", "−0.27 to −1.02", "−0.30 to −1.10", "−0.20 to −0.83", "check"],
            ["**11-pt dipole prior**", "**−0.10%**", "**−0.81%**", "**+1.55%**", "**full** (flat/scan chk)"],
            ["Unfolding 2 / 3 / 4 iter.", "+4.4 / +5.1 / +5.3", "+8.4 / +9.8 / +10.0", "−4.8 / −5.6 / −5.7", "check (*k*=1 nom.)"],
            ["**1-D per-bin mass fits**", "**−5.86%**", "**−10.26%**", "**+4.33%**", "**full (5.9% int.)**"],
            ["**1-D bin-by-bin**", "**−1.80%**", "**+0.43%**", "**−6.95%**", "**full (1.8% int.)**"],
        ],
        col_weights=[1.95, 1.05, 1.05, 1.05, 1.35],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.LEFT],
        font_size=7.8,
    )

    add_styled_table(
        s, CONTENT_X + 7.48, CONTENT_Y, 4.95, 6.08,
        headers=["13-Pt Fit Syst. Source", "*R*_{WS} [fm]", "*b* [(GeV/*c*)^{−2}]"],
        rows=[
            ["Radial vertex *V*_{r} ≤ 3 cm", "**0.722**", "0.073"],
            ["Track hits *N*_{hits} (`nhits25`)", "0 (grey 1.25)", "**0.208**"],
            ["Kaon PID (`chi2kk8`)", "0", "**0.069**"],
            ["Signal mass window", "**0.217**", "0.053"],
            ["Migration / eff. method", "**0.166**", "0.025"],
            ["Mass fit upper bound", "**0.116**", "0.012"],
            ["Yield extraction method", "0.068", "0.049"],
            ["Dipole vs. exponential incoh.", "0.045", "—"],
            ["Pileup ZDC window (1.5σ, 2.5σ)", "0.017", "0.003"],
            ["Signal shape & *w*_{pT} priors", "0.005 / 0.005", "0.004 / 0.006"],
            ["*N*_{prim}=2, *V*_{z}, χ^{2}_{ππ}, BBC, bkg, *y*", "0", "0"],
            ["**Total Systematic (31 refits)**", "**0.785 fm**", "**0.243**"],
            ["**Nominal ± Stat. (± c, s)**", "**6.98 ± 0.77 (±0.08)**", "**3.33 ± 0.29**"],
        ],
        col_weights=[2.05, 1.15, 1.15],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT],
        font_size=8.3,
        highlight_rows={11, 12},
    )
