#!/usr/bin/env python3
"""Main Deck Part 3 (Slides 46–60): Cross Sections, Systematics, 13-Point Fit, bSat Theory, Summary."""

from __future__ import annotations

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
    GREEN_TINT,
    NAVY,
    RED_TINT,
    SLATE,
    SOFT_BG,
    TEAL,
    TEAL_TINT,
    TEXT_DARK,
    WARM_BG,
    add_bullets,
    add_card,
    add_equation_card,
    add_figure_grid,
    add_figure_panel,
    add_kpi_cards,
    add_styled_table,
    add_textbox,
    new_slide,
)


def build_part3(prs) -> None:
    # =========================================================================
    # SLIDE 46: GLOBAL NORMALIZATION FACTORS & INTEGRATED CROSS SECTIONS
    # =========================================================================
    s = new_slide(
        prs,
        "§10 · Integrated Cross Sections",
        "Global Normalization Factors and Mid-Rapidity Integrated Cross Sections (|y| < 0.5)",
        an_ref="AN §10.1–10.2, Eq. (35), Tab. 30",
    )
    add_kpi_cards(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.48,
        [
            (
                "Coherent  (*p*_{T} ≤ 0.10 GeV/*c*)",
                "1.006 ± 0.168 mb",
                "Syst: +0.078 / −0.077 mb (+7.8/−7.7%) · 38.7 pairs",
                ACCENT_BLUE,
            ),
            (
                "Intermediate  (0.10 < *p*_{T} ≤ 0.30 GeV/*c*)",
                "0.1476 ± 0.0473 mb",
                "Syst: ±0.0175 mb (±11.9%) · Inclusive sum · 17.0 pairs",
                TEAL,
            ),
            (
                "Incoherent  (0.30 < *p*_{T} < 0.90 GeV/*c*)",
                "0.263 ± 0.018 mb",
                "Syst: ±0.020 mb (±7.5%) · 319.9 pairs",
                CRIMSON,
            ),
        ],
        gap=0.16,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 1.64, 6.95, 4.44,
        headers=["Denominator / Analysis Ingredient", "Coherent", "Intermediate", "Incoherent"],
        rows=[
            ["Fiducial *p*_{T} range [GeV/*c*] (|*y*| < 0.5)", "*p*_{T} ≤ 0.10", "0.10 < *p*_{T} ≤ 0.30", "0.30 < *p*_{T} < 0.90"],
            ["In-time signal yield *S* [pairs]", "38.7 ± 6.5", "17.0 ± 4.7", "319.9 ± 19.9"],
            ["Nominal migration / MC correction", "3-iter unfolding", "1-iter `2×4` unfold", "1-D bin-by-bin"],
            ["Kaon PID factor **ε_{PID}**", "**1.000_{−0.02}**", "1 (*w*_{PID} ≈ 0.988)", "1 (*w*_{PID} ≈ 0.991)"],
            ["Vertex fiducial acceptance **ε_{Vz}**", "**0.960**", "**0.959**", "**0.959**"],
            ["BBC forward veto survival **ε_{BBC}**", "**0.826** (either)", "**0.975** (both)", "**0.955** (both)"],
            ["Exclusivity scale factor **f_{Nprim}**", "**0.984**", "**0.989**", "**0.995**"],
            ["Good-run luminosity **L** & **B(φ→K^{+}K^{-})**", "12.676 μb^{−1}", "12.676 μb^{−1}", "0.491 ± 0.005"],
        ],
        col_weights=[2.35, 1.15, 1.25, 1.2],
        font_size=9.5,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 7.12, CONTENT_Y + 1.64, 5.31, 4.44,
        title="Projection Consistency & Covariance Accounting",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Rapidity-projection check:** Integrating dσ/d*y* instead of dσ/d*p*_{T} gives **1.016 mb** (vs. 1.006 mb coherent, +1.0%) and **0.264 mb** (vs. 0.263 mb incoherent, +0.4%), confirming 1-D projection consistency.",
            ("**Region-specific integral covariances:**", [
                "**Coherent:** Unfolding neighbor correlations (`+0.3` / `−0.3`) cancel within 2% and are neglected, while 100%-correlated **σ_{R} adds linearly** across bins (`0.162 → 0.168 mb`).",
                "**Intermediate:** Full 2×2 data covariance (including shared *R*) is propagated through 1-iter unfolding (`ρ₁₂ = +0.226` included in `0.0473 mb`).",
                "**Incoherent:** Independent bin count errors in quadrature + linear sum of shared σ_{R} (`0.017 → 0.018 mb`).",
            ]),
            "**External scales:** Global STAR tracking and ZDC luminosity uncertainties are excluded from quoted systematics (§11.4).",
        ],
        font_size=10.1, sub_font_size=9.5, space_after=3.5,
    )

    # =========================================================================
    # SLIDE 47: DIFFERENTIAL CROSS SECTIONS DSIGMA/DPT AND DSIGMA/DY
    # =========================================================================
    s = new_slide(
        prs,
        "§10.2 · Differential Spectra: p_T & y",
        "Differential Cross Sections dσ/dp_{T} (Three Regions) and dσ/dy (Coherent & Incoherent)",
        an_ref="AN Figs. 139–140 (p. 89)",
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 2.96,
        "final_dpt",
        caption="Measured dσ/d*p*_{T} at |*y*| < 0.5 across the coherent, intermediate (inclusive coherent + incoherent), and incoherent intervals. Bars = stat., boxes = syst.",
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y + 3.08, 7.35, 3.00,
        "final_dy",
        caption="Measured dσ/d*y* for coherent (*p*_{T} ≤ 0.10 GeV/*c*, left) and incoherent (0.30 < *p*_{T} < 0.90 GeV/*c*, right).",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 7.50, CONTENT_Y + 3.08, 4.93, 3.00,
        title="Key Physical Features of the Spectra",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Sharp coherent peak:** dσ/d*p*_{T} peaks near 50–65 MeV/*c* (`19.20 mb/(GeV/c)`) with low-*p*_{T} two-source interference turnover below 30 MeV/*c*.",
            "**Smooth diffractive transition:** The two intermediate points (`1.03` & `0.445 mb/(GeV/c)`) bridge the steep nuclear falloff into the broad nucleon tail.",
            "**Flat, symmetric dσ/d*y*:** Correcting for the *V*_{z} = −5.4 cm acceptance asymmetry yields forward–backward symmetric, flat rapidity cross sections (`χ²/ndf = 2.3/2` coh, `0.65/4` incoh).",
        ],
        font_size=10.1, space_after=3.4, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 48: DIFFERENTIAL CROSS SECTIONS DSIGMA/DPT^2 (LOG & LINEAR)
    # =========================================================================
    s = new_slide(
        prs,
        "§10.2 · Differential Spectrum: p_T²",
        "13-Point Differential Cross Section dσ/dp_{T}^{2} Across Three Orders of Magnitude",
        an_ref="AN Figs. 141–142 (p. 90)",
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y, 5.95, 6.08,
        "final_dpt2_log",
        caption="All 13 measured dσ/d*p*_{T}^{2} bins on a logarithmic vertical scale (`0 ≤ p_T² < 0.81 (GeV/c)²`), overlaid with the 13-point combined fit, decomposed coherent & incoherent curves, and 68% statistical bands.",
    )
    add_figure_panel(
        s, CONTENT_X + 6.12, CONTENT_Y, 6.31, 3.55,
        "final_dpt2_lin",
        caption="dσ/d*p*_{T}^{2} on linear vertical scales in each *p*_{T} regime with bin-integrated 13-point fit.",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.12, CONTENT_Y + 3.68, 6.31, 2.40,
        title="Three Distinct Diffractive Regimes Resolved",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.07,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**`0 – 0.01 (GeV/c)²` (Coherent):** Reaches **211 mb/(GeV/*c*)^{2}** in `0.030–0.050 GeV/c`, suppressed to **162 mb/(GeV/*c*)^{2}** in `0–0.030 GeV/c` by destructive Au–Au photon-emitter interference.",
            "**`0.01 – 0.09 (GeV/c)²` (Intermediate):** Captures the first Woods-Saxon diffractive minimum (`3.44` and `0.89 mb/(GeV/c)²`), anchoring coherent-to-incoherent crossover.",
            "**`0.09 – 0.81 (GeV/c)²` (Incoherent):** Clean single-exponential decay spanning an 8× drop (`0.85 → 0.11 mb/(GeV/c)²`).",
        ],
        font_size=10.1, space_after=3.0,
    )

    # =========================================================================
    # SLIDE 49: COMPLETE TABULATED DIFFERENTIAL CROSS SECTIONS
    # =========================================================================
    s = new_slide(
        prs,
        "§10.2 · Numerical Cross-Section Tables",
        "Complete Tabulated Differential Cross Sections (All 13 p_{T} Bins and 8 Rapidity Bins)",
        an_ref="AN Tabs. 31–33 (pp. 91–92)",
    )
    # Left table: All 13 pT / pT^2 bins
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 7.65, 6.08,
        headers=["Region", "*p*_{T} [GeV/*c*]", "dσ/d*p*_{T} [mb/(GeV/*c*)]", "dσ/d*p*_{T}^{2} [mb/(GeV/*c*)^{2}]"],
        rows=[
            ["Coh (3-iter)", "0.000–0.030", "4.86 ± 1.93 ^{+0.62}/_{−0.62}", "162.0 ± 64.3 ^{+20.8}/_{−20.6}"],
            ["Coh (3-iter)", "0.030–0.050", "16.87 ± 4.11 ^{+3.36}/_{−3.34}", "210.9 ± 51.3 ^{+42.0}/_{−41.8}"],
            ["Coh (3-iter)", "0.050–0.065", "19.20 ± 5.08 ^{+2.74}/_{−2.72}", "167.0 ± 44.1 ^{+23.9}/_{−23.7}"],
            ["Coh (3-iter)", "0.065–0.100", "6.72 ± 2.89 ^{+1.04}/_{−1.05}", "40.7 ± 17.5 ± 6.4"],
            ["**Int (1-iter)**", "**0.100–0.200**", "**1.0307 ± 0.4212 ± 0.1903**", "**3.4358 ± 1.4039 ± 0.6342**"],
            ["**Int (1-iter)**", "**0.200–0.300**", "**0.4450 ± 0.1408 ± 0.0534**", "**0.8900 ± 0.2817 ± 0.1068**"],
            ["Incoh (1-D)", "0.300–0.425", "0.6181 ± 0.0982 ^{+0.0592}/_{−0.0594}", "0.8525 ± 0.1354 ^{+0.0817}/_{−0.0819}"],
            ["Incoh (1-D)", "0.425–0.525", "0.5357 ± 0.0767 ± 0.0474", "0.5639 ± 0.0807 ± 0.0499"],
            ["Incoh (1-D)", "0.525–0.600", "0.5421 ± 0.0735 ± 0.0530", "0.4819 ± 0.0653 ± 0.0471"],
            ["Incoh (1-D)", "0.600–0.675", "0.4657 ± 0.0612 ± 0.0338", "0.3653 ± 0.0480 ± 0.0265"],
            ["Incoh (1-D)", "0.675–0.750", "0.3336 ± 0.0502 ± 0.0239", "0.2341 ± 0.0352 ± 0.0168"],
            ["Incoh (1-D)", "0.750–0.825", "0.2260 ± 0.0410 ± 0.0213", "0.1435 ± 0.0260 ± 0.0135"],
            ["Incoh (1-D)", "0.825–0.900", "0.1941 ± 0.0371 ± 0.0257", "0.1125 ± 0.0215 ± 0.0149"],
        ],
        col_weights=[0.95, 1.05, 1.85, 1.9],
        alignments=[PP_ALIGN.CENTER, PP_ALIGN.CENTER, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT],
        font_size=8.8,
        highlight_rows={4, 5},
    )

    # Right table: All 8 rapidity bins
    add_styled_table(
        s, CONTENT_X + 7.80, CONTENT_Y, 4.63, 4.42,
        headers=["Region", "Rapidity *y*", "dσ/d*y* [mb]"],
        rows=[
            ["Coherent", "−0.50 to −0.25", "0.6742 ± 0.2315 ^{+0.0692}/_{−0.0686}"],
            ["Coherent", "−0.25 to +0.25", "1.1031 ± 0.4380 ^{+0.1407}/_{−0.1399}"],
            ["Coherent", "+0.25 to +0.50", "1.1826 ± 0.2646 ^{+0.0983}/_{−0.0969}"],
            ["Incoherent", "−0.50 to −0.30", "0.2781 ± 0.0340 ± 0.0232"],
            ["Incoherent", "−0.30 to −0.10", "0.2545 ± 0.0330 ± 0.0200"],
            ["Incoherent", "−0.10 to +0.10", "0.2514 ± 0.0339 ± 0.0222"],
            ["Incoherent", "+0.10 to +0.30", "0.2551 ± 0.0342 ± 0.0268"],
            ["Incoherent", "+0.30 to +0.50", "0.2795 ± 0.0356 ± 0.0389"],
        ],
        col_weights=[0.95, 1.15, 2.05],
        alignments=[PP_ALIGN.CENTER, PP_ALIGN.CENTER, PP_ALIGN.RIGHT],
        font_size=8.8,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 7.80, CONTENT_Y + 4.54, 4.63, 1.54,
        title="Table Notes",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.06,
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "Uncertainties are `stat ± syst` (excluding global STAR tracking & ZDC luminosity scales). "
        "Corresponding dσ/d*p*_{T} and dσ/d*p*_{T}^{2} bins share identical relative uncertainties.",
        font_size=9.5, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # =========================================================================
    # SLIDE 50: STATISTICAL DECOMPOSITION & SYSTEMATIC EVALUATION RULES
    # =========================================================================
    s = new_slide(
        prs,
        "§11.1–11.2 · Uncertainty Methodology",
        "Statistical Variance Correlation and End-to-End Systematic Decision Rules",
        an_ref="AN §11.1–11.2, Tab. 39",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "stat_corr_barlow",
        eq_tag="§11.1–11.2",
        note="Left: Shared background ratio R adds linearly across integrated bins (0.162 → 0.168 mb coherent). Right: Barlow subset uncertainty σ_Δ.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.18, 6.05, 4.90,
        title="What Is Already Inside Statistical Error vs. How Cuts Are Tested",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Three terms inside statistical errors (zero double-counting):**", [
                "1. Weighted Poisson fluctuations in signal window & sideband (`∑w²`);",
                "2. **1,000-trial bootstrap σ_{R}** (added linearly across bins in σ_{coh}, σ_{incoh}; propagated via 2×2 Jacobian covariance in σ_{int});",
                "3. MC embedding statistics (`<1%` relative in 1-D/2-D bin-by-bin).",
            ]),
            ("**Barlow subset rule for cut variations (Δ = x_{var} − x_{nom}):**", [
                "**|Δ|/σ_{Δ} ≤ 1 (Pass):** statistical subset noise → **0** assigned;",
                "**|Δ|/σ_{Δ} > 2 (Fail):** noise-subtracted **√(Δ² − σ_{Δ}²)** assigned;",
                "**1 < |Δ|/σ_{Δ} ≤ 2 (Grey zone):** **0** for per-bin track/PID; event-level cuts assigned only if corroborated by independent physics/samples.",
                "**Two documented σ_{Δ} edge cases checked by raw counts:** `no_nprim2` (MC eff jumps 14% at sparse counts) and coherent `vz35` (`σ_var ≈ σ_nom` collapses σ_{Δ}).",
            ]),
        ],
        font_size=9.9, sub_font_size=9.3, space_after=3.2,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.22, CONTENT_Y + 1.18, 6.21, 4.90,
        title="Full-Difference Rules & End-to-End `cuts.h` Regeneration",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Full shift |Δ| (no Barlow subtraction)** for variations re-analyzing the same events or moving pairs between window & sideband: **mass window, MC signal template, fit range, yield method, correction method, and generated-*p*_{T} prior**.",
            "**Integrals sum signed spectra first:** Varied *p*_{T} bins are summed with Δ*p*_{T} before taking Δσ, so opposite-sign migration shifts cancel properly rather than inflating local envelopes.",
            ("**Automated downstream regeneration (`tab:syst_regen`):**", [
                "*V*_{z} window → skim, MC, pileup map, ε_{Vz}, *f*_{Nprim}, MC *w*_{Vz};",
                "*V*_{r} cut → skim, MC, ρ^{0} pileup map & ρ^{0} *p*_{T} prior, *f*_{Nprim};",
                "*N*_{hits} → skim, MC (*N*_{fit}), pileup map, *f*_{Nprim}, **17.4M TOF donor map**;",
                "χ^{2}_{KK}, χ^{2}_{ππ} → skim, **2-D TOF donor map P(p₁, p₂) & MC w_{PID}**;",
                "`BBC mode` → skim, MC ZB veto, all ρ^{0} maps, matching ε_{BBC}.",
            ]),
        ],
        font_size=9.8, sub_font_size=9.2, space_after=3.0, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 51: INTEGRATED SYSTEMATIC UNCERTAINTY BUDGET
    # =========================================================================
    s = new_slide(
        prs,
        "§11.3 · Integrated Systematic Budget",
        "Complete Integrated Systematic Uncertainty Budget Across All Three p_{T} Regions",
        an_ref="AN Tab. 34, Figs. 143–144",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 6.65, 6.08,
        headers=["Systematic Source", "Coh.", "Int.", "Incoh.", "Treatment"],
        rows=[
            ["*N*_{prim} = 2 exclusivity", "4.1%", "4.1%", "4.1%", "Common scale (`no_nprim2`)"],
            ["Radial vertex *V*_{r} ≤ 3 cm", "2.8%", "0", "3.9%", "Pileup + *R* recalib."],
            ["*V*_{z}, *N*_{hits}, χ^{2}_{ππ}, BBC mode", "0", "0", "0", "Pass Barlow / in ε_{BBC}"],
            ["Kaon PID χ^{2}_{KK}", "0", "0", "2.4%", "Barlow (`χ²_KK ≤ 8`)"],
            ["Signal mass window", "2.2%", "7.9%", "1.7%", "Full diff (narrow/wide)"],
            ["Signal shape (MC template)", "1.3%", "1.8%", "0.8%", "Full difference"],
            ["Mass fit upper bound", "1.6%", "2.2%", "0.3%", "Full diff (`1.15` / `1.10`)"],
            ["Yield method (1-D bin fits)", "3.3%", "5.9%", "1.7%", "Full difference"],
            ["Migration / eff. method", "0.8%", "1.8%", "0.1%", "Full diff (1-D/2-D/unfold)"],
            ["Continuum background form", "0", "0", "0", "Inside bootstrap σ_{R}"],
            ["Out-of-time pileup weight", "3.1%", "2.7%", "2.7%", "Closure ⊕ 500 toy maps"],
            ["Generated *p*_{T} & *y* priors", "0.0%", "0.1%", "0.3%", "Full diff (*y* flat)"],
            ["Cross-region overlap", "−1.45%", "—", "−0.23%", "1-sided down (13-pt fit)"],
            ["BBC veto survival ε_{BBC}", "0.5%", "2.8%", "1.9%", "Disjoint Söding error"],
            ["ε_{Vz} (0.1%) & PDG *B* (1.0%)", "1.0%", "1.0%", "1.0%", "Diamond fits ⊕ PDG"],
            ["Coherent PID bound ε_{PID}^{coh}", "+2.0%", "—", "—", "1-sided gap 68% CL"],
            ["**Total Systematic**", "**+7.8/−7.7%**", "**11.9%**", "**7.5%**", "Quadrature sum"],
            ["**Statistical Uncertainty**", "**16.7%**", "**32.1%**", "**6.9%**", "Counts + linear σ_{R}"],
        ],
        col_weights=[2.05, 0.85, 0.72, 0.75, 1.55],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT, PP_ALIGN.LEFT],
        font_size=8.2,
        highlight_rows={16, 17},
    )

    add_figure_grid(
        s, CONTENT_X + 6.80, CONTENT_Y, 5.63, 6.08,
        [
            ("syst_sources_coh", "Coherent integrated cross section: uncertainty by source vs. total syst. & stat."),
            ("syst_sources_incoh", "Incoherent integrated cross section: balanced syst. (7.5%) and stat. (6.9%)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 52: KEY SYSTEMATIC DECISIONS & STEPWISE DECOMPOSITIONS
    # =========================================================================
    s = new_slide(
        prs,
        "§11.3 · Key Systematic Decisions",
        "Physics Audit of Leading Cut Variations: N_{prim} = 2, V_{r} ≤ 3 cm, V_{z}, and Background Forms",
        an_ref="AN §11.3, Tabs. 36, 38",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.65, 3.65,
        title="Four Critical Audit Findings",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**1. *N*_{prim} = 2 dropped (`no_nprim2`):** Shifts incoherent by `−4.6% ± 2.0%` (ratio 2.28); because out-of-time secondary vertices are independent of φ momentum, **√(4.6² − 2.0²) = 4.1%** is assigned uniformly across all 3 regions (coherent `−14.7%` has only 2 vs. ~5 failing pairs, 1.3σ).",
            "**2. *V*_{r} ≤ 3 cm stepwise audit (table below):** Direct data-vs.-MC pair loss agrees (`−1.5%` & `−0.8%`); upward shifts (`+2.8%` coh, `+4.4%` incoh) come from pileup-map & *R* recalibration → **3.9%** (incoh Barlow) and **2.8%** (coh corroborated) assigned.",
            "**3. Coherent `vz35` (`−5.8%`, ratio 1.90):** σ_{stat} shrinks with central value (`0.168 → 0.163 mb`); raw count loss is `3.7` pairs vs. `2.2` expected (`1σ` fluctuation → **0%**).",
            "**4. Continuum shapes:** All valid *B*(*q*) lie within **≤0.9σ_{R}** → **0%** extra error.",
        ],
        font_size=9.6, space_after=2.8,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 3.74, 5.65, 2.34,
        headers=["Stepwise Shift Under *V*_{r} ≤ 3 cm", "Coherent", "Incoherent"],
        rows=[
            ["Direct pair loss (data vs. MC, fixed *w*, *R*)", "−1.5%", "−0.8%"],
            ["Rebuild pileup weight map at *V*_{r} ≤ 3 cm", "+2.8%", "+1.8%"],
            ["Refit sideband ratio *R* (~1σ_{R} shift)", "+3.3%", "+2.9%"],
            ["Remaining (*f*_{Nprim}, MC eff./shape)", "−1.8%", "+0.5%"],
            ["**Net shift → Assigned systematic**", "**+2.8% → 2.8%**", "**+4.4% → 3.9%**"],
        ],
        col_weights=[2.85, 0.95, 1.0],
        font_size=8.7,
        highlight_rows={4},
    )

    add_figure_grid(
        s, CONTENT_X + 5.82, CONTENT_Y, 6.61, 6.08,
        [
            ("syst_var_coh", "Coherent integrated shifts Δ across all variations (error bars = Barlow σ_{Δ})."),
            ("syst_var_incoh", "Incoherent integrated shifts Δ across all variations (full tables in Backup B29–B30)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 53: DIFFERENTIAL SYSTEMATIC UNCERTAINTIES ACROSS PT AND Y
    # =========================================================================
    s = new_slide(
        prs,
        "§11.3 · Differential Systematics",
        "Bin-by-Bin Differential Systematic Uncertainties vs. Statistical Precision",
        an_ref="AN Tab. 35, Figs. 147–150",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 4.75, 6.08,
        title="Anatomy of Differential Uncertainty Peaks",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Coherent *p*_{T} (`12.8% – 19.9%` syst vs. `24% – 43%` stat):**",
            ("Peaks at **+19.9/−19.8%** in `30–50 MeV/c` due to **16.2%** 2-D cell vs. 3-iter unfolding redistribution (which cancels against `+8.9%` & `+10.6%` in adjacent bins to give only `0.8%` on σ_{coh}!).", []),
            "**Intermediate *p*_{T} (`18.5%` & `12.0%` syst vs. `40.9%` & `31.6%` stat):**",
            ("Driven by narrow mass window (`−13.9%`, `+6.0%`), 1-D bin fits (`−10.3%`, `+4.3%`), and 1-D bin-by-bin (`+0.4%`, `−7.0%`) — opposite signs reduce integrated syst to **11.9%**.", []),
            "**Incoherent *p*_{T} (`7.2% – 13.3%` syst vs. `13% – 19%` stat):**",
            ("Stat-dominated everywhere; top bin 825–900 MeV/*c* reaches **13.3%** from *N*_{hits} ≥ 25 (**9.31%**, Barlow ratio 2.62).", []),
            "**Incoherent *y* (`7.8% – 13.9%` syst vs. `12% – 13.5%` stat):**",
            ("Includes **~2.9%** *p*_{T}-slope projection uncertainty everywhere; forward bin `0.3 < y < 0.5` reaches **13.9%** from the **10.46%** 2-D cell fluctuation (full table in Backup B28).", []),
        ],
        font_size=9.7, sub_font_size=9.3, space_after=3.0, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 4.92, CONTENT_Y, 7.51, 6.08,
        [
            ("syst_unc_pt_coh", "Coherent dσ/d*p*_{T}: statistical vs. total systematic uncertainty per bin."),
            ("syst_unc_pt_incoh", "Incoherent dσ/d*p*_{T}: statistical vs. total systematic uncertainty per bin."),
            ("syst_unc_y_coh", "Coherent dσ/d*y*: statistical vs. total systematic uncertainty per bin."),
            ("syst_unc_y_incoh", "Incoherent dσ/d*y*: statistical vs. total systematic uncertainty per bin."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 54: COMBINED 13-POINT FIT — MODEL & METHODOLOGY
    # =========================================================================
    s = new_slide(
        prs,
        "§12.1 & §12.3 · 13-Point Combined Fit (1/3)",
        "Two-Component Woods-Saxon + Nucleon Scattering Model Across All 13 dσ/dp_{T}^{2} Bins",
        an_ref="AN §12.1, §12.3, Eqs. (36–38)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, 6.00, 1.08,
        "joint_model",
        eq_tag="Eq. (36)",
        note="t ≡ p_{T}²; 4 free parameters: (A_{coh}, R_{WS}, A_{incoh}, b) [or dipole Q₀²].",
    )
    add_equation_card(
        s, CONTENT_X + 6.16, CONTENT_Y, 6.27, 1.08,
        "woods_saxon",
        eq_tag="Eq. (37)",
        note="Normalized Fourier–Bessel transform (F_{WS}(0) = 1); skin diffuseness fixed to a = 0.535 fm.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.22, 6.00, 4.86,
        title="Physical Ingredients of the Joint Model",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Woods-Saxon coherent form factor:** *R*_{WS} floats freely alongside *A*_{coh} (`a = 0.535 fm` fixed).",
            "**Two-source low-*p*_{T} destructive interference:** Opposite-moving Au nuclei act symmetrically as photon emitter and target; negative-parity vector-meson amplitudes interfere destructively as *p*_{T} → 0 via `1 − c exp(−t / 2s²)`. Anchored to Run-19 coherent ρ^{0}: **c = 0.914 ± 0.007, s = 20.5 ± 1.0 MeV/c**.",
            "**Why interference cannot be omitted:** Setting *c* = 0 degrades χ^{2}/ndf from **3.01/9 → 5.55/9** and biases *R*_{WS} down to **6.03 ± 0.57 fm** (unsuppressed low-*t* point mimics a flatter slope!).",
            "**Incoherent nucleon component:** Tested with both **exponential** `A_incoh exp(−bt)` (nominal) and **dipole** `A_incoh / (1 + t/Q₀²)⁴`.",
        ],
        font_size=10.2, space_after=3.8,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.16, CONTENT_Y + 1.22, 6.27, 4.86,
        title="Bin-Integrated Minimization & Cholesky 68% Band",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Exact bin-averaged χ^{2}:** Every bin `[t_low, t_high]` compares data against `(1/Δt) ∫ (dσ/dt) dt` — essential across the sharp Woods-Saxon diffractive zero inside `(0.01, 0.09] (GeV/c)²`!",
            "**Zero circularity:** The 11-point reference prior *D*_{11}(*t*) used to unfold the 2 intermediate points remains **strictly frozen** during the 13-point fit.",
            "**Non-linear Cholesky 68% uncertainty band (§12.3):**",
            ("Linear error propagation fails near a diffractive zero (`F_WS → 0`).", [
                "Factor 4×4 fit covariance *V* = *LL*^{T} and draw **1,000 correlated parameter vectors** *p* + *Lz*, adding Gaussian perturbations in (*c*, *s*) (`±0.007`, `±1.0 MeV/c` → `±0.08 fm` on *R*_{WS}).",
                "Evaluate pointwise 16th–84th percentiles across the full *t* grid.",
            ]),
        ],
        font_size=10.2, sub_font_size=9.5, space_after=3.6, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 55: COMBINED 13-POINT FIT — EXTRACTED PARAMETERS & SPECTRA
    # =========================================================================
    s = new_slide(
        prs,
        "§12.2 · 13-Point Combined Fit (2/3)",
        "Extracted Effective Woods-Saxon Radius R_{WS} and Incoherent Nucleon Slope b",
        an_ref="AN §12.2, Eq. (39), Tab. 40",
    )
    add_kpi_cards(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.26,
        [
            (
                "Effective Woods-Saxon Radius *R*_{WS}",
                "6.98 ± 0.77 (stat) ± 0.79 (syst) fm",
                "± 0.08 (c, s) fm · Dipole model gives 7.03 ± 0.74 fm",
                ACCENT_BLUE,
            ),
            (
                "Incoherent Nucleon Slope b",
                "3.33 ± 0.29 (stat) ± 0.24 (syst) (GeV/c)⁻²",
                "Dipole scale: Q₀² = 0.84 ± 0.10 (GeV/c)²",
                CRIMSON,
            ),
            (
                "Fit Quality & Intermediate Match",
                "χ²/ndf = 3.01 / 9  (exp)",
                "4.81 / 9 (dipole) · Int. bins: +0.67σ & −0.74σ",
                FOREST,
            ),
        ],
        gap=0.14,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 1.38, 4.65, 2.50,
        headers=["13-Pt Fit Parameter", "Exponential (Nom.)", "Dipole Form"],
        rows=[
            ["***R*_{WS}** [fm]", "**6.980 ± 0.770**", "7.025 ± 0.736"],
            ["Incoherent shape", "*b* = **3.33 ± 0.29**", "*Q*_{0}^{2} = **0.84 ± 0.10**"],
            ["*A*_{coh} [mb/(GeV/*c*)^{2}]", "419 ± 103", "421 ± 100"],
            ["*A*_{incoh} [mb/(GeV/*c*)^{2}]", "1.28 ± 0.16", "1.52 ± 0.23"],
            ["χ^{2} / ndf", "**3.01 / 9**", "**4.81 / 9**"],
        ],
        col_weights=[1.55, 1.35, 1.3],
        font_size=9.3,
        highlight_rows={0, 4},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 4.00, 4.65, 2.08,
        title="11-Point vs. 13-Point Impact",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "11-pt outer fit gave *R*_{WS} = 7.204 ± 0.803 fm, *b* = 3.395 ± 0.314 (χ^{2}/ndf = 1.87/7).",
            "Adding the 2 intermediate bins shifts *R*_{WS} by −0.22 fm and *b* by −0.07 while tightening both errors; cross-component correlations stay < 0.06.",
        ],
        font_size=9.5, space_after=2.5, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 4.80, CONTENT_Y + 1.38, 7.63, 4.70,
        [
            ("joint_fit", "13-point combined fit on log scale: exponential (left) and dipole (right) models."),
            ("joint_fit_lin", "Nominal 13-point combined fit on linear vertical scales across all three *p*_{T} regions."),
        ],
        rows=2, cols=1, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 56: COMBINED 13-POINT FIT — 31 SIGNED REFITS, OVERLAP & CAVEATS
    # =========================================================================
    s = new_slide(
        prs,
        "§12.4–12.6 · 13-Point Combined Fit (3/3)",
        "31 Signed-Spectrum Parameter Refits, Cross-Region Admixture, and Physical Caveats",
        an_ref="AN §12.4–12.6, Tabs. 41–42",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.20, 3.55,
        title="Parameter Systematics & Admixture Bounds",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Why 31 signed refits:** Pointwise error boxes lose inter-bin sign correlations; refitting all 31 complete variation spectra preserves exact slope shifts (full table in Backup B30).",
            "**Leading *R*_{WS} sources (±0.785 fm total):** *V*_{r} ≤ 3 cm (**0.722 fm**), mass window (**0.217 fm**), migration method (**0.166 fm**), fit range (**0.116 fm**), dipole vs. exp (**0.045 fm**).",
            "**Leading *b* sources (±0.243 (GeV/*c*)^{−2} total):** *N*_{hits} ≥ 25 (**0.208**, Barlow 2.28), *V*_{r} (**0.073**), χ^{2}_{KK} ≤ 8 (**0.069**, Barlow 2.26), mass window (**0.053**).",
            "**Cross-region overlap (max of exp/dipole → 1-sided downward syst):** **1.45%** incoherent inside *p*_{T} ≤ 0.10 (`0.95, 0.69, 1.00, 3.11%` across bins); **0.23%** coherent inside *p*_{T} > 0.30 (`0.67%` in 1st bin).",
        ],
        font_size=9.5, space_after=2.6,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.68, 5.20, 2.40,
        title="Four Physical Caveats on Interpreting R_{WS} and b",
        fill=WARM_BG, accent_left=AMBER, title_color=AMBER, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Effective interaction radius:** Photon *k*_{T} and finite *s*s̄ dipole size are not deconvolved, so *R*_{WS} = 6.98 fm exceeds bare point-nucleon gold *R*_{WS} (~6.38 fm).",
            "Interference (*c*, *s*) anchored to Run-19 coherent ρ^{0}; diffuseness fixed at *a* = 0.535 fm.",
            "Wide intermediate bins (`Δt = 0.03, 0.05`) constrain dip integral rather than pointwise depth.",
        ],
        font_size=9.4, space_after=2.2, bullet_color=AMBER,
    )

    add_figure_grid(
        s, CONTENT_X + 5.36, CONTENT_Y, 7.07, 6.08,
        [
            ("fit_var_R", "Woods-Saxon radius *R*_{WS} across all 31 systematic refits (single label = shared; `coh / int / incoh`)."),
            ("fit_var_b", "Incoherent exponential slope *b* across all 31 systematic refits."),
        ],
        rows=1, cols=2, gap_x=0.10,
    )

    # =========================================================================
    # SLIDE 57: COMPARISON WITH BSAT DIPOLE MODEL (1/2) — FLUX & LOG SPECTRUM
    # =========================================================================
    s = new_slide(
        prs,
        "§13 · Theory Comparison (1/2)",
        "Comparison with the Impact-Parameter Saturated Color-Dipole Model (bSat) at W_{γN} = 14.3 GeV",
        an_ref="AN §13, Fig. 155 (pp. 104–105)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.95, 6.08,
        title="bSat Model Conditioning & XnXn Photon Flux Factor",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Model scope:** Impact-parameter saturated dipole (**bSat**) calculation for γ + Au → φ + Au^{(*)} at RHIC mid-rapidity photon–nucleon energy **W_{γN} = 14.3 GeV** (*t* ≈ *p*_{T}^{2}, private communication).",
            ("**Coherent bSat curve (`dσ_AuAu / dt`):**", [
                "Supplied directly with Au+Au photon flux folded in *(verifying explicit XnXn mutual-breakup conditioning in the coherent flux is an open item, §14.1)*.",
                "Omits the two-source destructive interference factor 1 − *c* exp(−*t* / 2*s*^{2}), causing the curve to **overshoot the lowest bin (*p*_{T} < 30 MeV/*c*)** while sitting slightly below 30–100 MeV/*c*.",
            ]),
            ("**Incoherent bSat curve (`dσ_γAu / dt × 5.83`):**", [
                "Supplied as bare γ+Au cross section without photon flux.",
                "Multiplied by **5.83** — the exact electrodynamic *X*n*X*n-conditioned photon flux sum *n*(*k*_{+}) + *n*(*k*_{−}) averaged over |*y*| < 0.5 (`5.92` at *y* = 0; vs. `5.1` without mutual-breakup weighting), with **zero free tuning** to φ data!",
            ]),
        ],
        font_size=10.3, sub_font_size=9.6, space_after=3.8,
    )

    add_figure_panel(
        s, CONTENT_X + 6.12, CONTENT_Y, 6.31, 6.08,
        "theory_log",
        caption="Measured 13-point dσ/d*p*_{T}^{2} compared with bSat dipole predictions on a logarithmic scale (black steps = bin-averaged coherent + 5.83 × incoherent theory sums in intermediate bins).",
    )

    # =========================================================================
    # SLIDE 58: COMPARISON WITH BSAT DIPOLE MODEL (2/2) — QUANTITATIVE RATIOS
    # =========================================================================
    s = new_slide(
        prs,
        "§13 · Theory Comparison (2/2)",
        "Quantitative Data-to-bSat Ratios Across Coherent, Intermediate, and Incoherent Regimes",
        an_ref="AN §13, Fig. 156 (p. 105)",
    )
    add_figure_panel(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 3.55,
        "theory_lin",
        caption="Measured dσ/d*p*_{T}^{2} vs. bSat predictions on linear vertical scales in the coherent, intermediate, and incoherent intervals.",
    )

    add_kpi_cards(
        s, CONTENT_X, CONTENT_Y + 3.68, 6.10, 2.40,
        [
            (
                "Coherent Data / bSat Ratio",
                "1.22 ± 0.20 (stat) ± 0.09 (syst)",
                "+1.0σ difference · (+3.7% t → 0 grid extension)",
                ACCENT_BLUE,
            ),
            (
                "Incoherent Data / bSat Ratio",
                "1.28 ± 0.09 (stat) ± 0.10 (syst)",
                "~2.1σ combined · (1.19 under linear t interp.)",
                CRIMSON,
            ),
        ],
        gap=0.14,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.26, CONTENT_Y + 3.68, 6.17, 2.40,
        title="Physics Interpretation Across Regimes",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**20–30% higher measured cross sections:** Data lie 22% (`1.0σ`) and 28% (`~2.1σ`; `19%` with linear interpolation across the 4 coarse logarithmic theory bins in `0.09–0.81`) above bSat, while reproducing the *t*-slope well.",
            "**Intermediate transition agreement:** Overlap-weighted coherent + incoherent bSat sums predict **2.909** and **1.323 mb/(GeV/*c*)^{2}** vs. measured `3.44 ± 1.40` (**+0.38σ**) and `0.89 ± 0.28` (**−1.54σ**).",
        ],
        font_size=9.9, space_after=3.0, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 59: EXECUTIVE SUMMARY OF RESULTS
    # =========================================================================
    s = new_slide(
        prs,
        "§14 · Summary",
        "Summary of the Run-19 STAR UPC φ(1020) → K^{+}K^{-} Photoproduction Measurement",
        an_ref="AN §14 (p. 106)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.15, 6.08,
        title="Experimental & Methodological Achievements",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Near-threshold kaon reconstruction unlocked:** Full Run-19 iTPC upgrade (40 inner rows) + `MinTrack = 2` + TOF-free `zdcmb` trigger (`12.68 μb⁻¹`) enable exclusive φ → K^{+}K^{-} (*p** = 127 MeV/*c*) down to *p*_{T} = 0.",
            "**100% data-driven detector calibrations:**",
            ("– **Out-of-time TPC pileup (12–18%):** Per-pair ZDC+TOF timing & drift-half topology weights (*c* = 0.969 closure; 2.7–3.1% syst).", []),
            ("– **Global sideband + 1,000-trial bootstrap σ_{R}:** Exact cell additivity and non-parametric shape coverage (`38.7`, `17.0`, `319.9` pairs).", []),
            ("– **Breakup-adapted BBC vetoes:** Either-side (`ε = 0.826`) below 0.10 GeV/*c* and both-sides (`ε = 0.975, 0.955`) above 0.10 GeV/*c*, proven via ZDC neutron correlations.", []),
            ("– **Data PID & exclusivity:** Coherent empty gap (`1.00_{−0.02}`), 17.4M TOF kaon donor map (`0.988–0.991`), and *f*_{Nprim} (`0.984–0.995`).", []),
            "**Validated zero-bias MC & unfolding:** Near-threshold mass shift reproduced within `+0.8 ± 1.1 MeV/c²`; 3-iter (coh), 1-iter `2×4` (int), and 1-D bin-by-bin (incoh) verified with 10,000 Poisson toys.",
        ],
        font_size=10.1, sub_font_size=9.5, space_after=3.2,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.32, CONTENT_Y, 6.11, 6.08,
        title="Headline Cross Sections & Physics Conclusions (|y| < 0.5, XnXn)",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_styled_table(
        s, ix, iy + 0.02, iw, 2.22,
        headers=["Observable", "Measured Value", "Stat. / Syst."],
        rows=[
            ["**σ_{coh}** (*p*_{T} ≤ 0.10)", "**1.006 ± 0.168 ^{+0.078}/_{−0.077} mb**", "16.7% / 7.8%"],
            ["**σ_{int}** (0.10–0.30)", "**0.1476 ± 0.0473 ± 0.0175 mb**", "32.1% / 11.9%"],
            ["**σ_{incoh}** (0.30–0.90)", "**0.263 ± 0.018 ± 0.020 mb**", "6.9% / 7.5%"],
            ["**R_{WS}** (13-pt fit)", "**6.98 ± 0.77 ± 0.79 ± 0.08 fm**", "χ^{2}/ndf = 3.01/9"],
            ["**Slope b** (13-pt fit)", "**3.33 ± 0.29 ± 0.24 (GeV/*c*)^{−2}**", "*Q*_{0}^{2} = 0.84 ± 0.10"],
        ],
        col_weights=[1.35, 2.25, 1.1],
        font_size=9.2,
        highlight_rows={0, 1, 2},
    )
    add_bullets(
        s, ix, iy + 2.34, iw, ih - 2.36,
        [
            "**Precision regime:** Coherent and intermediate integrals are statistics-limited, while incoherent reaches balanced **6.9% stat vs. 7.5% syst** precision.",
            "**Diffractive structure:** 13-point dσ/d*p*_{T}^{2} resolves low-*p*_{T} destructive interference, the nuclear Woods-Saxon slope, the `0.10–0.30 GeV/c` transition, and a clean nucleon exponential tail (flatter than ρ^{0}, reflecting the compact *s*s̄ dipole).",
            "**bSat dipole test (*W*_{γN} = 14.3 GeV):** Data exceed bSat by **22% (1.0σ)** in coherent and **28% (~2.1σ; 19% interpolated)** in incoherent while matching the *t*-dependence across three orders of magnitude.",
        ],
        font_size=9.8, space_after=3.2, bullet_color=CRIMSON,
    )

    # =========================================================================
    # SLIDE 60: OPEN ITEMS FOR PWG / GPC DISCUSSION
    # =========================================================================
    s = new_slide(
        prs,
        "§14.1 · Open Items & Review Checklist",
        "Remaining Open Items and Transparency Points for STAR PWG / GPC Review",
        an_ref="AN §14.1 (pp. 106–107)",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 6.08,
        headers=["#", "Open Item / Discussion Point", "Current Analysis Treatment", "Action Needed Before Publication"],
        rows=[
            ["1", "**External global STAR scale uncertainties**", "Excluded from internal systematic tables (§11.4)", "Add standard Run-19 global tracking (esp. 100–200 MeV/*c* iTPC kaons) & ZDC luminosity scales"],
            ["2", "**bSat dipole theory documentation**", "Private-communication curves; incoh × 5.83 *X*n*X*n flux", "Confirm explicit *X*n*X*n flux conditioning in coherent theory curve & finalize theory citation"],
            ["3", "**BBC veto alignment in *f*_{Nprim} data tuple**", "Skimmed coherent ρ^{0} tuple uses either-side veto (`1−ℓ = 0.8592`) for all 3 regions; *ℓ*_{emb} uses region veto", "Covered within 4.1% full `no_nprim2` systematic; optional both-sides ρ^{0} re-skim check"],
            ["4", "**Off-diagonal statistical covariances**", "Full 2×2 cov in σ_{int}; linear σ_{R} in σ_{coh}, σ_{incoh}; diagonal stat errors in 13-pt fit", "Unfolding neighbor covs cancel to 2% in σ_{coh}; evaluate full 13×13 covariance fit sensitivity if requested"],
            ["5", "**Relative region scales in 13-pt fit**", "31 signed refits (`vr3` = 0.722 fm leads *R*_{WS}; `nhits25` +1.07 fm at grey-zone 1.25); ε_{BBC} not varied across regions", "Confirm treatment of uncorrelated regional ε_{BBC} (`0.5%, 2.8%, 1.9%`) in joint shape fit"],
            ["6", "**Incoherent nucleon dissociation scope**", "Both-sides BBC veto retains 1-sided target dissociation", "State explicitly in paper cross-section definition (elastic + dissociative nucleon sum)"],
            ["7", "**Rapidity profile & SCHC polarization**", "Flat *y* (`w_y ≡ 1`, consistent with data) & transverse sin^{2}θ", "Document SCHC sin^{2}θ assumption as part of coherent acceptance definition"],
            ["8", "**Intermediate low-count diagnostics**", "Rejected BBC Söding Γ_{ρ} hits 220 MeV/*c*^{2} limit; 1 Poisson bin drives unweighted-eff *V*_{z} χ^{2} = 25.1/8", "Benign (yields verified by BW integral & raw counts; MC-weighted *V*_{z} validated in §9.3)"],
        ],
        col_weights=[0.35, 1.75, 2.15, 2.15],
        alignments=[PP_ALIGN.CENTER, PP_ALIGN.LEFT, PP_ALIGN.LEFT, PP_ALIGN.LEFT],
        font_size=9.1,
        highlight_rows={0, 1},
    )
