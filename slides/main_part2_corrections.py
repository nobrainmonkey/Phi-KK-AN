#!/usr/bin/env python3
"""Main Deck Part 2 (Slides 23–45): Pileup, Yields/Bootstrap, Data Efficiencies, and MC/Unfolding."""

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


def build_part2(prs) -> None:
    # =========================================================================
    # SLIDE 23: ORIGIN & EXPERIMENTAL EVIDENCE OF OUT-OF-TIME TPC PILEUP
    # =========================================================================
    s = new_slide(
        prs,
        "§6.1–6.2 · Out-of-Time Pileup (1/4)",
        "Mechanism and Direct Experimental Signatures of Out-of-Time UPC Pairs in the TPC",
        an_ref="AN §6.1–6.2 (pp. 27–29)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.45, 6.08,
        title="Why Out-of-Time UPC Pileup Reaches 12–18% at 3 kHz",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**40 μs TPC drift window:** Electrons drift 210 cm at *v*_{drift} ≈ 5.45 cm/μs → each frame integrates **~375 RHIC bunch crossings** (107 ns spacing, Δ*z* ≈ ±0.58 cm/crossing).",
            "**Rigid vertex shift:** When both tracks lie in the *same* TPC half, an out-of-time φ → K^{+}K^{-} translates rigidly along *z* while preserving exact *p*_{T}, opening angle, and *M*_{KK}!",
            "**Inverse breakup amplification:** In-time pairs must emit mutual *X*n*X*n neutrons to fire `zdcmb` (small fraction of UPC), whereas an out-of-time pair drifting into a triggered frame needs **zero neutron emission** (`0n0n`, `Xn0n`).",
            ("**Three direct signatures in Run-19 data:**", [
                "**1. Anomalously wide φ *V*_{z}:** Coherent φ Gaussian width is **33 ± 3 cm** (incoh 24 ± 1 cm) vs. **22 cm** for in-time TOF ρ^{0} — despite soft-kaon acceptance narrowing true in-time φ!",
                "**2. Flat ±100 cm plateau** in 0-TOF ρ^{0} (5× matched at ±45 cm, 50× at 100 cm).",
                "**3. Persists across all *R*_{ZDC}** (9–26× excess in >50 cm tails).",
            ]),
        ],
        font_size=10.4, sub_font_size=9.7, space_after=3.5,
    )

    add_figure_panel(
        s, CONTENT_X + 5.62, CONTENT_Y, 6.81, 2.96,
        "pileup_phi_width",
        caption="Unweighted *V*_{z} (|*V*_{z}| ≤ 100 cm) of coherent (61) & incoherent (440) φ window candidates vs. narrow in-time TOF-matched ρ^{0}.",
    )
    add_figure_grid(
        s, CONTENT_X + 5.62, CONTENT_Y + 3.08, 6.81, 3.00,
        [
            ("pileup_tof_vz", "Central-acceptance ρ^{0}: ≥1 TOF hit (in time) vs. 0 TOF hits (flat plateau)."),
            ("pileup_tof_ratio", "Unmatched / TOF-matched ρ^{0} ratio climbing to ~5 at ±45 cm and ~50 at 100 cm."),
        ],
        rows=1, cols=2, gap_x=0.10,
    )

    # =========================================================================
    # SLIDE 24: TWO FAST CLOCKS (TOF & ZDC TIMING VERTEX) & MIXTURE SOLVER
    # =========================================================================
    s = new_slide(
        prs,
        "§6.3–6.4 · Out-of-Time Pileup (2/4)",
        "Calibrating Two Independent Fast Clocks (TOF & ZDC Vertex) and Solving the Mixture Equation",
        an_ref="AN §6.3–6.4, Eq. (14)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "pileup_intime",
        eq_tag="Eqs. (14–15)",
        note="Solved in nine 5 cm bins of |V_{z} + 5 cm| using high-statistics ρ⁰ → π⁺π⁻ (700–4,000× φ statistics) under each region's BBC veto.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.18, 5.25, 4.90,
        title="ZDC Timing Calibration & Three Measured Pass Rates",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Bunch-crossing ZDC vertex *z*_{ZDC}:** East–West neutron arrival-time difference locates the *triggered* collision (~25–30% valid *z*_{ZDC} rate, identical for TOF-matched and unmatched ρ^{0}).",
            "**Linear calibration on TOF-matched ρ^{0}:** *z*_{ZDC} = −66.6 + 8.49 *V*_{z} (σ = 11.4 cm; matching window |Δ*V*_{z}| ≤ 2σ = **22.7 cm**; ±23.4 cm for both-sides BBC veto).",
            "**Why naive pass fractions fail:** The ±23 cm window covers ~46 cm, so non-Gaussian ZDC tails drop true in-time pass rate to **f_{TOF} ≈ 0.71**, while random central pileup lands inside ±23 cm **f_{chance} ≈ 0.48** of the time by pure chance!",
            "**Exact 3-rate solution:** Measure *f*_{TOF} (TOF-matched ρ^{0}), *f*_{chance} (20× event-mixed uncorrelated ZDC vertices), and *f*_{pairs} (all valid-*z*_{ZDC} pairs). E.g. at 40–45 cm: `(0.427 − 0.202)/(0.708 − 0.202) = 0.444` (vs. 0.60 naive!).",
        ],
        font_size=10.2, space_after=3.6, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.42, CONTENT_Y + 1.18, 7.01, 4.90,
        [
            ("pileup_zdc_tof", "TOF-matched ρ^{0}: tight in-time diagonal *z*_{ZDC} vs. TPC *V*_{z}."),
            ("pileup_zdc_notof", "TOF-unmatched ρ^{0}: in-time diagonal + horizontal out-of-time band!"),
            ("pileup_residual_classes", "Δ*V*_{z} in 30–45 cm: TOF in-time, all same-half, and event-mixed chance."),
            ("pileup_pass_same", "Measured pass rates *f*_{TOF}, *f*_{pairs}, and *f*_{chance} vs. |*V*_{z} + 5 cm|."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 25: DRIFT TOPOLOGY & PER-PAIR PILEUP WEIGHT ASSIGNMENT
    # =========================================================================
    s = new_slide(
        prs,
        "§6.5–6.6 · Out-of-Time Pileup (3/4)",
        "TPC Drift-Half Topology Proof and Why Per-Pair Weighting Is Critical for φ → K^{+}K^{-}",
        an_ref="AN §6.5–6.6, Tab. 11",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.35, 6.08,
        title="Only Same-Half TPC Pairs Can Reconstruct Out of Time",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Opposite drift velocities in East (*z* < 0) and West (*z* > 0):**",
            ("1. **Membrane-crossing track (*z* = 0):** East & West segments shift in *opposite* directions (split by 1.2 cm in 1 crossing) → helix breaks.", []),
            ("2. **Opposite-half pair (1 East, 1 West):** Helices separate by 2*v*_{drift}|Δ*t*| → fail common primary vertex fit.", []),
            ("3. **Same-half pair (both East or both West):** Both helices shift by the exact same Δ*z* → vertex survives at shifted *V*_{z}!", []),
            "**Confirmed in data:** Opposite-half/crossing pairs give **f_{in time} = 0.90–1.00** everywhere, while same-half pairs drop from **0.93 → 0.44** across |*V*_{z} + 5| ≤ 45 cm (full table in Backup B11).",
            ("**Why per-pair weight *w* (not global ρ^{0} factor) is mandatory:**", [
                "Small φ opening angle gives **91% (coh), 72% (int), 77% (incoh)** same-half pairs vs. **62%** in ρ^{0}, rising to ~100% at |*y*| > 0.3!",
                "Mean window weight: **0.82** coh (**18% pileup**), **0.88** int & incoh (**12% pileup**: 22.02/25 & 362.07/412 pairs).",
            ]),
        ],
        font_size=10.3, sub_font_size=9.7, space_after=3.4,
    )

    add_figure_grid(
        s, CONTENT_X + 5.52, CONTENT_Y, 6.91, 6.08,
        [
            ("pileup_fraction", "Extracted *f*_{in time} vs. |*V*_{z} + 5 cm|: same-half map vs. ~1.0 non-same-half closure."),
            ("pileup_weights_coh", "Per-pair pileup weight *w* distribution for the 54 coherent φ candidates."),
            ("pileup_meanw_coh_y", "Mean coherent pileup weight across *y* (strong topology gradient vs. *y*)."),
            ("pileup_weights_incoh", "Per-pair pileup weight *w* distribution for the 412 incoherent φ candidates."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 26: PILEUP CLOSURE TESTS & SYSTEMATIC UNCERTAINTY
    # =========================================================================
    s = new_slide(
        prs,
        "§6.7 · Out-of-Time Pileup (4/4)",
        "Pileup Method Closure on Guaranteed In-Time Topologies and Systematic Uncertainty",
        an_ref="AN §6.7 (pp. 35–36)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.35, 4.45,
        title="Three Quantitative Validation & Uncertainty Checks",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**1. Closure on guaranteed in-time pairs (opposite-half/crossing):**", [
                "Inverse-variance mean across the 9 *V*_{z} bins gives **c = 0.969 ± 0.012** (coherent) and **c = 0.968 ± 0.012** (int/incoh), 2.5σ below 1.0.",
                "Rather than rescaling ad hoc, full yield shift under *w* → *w*/*c* is assigned as systematic: **2.9% (coh), 2.5% (int), 2.5% (incoh)**.",
                "Varying ZDC window (1.5σ, 2.0σ, 2.5σ) shifts *c* by ≤0.003 and cross sections by **< 0.7%**.",
            ]),
            ("**2. Statistical precision of ρ^{0} map (500 Gaussian toy maps):**", [
                "Fluctuating all 9 *V*_{z} bins independently yields RMS shifts of **1.25% (coh), 1.16% (int), 0.99% (incoh)**.",
            ]),
            "**3. *p*_{T} independence & φ *V*_{z} profile:** Low-*p*_{T} vs. high-*p*_{T} same-half ρ^{0} agree within 1.1σ (`0.832` vs. `0.777`); weighted sideband-subtracted φ *V*_{z} matches luminous profile (`χ²/ndf = 12.3/8` coh, `6.3/8` incoh).",
        ],
        font_size=10.1, sub_font_size=9.5, space_after=3.2, bullet_color=TEAL,
    )

    add_kpi_cards(
        s, CONTENT_X, CONTENT_Y + 4.58, 5.35, 1.50,
        [
            ("Coherent Pileup Syst.", "3.1%", "2.9% closure ⊕ 1.25% toys", ACCENT_BLUE),
            ("Intermediate Syst.", "2.7%", "2.5% closure ⊕ 1.16% toys", TEAL),
            ("Incoherent Syst.", "2.7%", "2.5% closure ⊕ 0.99% toys", CRIMSON),
        ],
        gap=0.10,
    )

    add_figure_grid(
        s, CONTENT_X + 5.52, CONTENT_Y, 6.91, 6.08,
        [
            ("pileup_windows", "Closure *c* stability across 1.5σ, 2.0σ, and 2.5σ ZDC matching windows."),
            ("pileup_toys_coh", "Coherent φ yield distribution across 500 fluctuated toy pileup maps (RMS 1.25%)."),
            ("pileup_phi_vz", "Sideband-subtracted coherent φ *V*_{z} (weighted vs. unweighted) vs. luminous profile."),
            ("pileup_phi_vz_incoh", "Sideband-subtracted incoherent φ *V*_{z} vs. in-time di-pion luminous profile."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 27: SIGNAL EXTRACTION — KINEMATIC BINNING & GLOBAL SIDEBAND STRATEGY
    # =========================================================================
    s = new_slide(
        prs,
        "§7.1–7.2 · Signal Extraction (1/4)",
        "Differential Kinematic Binning and Global Sideband Subtraction Strategy",
        an_ref="AN §7.1–7.2, Eqs. (18–19)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "sideband_yield",
        eq_tag="Eqs. (18–20)",
        note="W_{win} and W_{out} sum per-pair pileup weights inside 1.00 < M_{KK} < 1.04 GeV/c² and in the outer sidebands within 2m_{K} < M_{KK} < 1.20 GeV/c².",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.18, 5.65, 4.90,
        title="13 Contiguous p_{T} Bins & Why Global Sideband Subtraction Is Nominal",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Differential binning across |*y*| < 0.5:**", [
                "**Coherent (≤0.10 GeV/*c*):** 4 *p*_{T} bins (`0, 30, 50, 65, 100 MeV/c`) × 3 *y* bins (`−0.50, −0.25, 0.25, 0.50`).",
                "**Intermediate (0.10–0.30 GeV/*c*):** 2 *p*_{T} bins (`(0.10, 0.20]`, `(0.20, 0.30]`).",
                "**Incoherent (0.30–0.90 GeV/*c*):** 7 *p*_{T} bins (`0.300, 0.425, 0.525, 0.600, 0.675, 0.750, 0.825, 0.900`) × 5 *y* bins (width 0.20).",
            ]),
            ("**Why global sideband ratio *R* beats per-bin free fits:**", [
                "Sparse cells (2–18 pairs) cannot constrain free background exponents (*a*, *b*); global *R* avoids empty-bin likelihood pathologies, works in 2-D (*y*, *p*_{T}) cells, and guarantees **exact additivity** of differential yields to the integral.",
                "**1-D per-bin mass fits** (shape fixed to region fit) serve as the yield-method systematic cross-check (§7.6).",
                "**No LS pre-subtraction:** LS is smooth (`0, 0, 9` window pairs); *R*·*W*_{out} removes all smooth continuum directly. Second-order BW tail leakage into *W*_{out} is negligible (`0.02–0.24%`).",
            ]),
        ],
        font_size=10.1, sub_font_size=9.5, space_after=3.2,
    )

    add_figure_grid(
        s, CONTENT_X + 5.82, CONTENT_Y + 1.18, 6.61, 4.90,
        [
            ("yield_ls_coh", "Pileup-weighted coherent ULS vs. LS *M*_{KK} spectrum (0 LS in signal window)."),
            ("yield_ls_incoh", "Pileup-weighted incoherent ULS vs. LS *M*_{KK} spectrum (smooth 2.2% LS)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 28: INTEGRATED INVARIANT-MASS FITS & CONTINUUM SHAPES
    # =========================================================================
    s = new_slide(
        prs,
        "§7.3 · Signal Extraction (2/4)",
        "Integrated Weighted Invariant-Mass Fits and Continuum Background Parameterizations",
        an_ref="AN §7.3, Tab. 12",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.00,
        "mass_fit",
        eq_tag="Eqs. (16–17)",
        note="Voigtian V (Breit-Wigner Γ_{φ} = 4.249 MeV/c² fixed ⊗ Gaussian σ) + threshold continuum B(q); weighted binned ML with Baker–Cousins χ²/ndf.",
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 1.12, 5.65, 2.35,
        headers=["Continuum Model *B*(*q*)", "Coh χ²/ndf", "Coh *R*", "Incoh χ²/ndf", "Incoh *R*"],
        rows=[
            ["**B_{0} q^{a} e^{−bq} (nominal)**", "**39.7 / 34**", "**0.0870**", "**118.7 / 134**", "**0.1364**"],
            ["*B*_{0} *q*^{a}", "43.3 / 35", "0.1178", "119.0 / 135", "0.1403"],
            ["*B*_{0} (1 + *a q*)", "46.1 / 35", "0.0976", "121.7 / 135", "0.1350"],
            ["*B*_{0} √*q* (1 + *a q*)", "42.8 / 35", "0.1498*", "118.7 / 135", "0.1392"],
        ],
        col_weights=[1.75, 0.95, 0.8, 1.05, 0.85],
        font_size=9.4,
        highlight_rows={0},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.58, 5.65, 2.50,
        title="Physical Mass-Peak & Threshold Turn-On Features",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Peak shift & resolution:** Coherent fits **M_{φ} = 1018.1 MeV/c²** (`σ = 4.4 MeV/c²`) and intermediate fits **1016.8 MeV/c²** (`σ = 4.0 MeV/c²`), vs. incoherent **1019.6 MeV/c²** (`σ = 1.8 MeV/c²`) — quantitatively reproduced by slow-kaon d*E*/d*x* energy loss in MC (§9.3)!",
            "**Why *√q* fails in coherent (*):** Bare *S*-wave phase space √*q* is suppressed near threshold at *p*_{T} ≤ 0.10 because soft kaons fall below TPC tracking threshold, driving free exponent to **a ≈ 1.9** (vs. 0.56 in incoherent).",
        ],
        font_size=9.9, space_after=3.0,
    )

    add_figure_grid(
        s, CONTENT_X + 5.82, CONTENT_Y + 1.12, 6.61, 4.96,
        [
            ("yield_fit_coh", "Coherent weighted *M*_{KK} fit (χ^{2}/ndf = 39.7/34, *R* = 0.0870)."),
            ("yield_fit_incoh", "Incoherent weighted *M*_{KK} fit (χ^{2}/ndf = 118.7/134, *R* = 0.1364)."),
            ("yield_shapes_coh", "Coherent sideband zoom comparing the 4 background forms."),
            ("yield_shapes_incoh", "Incoherent sideband zoom (all 4 curves overlap within ±0.1σ_{R})."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 29: POISSON BOOTSTRAP SIGMA_R & FINAL SIGNAL YIELDS
    # =========================================================================
    s = new_slide(
        prs,
        "§7.4–7.5 · Signal Extraction (3/4)",
        "Poisson Bootstrap Uncertainty σ_{R}, Correlated Variance, and Extracted Signal Yields",
        an_ref="AN §7.4–7.5, Tabs. 13–14",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.30, 2.72,
        title="Why 1,000-Trial Poisson Bootstrap Replaces Minuit Covariance",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.07,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Collinearity breakdown:** With ~61 weighted sideband pairs in coherent, (*B*_{0}, *a*, *b*) correlate at |ρ| > 0.998, making linear Taylor propagation give σ_{R} ≈ 0.20 (> 2*R*).",
            "**Non-parametric bootstrap:** Draw each candidate `Poisson(μ = 1)` times with weight *w* across **1,000 pseudo-experiments**, refit all free parameters (`993–1000/1000` converge), and set **σ_{R}** to half the central 68% quantile span.",
            "**Captures shape freedom:** Every valid alternative *B*(*q*) falls inside **±0.9σ_{R}**, proving shape spread is statistical (zero double-counted systematic!). Shared *R* adds **linearly** across integrated bins (and induces `Cov(S₁, S₂) = 0.430 pairs²` in intermediate).",
        ],
        font_size=10.0, space_after=3.0,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 2.84, 6.30, 3.24,
        headers=["Sample / Bin", "Raw *N*_{win}", "Nominal *R* ± σ_{R}", "68% *R* Span", "In-Time Signal *S*"],
        rows=[
            ["**Coherent** (≤ 0.10)", "54 (0 LS)", "0.0870 ± 0.033", "0.052–0.117", "**38.7 ± 6.5**"],
            ["Int. low `(0.10, 0.20]`", "12 (0 LS)", "0.0742 ± 0.019", "0.053–0.091", "7.54 ± 3.09"],
            ["Int. high `(0.20, 0.30]`", "13 (0 LS)", "0.0742 ± 0.019", "0.053–0.091", "9.43 ± 3.39"],
            ["**Intermediate Total**", "**25 (0 LS)**", "**0.0742 ± 0.019**", "0.053–0.091", "**17.0 ± 4.7** (16.96)"],
            ["**Incoherent** (0.30–0.90)", "412 (9 LS)", "0.1364 ± 0.027", "0.103–0.157", "**319.9 ± 19.9**"],
        ],
        col_weights=[1.55, 0.95, 1.25, 1.05, 1.35],
        font_size=9.5,
        highlight_rows={0, 3, 4},
    )

    add_figure_grid(
        s, CONTENT_X + 6.46, CONTENT_Y, 5.97, 6.08,
        [
            ("yield_bootstrap_R_coh", "1,000-resample coherent *R* distribution (68% band covers valid models)."),
            ("yield_bootstrap_S_coh", "Bootstrap coherent total yield *S*_{coh} (RMS 6.4 matches analytic 6.5)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 30: 2-D CELL YIELDS & ALTERNATIVE YIELD EXTRACTION CROSS-CHECKS
    # =========================================================================
    s = new_slide(
        prs,
        "§7.4, §7.6–7.7 · Signal Extraction (4/4)",
        "2-D (y, p_{T}) Yield Projections, 1-D Per-Bin Mass Fits, and MC Signal Template Checks",
        an_ref="AN §7.6–7.7 (pp. 41–43)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 4.55, 6.08,
        title="Two Independent Yield Cross-Checks",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Cross-Check 1 — 1-D Mass Fits per Bin (§7.6):**", [
                "Fit all 13 *p*_{T} bins and 8 *y* bins individually (all 21 plots in Backup B14–B16), fixing *M*_{φ}, σ, and (*a*, *b*) to the region fit while floating *N*_{sig} and *B*_{0}.",
                "Summed *S*_{win}^{fit}: **37.5** vs. **38.7** (coh), **16.86** vs. **16.96** (int), **324.8** vs. **319.9** (incoh).",
                "Propagated through full efficiency/unfolding chain → **yield-method systematic**: **−3.3% (coh), −5.9% (int), +1.7% (incoh)**.",
            ]),
            ("**Cross-Check 2 — MC Embedding Line-Shape Template (§7.7):**", [
                "Slow coherent kaons produce asymmetric energy-loss & threshold skewness.",
                "Replacing the analytical Voigtian with the reconstructed MC *M*_{KK} template (floating scale + global shift) improves coherent χ^{2}/ndf (`34.9/35` vs. `39.7/34`).",
                "Shifts integrated cross sections by **+1.3% (coh), −1.8% (int), −0.8% (incoh)** → **signal-shape systematic**.",
            ]),
        ],
        font_size=10.2, sub_font_size=9.5, space_after=3.8, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 4.72, CONTENT_Y, 7.71, 6.08,
        [
            ("yield_cells_coh", "Coherent sideband-subtracted yield *S* in 3 × 4 (*y*, *p*_{T}) cells."),
            ("yield_pt_coh", "Coherent *p*_{T} bins: raw *W*_{win}, nominal *S*, and 1-D bin fit *S*_{win}^{fit}."),
            ("yield_pt_incoh", "Incoherent *p*_{T} bins: *W*_{win}, nominal *S*, and 1-D bin fit *S*_{win}^{fit}."),
            ("yield_template_coh", "Coherent peak: analytical Voigtian vs. MC embedding line-shape template."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 31: DATA EFFICIENCIES (1/6) — LONGITUDINAL VERTEX ACCEPTANCE EPS_VZ
    # =========================================================================
    s = new_slide(
        prs,
        "§8.1 · Data Corrections: Vertex Window ε_Vz",
        "Longitudinal Luminous-Diamond Calibration and Fiducial Efficiency ε_{Vz}",
        an_ref="AN §8.1, Eqs. (21–23), Tabs. 15–17",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "soding",
        eq_tag="Eq. (23)",
        note="Modified Söding fit (ρ⁰ + direct π⁺π⁻ B_{ππ} + ρ⁰–ω interference + remnant f_{p}) verifies 95.2% purity of in-time coherent π⁺π⁻ (χ²/ndf = 85.5/86).",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.18, 4.95, 4.90,
        title="From Inclusive Artifacts to Pure In-Time Diamond",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Inclusive 2-track diagnostics:** Uncut 2-track vertices reveal a **3.8 cm Be beam-pipe ring** (equal ULS/LS, flat in *z*) and a **±10 cm vertex-finder boundary box**, plus a broad out-of-time *V*_{z} plateau.",
            "**Pure in-time coherent π^{+}π^{-} sample:** `TofMult ≤ 6`, ≥1 TOF-matched pion, |*n*σ_{π}| < 3, *p*_{T}^{ππ} < 0.10 GeV/*c*, `0.60 < M_ππ < 0.95 GeV/c²` (56,788 ULS, 0.53% LS; Söding parameters match STAR PRC 96, 054904!).",
            "**Genuine double-Gaussian RHIC diamond:** Both pipe ring and pileup vanish; 4 fit variants (ULS vs. ULS−LS, with/without *V*_{r} < 3 cm) give stable core **σ_{1} = 18.5 cm** + genuine bunch tail **σ_{2} = 32.4 cm** (*w*_{2} ≈ 17%) centered at **−5.4 cm**.",
            "**Nominal result:** **ε_{Vz} = 0.960 ± 0.001** (either-side veto) and **0.959 ± 0.001** (both-sides veto), matching direct histogram counts within 0.001 and defining MC target *f*_{lum}(*z*).",
        ],
        font_size=10.0, space_after=3.4,
    )

    add_figure_grid(
        s, CONTENT_X + 5.12, CONTENT_Y + 1.18, 7.31, 4.90,
        [
            ("vz_vxvy_all", "Inclusive 2-track *V*_{x} vs. *V*_{y}: beam spot, 3.8 cm pipe ring & ±10 cm box."),
            ("vz_pion_mass_fit", "Modified Söding fit to in-time coherent ULS − LS *M*_{ππ} (95.2% purity)."),
            ("vz_pion_vz", "In-time coherent π^{+}π^{-} *V*_{z} distribution: zero out-of-time plateau."),
            ("vz_pion_fit_vr3_sub", "Double-Gaussian fit to in-time ULS − LS *V*_{z} (ε_{Vz} = 0.960 ± 0.001)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 32: DATA EFFICIENCIES (2/6) — COHERENT BBC VETO EFFICIENCY
    # =========================================================================
    s = new_slide(
        prs,
        "§8.2 · Data Corrections: Coherent ε_BBC",
        "Coherent BBC Veto Signal Survival Efficiency (ε_{BBC}^{coh} = 0.826 ± 0.004)",
        an_ref="AN §8.2, Tab. 18",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.25, 6.08,
        title="Disjoint Modified Söding Calibration Without TofMult Bias",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Unbiased baseline:** Remove the BBC veto *and* drop `TofMult ≤ 6` (since high TOF multiplicity correlates with BBC hits), keeping ≥1 TOF match, 2-track vertex, |*n*σ_{π}| < 3, *p*_{T}^{ππ} < 0.10 GeV/*c* (LS/ULS stays tiny at 1.0%).",
            "**Statistically disjoint Söding fits:** Fit **passing** and **rejected** ULS − LS spectra separately (`χ²/ndf = 85/86` and `87/86`) and compute **ε_{BBC} = Y_{pass} / (Y_{pass} + Y_{rej})**.",
            "**Direct proof of self-veto:** The *rejected* spectrum (`11,722 ± 315` signal pairs vs. `55,730 ± 722` passing) exhibits the exact same ρ^{0} peak and **ρ^{0}–ω interference dip at 0.78 GeV/*c*^{2}**!",
            ("**Cross-checks & flat kinematics:**", [
                "**Nominal Söding (excl. *f*_{p}):** **0.826 ± 0.004** (0.5% syst)",
                "Isolated ρ^{0} BW integral: **0.823 ± 0.006**",
                "Raw ULS − LS count: **0.817 ± 0.001** (0.009 lower as veto cuts *f*_{p})",
                "Flat across *M*_{ππ} (χ^{2} = 8.4/7) and *y*_{ππ} (χ^{2} = 2.4/8)",
                "**In-situ coherent φ → K^{+}K^{-} check:** **0.84 ± 0.06**!",
            ]),
        ],
        font_size=10.2, sub_font_size=9.6, space_after=3.4,
    )

    add_figure_grid(
        s, CONTENT_X + 5.42, CONTENT_Y, 7.01, 6.08,
        [
            ("bbc_post_coh", "Coherent π^{+}π^{-} events *passing* the either-side BBC veto (55,730 ± 722)."),
            ("bbc_rej_coh", "Events *rejected* by the either-side veto: identical ρ^{0}–ω interference dip!"),
            ("bbc_compare_coh", "Before vs. after either-side BBC veto across yield definitions."),
            ("bbc_phi_pass_coh", "In-situ coherent φ → K^{+}K^{-} survival ratio (0.84 ± 0.06) vs. *p*_{T}."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 33: DATA EFFICIENCIES (3/6) — INCOHERENT BBC BREAKUP PHYSICS & CALIBRATION
    # =========================================================================
    s = new_slide(
        prs,
        "§8.3 · Data Corrections: Incoherent ε_BBC",
        "Physical Origin of High-p_{T} BBC Firing and Both-Sides Veto Calibration (ε_{BBC}^{incoh} = 0.955)",
        an_ref="AN §8.3.1–8.3.2, Tabs. 19–20",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.40, 3.65,
        title="Three Proofs That BBC Activity Comes from Target Breakup",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**1. Rate-independent:** Survival is completely flat vs. *R*_{ZDC} → **not** random overlapping beam pileup.",
            "**2. Same-side ZDC neutron correlation:** A BBC side fires **4× more often** (8% → 33%) when the *same-side* ZDC sees multi-neutrons (`ADC > 700`), with **zero** dependence on the *opposite-side* ZDC.",
            "**3. East × West independence:** Coincident East+West firing matches the product of single-side rates across all 3×3 ZDC classes (**3.76 ± 0.19% obs vs. 3.88% pred**; <0.1% hadronic excess!).",
        ],
        font_size=10.1, space_after=3.2, bullet_color=CRIMSON,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 3.78, 5.40, 2.30,
        headers=["BBC Treatment on Incoherent φ", "ε_{BBC}", "Corrected φ Yield"],
        rows=[
            ["**Both-sides veto (nominal)**", "**0.955 ± 0.018**", "**335 ± 21 ± 6**"],
            ["Either-side veto (incoh ρ^{0} ε)", "0.653 ± 0.032", "331 ± 25 ± 16"],
            ["No BBC veto applied", "1.000", "326 ± 20"],
            ["*Miscorrected with coherent 0.826*", "*0.826 (wrong)*", "*261 (−22% bias!)*"],
        ],
        col_weights=[1.9, 1.0, 1.2],
        font_size=9.5,
        highlight_rows={0},
    )

    add_figure_grid(
        s, CONTENT_X + 5.56, CONTENT_Y, 6.87, 6.08,
        [
            ("bbc_vs_pt", "ρ^{0} survival vs. *p*_{T}: either-side drops to 52%, both-sides stays >95%."),
            ("bbc_vs_rate", "Flat survival vs. *R*_{ZDC} rules out random beam pileup."),
            ("bbc_vs_zdc_incoh", "Incoherent ρ^{0}: BBC firing rises 4× with same-side ZDC neutrons (filled)."),
            ("bbc_product", "Observed East+West coincidence equals independent single-side product."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 34: DATA EFFICIENCIES (4/6) — INCOH RHO CONTINUUM & INTERMEDIATE BBC
    # =========================================================================
    s = new_slide(
        prs,
        "§8.3.3 & §8.4 · Continuum Diagnosis & Intermediate ε_BBC",
        "Multi-Pion Origin of Incoherent ρ^{0} Continuum and Intermediate BBC Calibration (ε_{BBC}^{int} = 0.975)",
        an_ref="AN §8.3.3, §8.4 (pp. 53–55)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.40, 3.30,
        title="What Is the 35–39% Continuum f_{p} Under Incoherent ρ^{0}?",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Partially reconstructed multi-pion photoproduction** (e.g. γN → π^{+}π^{+}π^{-}π^{-}X with 2 tracks in TPC):",
            "**2:1 ULS:LS combinatorics:** LS/ULS jumps from 0.3% (coh) to **22–26%** above 0.4 GeV/*c*, predicting ~28% unsubtracted ULS − LS continuum (matching fitted 35–39% *f*_{p}).",
            "**Not PID or pileup:** Unchanged under |*n*σ_{π}| < 1.5 or 2 TOF matches; LS coincident BBC rate (7.9% vs. 9.0% product) confirms 1-sided γN origin.",
            "**Zero impact on φ → K^{+}K^{-}:** φ is 35× narrower (4.25 vs. 150 MeV/*c*^{2}) with 2 kaons (only 2.2% LS), and *M*_{KK} sidebands subtract all smooth backgrounds.",
        ],
        font_size=9.9, space_after=2.8, bullet_color=CRIMSON,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.42, 5.40, 2.66,
        title="Intermediate Region Both-Sides Veto (0.10 < p_{T} ≤ 0.30)",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "Disjoint modified Söding fits (`|y_ππ| < 0.5`, ≥1 TOF match): **Y_{pass} = 11,718 ± 811** vs. **Y_{rej} = 302 ± 332**.",
            "Yields **ε_{BBC}^{int} = 0.975 ± 0.027** (2.76% syst), confirmed by isolated ρ^{0} BW (**0.980 ± 0.033**) and ULS − LS counts (**0.975 ± 0.002**).",
            "Sparse rejected counts push Γ_{ρ} to its 220 MeV/*c*^{2} limit without biasing the integrated signal yield.",
        ],
        font_size=10.0, space_after=3.0, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.56, CONTENT_Y, 6.87, 6.08,
        [
            ("bbc_rho_mass_incoh", "Incoherent π^{+}π^{-} ULS, LS, and ULS − LS spectra without BBC veto."),
            ("bbc_rho_ls", "LS/ULS and low-mass/peak ratios climbing sharply across *p*_{T} > 0.15 GeV/*c*."),
            ("bbc_int_pass", "Intermediate π^{+}π^{-} events passing the both-sides BBC veto (11,718 ± 811)."),
            ("bbc_int_fail", "Intermediate π^{+}π^{-} events failing the both-sides BBC veto (302 ± 332)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 35: DATA EFFICIENCIES (5/6) — KAON PID EFFICIENCY
    # =========================================================================
    s = new_slide(
        prs,
        "§8.5 · Data Corrections: Kaon PID",
        "100% Data-Driven Kaon PID Calibration: Coherent Gap Bound & 17.4M TOF Donor Map",
        an_ref="AN §8.5.1–8.5.2, Eqs. (24–25)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.35, 2.85,
        title="Coherent Region: Direct In-Situ Gap Count",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Zero reliance on MC d*E*/d*x*:** No simulated d*E*/d*x* cut is ever applied.",
            "**Empty boundary gap:** Removing χ^{2}_{KK} ≤ 15 in coherent data leaves **54** pairs at ≤15, **0 pairs anywhere in 15 < χ^{2}_{KK} ≤ 60** (vs. 1.0 expected background), and 6 background pairs at >60.",
            "**Result:** **ε_{PID}^{coh} = 1.00_{−0.02}** (68% CL binomial bound 0.979 → **+2.0%/−0.0% syst**), confirmed by 2-dof χ^{2} fit (**0.999**) and donor transfer (**0.990**).",
        ],
        font_size=10.1, space_after=3.0,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 2.98, 5.35, 3.10,
        title="Intermediate & Incoherent: 2-D TOF-Kaon Donor Map w_{PID}",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**17.4M pure TOF kaons** from 60–80% peripheral `zdcmb` events (`0.22 < m² < 0.28`, *N*_{hits} ≥ 20, identical *n*σ_{K} mean/width/tails to 70–80% within 0.003; low-*p* π mismatches >8σ away cleaned).",
            "**2-D pair lookup *P*(*p*_{1}, *p*_{2}):** 10,000 random 2-track draws per `(10 MeV/c × 10 MeV/c)` cell testing `χ²_KK ≤ 10 & χ²_ππ ≥ 15` (clamped below 0.17 GeV/*c* for 4.7% soft daughters).",
            "**Per-pair MC weight *w*_{PID} = *P*(*p*_{K+}, *p*_{K−}):** Effective pair efficiency is **0.987 & 0.989** (int bins) and **0.991** (incoh); rebuilt under every cut variation!",
        ],
        font_size=9.9, space_after=2.8, bullet_color=CRIMSON,
    )

    add_figure_grid(
        s, CONTENT_X + 5.52, CONTENT_Y, 6.91, 6.08,
        [
            ("pid_coh_gap", "Coherent χ^{2}_{KK} without PID cut: 54 pass ≤15, 0 in shaded gap 15–60."),
            ("pid_coh_fit", "Coherent χ^{2}_{KK} fitted with scaled 2-dof χ^{2} + background (ε = 0.999)."),
            ("pid_map", "2-D TOF-kaon donor survival map *P*(*p*_{1}, *p*_{2}) (scale 0.95–1.00)."),
            ("pid_eff_pt", "Effective incoherent pair PID efficiency across *p*_{T} (mean 0.991)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 36: DATA EFFICIENCIES (6/6) — EXCLUSIVITY SCALE FACTOR F_NPRIM
    # =========================================================================
    s = new_slide(
        prs,
        "§8.6 · Data Corrections: Exclusivity f_Nprim",
        "Exclusivity Multiplicity Scale Factor f_{Nprim} and Why Coherent ρ^{0} Anchors All Regions",
        an_ref="AN §8.6, Eq. (26) (pp. 58–60)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 0.98,
        "fnprim",
        eq_tag="Eq. (26)",
        note="Corrects only the small residual extra-track occupancy difference between zdcmb physics frames and zero-bias embedding frames.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.10, 5.50, 4.98,
        title="Data vs. Zero-Bias Embedding Loss & Reference Proof",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_styled_table(
        s, ix, iy + 0.02, iw, 1.65,
        headers=["Region", "1 − ℓ_{data} (Coh ρ^{0})", "1 − ℓ_{emb} (ZB MC)", "**f_{Nprim}**"],
        rows=[
            ["**Coherent**", "0.8592 (14.08%)", "0.8731 (12.69%)", "**0.984** (+1.6%)"],
            ["**Intermediate**", "0.8592 (14.08%)", "0.8692 (13.08%)", "**0.989** (+1.2%)"],
            ["**Incoherent**", "0.8592 (14.08%)", "0.8637 (13.63%)", "**0.995** (+0.5%)"],
        ],
        col_weights=[1.15, 1.35, 1.35, 1.15],
        font_size=9.1,
    )
    add_bullets(
        s, ix, iy + 1.76, iw, ih - 1.78,
        [
            "**Why coherent ρ^{0} measures pure out-of-time pileup:** Extra vertices sit randomly across the entire TPC (**RMS(Δz) = 112 cm** vs. 28 cm same-crossing), and extra in-time TOF hits stay **flat at 0.3–0.5** even when ≥5 extra TPC tracks appear!",
            "**Why incoherent ρ^{0} (ℓ = 20.5%) must NOT be used:** Its extra 6.5% loss exhibits a **linear rise in extra in-time TOF hits (0.5 → 7)** — proving those are inelastic *in-time* multi-track γN events excluded by our exclusive TPC definition.",
            "**End-to-end check:** Dropping *N*_{prim} = 2 entirely assigns a **4.1% common scale systematic** (§11.3).",
        ],
        font_size=9.5, space_after=2.6,
    )

    add_figure_grid(
        s, CONTENT_X + 5.66, CONTENT_Y + 1.10, 6.77, 4.98,
        [
            ("nprim_compare", "0, 1–4, and ≥5 extra-track fractions in coherent ρ^{0} data vs. φ embeddings."),
            ("nprim_dz", "Wide Δ*z* separation (RMS 112 cm) between signal and extra vertices."),
            ("nprim_tof_profile", "Mean extra in-time TOF hits vs. extra TPC tracks: flat in coh ρ^{0}, linear in incoh ρ^{0}!"),
            ("nprim_extra_coh", "Extra primary tracks (*N*_{prim} − 2) in in-time coherent ρ^{0} events."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 37: MC EMBEDDING (1/9) — PRODUCTION CHAIN & COMPOSITE WEIGHTS
    # =========================================================================
    s = new_slide(
        prs,
        "§9.1 · MC Embedding: Generation",
        "Zero-Bias MC Embedding Chain (64.9M Events) and Composite Weight Architecture",
        an_ref="AN §9.1, Eq. (27), Tab. 21",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.08,
        "mc_weight",
        eq_tag="Eq. (27)",
        note="Truth weights w(r, R_{ZDC}), w_{Vz}(z_{gen}), and w_{pT}(p_{T}^{gen}) multiply both numerator & denominator; w_{PID} multiplies selected numerator pairs (p_{T} > 0.10).",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.20, 6.45, 4.88,
        title="Six-Stage Starsim + Zero-Bias ADC Mixing Pipeline",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**1. Flat parent kinematics + truncated BW:** Uniform in *p*_{T}^{gen} (`[0, 0.15]` coh; `[0, 1.00] GeV/c` wide-range), *y*^{gen} ∈ `[−0.55, 0.55]`, and φ; relativistic BW over **2m_{K} ≤ m ≤ m_{φ} + 5Γ_{φ} = 1.0407 GeV/c²**.",
            "**2. Two-width *V*_{z} production:** Centered at `(−0.33, −0.36, −5.45) cm`; ~45% generated with σ_{z} = 18.6 cm (core) + ~55% with σ_{z} = 40.0 cm (high tail stats before reweighting).",
            "**3. Polarized SCHC decay:** Transverse vector-meson polarization **dN/d(cos θ) = (3/4)(1 − cos²θ)** along beam axis in φ rest frame.",
            "**4. GEANT3 (`y2019a`) + `TpcRS`:** Models kaon d*E*/d*x* loss, multiple scattering, hadronic interactions, in-flight K^{±} decays, and pad electronics.",
            "**5. `StTpcMixerMaker` + `P2019a`:** Mixes simulated pad ADCs into **real Run-19 Au+Au zero-bias TPC frames** (`DbV20231208`), embedding real noise, dead sectors & pileup vertices.",
            "**6. Truth matching (`idTruth`):** Both selected primary tracks must match the generated K^{+} and K^{-}; **no simulated d*E*/d*x* cut applied**.",
        ],
        font_size=10.0, space_after=3.0,
    )

    add_styled_table(
        s, CONTENT_X + 6.62, CONTENT_Y + 1.20, 5.81, 1.88,
        headers=["Embedding Set", "*p*_{T}^{gen} [GeV/*c*]", "Generated", "Selected Pairs"],
        rows=[
            ["**Coherent set**", "0 – 0.15", "32.6M (14.8+17.8M)", "**137k** (coherent)"],
            ["**Wide-range**", "0 – 1.00", "32.3M (14.7+17.6M)", "**123k** (int) / **3.6M** (incoh)"],
        ],
        col_weights=[1.25, 1.0, 1.5, 1.55],
        font_size=9.5,
    )
    add_figure_panel(
        s, CONTENT_X + 6.62, CONTENT_Y + 3.20, 5.81, 2.88,
        "mc_decay_coh",
        caption="Generator truth verification: rest-frame cos θ matches (3/4)(1 − cos^{2}θ) across all *p*_{T}^{gen} slices.",
    )

    # =========================================================================
    # SLIDE 38: MC EMBEDDING (2/9) — EVENT ENVIRONMENT REWEIGHTING
    # =========================================================================
    s = new_slide(
        prs,
        "§9.2 · MC Embedding: Event Reweighting",
        "Aligning Zero-Bias Background Frames and Collision Vertices: w(r, R_{ZDC}) and w_{Vz}(z_{gen})",
        an_ref="AN §9.2.1–9.2.2, Tab. 22",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.35, 6.08,
        title="Why Both Event-Environment Weights Are Essential",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**1. 2-D Run × ZDC Rate Weight *w*(*r*, *R*_{ZDC}):**", [
                "`zdcmb` triggers scale with luminosity (∝ *R*_{ZDC}), whereas zero-bias frames are clocked uniformly in wall time — oversampling quiet end-of-fill periods.",
                "Because efficiency drops **11% (coh) and 9% (incoh)** from 1.2 → 5.2 kHz (extra pileup tracks failing *N*_{prim} = 2), unweighted ZB frames overestimate efficiency by +0.76%.",
                "`StTpcMixerMaker` sets header `runId = 1`, so true run *r* is recovered uniquely from `(fill, ZDC scalers)` (bad runs get *w* = 0).",
                "2-D `(run × 100 Hz)` weighting closes rate/fill/run *identically* (*n*_{eff} = 0.84*N*) and cuts uncalibrated **East/West singles misplacement from 8–10% → 1.4%**!",
            ]),
            ("**2. Continuous Mixture Vertex Weight *w*_{Vz}(*z*_{gen}):**", [
                "Coherent efficiency drops **~40%** from TPC center (`0.87%`) to ±45 cm edges (`0.52%`) as soft kaons exit endcaps.",
                "Reweighting `g_MC = 0.45 G(18.6) + 0.55 G(40.0)` to data *f*_{lum}(*z*) avoids tail weight spikes (*n*_{eff} = 0.965*N*, closure <0.8%).",
            ]),
        ],
        font_size=9.9, sub_font_size=9.4, space_after=3.2,
    )

    add_figure_grid(
        s, CONTENT_X + 5.52, CONTENT_Y, 6.91, 6.08,
        [
            ("mc_weight_map", "2-D event weight map *w*(*r*, *R*_{ZDC}) across the 35 good runs × 100 Hz slices."),
            ("mc_eff_rate_coh", "Coherent MC efficiency vs. *R*_{ZDC} (−11% drop from 1.2 to 5.2 kHz)."),
            ("mc_vz_weight", "Generated 18.6 + 40 cm *V*_{z} mixture reweighted to in-time di-pion *f*_{lum}(*z*)."),
            ("mc_eff_vz_coh", "Coherent MC efficiency vs. *z*_{gen} (~40% drop toward ±45 cm edges)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 39: MC EMBEDDING (3/9) — VALIDATION OF MASS SHIFT & RESOLUTION
    # =========================================================================
    s = new_slide(
        prs,
        "§9.3.1 · MC Validation (1/2): Mass Peak",
        "Direct Validation of Near-Threshold Kaon Energy Loss and Momentum Resolution on M_{KK}",
        an_ref="AN §9.3.1 (pp. 66–67)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.25, 6.08,
        title="How Two Competing Effects Sculpt the Coherent Peak",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Crucial test of the ~0.8% coherent efficiency:** Near 127 MeV/*c*, tiny errors in GEANT material budget or turn-on momentum would shift and distort the reconstructed φ peak!",
            ("**1. Threshold acceptance bias (+4.3 MeV/*c*^{2}):**", [
                "Tracking efficiency rises steeply with daughter momentum, preferentially selecting decays from the upper half of the natural φ Breit-Wigner (`1019.2 → 1023.5 MeV/c²` mean truth mass).",
            ]),
            ("**2. Beam-pipe & inner-TPC ionization loss (−5.4 MeV/*c*^{2}):**", [
                "Slow kaons lose energy before entering active gas (`M_rec − m_gen = −5.4 MeV/c²`, RMS `4.1 MeV/c²`).",
            ]),
            ("**Net MC prediction = 1018.1 MeV/*c*^{2} — spot-on with data (1018.1 ± 1.6 MeV/*c*^{2})!**", [
                "Template fit free offset: **+0.8^{+1.0}_{−1.1} MeV/c²** (coh) and **+0.2 ± 0.2 MeV/c²** (incoh).",
                "Extra Gaussian smearing scan increases −2 ln *L* monotonically from **σ_{extra} = 0** (no underestimated resolution).",
            ]),
        ],
        font_size=10.1, sub_font_size=9.5, space_after=3.4, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.42, CONTENT_Y, 7.01, 6.08,
        [
            ("mc_mass_reco_coh", "Coherent MC: high-mass truth selection (+4.3) + energy loss (−5.4) → 1018.1 MeV/*c*^{2}."),
            ("mc_mass_shift_coh", "Coherent MC reconstructed minus generated mass (mean −5.4, RMS 4.1 MeV/*c*^{2})."),
            ("mc_template_fit_coh", "Coherent data fitted with MC mass template (χ^{2}/ndf = 34.9/35 vs. 39.7/34 Voigtian)."),
            ("mc_smear_coh", "Profile likelihood Δ(−2 ln *L*) vs. extra Gaussian smearing σ_{extra} (minimum at 0)."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 40: MC EMBEDDING (4/9) — VALIDATION OF TRACKS, HITS, VR & VZ
    # =========================================================================
    s = new_slide(
        prs,
        "§9.3.2 · MC Validation (2/2): Kinematics & Vertex",
        "Data-to-Embedding Agreement Across Daughter Kinematics, TPC Hits, V_{r}, and V_{z}",
        an_ref="AN §9.3.2 (pp. 68–70)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.15, 6.08,
        title="Quantitative Post-Selection Validation Summary",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Daughter *p*_{T} & η:** Single-kaon *p*_{T} matches closely (`χ²/ndf = 8.5/9` coh, `24.0/17` incoh), as does incoherent η (`7.2/18`; coherent η `27.5/18` reflects a 1.6σ *y* > 0 count fluctuation).",
            "**TPC fit points (*N*_{fit}) & empty 15–19 tail:** Shapes agree (9.2/18 coh, 30.7/27 incoh) within a ~1.5-hit mean offset (33.1 vs. 31.6). Lowering the cut to *N*_{hits} ≥ 15 adds **0 data pairs** in 15 ≤ *N*_{hits} ≤ 19 (0.03% in MC) → post-vertex *N*_{hits} ≥ 20 efficiency is **>99.9%**!",
            "**Uncut radial vertex *V*_{r}:** Sideband-subtracted data match MC in 3 < *V*_{r} ≤ 5 cm (17 ± 6% vs. 15.9% coh; 6.1 ± 1.3% vs. 5.3% incoh) and in 5–10 cm (2.2% vs. 2.2% incoh) — zero beam-pipe contamination.",
            "**Post-selection *R*_{ZDC} & *V*_{z}:** Selected MC pairs reproduce data *R*_{ZDC} (`3.09` vs. `3.07 ± 0.03 kHz`) and reconstructed *V*_{z} (`24.6/17` coh, `19.2/17` incoh), jointly validating pileup weights and simulated *V*_{z} efficiency!",
        ],
        font_size=10.1, space_after=3.8, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.32, CONTENT_Y, 7.11, 6.08,
        [
            ("mc_kaon_pt_coh", "Coherent single-kaon *p*_{T}: data vs. weighted MC (χ^{2}/ndf = 8.5/9)."),
            ("mc_minhits_coh", "Smaller daughter *N*_{hits} down to 15: zero pairs in 15–19 tail!"),
            ("mc_vr_coh", "Sideband-subtracted uncut coherent *V*_{r} vs. weighted MC."),
            ("mc_vz_selected_coh", "Reconstructed *V*_{z} of selected coherent candidates vs. weighted MC."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 41: MC EMBEDDING (5/9) — GENERATED PT PRIORS & PROJECTION PHYSICS
    # =========================================================================
    s = new_slide(
        prs,
        "§9.4 · MC Embedding: Kinematic Priors",
        "Data-Driven Generated-p_{T} Priors Across All Three Regions and Projection Sensitivity",
        an_ref="AN §9.4.1–9.4.4, Eqs. (28–30)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.00,
        "coh_pt_prior",
        eq_tag="Eqs. (28, 30)",
        note="Coherent nuclear slope + 2-source interference from Run-19 ρ⁰; Intermediate uses non-circular frozen 11-point outer fit D₁₁(t); Incoherent uses φ data e^{−bp_T²}.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.12, 5.35, 4.96,
        title="Region-by-Region w_{pT}(p_{T}^{gen}) & Rapidity Treatment",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Coherent (universal Au form factor from Run-19 ρ^{0}):** Fitted on TOF-matched coherent ρ^{0} (`|y_ππ| < 0.5`), giving **b = 410.6 ± 4.6 (GeV/c)^{−2}, c = 0.914, s = 20.5 MeV/c**. Direct χ^{2} scan on coherent φ gives **b = 385^{+96}_{−86}** (consistent; used as prior systematic; flat *p*_{T} disfavored at `21.3/9`).",
            "**Incoherent (meson-size dependent → directly from φ data):** Small *s*s̄ dipole has flatter slope than ρ^{0}; scanning 320 φ pairs gives **b = 3.39 ± 0.32 (GeV/c)^{−2}** (`χ²/ndf = 1.6/5` vs. `49.4/6` flat; `3.08, 3.71` bounds define prior systematic).",
            "**Intermediate (non-circular frozen 11-point fit *D*_{11}):** Fitted *only* to the 4 coherent + 7 incoherent outer points (*R*_{WS} = 7.204 fm, *b* = 3.395); frozen during the 13-point fit! Dipole *D*_{11} (*Q*_{0}^{2} = 0.791) gives the systematic.",
            "**Why *w*_{pT} affects *y* bins (±2.9%) but not *p*_{T} bins (<0.5%):** Each *y* bin integrates across the 4× incoherent *p*_{T} efficiency climb (`9.4% → 38.2%`)! Measured dσ/d*y* is flat (`w_y ≡ 1`).",
        ],
        font_size=9.7, space_after=2.8,
    )

    add_figure_grid(
        s, CONTENT_X + 5.52, CONTENT_Y + 1.12, 6.91, 4.96,
        [
            ("mc_rho_pt", "In-time coherent ρ^{0} *p*_{T} fit: *b* = 410.6, *c* = 0.914, *s* = 20.5 MeV/*c*."),
            ("mc_coh_check", "Coherent φ in 10 MeV/*c* bins vs. ρ^{0} prior, φ-scan, STARlight & flat."),
            ("mc_incoh_check", "Incoherent φ data vs. fitted *b* = 3.39 (GeV/*c*)^{−2} and flat *p*_{T}^{gen}."),
            ("mc_prior_int", "Frozen 11-point reference prior *D*_{11} across 0.10 < *p*_{T} ≤ 0.30 GeV/*c*."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 42: MC EMBEDDING (6/9) — ACCEPTANCE × EFFICIENCY & POLARIZATION
    # =========================================================================
    s = new_slide(
        prs,
        "§9.5 · MC Embedding: Acceptance & Efficiency",
        "Acceptance × Efficiency Anatomy (0.80% → 21.1%), Rapidity Dip, and SCHC Polarization",
        an_ref="AN §9.5, Tabs. 23–24",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 5.25, 2.82,
        headers=["Sequential MC Stage", "Coherent", "Incoherent"],
        rows=[
            ["**Both kaons reconstructed**", "**1.00%**", "**27.35%**"],
            ["2-track signal vertex", "95.1%", "95.3%"],
            ["Whole-event *N*_{prim} = 2 (ZB)", "87.5%", "86.6%"],
            ["BBC veto + *N*_{hits} + *V*_{z}, *V*_{r}", "96.5%", "97.6%"],
            ["(*y*, *p*_{T}), *M*_{KK} window & *w*_{PID}", "98.7%", "95.9%"],
            ["**Combined MC ε_{MC}**", "**0.795%**", "**21.12%**"],
        ],
        col_weights=[2.35, 0.85, 0.9],
        font_size=9.0,
        highlight_rows={0, 5},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 2.90, 5.25, 3.18,
        title="Physical Drivers of the Acceptance Curves",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Coherent *y* dip & Eastward asymmetry:** At *y* ≈ 0, *p* ≈ 127 MeV/*c* curls before 20 rows (`0.51%` in |*y*| < 0.25 vs. `0.99%` & `1.22%` at |*y*| > 0.25 where longitudinal boost adds momentum). The 23% *y* > 0 excess comes from *V*_{z} ≈ −5.4 cm path length — matching raw data (`χ²/ndf = 2.4/2` for flat truth *y*!).",
            "**Incoherent *p*_{T} climb:** Rises **4×** (`9.42% → 38.23%`) across 0.30–0.90 GeV/*c*, flat at ~21.3% vs. *y* (int bins: `0.97%` & `3.35%` true eff.).",
            "**SCHC sin^{2}θ sensitivity:** Coherent acceptance vanishes at **|cos θ| > 0.6**; unpolarized decay would raise σ_{coh} by ~40% (incoherent varies only 20.7–24.2%).",
        ],
        font_size=9.6, space_after=2.6,
    )

    add_figure_grid(
        s, CONTENT_X + 5.42, CONTENT_Y, 7.01, 6.08,
        [
            ("mc_eff_pt_coh", "Coherent ε vs. *p*_{T} (1.08% → 0.69% as daughter momentum splits unevenly)."),
            ("mc_eff_y_coh", "Coherent ε vs. *y* (0.51% central dip; 1.22% vs. 0.99% forward-backward shift)."),
            ("mc_eff_pt_incoh", "Incoherent ε vs. *p*_{T} climbing 4× from 9.4% to 38.2% (with & without *w*_{PID})."),
            ("mc_eff_costheta_coh", "Coherent ε vs. rest-frame |cos θ|: peaks at 1.9% and vanishes above 0.6."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 43: MC EMBEDDING (7/9) — RESOLUTION, MIGRATION & UNFOLDING CHOICE
    # =========================================================================
    s = new_slide(
        prs,
        "§9.6.1–9.6.2, §9.6.8–9.6.9 · Migration & Unfolding",
        "Bin-to-Bin Migration Anatomy and Region-Adapted Correction Strategy",
        an_ref="AN §9.6, Eqs. (32–33), Tabs. 25, 28",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "dagostini",
        eq_tag="Eqs. (32–33)",
        note="Iterative Bayesian (D'Agostini) unfolding with overflow guard bins, multiplicative orthogonal feed-in trimming, and analytical Jacobian covariance.",
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 1.18, 5.45, 2.40,
        headers=["Region / Spectrum", "Stay in Gen. Bin", "Bin Purity", "Nominal Correction"],
        rows=[
            ["**Coherent *p*_{T}** (4 bins)", "46 – 72%", "**45 – 65%**", "**1-D Unfolding (3 iter.)**"],
            ["**Coherent *y*** (3 bins)", "88 – 100%", "99%, **72%**, 99%", "**1-D Unfolding (3 iter.)**"],
            ["**Intermediate *p*_{T}** (2 bins)", "99%, 92%", "80% (feed-down)", "**1-D Unfolding (1 iter., 2×4)**"],
            ["**Incoherent *p*_{T}, *y***", "**87 – 99%**", "**88 – 98%**", "**1-D Bin-by-Bin (S / ε_{bin})**"],
        ],
        col_weights=[1.55, 1.05, 1.05, 1.55],
        font_size=9.2,
        highlight_rows={0, 2, 3},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.70, 5.45, 2.38,
        title="Why Each Region Requires Its Specific Scheme",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Coherent:** ~12 MeV/*c* *p*_{T} resolution in 15–35 MeV/*c* bins gives **35–55% migration**; 2× higher outer-*y* eff feeds **28%** of central-*y* pairs!",
            "**Intermediate (`2×4`):** ~20% of `(0.20, 0.30]` feeds down from *p*_{T} > 0.30; 1-iter unfolding with frozen *D*_{11} prior removes feed-down.",
            "**Incoherent:** 3-iter unfolding agrees within ≤1.6% in *p*_{T} (0.1% integral); 1-D bin-by-bin avoids correlations. *(−10.46% 2-D cell shift in 0.3 < y < 0.5 reflects low S = 5.44 in 9.4%-eff lowest-p_{T} cell; kept in syst.)*",
        ],
        font_size=9.1, space_after=2.2, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.62, CONTENT_Y + 1.18, 6.81, 4.90,
        [
            ("mc_mig_pt_coh", "Coherent *p*_{T} migration matrix (46–72% diagonal retention)."),
            ("mc_mig_pt_incoh", "Incoherent *p*_{T} migration matrix (87–99% diagonal retention)."),
            ("mc_resp_int", "Intermediate 2 × 4 response matrix *R*_{ij} (including guard bins)."),
            ("mc_ratio_y_incoh", "Incoherent *y*: 1-D unfolding agrees to 0.05%; 2-D cell shift −10.46% in last bin."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    # =========================================================================
    # SLIDE 44: MC EMBEDDING (8/9) — CLOSURE, ITERATIONS & 10,000 POISSON TOYS
    # =========================================================================
    s = new_slide(
        prs,
        "§9.6.3–9.6.6 · Unfolding Validation",
        "Unfolding Iteration Optimization, Split-Sample Closure, and 10,000-Toy Proof at 39 Pairs",
        an_ref="AN §9.6.3–9.6.6, Tabs. 26–27",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.25, 6.08,
        title="Rigorous Low-Statistics Unfolding Proofs",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Why *k* = 3 iterations in coherent:**", [
                "**Stress test (*b* = 385 truth unfolded with *b* = 411 response):** Last-bin bias drops from `−3.9%` (*k*=1) → `−1.7%` (*k*=2) → **`−0.7%` (*k*=3)**.",
                "**Direct data prior test (*b* = 385 vs. 411):** Max bin shift drops from `3.5%` (*k*=1) → **`≤ 0.5%` (*k*=3)**, while avoiding the 40–80% statistical error blow-up at *k* = 10.",
            ]),
            "**Split-sample Half-A / Half-B closure:** Closes within **≤1.5%** (coherent), **≤2.3%** (intermediate *k*=1), and **≤1.1%** (incoherent).",
            ("**10,000 Poisson toys at observed 39 coherent pairs:**", [
                "Mean unfolded bias: **−0.2% to −0.7%** across coherent *p*_{T} bins (`≤1.8%` in *y*).",
                "Mean Jacobian error / ensemble RMS: **0.995 – 1.007**.",
                "Fixed-RMS pull widths: **0.99 – 1.01**; 1σ interval coverage: **66.6 – 68.4%** (`67.4–67.7%` in intermediate toys!).",
            ]),
            "**Refolding & correlations:** Refolded χ^{2} = `0.5` (4 *p*_{T} bins) & `0.0` (3 *y* bins); neighbor correlations (`+0.3` / `−0.3`) cancel within 2% in σ_{coh} (`+0.226` propagated in σ_{int}).",
        ],
        font_size=9.9, sub_font_size=9.3, space_after=3.2,
    )

    add_figure_grid(
        s, CONTENT_X + 5.42, CONTENT_Y, 7.01, 6.08,
        [
            ("mc_3B_pt_coh", "Coherent *p*_{T} stress test (*b* = 385 vs. 411): bias < 1% by *k* = 3."),
            ("mc_unfold_pt_coh", "Coherent d*N*/d*p*_{T}: 3-iter unfolding vs. 1-D & 2-D bin-by-bin."),
            ("mc_toys_cov_coh", "10,000 Poisson toys at 39 pairs: 68% CI coverage = 66.6–67.9%."),
            ("mc_unfold_int", "Intermediate d*N*/d*p*_{T}: 1-iter `2×4` unfolding vs. 1-D bin-by-bin."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 45: MC EMBEDDING (9/9) — TRANSPARENCY & SCOPE OF ASSUMPTIONS
    # =========================================================================
    s = new_slide(
        prs,
        "§9.7 · Simulation Transparency",
        "Audit of the ~0.8% Coherent Acceptance: What Is Proven in Data vs. External Assumptions",
        an_ref="AN §9.7, Tab. 29 (pp. 85–87)",
    )
    cards = [
        (
            "1 · Strictly Minimized Simulation Scope",
            ACCENT_BLUE,
            BLUE_TINT,
            [
                "**GEANT3 / `TpcRS` models ONLY:** geometric acceptance, near-threshold kaon helix tracking, 2-track Minuit vertexing, and momentum/mass resolution.",
                "**Bypassed or anchored to Run-19 data:** TPC d*E*/d*x* PID (`ε_PID`, `w_PID`), forward BBC breakup (`ε_BBC`), luminous diamond (`ε_Vz`, `w_Vz`), run×rate occupancy (`w(r, R_ZDC)`), and extra-track multiplicity (`ZB frames × f_Nprim`).",
            ],
        ),
        (
            "2 · Direct Experimental Validations in φ Data",
            FOREST,
            GREEN_TINT,
            [
                "**Energy loss & turn-on:** Coherent MC reproduces the net −1.4 MeV/*c*^{2} peak shift within **+0.8 ± 1.1 MeV/c²** with **σ_{extra} = 0**.",
                "**Acceptance gradients:** Corrected dσ/d*y* is flat and symmetric despite a **2.4× coherent *y*-efficiency jump** and **40% *V*_{z} drop**.",
                "**Harsh cut stability:** Raising *N*_{hits} to 25 (removing 40% of coherent pairs!) or dropping *N*_{prim} = 2 yields consistent cross sections.",
            ],
        ),
        (
            "3 · Imperfections Covered by Systematics",
            AMBER,
            WARM_BG,
            [
                "** Residual *N*_{prim} = 2 occupancy:** ~4-point difference when dropping *N*_{prim} = 2 on φ data → **4.1% common scale systematic**.",
                "**~1.5-hit mean *N*_{fit} offset:** Covered by *N*_{hits} ≥ 15 / ≥ 25 end-to-end variations (9.31% in top incoherent *p*_{T} bin).",
                "**Peak/window tails & migration:** Covered by narrow/wide mass windows, MC line-shape template, and 1-D/2-D/unfolding envelopes.",
            ],
        ),
        (
            "4 · Unmeasured External Inputs (Explicit Scope)",
            CRIMSON,
            RED_TINT,
            [
                "**Global STAR tracking scale** for 100–200 MeV/*c* iTPC kaons and **ZDC luminosity scale** (external publication systematics, §14.1).",
                "**SCHC sin^{2}θ decay polarization:** Unobservable at |cos θ| > 0.6 where coherent acceptance is zero; fixed by photoproduction physics.",
                "**Mass range definition:** Cross sections defined on `2m_K ≤ m ≤ m_φ + 5Γ_φ` without extrapolating the ~3.2% far off-shell tail.",
            ],
        ),
    ]
    cw = (CONTENT_W - 0.18) / 2.0
    ch = (CONTENT_H - 0.18) / 2.0
    for idx, (ctitle, ccol, _, cbul) in enumerate(cards):
        r, c = divmod(idx, 2)
        ix, iy, iw, ih = add_card(
            s, CONTENT_X + c * (cw + 0.18), CONTENT_Y + r * (ch + 0.18), cw, ch,
            title=ctitle, fill=SOFT_BG, accent_left=ccol, title_color=ccol, title_size=12.0,
        )
        add_bullets(s, ix, iy, iw, ih, cbul, font_size=10.6, space_after=4.0, bullet_color=ccol)
