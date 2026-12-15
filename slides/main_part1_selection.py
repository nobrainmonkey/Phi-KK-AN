#!/usr/bin/env python3
"""Main Deck Part 1 (Slides 1–22): Intro, Dataset, Event, Track/PID, and Candidate Selection."""

from __future__ import annotations

from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from pptx_theme import (
    ACCENT_BLUE,
    AMBER,
    BLUE_TINT,
    BORDER_GRAY,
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
    SLIDE_H,
    SLIDE_W,
    SOFT_BG,
    TEAL,
    TEAL_TINT,
    TEXT_DARK,
    WARM_BG,
    WHITE,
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


def build_part1(prs) -> None:
    # =========================================================================
    # SLIDE 1: COVER SLIDE
    # =========================================================================
    s = prs.slides.add_slide(prs.slide_layouts[6])
    # Top navy banner
    banner = s.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(SLIDE_W), Inches(2.55)
    )
    banner.fill.solid()
    banner.fill.fore_color.rgb = NAVY
    banner.line.fill.background()

    stripe = s.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(0), Inches(2.55), Inches(SLIDE_W), Inches(0.07)
    )
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = ACCENT_BLUE
    stripe.line.fill.background()

    add_textbox(
        s,
        0.55,
        0.26,
        12.2,
        0.30,
        "**STAR COLLABORATION  ·  ANALYSIS NOTE COMPREHENSIVE REVIEW**",
        font_size=11.0,
        color=BLUE_TINT,
    )

    add_textbox(
        s,
        0.55,
        0.60,
        12.2,
        1.18,
        "**Coherent and Incoherent φ(1020) → K^{+}K^{-} Photoproduction\nin Ultra-Peripheral Au+Au Collisions at √*s*_{NN} = 200 GeV**",
        font_size=25.0,
        color=WHITE,
        line_spacing=1.12,
    )
    add_textbox(
        s,
        0.55,
        1.88,
        12.2,
        0.50,
        "**Xihe Han**   ·   Run-19 `SL23e` Production (`zdcmb` Trigger `700001`, *X*n*X*n Mutual Dissociation, Full iTPC Upgrade)",
        font_size=13.0,
        color=BLUE_TINT,
    )

    # Left column on cover: Executive summary & key highlights
    ix, iy, iw, ih = add_card(
        s,
        0.55,
        2.82,
        6.35,
        3.25,
        title="Measurement Scope & Headline Results (|y| < 0.5)",
        fill=SOFT_BG,
        accent_left=ACCENT_BLUE,
        title_size=13.0,
    )
    add_bullets(
        s,
        ix,
        iy,
        iw,
        ih,
        [
            "**First STAR UPC φ(1020) → K^{+}K^{-} cross-section measurement**, enabled by the Run-19 inner TPC upgrade (13 → 40 inner pad rows, tracking threshold down to *p*_{T} ~ 60 MeV/*c*).",
            "**Three contiguous pair-*p*_{T} regimes** (13 differential *p*_{T} / *p*_{T}^{2} bins + *y* spectra):",
            (
                "**Integrated mid-rapidity cross sections (*X*n*X*n breakup):**",
                [
                    "**Coherent** (*p*_{T} ≤ 0.10 GeV/*c*):  **1.006 ± 0.168 (stat) ^{+0.078}/_{−0.077} (syst) mb**",
                    "**Intermediate** (0.10 < *p*_{T} ≤ 0.30 GeV/*c*):  **0.1476 ± 0.0473 (stat) ± 0.0175 (syst) mb**",
                    "**Incoherent** (0.30 < *p*_{T} < 0.90 GeV/*c*):  **0.263 ± 0.018 (stat) ± 0.020 (syst) mb**",
                ],
            ),
            "**Joint 13-point Woods-Saxon + nucleon fit:** *R*_{WS} = **6.98 ± 0.77 ± 0.79 fm**, *b* = **3.33 ± 0.29 ± 0.24 (GeV/*c*)^{−2}**; compared with **bSat** color-dipole predictions at *W*_{γN} = 14.3 GeV.",
        ],
        font_size=9.9,
        sub_font_size=9.3,
        space_after=2.4,
    )

    # Bottom KPI strip on left
    add_kpi_cards(
        s,
        0.55,
        6.16,
        6.35,
        1.02,
        [
            ("Good-Run Luminosity", "12.68 μb⁻¹", "35 runs · 138.4M zdcmb", ACCENT_BLUE),
            ("In-Time Signal Yields", "38.7 / 17.0 / 319.9", "Coh / Int / Incoh pairs", TEAL),
            ("Deck Structure", "60 Main + 30 Backup", "Complete AN §1–§14 & App. A–C", CRIMSON),
        ],
        gap=0.12,
    )

    # Right panel on cover: Hero 13-point dsigma/dpT^2 figure
    add_figure_panel(
        s,
        7.08,
        2.82,
        5.70,
        4.36,
        "final_dpt2_log",
        caption="Measured dσ/d*p*_{T}^{2} across all 13 bins with 13-point Woods-Saxon + exponential fit.",
        caption_size=9.5,
    )

    # =========================================================================
    # SLIDE 2: ANALYSIS CHAIN & PRESENTATION ROADMAP
    # =========================================================================
    s = new_slide(
        prs,
        "§1 · Overview & Roadmap",
        "End-to-End Analysis Architecture and Review Roadmap",
        an_ref="AN §1.1 (pp. 3–4)",
    )
    cols = [
        (
            "Pillar I · Data, Pileup & Raw Yields",
            ACCENT_BLUE,
            BLUE_TINT,
            [
                ("**§2 Dataset & Trigger (Slides 7–9)**", [
                    "Run-19 Au+Au 200 GeV (`SL23e`), `zdcmb` (`700001`)",
                    "Database luminosity QA & 5 BES-II bad runs removed",
                ]),
                ("**§3 Event Selection (Slides 10–12)**", [
                    "Centered vertex window |*V*_{z} + 5 cm| ≤ 45 cm, *V*_{r} ≤ 5 cm",
                    "Region-adapted BBC veto (either-side vs. both-sides)",
                    "Whole-event TPC exclusivity (*N*_{prim} = 2)",
                ]),
                ("**§4 Tracks & d*E*/d*x* PID (Slides 13–16)**", [
                    "`StMinuitVertexFinder` (`MinTrack = 2`) & iTPC 40 rows",
                    "TOF-kaon *n*σ_{K}(*p*) recentering + in-situ UPC φ check",
                ]),
                ("**§5–§7 Candidates, Pileup & Yields (Slides 17–30)**", [
                    "Coherent (54), Intermediate (25), Incoherent (412) ULS",
                    "Per-pair ZDC+TOF timing weight *w* for 40 μs TPC pileup",
                    "Global sideband *R* = *B*_{win}/*B*_{out} + 1,000-trial bootstrap σ_{R}",
                ]),
            ],
        ),
        (
            "Pillar II · Data & Embedding Corrections",
            TEAL,
            TEAL_TINT,
            [
                ("**§8 Data-Driven Efficiencies (Slides 31–36)**", [
                    "**ε_{Vz} = 0.960 / 0.959**: in-time coherent π^{+}π^{-} diamond",
                    "**ε_{BBC} = 0.826 / 0.975 / 0.955**: disjoint Söding fits & breakup proof",
                    "**ε_{PID}**: in-situ gap 1.00_{−0.02} (coh) & 17.4M TOF donor map *w*_{PID}",
                    "**f_{Nprim} = 0.984 / 0.989 / 0.995**: data/MC extra-track ratio",
                ]),
                ("**§9 Zero-Bias MC Embedding (Slides 37–45)**", [
                    "64.9M embedded φ → K^{+}K^{-} events (`StTpcMixerMaker`)",
                    "2-D run×rate *w*(*r*, *R*_{ZDC}) & mixture *w*_{Vz}(*z*_{gen})",
                    "Near-threshold mass shift (−1.4 MeV/*c*^{2}) & track QA",
                    "Non-circular *p*_{T} priors (*ρ*^{0}, 11-pt *D*_{11}, *φ*) & sin^{2}θ",
                    "3-iter unfolding (coh), 1-iter `2×4` (int), 1-D (incoh)",
                    "Split-sample closure & 10,000 Poisson toys at 39 pairs",
                ]),
            ],
        ),
        (
            "Pillar III · Results, Systematics & Physics",
            CRIMSON,
            RED_TINT,
            [
                ("**§10 Cross Sections (Slides 46–49)**", [
                    "Integrated σ_{coh}, σ_{int}, σ_{incoh} & *y*-integral checks",
                    "Differential dσ/d*p*_{T}, dσ/d*y* & 13-pt dσ/d*p*_{T}^{2} tables",
                ]),
                ("**§11 Systematic Uncertainties (Slides 50–53)**", [
                    "Linear shared-σ_{R} correlation & `cuts.h` reruns",
                    "Barlow subset tests vs. full-difference envelopes",
                    "Budgets: +7.8/−7.7% (coh), 11.9% (int), 7.5% (incoh)",
                ]),
                ("**§12–§13 Joint 13-Pt Fit & bSat (Slides 54–58)**", [
                    "Woods-Saxon *F*_{WS}(*t*; *R*_{WS}) × interference + *e*^{−bt}",
                    "31 signed refits, overlap bounds & bSat (*X*n*X*n = 5.83)",
                ]),
                ("**§14 Summary, Open Items & Backups (59–90)**", [
                    "Open publication items + Appendices A, B, C (B1–B30)",
                ]),
            ],
        ),
    ]
    col_w = (CONTENT_W - 2 * 0.16) / 3.0
    for i, (ctitle, ccol, ctint, citems) in enumerate(cols):
        cx = CONTENT_X + i * (col_w + 0.16)
        ix, iy, iw, ih = add_card(
            s, cx, CONTENT_Y, col_w, 5.25, title=ctitle, fill=SOFT_BG, accent_left=ccol, title_color=ccol, title_size=12.0
        )
        add_bullets(s, ix, iy, iw, ih, citems, font_size=9.5, sub_font_size=8.8, space_after=2.2, bullet_color=ccol)

    # Bottom convention banner
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 5.36, CONTENT_W, 0.74, fill=WARM_BG, accent_left=AMBER, pad_y=0.06
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "**Notation Convention (identical to rewritten AN):** Unsubscripted *p*_{T}, *y*, and *M*_{KK} always denote K^{+}K^{-} pair quantities; "
        "single-track variables are written explicitly (*p*, track *p*_{T}, η); control di-pions use *p*_{T}^{ππ}, *y*_{ππ}, *M*_{ππ}. "
        "Disambiguated symbols: *R*_{ZDC} (ZDC rate), *R* = *B*_{win}/*B*_{out} (sideband ratio), *R*_{WS} (Woods-Saxon half-density radius), κ = √*t*/(ℏ*c*).",
        font_size=10.3, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # =========================================================================
    # SLIDE 3: PHYSICS OF UPC PHI PHOTOPRODUCTION & THREE PT REGIONS
    # =========================================================================
    s = new_slide(
        prs,
        "§1 · Physics Motivation",
        "Physics of UPC φ(1020) → K^{+}K^{-} Photoproduction & Three Pair-p_{T} Regimes",
        an_ref="AN §1, §5.1",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.75, 3.05,
        title="Dipole-Target Scattering in Ultra-Peripheral Au+Au (*b* > 2*R*_{Au})",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Quasi-real photon + Pomeron exchange:** Intense Lorentz-boosted EM field emits a quasi-real virtual photon that fluctuates into an *s*s̄ dipole and scatters elastically via color-singlet Pomeron exchange into a real φ(1020).",
            "**Mutual Coulomb dissociation (*X*n*X*n):** Additional soft photon exchanges excite Giant Dipole Resonances in *both* Au ions, emitting forward neutrons into East & West ZDCs (`zdcmb` trigger; no extrapolation to 0n channels).",
            "**Coherent regime** (*p*_{T} ≲ ℏ*c*/*R*_{Au} ≈ 30–60 MeV/*c*): Coherent coupling to the whole Au nucleus probes average spatial gluon density & nuclear shadowing.",
            "**Incoherent regime** (*p*_{T} ≳ 0.30 GeV/*c*): Dipole resolves a single nucleon, breaking up the target and probing event-by-event sub-nucleonic fluctuations.",
        ],
        font_size=11.3, space_after=4.0,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 3.18, 6.75, 2.90,
        headers=["Region", "Pair *p*_{T} [GeV/*c*]", "Bins", "Dominant Physics & Treatment"],
        rows=[
            ["**Coherent**", "*p*_{T} ≤ 0.10", "4 *p*_{T}, 3 *y*", "Coherent nuclear peak; either-side BBC veto; 3-iter unfolding"],
            ["**Intermediate**", "0.10 < *p*_{T} ≤ 0.30", "2 *p*_{T}", "Diffractive dip → incoherent transition (inclusive sum); 1-iter"],
            ["**Incoherent**", "0.30 < *p*_{T} < 0.90", "7 *p*_{T}, 5 *y*", "Nucleon scattering (dissociative kept); upper edge fixed by K/e d*E*/d*x*"],
        ],
        col_weights=[1.15, 1.25, 0.85, 2.65],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.CENTER, PP_ALIGN.CENTER, PP_ALIGN.LEFT],
        font_size=10.2,
    )

    add_figure_panel(
        s, CONTENT_X + 6.92, CONTENT_Y, 5.51, 6.08,
        "pair_pt_regions",
        caption="Preselected ULS vs. LS pair *p*_{T} (before kaon PID): sharp ULS coherent nuclear peak below 0.10 GeV/*c* is absent in LS pairs. Vertical dashed lines at 0.10 and 0.30 GeV/*c* delimit the three analysis regions.",
    )

    # =========================================================================
    # SLIDE 4: MASTER CROSS-SECTION FORMULA & INGREDIENT MAP
    # =========================================================================
    s = new_slide(
        prs,
        "§1 & §10 · Cross-Section Definition",
        "Master Cross-Section Formula, Ingredient Provenance, and Physical Scope",
        an_ref="AN Eq. (1), §10.1",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.22,
        "xsec_master",
        eq_tag="Eq. (1)",
        note="Differential spectra follow from dividing σ_{bin} by Δy, Δp_{T}, or Δ(p_{T}^{2}) = p_{T,high}^{2} − p_{T,low}^{2} at mid-rapidity |y| < 0.5.",
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 1.35, 7.65, 4.72,
        headers=["Symbol", "Physical Meaning", "Source", "Nominal Values (Coh / Int / Incoh)"],
        rows=[
            ["**N_{corr}**", "In-time background-subtracted yield corrected for acceptance, tracking & migration", "Data *S* + ZB MC", "Unfolded (3 iter / 1 iter) or 1-D bin-by-bin"],
            ["**ε_{PID}**", "Kaon d*E*/d*x* PID efficiency (external in coh; per-pair *w*_{PID} inside *N*_{corr} for *p*_{T} > 0.10)", "Run-19 Data", "**1.000_{−0.02}** / (*w*_{PID} ≈ 0.988) / (*w*_{PID} ≈ 0.991)"],
            ["**ε_{Vz}**", "In-time luminous diamond fraction inside |*V*_{z} + 5 cm| ≤ 45 cm", "In-time π^{+}π^{-} Data", "**0.960** / **0.959** / **0.959**  (±0.1%)"],
            ["**ε_{BBC}**", "Signal survival under BBC forward rapidity-gap veto (breakup self-veto)", "Disjoint ρ^{0} Söding", "**0.826** (either) / **0.975** (both) / **0.955** (both)"],
            ["**f_{Nprim}**", "Data-to-embedding scale factor for whole-event *N*_{prim} = 2 exclusivity", "Coh ρ^{0} / ZB MC", "**0.984** / **0.989** / **0.995**  (±4.1% syst)"],
            ["**L**, **B**", "Good-run `zdcmb` integrated luminosity & PDG φ → K^{+}K^{-} branching fraction", "STAR DB / PDG", "**12.6759 μb^{−1}**  ·  **B = 0.491 ± 0.005**"],
        ],
        col_weights=[0.85, 2.55, 1.15, 2.15],
        alignments=[PP_ALIGN.CENTER, PP_ALIGN.LEFT, PP_ALIGN.CENTER, PP_ALIGN.CENTER],
        font_size=9.8,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 7.82, CONTENT_Y + 1.35, 4.61, 4.72,
        title="Three Exact Cross-Section Scope Conditions",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**1. Mutual neutron emission (*X*n*X*n):**", [
                "Defined directly as `zdcmb`-triggered photoproduction (≥1 neutron in both East & West ZDCs); no model-dependent extrapolation to 0n0n or *X*n0n.",
            ]),
            ("**2. Central exclusivity & dissociation:**", [
                "*N*_{prim} = 2 excludes extra in-time tracks in the TPC barrel (|η| ≲ 1.5).",
                "For *p*_{T} > 0.10 GeV/*c*, the both-sides BBC veto retains one-sided forward nucleon dissociation.",
            ]),
            ("**3. Truncated Breit-Wigner mass interval:**", [
                "Normalized over **2*m*_{K} ≤ *m* ≤ *m*_{φ} + 5Γ_{φ} = 1.0407 GeV/*c*^{2}**, avoiding model-dependent ~3.2% far off-shell tails.",
            ]),
        ],
        font_size=10.8, sub_font_size=9.9, space_after=4.5, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 5: EXPERIMENTAL CHALLENGES UNIQUE TO UPC PHI -> K+K- (1/2)
    # =========================================================================
    s = new_slide(
        prs,
        "§1.2 · Analysis Strategy (1/2)",
        "Why UPC φ → K^{+}K^{-} Differs Fundamentally from STAR ρ^{0} → π^{+}π^{-} and J/ψ → e^{+}e^{-}",
        an_ref="AN §1.2, §2",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, 5.95, 1.15,
        "kaon_pstar",
        eq_tag="Eq. (2)",
        note="m_{φ} = 1019.46 MeV/c² lies only 32.1 MeV/c² above 2m_{K} = 987.35 MeV/c² (vs. p* ≈ 360 MeV/c in ρ⁰ → π⁺π⁻).",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.12, CONTENT_Y, 6.31, 1.15,
        title="Consequence: Daughter Kaons Curl Up Inside the TOF Barrel (r = 2.1 m)",
        fill=RED_TINT, accent_left=CRIMSON, title_color=CRIMSON, pad_y=0.07,
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "**0 out of 60** pre-PID coherent signal-window pairs have a TOF hit, and **75%** of incoherent pairs lack full TOF matching. "
        "Requiring TOF at trigger or offline level would **wipe out 100% of the coherent φ signal**.",
        font_size=11.0, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # Two side-by-side deep explanation cards
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.32, 6.08, 4.75,
        title="Challenge 1 · Triggering & Reconstructing ~100 MeV/c Kaons",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Hardware solution — Run-19 iTPC + `zdcmb` trigger:**",
            ("iTPC inner pad rows increased from **13 → 40** (total 45 → 72), lowering TPC tracking threshold to *p*_{T} ~ 60 MeV/*c* and extending |η| ≲ 1.5.", [
                "`StMinuitVertexFinder` configured with `MinTrack = 2` (was 5 in earlier Au+Au productions) reconstructs two-prong vertices directly.",
            ]),
            ("`zdcmb` trigger (`700001`) triggers purely on East+West ZDC neutrons:", [
                "**Zero TOF multiplicity condition** and **zero online BBC veto**.",
                "Records soft coherent φ daughters alongside hadronic collisions (removed offline).",
            ]),
            "**Acceptance penalty:** Even with iTPC, coherent two-kaon reconstruction efficiency is **~0.80%** (rising to **21.1%** in incoherent), making rigorous data validation of near-threshold energy loss and tracking mandatory (§9.3).",
        ],
        font_size=11.2, sub_font_size=10.3, space_after=4.5,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.35, CONTENT_Y + 1.32, 6.08, 4.75,
        title="Challenge 2 · 40 μs Out-of-Time TPC Pileup Without TOF",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**TPC integration window:** Electrons drift 210 cm at 5.45 cm/μs → each readout integrates **~40 μs (~375 RHIC bunch crossings)**.",
            "**Why pileup reaches 12–18% at 3 kHz ZDC rate:**",
            ("In-time signal requires mutual *X*n*X*n breakup (small fraction of total UPC), whereas an out-of-time UPC pair drifting through the TPC needs **no neutron emission at all** (`0n0n` / `Xn0n`).", [
                "When both daughters stay in the **same TPC drift half**, the vertex shifts rigidly in *z* while preserving exact *p*_{T} and *M*_{KK}!",
            ]),
            ("**Statistical solution (§6):**", [
                "Calibrate **two independent fast clocks** (TOF + ZDC timing vertex *z*_{ZDC}) on high-statistics ρ^{0} → π^{+}π^{-} control data.",
                "Assign every φ candidate a topology- and *V*_{z}-dependent **in-time probability weight *w*** (retaining 100% of scarce statistics).",
            ]),
        ],
        font_size=11.2, sub_font_size=10.3, space_after=4.5, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 6: EXPERIMENTAL CHALLENGES & DESIGN PRINCIPLES (2/2)
    # =========================================================================
    s = new_slide(
        prs,
        "§1.2 · Analysis Strategy (2/2)",
        "Four Additional Design Principles: Sparse Yields, Hybrid Simulation, BBC Adaptation & Recalibration",
        an_ref="AN §1.2 (pp. 4–5)",
    )
    cards_2x2 = [
        (
            "3 · Global Sideband Ratio R + Poisson Bootstrap (Sparse Counts)",
            ACCENT_BLUE,
            [
                "Coherent (*S* = 38.7) and intermediate (*S* = 17.0) samples have only **2–18 pairs per (*y*, *p*_{T}) cell** — too sparse for free per-cell background fits.",
                "Fit each region's full mass spectrum once for **R = B_{win} / B_{out}**, subtract *R*·*W*_{out} in every cell, and evaluate **σ_{R}** via **1,000 Poisson bootstrap resamples**.",
                "**Guardrail:** Never apply cuts that starve the mass sideband without cleaning the signal window (e.g. single-track *p*_{T} ≤ 0.20 GeV/*c* is rejected).",
            ],
        ),
        (
            "4 · Strict Division of Labor: Simulation vs. Run-19 Control Data",
            TEAL,
            [
                "**Zero-bias MC embedding** is trusted *only* for detector geometry, near-threshold kaon tracking, vertexing, and momentum migration (after 2-D run×rate, *V*_{z}, and *p*_{T} reweighting).",
                "**Calibrated directly from Run-19 data** (never taken from GEANT): low-*p* TPC d*E*/d*x* shifts & non-Gaussian tails, forward BBC nuclear-breakup rates, luminous *V*_{z} profile, and residual *N*_{prim} = 2 occupancy.",
            ],
        ),
        (
            "5 · Region-Adapted BBC Veto for Forward Nuclear Breakup",
            CRIMSON,
            [
                "Forward target breakup grows steeply with momentum transfer *p*_{T}.",
                "**p_{T} ≤ 0.10 GeV/c (Coherent):** **Either-side BBC veto** enforces two-sided rapidity gaps with modest loss (**ε_{BBC} = 0.826 ± 0.004**).",
                "**p_{T} > 0.10 GeV/c (Int & Incoh):** Either-side veto would discard **35–48%** of signal from one-sided dissociation! Switching to **both-sides coincidence veto** rejects hadronic events while keeping **ε_{BBC} = 0.975 & 0.955**.",
            ],
        ),
        (
            "6 · End-to-End Automated Pipeline Recalibration (`cuts.h`)",
            FOREST,
            [
                "Each *p*_{T} region runs as a self-contained pipeline driven by a single header `cuts.h`.",
                "Whenever any cut or parameter is varied for a systematic test (*V*_{r}, *V*_{z}, *N*_{hits}, χ^{2}_{KK}, BBC mode, mass window, fit range), **every downstream calibration** (data skim, pileup map, bootstrap *R*, TOF donor map *w*_{PID}, *f*_{Nprim}, MC weights & unfolding) regenerates automatically.",
            ],
        ),
    ]
    cw = (CONTENT_W - 0.18) / 2.0
    ch = (CONTENT_H - 0.18) / 2.0
    for idx, (ctitle, ccol, cbul) in enumerate(cards_2x2):
        r, c = divmod(idx, 2)
        ix, iy, iw, ih = add_card(
            s, CONTENT_X + c * (cw + 0.18), CONTENT_Y + r * (ch + 0.18), cw, ch,
            title=ctitle, fill=SOFT_BG, accent_left=ccol, title_color=ccol, title_size=12.0,
        )
        add_bullets(s, ix, iy, iw, ih, cbul, font_size=11.0, space_after=4.0, bullet_color=ccol)

    # =========================================================================
    # SLIDE 7: DATASET, ITPC UPGRADE & ZDCMB TRIGGER
    # =========================================================================
    s = new_slide(
        prs,
        "§2 · Dataset & Trigger",
        "Run-19 Au+Au 200 GeV Dataset (`SL23e`) and ZDC Minimum-Bias Trigger (`zdcmb`)",
        an_ref="AN §2.1 (pp. 6–7)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.55, 6.08,
        title="Dataset & `zdcmb` Hardware Trigger Specifications",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Collision system:** Run-19 Au+Au at √*s*_{NN} = 200 GeV, reconstructed in `MuDst` with production library **`SL23e`** (first full-iTPC Au+Au run).",
            ("**Trigger `zdcmb` (offline ID `700001`):**", [
                "East ZDC signal + West ZDC signal + East–West ZDC TAC timing coincidence (`θ < 2 mrad` forward neutrons).",
                "**No TOF multiplicity condition** and **no BBC veto** online.",
                "**138.38 million** recorded events at unit prescale (`prescale = 1`).",
            ]),
            ("**Clean low-luminosity beam environment:**", [
                "99.6% of data taken at **1.5 < *R*_{ZDC} < 5.0 kHz** (span 1.35–6.6 kHz).",
                "Mean ZDC spacing **200–700 μs** ≫ 40 μs TPC drift → hadronic pileup is rare, while `0n0n` EM pileup is subtracted statistically (§6).",
            ]),
            "**ZDC ADC handling:** No offline ZDC ADC threshold applied; hardware trigger treated as **100% efficient** for ≥1 neutron per side (*X*n*X*n definition). Large pulses saturate the 12-bit ADC into the overflow spike.",
        ],
        font_size=11.1, sub_font_size=10.2, space_after=4.2,
    )

    add_figure_grid(
        s, CONTENT_X + 5.72, CONTENT_Y, 6.71, 6.08,
        [
            ("all_bbc_zdc_coin", "ZDC and BBC coincidence rates across the Run-19 `zdcmb` sample (99.6% within 1.5–5.0 kHz)."),
            ("all_zdc_ua", "East & West ZDC unattenuated ADC distributions (12-bit ADC overflow spike at upper edge)."),
        ],
        rows=2, cols=1, gap_y=0.12,
    )

    # =========================================================================
    # SLIDE 8: LUMINOSITY CALIBRATION & STABILITY
    # =========================================================================
    s = new_slide(
        prs,
        "§2.2 · Luminosity",
        "Run-by-Run Integrated Luminosity Verification and DAQ Livetime Stability",
        an_ref="AN §2.2 (pp. 7–8)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.38,
        title="STAR Run-19 Database Luminosity Cross-Checks",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "Run-by-run luminosities for trigger `700001` come from the official **STAR Run-19 luminosity database** (*L*_{int} = **13.2666 μb^{−1}** before bad-run removal).",
            "**Two independent consistency checks:** (1) Live ZDC coincidences ⟨*R*_{ZDC}⟩ × *t*_{run} × livetime scale linearly with database luminosity, implying a constant effective ZDC cross section of **12.2 b** across all beam rates; (2) recorded `zdcmb` events per unit luminosity stay flat across all runs.",
        ],
        font_size=11.0, space_after=2.5,
    )

    add_figure_grid(
        s, CONTENT_X, CONTENT_Y + 1.50, CONTENT_W, 4.58,
        [
            ("zdc_rate_vs_lumi", "Live ZDC coincidences vs. database luminosity (left) and implied ZDC cross section (~12.2 b) vs. mean ZDC rate (right)."),
            ("lumi_vs_events", "Recorded `zdcmb` events vs. integrated luminosity (left) and recorded events per unit luminosity across runs (right)."),
        ],
        rows=1, cols=2, gap_x=0.16,
    )

    # =========================================================================
    # SLIDE 9: BES-II BAD-RUN REJECTION
    # =========================================================================
    s = new_slide(
        prs,
        "§2.3 · Bad-Run QA",
        "BES-II Run Quality Assurance and Final Good-Run Luminosity",
        an_ref="AN §2.3, Tab. 1",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.20, 4.45,
        title="Official STAR BES-II Run-19 200 GeV Au+Au QA List",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Standardized collaboration QA:** Runs with degraded TPC sector HV, tracking efficiency, or detector readout are rejected using the official STAR BES-II Run-19 200 GeV Au+Au bad-run list.",
            "**5 bad runs identified** in our `700001` trigger sample, accounting for **0.5907 μb^{−1}** (4.45% of raw luminosity, dominated by run `20193001`).",
            "**Surviving physics sample:** **35 good physics runs** across 6 RHIC fills.",
            "**Zero-bias MC alignment:** The ~5% of zero-bias embedding frames recorded during these 5 excluded runs automatically receive event weight **w(r, R_{ZDC}) = 0** (§9.2).",
            "**Global luminosity uncertainty:** Common external scale uncertainty across all reported cross sections, quoted separately from internal analysis systematics (§11.4).",
        ],
        font_size=11.5, space_after=5.0,
    )

    add_kpi_cards(
        s, CONTENT_X, CONTENT_Y + 4.62, 6.20, 1.44,
        [
            ("Raw Luminosity (40 runs)", "13.2666 μb⁻¹", "Trigger 700001, prescale = 1", SLATE),
            ("Nominal Good-Run Lumi", "12.6759 μb⁻¹", "35 good runs (−0.5907 μb⁻¹)", ACCENT_BLUE),
        ],
        gap=0.16,
    )

    add_styled_table(
        s, CONTENT_X + 6.42, CONTENT_Y, 6.01, 4.45,
        headers=["Excluded BES-II Bad Run", "Integrated Luminosity [μb^{−1}]", "Share of Raw Lumi"],
        rows=[
            ["`20191005`", "0.145248", "1.09%"],
            ["`20191015`", "0.000152", "< 0.01%"],
            ["`20192001`", "0.040369", "0.30%"],
            ["`20193001`", "0.404860", "3.05%"],
            ["`20193019`", "0.000067", "< 0.01%"],
            ["**Total Removed (5 runs)**", "**0.590695**", "**4.45%**"],
            ["**Retained Nominal (35 runs)**", "**12.6759**", "**95.55%**"],
        ],
        col_weights=[1.3, 1.4, 1.0],
        alignments=[PP_ALIGN.CENTER, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT],
        font_size=11.0,
        highlight_rows={5, 6},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.42, CONTENT_Y + 4.62, 6.01, 1.44,
        title="Accounting Consistency",
        fill=GREEN_TINT, accent_left=FOREST, title_color=FOREST,
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "Identical 35-run filtering is enforced across the φ candidate skim, all ρ^{0} → π^{+}π^{-} control calibrations (pileup, *V*_{z}, BBC, *f*_{Nprim}), peripheral TOF kaon donors, and MC event weights.",
        font_size=10.8, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # =========================================================================
    # SLIDE 10: EVENT SELECTION — PRIMARY VERTEX WINDOW
    # =========================================================================
    s = new_slide(
        prs,
        "§3.1 · Event Selection: Vertex",
        "Primary-Vertex Fiducial Window Centered on the Run-19 Luminous Diamond",
        an_ref="AN §3.1, Eq. (4)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.05,
        "vz_cut",
        eq_tag="Eq. (4)",
        note="Longitudinal window spans −50 ≤ V_{z} ≤ +40 cm (centered at V_{z} = −5 cm rather than z = 0); radial cut V_{r} ≤ 5 cm.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.20, 6.25, 4.88,
        title="Why Center at V_{z} = −5 cm and Require V_{r} ≤ 5 cm?",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**True luminous diamond offset:** RHIC beam timing places the Run-19 collision center at **V_{z} ≈ −5.4 cm** (East side), not at the TPC central membrane (*z* = 0).",
            "**Symmetric tail & pileup clipping:** Centering ±45 cm at −5 cm (`−50` to `+40 cm`) cuts symmetrically into both tails of the true collision diamond and matches the symmetry axis of out-of-time pileup (which dominates outside ±45 cm).",
            "**Two-part efficiency treatment (zero double counting):**",
            ("1. **Geometric fiducial fraction ε_{Vz} = 0.960 / 0.959** (measured from TOF-matched coherent π^{+}π^{-} data, §8.1) corrects for genuine in-time collisions outside `[-50, 40] cm` (since ZDC luminosity integrates over all *z*).", []),
            ("2. **Within-window tracking & vertexing efficiency** across `[-50, 40] cm` is modeled by MC embedding reweighted to *f*_{lum}(*z*), §9.2.", []),
            "**Radial confinement (*V*_{r} ≤ 5 cm):** Eliminates poorly constrained vertices pinned at the ±10 cm vertex-finder search box; after PID & sideband subtraction, φ data show zero 3.8 cm beam-pipe excess (checked via *V*_{r} ≤ 3 cm systematic).",
        ],
        font_size=10.9, space_after=3.8,
    )

    add_figure_grid(
        s, CONTENT_X + 6.42, CONTENT_Y + 1.20, 6.01, 4.88,
        [
            ("coh_nm1_vz", "*N* − 1 *V*_{z} distribution of coherent candidates (−50 to +40 cm dashed)."),
            ("coh_nm1_vr", "*N* − 1 *V*_{r} distribution of coherent candidates (*V*_{r} ≤ 5 cm dashed)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 11: EVENT SELECTION — BBC FORWARD RAPIDITY-GAP VETO
    # =========================================================================
    s = new_slide(
        prs,
        "§3.2 · Event Selection: BBC Veto",
        "Offline BBC Forward Rapidity-Gap Veto: DSM Bit Extraction and Region Split",
        an_ref="AN §3.2, Eqs. (5)–(10)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.02,
        "bbc_veto",
        eq_tag="Eq. (10)",
        note="Extracted offline on every zdcmb event from StTriggerData::lastDSM(1) bits 1 & 2 (global DSM bits 17 & 18: side small-tile ADC sum > 50).",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.16, 6.10, 4.92,
        title="Detector Hardware & DSM Trigger Logic",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**BBC acceptance:** Annular scintillators at *z* = ±3.7 m; inner (small) tiles active in Run 19 cover **3.3 < |η| < 5.0** (18 tiles read out by 16 PMTs per side), bridging the gap between iTPC (|η| ≲ 1.5) and ZDC (θ < 2 mrad).",
            "**Hardware threshold:** Qualifying in-time PMT hits satisfy `ADC > 20` and `100 ≤ TDC ≤ 2300`; a side flag fires (`bit = 1`) when summed small-tile `ADC > 50`.",
            "**Offline readout without online bias:** Even though `zdcmb` applies no online BBC cut, Level-0 electronics record `bbcEast = (lastDSM(1) >> 1) & 1` and `bbcWest = (lastDSM(1) >> 2) & 1` on every event.",
            "**Allows direct self-calibration:** Because unvetoed events are on tape, we measure exact signal veto survival **ε_{BBC}** in data by fitting both passing and rejected spectra (§8.2–§8.4)!",
        ],
        font_size=11.1, space_after=4.5,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.28, CONTENT_Y + 1.16, 6.15, 4.92,
        title="Why Switch from Either-Side to Both-Sides Above 0.10 GeV/c?",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_styled_table(
        s, ix, iy + 0.02, iw, 1.92,
        headers=["Sample (*p*_{T} [GeV/*c*])", "Nominal BBC Veto", "ε_{BBC} (Data)", "Loss"],
        rows=[
            ["**Coherent** (≤ 0.10)", "**Either-side** (`E=0 & W=0`)", "**0.826 ± 0.004**", "17.4%"],
            ["**Intermediate** (0.10–0.30)", "**Both-sides** (`!(E=1 & W=1)`)", "**0.975 ± 0.027**", "2.5%"],
            ["**Incoherent** (0.30–0.90)", "**Both-sides** (`!(E=1 & W=1)`)", "**0.955 ± 0.018**", "4.5%"],
        ],
        col_weights=[1.5, 1.65, 1.2, 0.75],
        font_size=9.6,
    )
    add_bullets(
        s, ix, iy + 2.04, iw, ih - 2.06,
        [
            "**One-sided nuclear breakup:** Incoherent nucleon scattering violently dissociates the target Au nucleus on *one* side, spraying charged fragments into that BBC (`35–48%` loss under an either-side veto!).",
            "**Two-sided hadronic rejection preserved:** Hadronic Au+Au collisions fire *both* BBCs together, whereas genuine incoherent breakup fires East & West independently (coincidence = product = `3.8%`).",
            "Both-sides veto retains dissociative incoherent signal with **>95% efficiency**.",
        ],
        font_size=10.3, space_after=3.2, bullet_color=CRIMSON,
    )

    # =========================================================================
    # SLIDE 12: EVENT SELECTION — CENTRAL EXCLUSIVITY (N_PRIM = 2)
    # =========================================================================
    s = new_slide(
        prs,
        "§3.3 · Event Selection: Exclusivity",
        "Central-Barrel Exclusivity Requirement: Two-Track Vertex and Whole-Event N_{prim} = 2",
        an_ref="AN §3.3 (p. 11)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.15, 6.08,
        title="Two-Tier Multiplicity Requirement",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**1. Candidate vertex multiplicity = 2:** The reconstructed primary vertex of the K^{+}K^{-} candidate must have **exactly two** associated primary tracks.",
            "**2. Total event multiplicity *N*_{prim} = 2:** Summing all primary tracks across *every* reconstructed vertex in the event (prior to any track-quality cuts) must equal **2** — zero extra primary tracks anywhere in the TPC.",
            ("**Dramatic background rejection in cutflow:**", [
                "Coherent preselection + BBC veto: `313,439 → 74,804` pairs (`55,367 → 11,507` in mass window).",
                "Incoherent preselection + BBC veto: `462,742 → 103,982` pairs (`81,811 → 16,391` in mass window).",
                "**~76% of two-track vertices** passing the BBC veto sit in frames with additional vertices elsewhere along *z*!",
            ]),
        ],
        font_size=11.3, sub_font_size=10.4, space_after=4.8,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 6.33, CONTENT_Y, 6.10, 6.08,
        title="Dual Physical Role & Efficiency Accounting",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Role A — Defines central-barrel exclusivity (no correction):**", [
                "Inelastic photon–nucleus interactions that produce extra *in-time* charged tracks inside the TPC alongside the φ are **excluded from our cross-section definition**.",
                "Confirmed in incoherent ρ^{0} data (§8.6), where an extra 6.5% *N*_{prim} > 2 rate is accompanied by linear in-time TOF multiplicity.",
            ]),
            ("**Role B — Accidental random out-of-time pileup loss (corrected):**", [
                "Unrelated out-of-time collisions during the 40 μs TPC drift frequently form secondary vertices (`RMS(Δz) = 112 cm`), causing **~14.1%** of genuine exclusive events to fail *N*_{prim} = 2.",
                "**Zero-bias MC embedding** automatically simulates **12.7–13.6%** random loss from real Run-19 background frames.",
                "**Scale factor *f*_{Nprim} = (1 − ℓ_{data})/(1 − ℓ_{emb}) = 0.984–0.995** corrects the tiny 0.5–1.6% residual difference (§8.6), verified end-to-end by dropping *N*_{prim} = 2 (`4.1%` common systematic, §11.3).",
            ]),
        ],
        font_size=11.1, sub_font_size=10.2, space_after=4.5, bullet_color=TEAL,
    )

    # =========================================================================
    # SLIDE 13: TRACK QUALITY & STMINUITVERTEXFINDER
    # =========================================================================
    s = new_slide(
        prs,
        "§4.2 · Track & Vertex Reconstruction",
        "`StMinuitVertexFinder` Configuration and Minimal Track-Quality Cut (N_{hits} ≥ 20)",
        an_ref="AN §4.2.1, Tab. 2",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 6.25, 3.05,
        headers=["`PrimaryVertexCuts` Parameter", "SL23e Value", "Physical Role in Vertexing"],
        rows=[
            ["`MinNumberOfFitPointsOnTrack`", "**20**", "Global helix must have *N*_{fit}^{glob} ≥ 20 TPC points"],
            ["`RImpactMax` / `DcaZMax`", "**6 cm / 6 cm**", "Global helix transverse & *z* DCA to seed"],
            ["`MinTrack`", "**2** (was 5!)", "Enables exclusive 2-prong UPC vertices in Run 19"],
            ["`ZMin`, `ZMax`", "−200, +205 cm", "Full TPC longitudinal vertex search span"],
            ["`MinTrackPt` / `MinFracPoss`", "**0 / 0**", "**Zero** explicit track-*p*_{T} or *N*_{fit}/*N*_{poss} floor"],
        ],
        col_weights=[1.65, 0.95, 2.3],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.CENTER, PP_ALIGN.LEFT],
        font_size=9.8,
        highlight_rows={2, 4},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.18, 6.25, 2.90,
        title="Hit-Count Definitions & Minimal-Cut Philosophy",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.07,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Four distinct STAR quantities:** *N*_{fit}^{glob} (global helix), ***N*_{fit}** (primary refit including vertex = `getNhitsFit()`), ***N*_{hits} ≡ *N*_{fit} − 1** (TPC pad rows on primary track), and *N*_{poss}.",
            "**Why *N*_{hits} ≥ 20 (*N*_{fit} ≥ 21) is >99.9% efficient post-vertex:** Both tracks on a 2-track vertex *already* passed *N*_{fit}^{glob} ≥ 20; *N*_{fit} ≥ 21 trims only the ~1% refit outlier-drop tail.",
            "**No DCA, single-track η, or d*E*/d*x*-hit cuts:** Tracks are already vertex-constrained; extra cuts would only lose threshold kaons and add MC dependence.",
        ],
        font_size=10.4, space_after=3.2,
    )

    add_figure_grid(
        s, CONTENT_X + 6.42, CONTENT_Y, 6.01, 6.08,
        [
            ("track_nhitsfit", "Primary-track *N*_{fit} (including vertex point): sharp step at *N*_{fit} = 21 extending up to 72 iTPC+TPC points."),
            ("track_nhitsfit_log", "Logarithmic scale showing the tiny ~1% refit tail below *N*_{fit} = 21 removed by *N*_{hits} ≥ 20."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 14: ROLE OF ITPC UPGRADE & TUPLE PRESELECTION
    # =========================================================================
    s = new_slide(
        prs,
        "§4.1 & §4.2.2 · iTPC & Preselection",
        "Impact of the Run-19 iTPC Upgrade and Skimmed Pair-Tuple Preselection",
        an_ref="AN §4.1, §4.2.2",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 6.10, 2.90,
        title="How the iTPC Upgrade Enables UPC φ → K^{+}K^{-}",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**13 → 40 continuous inner pad rows** raise maximum TPC points per track from **45 → 72**.",
            "**Rescues curlers and forward tracks:** Soft kaons (*p*_{T} ~ 80–130 MeV/*c*) that curl up before reaching the outer TPC sectors—or exit the endcaps near |η| ≈ 1.5—now easily accumulate **≥20 hits inside the inner sector alone** (creating the step at 20 in hit iTPC rows).",
            "Makes *N*_{hits} ≥ 20 a **gentle quality cut** (unlike pre-2019 15-hit UPC cuts with only 13 inner rows).",
        ],
        font_size=10.8, space_after=3.5,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.04, 6.10, 3.04,
        title="Loose Skimmed Pair-Tuple Preselection (`MuDst` → Tuple)",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "`zdcmb` trigger (`700001`), excluding the 5 BES-II bad runs;",
            "Primary vertex with **exactly 2 associated primary tracks**;",
            "Loose uncorrected two-kaon pull **χ^{2}_{KK} < 100** (|nσ_{K}| < 10);",
            "Single-track *p*_{T} < 1.0 GeV/*c* and pair *p*_{T} < 1.0 GeV/*c*;",
            "Two-kaon mass ***M*_{KK} < 1.20 GeV/*c*^{2}**; **zero TOF requirement**;",
            "Retains **1,922,337 ULS** signal candidates and **LS** background control pairs.",
        ],
        font_size=10.6, space_after=3.0, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 6.28, CONTENT_Y, 6.15, 6.08,
        [
            ("track_nhitsposs", "Possible TPC points *N*_{poss}: peaks from inner-sector endcap exits and full radial traversal up to 72."),
            ("track_itpc_rows", "Hit iTPC pad rows per primary track (up to 40; step at 20 from inner-only low-*p*_{T} tracks)."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 15: TPC DE/DX PID & LOW-MOMENTUM NSIGMA_K SHIFT
    # =========================================================================
    s = new_slide(
        prs,
        "§4.3 · TPC dE/dx Identification",
        "TPC Specific Ionization (dE/dx) Variables and the Low-Momentum nσ_{K} Offset",
        an_ref="AN §4.1, §4.3, Eqs. (11)–(12)",
    )
    add_equation_card(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 1.04,
        "nsigma_chi2",
        eq_tag="Eqs. (11–12)",
        note="Evaluated for X ∈ {K, π, e, p} against Bichsel theoretical curves (σ_{dE/dx} ≈ 7–8%). No TOF PID is used in candidate selection.",
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 1.18, 4.45, 4.90,
        title="Key Features in Preselected Data",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Clean 1/β^{2} separation below 0.7 GeV/*c*:** Kaon ionization sits far above pions at coherent momenta (*p* < 0.3 GeV/*c*), crosses electrons near 0.5–0.7 GeV/*c*, and merges with pions above ~1.0 GeV/*c*.",
            "**Pion dominance at preselection:** Because uncorrected χ^{2}_{KK} < 100 allows |*n*σ_{K}| < 10, ρ^{0} → π^{+}π^{-} and continuum di-pions swamp the tuple (*n*σ_{π} peaks sharply at 0; *n*σ_{K} shows a huge pion peak at negative pulls).",
            "**Critical calibration discovery:** Zooming in on the genuine kaon band reveals a **systematic upward shift of +1.0 to +1.6σ** above *n*σ_{K} = 0 at low momentum — requiring data-driven recentering before tight χ^{2}_{KK} cuts!",
        ],
        font_size=10.6, space_after=4.2,
    )

    add_figure_grid(
        s, CONTENT_X + 4.62, CONTENT_Y + 1.18, 7.81, 4.90,
        [
            ("dedx_p_all", "Measured d*E*/d*x* vs. *p* with Bichsel curves."),
            ("nsigk_p_all", "Uncorrected *n*σ_{K} vs. *p* (kaon band shifted > +1σ)."),
            ("nsig_1d_k", "1-D uncorrected *n*σ_{K} (dominated by negative π peak)."),
            ("nsig_1d_pi", "1-D *n*σ_{π} centered at zero."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 16: RECENTERING NSIGMA_K WITH PERIPHERAL TOF KAONS & IN-SITU PHI CHECK
    # =========================================================================
    s = new_slide(
        prs,
        "§4.3.1–4.3.2 · nσ_K Calibration",
        "Recentering nσ_{K}(p) with Peripheral TOF Kaons and In-Situ UPC φ → K^{+}K^{-} Validation",
        an_ref="AN §4.3.1–4.3.2, Eq. (13)",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.20, 6.08,
        title="Calibration & In-Situ Cross-Check Protocol",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Peripheral TOF kaon sample (70–80% Au+Au, `zdcmb`):**", [
                "Lowest-multiplicity hadronic bin mimics empty-TPC UPC occupancy while providing >10^{5} kaons/bin above 0.20 GeV/*c*.",
                "Clean TOF cut **0.22 < *m*^{2} < 0.27 GeV^{2}/*c*^{4}** (*m*_{K}^{2} = 0.244), *N*_{hits} ≥ 20, |*n*σ_{K}| < 5; Gaussian fits in 0.10 GeV/*c* slices.",
                "Mean offset peaks at **+1.56 ± 0.06** in `0.10–0.20 GeV/c` (283 kaons near 0.18–0.20 GeV/*c* due to TOF reach).",
            ]),
            "**Recentering law:** **nσ_{K}^{corr} = nσ_{K} − ⟨nσ_{K}⟩(p)** (linearly interpolated; clamped below 0.15 GeV/*c*). Used in **all** χ^{2}_{KK} cuts hereafter.",
            ("**In-situ UPC φ → K^{+}K^{-} tag-and-probe check:**", [
                "Tag track rejects π via |*n*σ_{π}| ≥ 3; unbiased probe fitted with Gaussian + upper-sideband (`1.06–1.10`) template.",
                "4 of 5 bins match within 1σ (`0.2–0.3 GeV/c` differs by 0.28σ ≪ √15 = 3.9σ coherent & √10 = 3.2σ incoherent circles; absorbed by data PID efficiency).",
            ]),
        ],
        font_size=10.4, sub_font_size=9.7, space_after=3.6,
    )

    add_figure_grid(
        s, CONTENT_X + 5.36, CONTENT_Y, 7.07, 6.08,
        [
            ("tof_m2_kaon", "Peripheral kaon tuple TOF *m*^{2} (0.22–0.27 window)."),
            ("tof_nsigk_mean", "Fitted Gaussian mean ⟨*n*σ_{K}⟩(*p*) vs. momentum."),
            ("phi_probe_mass", "UPC φ tag-and-probe *M*_{KK} spectrum + Voigtian fit."),
            ("phi_nsigk_mean", "In-situ UPC φ decay kaons vs. 70–80% TOF curve."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 17: COHERENT CANDIDATE SELECTION, CUTFLOW & RAPIDITY BOUNDARY
    # =========================================================================
    s = new_slide(
        prs,
        "§5.2 · Coherent Candidates (1/2)",
        "Coherent Selection (p_{T} ≤ 0.10 GeV/c), Cutflow, and Geometric Rapidity Boundary |y| < 0.5",
        an_ref="AN §5.2.1–5.2.2, Tabs. 3–4",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 6.15, 3.55,
        headers=["Cumulative Coherent Selection Step", "All Masses (<1.20)", "1.00–1.04 GeV/*c*^{2}"],
        rows=[
            ["Preselected ULS 2-track tuple", "1,922,337", "329,903"],
            ["Either-side BBC veto (`E=0 & W=0`)", "313,439", "55,367"],
            ["Whole-event exclusivity *N*_{prim} = 2", "74,804", "11,507"],
            ["|*V*_{z} + 5 cm| ≤ 45 cm  &  *V*_{r} ≤ 5 cm", "34,253", "4,651"],
            ["Both primary tracks *N*_{hits} ≥ 20", "33,859", "4,563"],
            ["Coherent pair *p*_{T} ≤ 0.10 GeV/*c*", "7,842", "82"],
            ["Fiducial pair rapidity |*y*| < 0.5", "403", "60"],
            ["**Recentered kaon PID χ^{2}_{KK} ≤ 15**", "**126**", "**54** (0 LS)"],
        ],
        col_weights=[2.35, 1.0, 1.1],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT],
        font_size=9.7,
        highlight_rows={7},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.68, 6.15, 2.40,
        title="Why Zero Coherent Signal Exists Beyond |y| = 0.5",
        fill=SOFT_BG, accent_left=ACCENT_BLUE, pad_y=0.07,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Exact geometric cutoff:** Not a single mass-window pair is reconstructed at |*y*| > 0.5 on either side of STAR (Backup B3).",
            "A soft coherent daughter (*p*_{T}^{track} ≈ 0.13 GeV/*c*) from a parent at |*y*| = 0.5 already sits at **|η| ≈ 1.5**, the outer edge of the iTPC!",
            "**|y| < 0.5 adopted across all 3 regions** for identical rapidity coverage. Raw *y* > 0 excess comes from *V*_{z} ≈ −5.4 cm acceptance asymmetry (§9.5).",
        ],
        font_size=10.3, space_after=3.0,
    )

    add_figure_grid(
        s, CONTENT_X + 6.33, CONTENT_Y, 6.10, 6.08,
        [
            ("coh_nm1_pair_pt", "*N* − 1 pair *p*_{T} distribution isolating the coherent diffraction peak below 0.10 GeV/*c*."),
            ("coh_rapidity_full", "Unwindowed coherent pair rapidity *y*: signal-window pairs vanish completely outside |*y*| < 0.5."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 18: COHERENT PID, REJECTED SINGLE-TRACK PT CUT & FINAL SPECTRUM
    # =========================================================================
    s = new_slide(
        prs,
        "§5.2 · Coherent Candidates (2/2)",
        "Coherent PID Isolation, Why Single-Track p_{T} Cuts Are Rejected, and Final Coherent Peak",
        an_ref="AN §5.2.3–5.2.5",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 4.55, 6.08,
        title="Key Coherent Selection Findings",
        fill=SOFT_BG, accent_left=ACCENT_BLUE,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            ("**Wide χ^{2}_{KK} ≤ 15 circle (3.9σ radius):**", [
                "At coherent momenta (*p* < 0.30 GeV/*c*), kaon d*E*/d*x* is completely isolated.",
                "Removes 6 of 60 window pairs — and **0 pairs fall anywhere in 15 < χ^{2}_{KK} ≤ 60**, proving ~100% kaon efficiency (1.00_{−0.02}) and insensitivity to <0.20 GeV/*c* *n*σ_{K} clamping!",
            ]),
            ("**Why track *p*_{T} ≤ 0.20 GeV/*c* was REJECTED:**", [
                "Back-to-back single-track *p*_{T} correlates tightly with *M*_{KK} ≈ 2√(*m*_{K}^{2} + *p*^{∗2}).",
                "Cutting at 0.20 GeV/*c* removes **0 / 54** signal-window pairs (zero purity gain!) while wiping out **65 / 72** sideband pairs — starving background subtraction and carving an artificial threshold cliff.",
            ]),
            ("**Final raw coherent sample:**", [
                "**54 ULS pairs** and **0 LS pairs** in 1.00 < *M*_{KK} < 1.04 GeV/*c*^{2} (126 ULS across *M*_{KK} < 1.20).",
            ]),
        ],
        font_size=10.5, sub_font_size=9.8, space_after=4.0,
    )

    add_figure_panel(
        s, CONTENT_X + 4.72, CONTENT_Y, 7.71, 3.12,
        "coh_mass",
        caption="Final unweighted coherent ULS and LS *M*_{KK} spectrum: 54 ULS and 0 LS inside 1.00–1.04 GeV/*c*^{2}.",
    )
    add_figure_grid(
        s, CONTENT_X + 4.72, CONTENT_Y + 3.22, 7.71, 2.86,
        [
            ("coh_nm1_pid", "*N* − 1 χ^{2}_{KK}: empty gap across 15 < χ^{2}_{KK} ≤ 60."),
            ("coh_mass_trackpt", "Rejected track *p*_{T} ≤ 0.20 GeV/*c* wipes out sideband (72 → 7)."),
        ],
        rows=1, cols=2, gap_x=0.10,
    )

    # =========================================================================
    # SLIDE 19: INCOHERENT CANDIDATES, CUTFLOW & 2-D KAON/PION PID
    # =========================================================================
    s = new_slide(
        prs,
        "§5.3 · Incoherent Candidates (1/2)",
        "Incoherent Selection (0.30 < p_{T} < 0.90 GeV/c), Cutflow, and 2-D Kaon/Pion PID",
        an_ref="AN §5.3.1–5.3.2, Tabs. 5–7",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, 6.05, 3.60,
        headers=["Cumulative Incoherent Selection Step", "All Masses", "1.00–1.04 GeV/*c*^{2}"],
        rows=[
            ["Preselected ULS 2-track tuple", "1,922,337", "329,903"],
            ["Both-sides BBC veto (`!(E=1 & W=1)`)", "462,742", "81,811"],
            ["Whole-event exclusivity *N*_{prim} = 2", "103,982", "16,391"],
            ["|*V*_{z} + 5 cm| ≤ 45 cm  &  *V*_{r} ≤ 5 cm", "54,107", "7,875"],
            ["Both primary tracks *N*_{hits} ≥ 20", "53,484", "7,748"],
            ["Incoherent pair 0.30 < *p*_{T} < 0.90 GeV/*c*", "32,711", "6,498"],
            ["Fiducial pair rapidity |*y*| < 0.5", "5,711", "1,039"],
            ["Kaon core χ^{2}_{KK} ≤ 10 (3.16σ circle)", "757", "412"],
            ["**Pion veto χ^{2}_{ππ} ≥ 15 (nominal)**", "**754**", "**412** (9 LS)"],
        ],
        col_weights=[2.35, 0.95, 1.15],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.RIGHT, PP_ALIGN.RIGHT],
        font_size=9.5,
        highlight_rows={8},
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.72, 6.05, 2.36,
        title="Optimizing χ^{2}_{KK} ≤ 10 and Pion Veto χ^{2}_{ππ} ≥ 15",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "Boosted daughters (*p* ≈ 0.2–0.8 GeV/*c*) approach the pion band → tighten to **χ^{2}_{KK} ≤ 10** (radius 3.16σ): loosening to 15 adds only 9 window pairs at the cost of **+71 sideband background pairs**, while tightening to 8 loses 10 signal pairs (`8` and `15` kept as systematic variations).",
            "**χ^{2}_{ππ} ≥ 15** loses **0** window pairs while trimming residual upper-sideband pions.",
        ],
        font_size=10.2, space_after=3.0, bullet_color=CRIMSON,
    )

    add_figure_grid(
        s, CONTENT_X + 6.22, CONTENT_Y, 6.21, 6.08,
        [
            ("incoh_kaon_plane", "2-D (*n*σ_{K,1}^{corr}, *n*σ_{K,2}^{corr}) plane for mass-window pairs: solid circle χ^{2}_{KK} = 10 cleanly isolates the kaon core from negative-*n*σ pions."),
            ("incoh_chi2_kk", "1-D pair χ^{2}_{KK} distribution in the signal mass window before and after nominal PID."),
        ],
        rows=2, cols=1, gap_y=0.10,
    )

    # =========================================================================
    # SLIDE 20: ELECTRON-BAND OVERLAP & UPPER PT < 0.90 GEV/C BOUNDARY
    # =========================================================================
    s = new_slide(
        prs,
        "§5.3.3 · Electron-Band Crossing Study",
        "TOF Kaon Donor Proof: Why No Electron Veto Is Applied and Why p_{T} Stops at 0.90 GeV/c",
        an_ref="AN §5.3.3, Tab. 8",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.40, 3.48,
        title="The Puzzle & 5.2M TOF-Kaon Donor Test",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Observation:** At *p* ≈ 0.5–0.7 GeV/*c*, kaon d*E*/d*x* crosses the electron plateau. Candidate cuts (`χ²_ee ≥ 10` & `χ²_ee ≥ 2χ²_KK`) reject **18 / 412** window pairs — and the **rejected pairs peak sharply at *m*_{φ}**!",
            "**Unbiased TOF donor resampling:** Draw 4,000 random pairs per data candidate from **5.2M pure TOF-identified kaons** (70–80% Au+Au, matched in charge & 10 MeV/*c* *p* bin, zero d*E*/d*x* bias) + 2M toy φ decays.",
            "**Result:** Pure kaons predict **19.93 losses vs. 18 observed** (`5.3%` vs. `4.8%`), reproducing the `0.70–0.90` concentration (`17.79` vs. `17`) and exact χ^{2}_{ee} shape!",
        ],
        font_size=10.3, space_after=3.5, bullet_color=CRIMSON,
    )

    add_styled_table(
        s, CONTENT_X, CONTENT_Y + 3.60, 5.40, 2.48,
        headers=["Pair *p*_{T} [GeV/*c*]", "Covered Pairs", "Observed Loss", "Predicted Pure-K Loss"],
        rows=[
            ["0.30–0.50", "67 / 96", "0", "0.00"],
            ["0.50–0.70", "181 / 189", "1", "2.15"],
            ["0.70–0.90", "127 / 127", "**17** (13.4%)", "**17.79** (14.0%)"],
            ["**Total (0.30–0.90)**", "**375 / 412**", "**18 (4.8%)**", "**19.93 (5.3%)**"],
        ],
        col_weights=[1.3, 1.1, 1.0, 1.3],
        font_size=9.8,
        highlight_rows={3},
    )

    add_figure_grid(
        s, CONTENT_X + 5.56, CONTENT_Y, 6.87, 4.82,
        [
            ("incoh_mass_erej", "*M*_{KK} of the 18 pairs rejected by candidate e-cuts: clear φ peak!"),
            ("incoh_tof_loss", "Rejected fraction vs. pair *p*_{T}: data vs. TOF donors & toy φ."),
            ("incoh_tof_ee", "Measured vs. TOF-donor predicted χ^{2}_{ee} distribution."),
            ("incoh_electron_plane", "χ^{2}_{KK} vs. χ^{2}_{ee} plane showing candidate cut lines."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.08,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X + 5.56, CONTENT_Y + 4.92, 6.87, 1.16,
        fill=WARM_BG, accent_left=AMBER, pad_y=0.06,
    )
    add_textbox(
        s, ix, iy, iw, ih,
        "**Two Direct Decisions:** (1) **Apply NO electron-rejection cut** (rejected pairs are real φ kaons; smooth e^{+}e^{-} continuum is removed by sideband subtraction); "
        "(2) **Fix upper measurement limit at p_{T} < 0.90 GeV/c**, above which K/e d*E*/d*x* bands become inseparable.",
        font_size=10.2, color=TEXT_DARK, valign=MSO_ANCHOR.MIDDLE,
    )

    # =========================================================================
    # SLIDE 21: SELECTED INCOHERENT & INTERMEDIATE CANDIDATE SAMPLES
    # =========================================================================
    s = new_slide(
        prs,
        "§5.3.4 & §5.4 · Incoherent & Intermediate",
        "Final Incoherent (0.30–0.90 GeV/c) and Intermediate (0.10–0.30 GeV/c) Candidate Spectra",
        an_ref="AN §5.3.4, §5.4",
    )
    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y, 5.15, 2.94,
        title="Incoherent Sample (0.30 < p_{T} < 0.90 GeV/c)",
        fill=SOFT_BG, accent_left=CRIMSON, title_color=CRIMSON,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**412 raw ULS pairs** and **9 LS pairs (2.2%)** inside 1.00 < *M*_{KK} < 1.04 GeV/*c*^{2} (754 ULS across *M*_{KK} < 1.20).",
            "**Why LS is not subtracted:** LS is sparse and featureless; ULS sideband subtraction directly removes all smooth non-peaking backgrounds (combinatorial + exclusive continuum).",
            "Divided into **7 *p*_{T} bins** and **5 *y* bins** across |*y*| < 0.5.",
        ],
        font_size=10.5, space_after=3.5, bullet_color=CRIMSON,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 3.08, 5.15, 3.00,
        title="Intermediate Transition Sample (0.10 < p_{T} ≤ 0.30 GeV/c)",
        fill=SOFT_BG, accent_left=TEAL, title_color=TEAL,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Identical event, track & PID cuts** as incoherent (both-sides BBC veto, *N*_{prim} = 2, *N*_{hits} ≥ 20, χ^{2}_{KK} ≤ 10, χ^{2}_{ππ} ≥ 15).",
            "Retains **101 ULS pairs** (6 LS) across 2*m*_{K} < *M*_{KK} < 1.20, and **25 ULS pairs (0 LS)** inside 1.00–1.04 GeV/*c*^{2}.",
            ("**Two equal-width *p*_{T} bins** integrated over |*y*| < 0.5:", [
                "`(0.10, 0.20] GeV/c` (Δ*p*_{T}^{2} = 0.03): **12** window ULS pairs",
                "`(0.20, 0.30] GeV/c` (Δ*p*_{T}^{2} = 0.05): **13** window ULS pairs",
            ]),
        ],
        font_size=10.4, sub_font_size=9.8, space_after=3.2, bullet_color=TEAL,
    )

    add_figure_grid(
        s, CONTENT_X + 5.32, CONTENT_Y, 7.11, 6.08,
        [
            ("incoh_mass", "Unweighted incoherent ULS & LS *M*_{KK} spectrum (412 ULS, 9 LS in window)."),
            ("incoh_pair_pt", "Pair *p*_{T} of the 412 incoherent mass-window candidates."),
            ("yield_fit_int", "Intermediate (0.10 < *p*_{T} ≤ 0.30 GeV/*c*) pileup-weighted ULS *M*_{KK} spectrum."),
            ("incoh_pair_y", "Pair rapidity *y* of the 412 incoherent mass-window candidates."),
        ],
        rows=2, cols=2, gap_x=0.10, gap_y=0.09,
    )

    # =========================================================================
    # SLIDE 22: CONSOLIDATED SUMMARY OF CUTS, CORRECTIONS & REJECTED CUTS
    # =========================================================================
    s = new_slide(
        prs,
        "§5.5–5.6 · Selection Synthesis",
        "Consolidated Map of All Selection Requirements, Corrections, and Studied Alternatives",
        an_ref="AN Tabs. 9–10 (pp. 25–26)",
    )
    add_styled_table(
        s, CONTENT_X, CONTENT_Y, CONTENT_W, 4.10,
        headers=["Selection Requirement", "Physical Motivation", "How Efficiency / Bias Is Handled"],
        rows=[
            ["`zdcmb` trigger (`700001`), 35 good runs", "Mutual *X*n*X*n breakup with zero TOF bias on soft kaons", "Defines *X*n*X*n cross section; *L* = 12.6759 μb^{−1}"],
            ["|*V*_{z} + 5 cm| ≤ 45 cm,  *V*_{r} ≤ 5 cm", "Centered on −5.4 cm diamond; suppresses pileup & 10 cm box", "Data **ε_{Vz} = 0.960/0.959** (outer) + MC *w*_{Vz} (inner)"],
            ["*N*_{prim} = 2 across entire event", "Defines central exclusivity; loses ~14% to random pileup", "Zero-bias MC (~13%) × **f_{Nprim} = 0.984–0.995** (4.1% syst)"],
            ["BBC veto: either-side (coh) / both-sides (int, incoh)", "Rejects hadronic collisions while preserving 1-sided breakup", "Data Söding fits: **ε_{BBC} = 0.826 / 0.975 / 0.955**"],
            ["Both tracks *N*_{hits} ≥ 20 (*N*_{fit} ≥ 21), |*y*| < 0.5", "Matches `StMinuitVertexFinder` threshold & iTPC η edge", "Zero-bias MC embedding (>99.9% post-vertex hit eff.)"],
            ["χ^{2}_{KK} ≤ 15 (coh)  |  χ^{2}_{KK} ≤ 10, χ^{2}_{ππ} ≥ 15 (int, incoh)", "Isolates kaon d*E*/d*x* core; trims upper-sideband pions", "**ε_{PID}^{coh} = 1.00_{−0.02}**  |  17.4M TOF donor weight **w_{PID}**"],
            ["1.00 < *M*_{KK} < 1.04 GeV/*c*^{2}  (ULS pairs)", "Spans ±5Γ_{φ}; outer masses form background sideband", "Global sideband *R* + identical window in MC embedding"],
        ],
        col_weights=[2.05, 2.35, 2.25],
        alignments=[PP_ALIGN.LEFT, PP_ALIGN.LEFT, PP_ALIGN.LEFT],
        font_size=9.5,
    )

    ix, iy, iw, ih = add_card(
        s, CONTENT_X, CONTENT_Y + 4.22, CONTENT_W, 1.86,
        title="Studied & Rejected Cuts (Retained Only Where Valid as Systematic Cross-Checks)",
        fill=WARM_BG, accent_left=AMBER, title_color=AMBER, pad_y=0.06,
    )
    add_bullets(
        s, ix, iy, iw, ih,
        [
            "**Single-track *p*_{T} ≤ 0.20 GeV/*c* (coh):** Removes 0/54 signal pairs vs. 65/72 sideband pairs (rejected; starves background fit).",
            "**Electron-rejection cuts (incoh):** Removes 18 pure φ kaons vs. 19.93 predicted by TOF donors (rejected; sets *p*_{T} < 0.90 GeV/*c* ceiling).",
            "**Either-side BBC veto for *p*_{T} > 0.10 GeV/*c*:** Discards 21% (int) and 35% (incoh) dissociative signal (kept as BBC-mode systematic check, passing Barlow test).",
            "**Wider |*y*| > 0.5 (coh):** Contains 0 mass-window pairs.   **χ^{2}_{KK} ≤ 8 or 15 (int/incoh):** Inferior purity/loss trade-off (kept as PID systematic variations).",
        ],
        font_size=9.8, space_after=2.5, bullet_color=AMBER,
    )
