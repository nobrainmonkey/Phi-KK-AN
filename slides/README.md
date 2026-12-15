# STAR Run-19 Au+Au 200 GeV UPC $\phi(1020) \to K^+ K^-$ Analysis Review Slides

Comprehensive 90-slide widescreen (16:9) PowerPoint presentation generated from the rewritten Analysis Note (`analysis_note/main.typ` / `analysis_note/main.pdf`) for STAR Collaboration PWG / GPC review.

## Output File

- **`STAR_Run19_UPC_Phi_KK_Analysis_Review.pptx`** — **90 slides** (~13.2 MB):
  - **Main Deck (Slides 1–60):** Complete walkthrough of Sections 1–14 of the Analysis Note:
    - **Slides 1–6 (§1):** Physics motivation, three pair-$p_T$ regimes, master cross-section formula, and six experimental design principles unique to near-threshold $K^+K^-$ reconstruction.
    - **Slides 7–9 (§2):** Run-19 `SL23e` dataset, full iTPC upgrade, `zdcmb` (`700001`) hardware trigger, database luminosity QA, and BES-II bad-run rejection ($L_{\text{nominal}} = 12.6759\,\mu\text{b}^{-1}$).
    - **Slides 10–12 (§3):** Primary-vertex window ($|V_z + 5\,\text{cm}| \le 45\,\text{cm}$, $V_r \le 5\,\text{cm}$), `lastDSM(1)` BBC forward veto modes (either-side vs. both-sides), and whole-event $N_{\text{prim}} = 2$ exclusivity.
    - **Slides 13–16 (§4):** `StMinuitVertexFinder` (`MinTrack = 2`), iTPC 40-row hit distributions, TPC $\mathrm{d}E/\mathrm{d}x$ variables, 70–80% peripheral TOF kaon $\langle n\sigma_K \rangle(p)$ recentering, and in-situ UPC $\phi \to K^+K^-$ tag-and-probe check.
    - **Slides 17–22 (§5):** Coherent ($p_T \le 0.10\,\text{GeV}/c$, 54 ULS / 0 LS), incoherent ($0.30 < p_T < 0.90\,\text{GeV}/c$, 412 ULS / 9 LS, including the 5.2M TOF-donor electron-crossing proof), and intermediate ($0.10 < p_T \le 0.30\,\text{GeV}/c$, 25 ULS / 0 LS) selections, cutflows, and consolidated cut-to-correction summary.
    - **Slides 23–26 (§6):** Mechanism and data signatures of 40 $\mu$s out-of-time TPC pileup, TOF + ZDC timing vertex calibration, drift-half topology proof, per-pair weight assignment, and closure/toy uncertainties.
    - **Slides 27–30 (§7):** 13-bin $p_T$ and 8-bin $y$ binning, global sideband ratio $R = B_{\text{win}}/B_{\text{out}}$, 1,000-trial Poisson bootstrap $\sigma_R$, correlated bin variance, 1-D per-bin fits, and MC line-shape template cross-checks.
    - **Slides 31–36 (§8):** Four data-driven corrections ($\varepsilon_{V_z}$, $\varepsilon_{\text{BBC}}$ across all three regions with ZDC neutron breakup & multi-pion continuum proofs, $\varepsilon_{\text{PID}}^{\text{coh}}$ & 17.4M TOF donor map $w_{\text{PID}}$, and $f_{N_{\text{prim}}}$).
    - **Slides 37–45 (§9):** 64.9M zero-bias MC embedding production, 2-D $(r, R_{\text{ZDC}})$ and mixture $V_z$ reweighting, near-threshold mass-shift and track validation, non-circular $p_T$ priors ($\rho^0$, frozen 11-point $D_{11}$, $\phi$ scan), acceptance $\times$ efficiency & SCHC $\sin^2\theta$ sensitivity, region-specific unfolding (3-iter, 1-iter $2\times 4$, 1-D bin-by-bin), 10,000 Poisson toys at 39 coherent pairs, and explicit simulation scope audit.
    - **Slides 46–49 (§10):** Global normalization table, integrated mid-rapidity cross sections ($\sigma_{\text{coh}}$, $\sigma_{\text{int}}$, $\sigma_{\text{incoh}}$), differential $\mathrm{d}\sigma/\mathrm{d}p_T$, $\mathrm{d}\sigma/\mathrm{d}y$, $\mathrm{d}\sigma/\mathrm{d}p_T^2$ spectra, and complete 21-bin numerical cross-section tables.
    - **Slides 50–53 (§11):** Linear inter-bin $\sigma_R$ correlation, automated `cuts.h` regeneration, Barlow subset rules (and edge cases), integrated systematic budgets, stepwise $V_r \le 3\,\text{cm}$ audit, and differential systematic profiles.
    - **Slides 54–56 (§12):** Joint 13-point Woods-Saxon + nucleon fit ($R_{\text{WS}}$ and $b$), Cholesky 68% bands, 31 signed-spectrum refits, cross-region overlap bounds, and physical caveats.
    - **Slides 57–58 (§13):** Comparison with **bSat** color-dipole predictions at $W_{\gamma N} = 14.3\,\text{GeV}$ ($XnXn$ photon flux factor $5.83$).
    - **Slides 59–60 (§14):** Executive summary and 8 open items for PWG / GPC discussion.
  - **Backup Deck (Slides 61–90 / `B1–B30`):** Complete backup directory (`B1`), peripheral TOF kaon fits, rapidity-sliced mass spectra, multi-species PID plots, **Appendix A** single-track distributions, full 9-bin pileup lookup table, **Appendix B** all 21 differential mass fits, luminous-region & BBC Söding tables, TOF donor & $f_{N_{\text{prim}}}$ diagnostics, MC weighting/resolution/unfolding/10k-toy checks, 20-item MC validation matrix, 21-bin differential systematic breakdown table, and **Appendix C** complete variation tables.

## Rebuilding from Source

Requirements: `pdftoppm` (Poppler), `typst`, and Python with `python-pptx` + `Pillow` (installed in `../.venv`).

```bash
# Regenerate PNG figure/equation cache (if needed), build the 90-slide PPTX, and run layout QA:
../.venv/bin/python prepare_assets.py
../.venv/bin/python build_slides.py
../.venv/bin/python audit_slides.py
```
