#!/usr/bin/env python3
"""Master builder for the 90-slide STAR Run-19 UPC phi -> K+K- Analysis Review PPTX."""

from __future__ import annotations

from pathlib import Path

from backup_slides import build_backup
from main_part1_selection import build_part1
from main_part2_corrections import build_part2
from main_part3_results import build_part3
from pptx_theme import EQS_DIR, FIGS_DIR, SLIDES_DIR, create_presentation, finalize_slide_numbers
from prepare_assets import EQUATIONS, FIGURES, render_equations, render_figures

OUT_PPTX = SLIDES_DIR / "STAR_Run19_UPC_Phi_KK_Analysis_Review.pptx"


def ensure_assets() -> None:
    missing_eqs = [k for k in EQUATIONS if not (EQS_DIR / f"{k}.png").exists()]
    missing_figs = [k for k in FIGURES if not (FIGS_DIR / f"{k}.png").exists()]
    if missing_eqs:
        render_equations()
    if missing_figs:
        render_figures()


def main() -> None:
    ensure_assets()
    prs = create_presentation()

    build_part1(prs)
    n1 = len(prs.slides)
    build_part2(prs)
    n2 = len(prs.slides)
    build_part3(prs)
    main_count = len(prs.slides)

    build_backup(prs)
    total_count = len(prs.slides)

    finalize_slide_numbers(prs, main_count=main_count)
    prs.save(str(OUT_PPTX))
    size_mb = OUT_PPTX.stat().st_size / (1024 * 1024)
    print(
        f"Built {OUT_PPTX.name}: {total_count} slides "
        f"(Main: {main_count} [P1={n1}, P2={n2-n1}, P3={main_count-n2}], "
        f"Backup: {total_count - main_count}) — {size_mb:.2f} MB"
    )


if __name__ == "__main__":
    main()
