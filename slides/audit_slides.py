#!/usr/bin/env python3
"""Comprehensive geometric, aspect-ratio, and text-overflow QA auditor for the PPTX deck."""

from __future__ import annotations

import io
import math
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE_TYPE

PPTX_PATH = Path(__file__).resolve().parent / "STAR_Run19_UPC_Phi_KK_Analysis_Review.pptx"
EMU_PER_INCH = 914400.0
EMU_PER_PT = 12700.0


def _in(emu: int) -> float:
    return emu / EMU_PER_INCH


def _estimate_tf_height_in(tf, avail_w_in: float) -> float:
    """Conservative height estimate (inches) for wrapped paragraphs in a text_frame."""
    pad_lr = _in((tf.margin_left or 0) + (tf.margin_right or 0))
    pad_tb = _in((tf.margin_top or 0) + (tf.margin_bottom or 0))
    usable_w_pt = max(24.0, (avail_w_in - pad_lr) * 72.0)

    total_pt = 0.0
    for p in tf.paragraphs:
        runs = p.runs
        text = "".join(r.text for r in runs)
        if not text.strip():
            continue
        sizes = [r.font.size.pt for r in runs if r.font.size is not None]
        fsize = max(sizes) if sizes else 11.0
        # Average glyph width for Calibri ~ 0.49 * font_size (slightly wider if bold/uppercase)
        avg_char_pt = 0.51 * fsize
        # Account for hanging indent marL
        marL_emu = int(p._p.pPr.get("marL", "0")) if p._p.pPr is not None and p._p.pPr.get("marL") else 0
        indent_emu = int(p._p.pPr.get("indent", "0")) if p._p.pPr is not None and p._p.pPr.get("indent") else 0
        eff_w_pt = max(20.0, usable_w_pt - max(0.0, (marL_emu + indent_emu) / EMU_PER_PT))
        chars_per_line = max(8.0, eff_w_pt / avg_char_pt)
        n_lines = 0
        for seg in text.split("\n"):
            n_lines += max(1, math.ceil(len(seg) / chars_per_line))
        lsp = p.line_spacing if isinstance(p.line_spacing, (int, float)) else 1.15
        space_after = p.space_after.pt if p.space_after is not None else 0.0
        space_before = p.space_before.pt if p.space_before is not None else 0.0
        total_pt += n_lines * (fsize * lsp * 1.16) + space_after + space_before
    return pad_tb + total_pt / 72.0


def audit() -> int:
    prs = Presentation(str(PPTX_PATH))
    sw = _in(prs.slide_width)
    sh = _in(prs.slide_height)

    issues: list[str] = []
    pic_count = 0
    table_count = 0

    for s_idx, slide in enumerate(prs.slides, start=1):
        for sh_idx, shape in enumerate(slide.shapes):
            x, y, w, h = _in(shape.left), _in(shape.top), _in(shape.width), _in(shape.height)
            # 1. Canvas bounds check
            if x < -0.02 or y < -0.02 or x + w > sw + 0.03 or y + h > sh + 0.03:
                issues.append(f"Slide {s_idx}: shape #{sh_idx} ({shape.name}) out of canvas ({x:.2f},{y:.2f},{w:.2f}x{h:.2f})")

            # 2. Content vs. footer boundary check (slides >= 2)
            if s_idx >= 2 and 0.88 <= y < 7.10 and (y + h) > 7.13:
                issues.append(f"Slide {s_idx}: content shape #{sh_idx} ({shape.name}) crosses footer at y+h={y+h:.2f}\"")

            # 3. Picture aspect-ratio fidelity check
            if shape.shape_type == MSO_SHAPE_TYPE.PICTURE:
                pic_count += 1
                with Image.open(io.BytesIO(shape.image.blob)) as im:
                    px_w, px_h = im.size
                nat_ar = px_w / float(px_h)
                box_ar = w / float(h)
                if abs(nat_ar - box_ar) / nat_ar > 0.015:
                    issues.append(
                        f"Slide {s_idx}: picture #{sh_idx} distorted (box AR={box_ar:.3f} vs native={nat_ar:.3f})"
                    )

            # 4. Textbox overflow check
            if shape.has_text_frame and shape.shape_type != MSO_SHAPE_TYPE.TABLE:
                est_h = _estimate_tf_height_in(shape.text_frame, w)
                if est_h > h * 1.04 and h > 0.30:
                    preview = shape.text_frame.text.strip().replace("\n", " ")[:60]
                    issues.append(
                        f"Slide {s_idx}: text overflow risk (est {est_h:.2f}\" > box {h:.2f}\") in '{preview}...'"
                    )

            # 5. Table cell height check
            if shape.has_table:
                table_count += 1
                tbl = shape.table
                col_ws = [_in(c.width) for c in tbl.columns]
                req_table_h = 0.0
                for r_i, row in enumerate(tbl.rows):
                    row_req = _in(row.height)
                    for c_i, cell in enumerate(row.cells):
                        ch = _estimate_tf_height_in(cell.text_frame, col_ws[c_i])
                        row_req = max(row_req, ch)
                    req_table_h += row_req
                if req_table_h > h * 1.03:
                    issues.append(
                        f"Slide {s_idx}: table height tight (est {req_table_h:.2f}\" > allocated {h:.2f}\", {len(tbl.rows)} rows)"
                    )

    print(
        f"Audited {len(prs.slides)} slides ({pic_count} pictures, {table_count} tables): "
        f"{len(issues)} warnings/issues found."
    )
    for msg in issues:
        print("  [WARN]", msg)
    return len(issues)


if __name__ == "__main__":
    raise SystemExit(0 if audit() == 0 else 1)
