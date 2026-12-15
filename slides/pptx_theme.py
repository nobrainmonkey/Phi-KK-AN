#!/usr/bin/env python3
"""Reusable PowerPoint theme, rich-text parser, and aspect-locked layout primitives."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Sequence

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Emu, Inches, Pt

SLIDES_DIR = Path(__file__).resolve().parent
FIGS_DIR = SLIDES_DIR / "assets" / "figs"
EQS_DIR = SLIDES_DIR / "assets" / "eqs"

# 16:9 Widescreen dimensions (inches)
SLIDE_W = 13.333
SLIDE_H = 7.500

CONTENT_X = 0.45
CONTENT_Y = 0.92
CONTENT_W = 12.433
CONTENT_H = 6.12  # Bottom of content zone = 7.04", safely above footer at 7.13"

# Color palette — crisp academic STAR / BNL scientific review aesthetic
NAVY = RGBColor(16, 42, 67)          # #102A43 primary headings & table headers
ACCENT_BLUE = RGBColor(26, 95, 180)  # #1A5FB4 coherent / primary accent
TEAL = RGBColor(14, 116, 144)        # #0E7490 intermediate / calibration accent
CRIMSON = RGBColor(180, 35, 24)      # #B42318 incoherent / alert / cut highlight
AMBER = RGBColor(180, 83, 9)         # #B45309 caution / key takeaway stripe
FOREST = RGBColor(21, 128, 61)       # #15803D validation pass / closure green

TEXT_DARK = RGBColor(24, 39, 56)     # #182738 primary body text
SLATE = RGBColor(72, 101, 129)       # #486581 subtitles & captions
MUTED = RGBColor(110, 132, 156)      # #6E849C footer text
WHITE = RGBColor(255, 255, 255)

SOFT_BG = RGBColor(244, 247, 251)    # #F4F7FB card background
BLUE_TINT = RGBColor(235, 243, 254)  # #EBF3FE highlight row / formula tint
TEAL_TINT = RGBColor(236, 250, 252)  # #ECFAFC teal tint
RED_TINT = RGBColor(254, 242, 242)   # #FEF2F2 crimson tint
WARM_BG = RGBColor(255, 249, 235)    # #FFF9EB takeaway callout background
GREEN_TINT = RGBColor(240, 253, 244) # #F0FDF4 validation card background
ZEBRA_BG = RGBColor(247, 250, 253)   # #F7FAFD alternating table row
BORDER_GRAY = RGBColor(214, 224, 235)# #D6E0EB subtle border
LIGHT_RULE = RGBColor(228, 234, 241) # #E4EAF1 thin divider

FONT_SANS = "Calibri"
FONT_MONO = "Consolas"

_TOKEN_RE = re.compile(r"(`[^`]+`|\*[^*]+\*|_\{[^}]+\}|\^\{[^}]+\})")


def create_presentation() -> Presentation:
    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W)
    prs.slide_height = Inches(SLIDE_H)
    return prs


def _set_subscript(run, is_sub: bool = True) -> None:
    rPr = run._r.get_or_add_rPr()
    rPr.set("baseline", "-25000" if is_sub else "30000")


def _set_hanging_indent(paragraph, left_in: float, hang_in: float) -> None:
    pPr = paragraph._p.get_or_add_pPr()
    pPr.set("marL", str(int(Inches(left_in))))
    pPr.set("indent", str(int(Inches(-hang_in))))


def _set_cell_border(cell, side: str, color_hex: str = "D6E0EB", width_pt: float = 0.6) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tag = f"a:ln{side}"
    existing = tcPr.find(qn(tag))
    if existing is not None:
        tcPr.remove(existing)
    ln = OxmlElement(tag)
    ln.set("w", str(int(Pt(width_pt))))
    ln.set("cap", "flat")
    ln.set("cmpd", "sng")
    ln.set("algn", "ctr")
    solid = OxmlElement("a:solidFill")
    srgb = OxmlElement("a:srgbClr")
    srgb.set("val", color_hex)
    solid.append(srgb)
    ln.append(solid)
    tcPr.append(ln)


def _clear_cell_borders(cell) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    for side in ("L", "R", "T", "B"):
        tag = f"a:ln{side}"
        existing = tcPr.find(qn(tag))
        if existing is not None:
            tcPr.remove(existing)
        ln = OxmlElement(tag)
        no_fill = OxmlElement("a:noFill")
        ln.append(no_fill)
        tcPr.append(ln)


def populate_rich_runs(
    paragraph,
    text: str,
    font_size: float = 13.0,
    color: RGBColor = TEXT_DARK,
    bold_default: bool = False,
    bold_color: RGBColor | None = None,
    font_name: str = FONT_SANS,
) -> None:
    """Parse **bold**, *italic*, `code`, _{sub}, and ^{sup} into native PPTX runs."""
    segments = text.split("**")
    for idx, seg in enumerate(segments):
        if not seg:
            continue
        is_bold = bold_default or (idx % 2 == 1)
        seg_color = (bold_color if (idx % 2 == 1 and bold_color is not None) else color)
        pos = 0
        for m in _TOKEN_RE.finditer(seg):
            if m.start() > pos:
                plain = seg[pos:m.start()]
                r = paragraph.add_run()
                r.text = plain
                r.font.name = font_name
                r.font.size = Pt(font_size)
                r.font.bold = is_bold
                r.font.color.rgb = seg_color
            tok = m.group(0)
            r = paragraph.add_run()
            r.font.size = Pt(font_size)
            r.font.bold = is_bold
            r.font.color.rgb = seg_color
            if tok.startswith("`") and tok.endswith("`"):
                r.text = tok[1:-1]
                r.font.name = FONT_MONO
                r.font.size = Pt(max(8.0, font_size - 0.8))
            elif tok.startswith("*") and tok.endswith("*"):
                r.text = tok[1:-1]
                r.font.name = font_name
                r.font.italic = True
            elif tok.startswith("_{") and tok.endswith("}"):
                r.text = tok[2:-1]
                r.font.name = font_name
                _set_subscript(r, is_sub=True)
            elif tok.startswith("^{") and tok.endswith("}"):
                r.text = tok[2:-1]
                r.font.name = font_name
                _set_subscript(r, is_sub=False)
            pos = m.end()
        if pos < len(seg):
            r = paragraph.add_run()
            r.text = seg[pos:]
            r.font.name = font_name
            r.font.size = Pt(font_size)
            r.font.bold = is_bold
            r.font.color.rgb = seg_color


def add_textbox(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    text: str,
    font_size: float = 13.0,
    color: RGBColor = TEXT_DARK,
    bold: bool = False,
    bold_color: RGBColor | None = None,
    align: PP_ALIGN = PP_ALIGN.LEFT,
    valign: MSO_ANCHOR = MSO_ANCHOR.TOP,
    line_spacing: float = 1.12,
):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.02)
    tf.margin_right = Inches(0.02)
    tf.margin_top = Inches(0.01)
    tf.margin_bottom = Inches(0.01)
    tf.vertical_anchor = valign
    lines = text.split("\n")
    for i, line in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = line_spacing
        if i > 0:
            p.space_before = Pt(2)
        populate_rich_runs(
            p,
            line,
            font_size=font_size,
            color=color,
            bold_default=bold,
            bold_color=bold_color,
        )
    return tb


def new_slide(
    prs: Presentation,
    section_pill: str,
    title: str,
    an_ref: str = "",
    pill_color: RGBColor = ACCENT_BLUE,
    is_backup: bool = False,
):
    """Create a framed content slide with header breadcrumb, title, AN ref, and footer."""
    blank_layout = prs.slide_layouts[6]
    slide = prs.slides.add_slide(blank_layout)

    # Top accent bar
    top_bar = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(SLIDE_W), Inches(0.055)
    )
    top_bar.fill.solid()
    top_bar.fill.fore_color.rgb = TEAL if is_backup else NAVY
    top_bar.line.fill.background()

    # Section pill
    pill_w = min(4.2, max(1.9, 0.088 * len(section_pill) + 0.36))
    pill = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(CONTENT_X), Inches(0.13), Inches(pill_w), Inches(0.22)
    )
    pill.adjustments[0] = 0.45
    pill.fill.solid()
    pill.fill.fore_color.rgb = pill_color
    pill.line.fill.background()
    tf = pill.text_frame
    tf.word_wrap = False
    tf.margin_left = Inches(0.08)
    tf.margin_right = Inches(0.08)
    tf.margin_top = Inches(0.01)
    tf.margin_bottom = Inches(0.01)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = section_pill.upper()
    r.font.name = FONT_SANS
    r.font.size = Pt(8.5)
    r.font.bold = True
    r.font.color.rgb = WHITE

    # Top-right AN reference badge
    if an_ref:
        ref_w = min(3.4, max(1.4, 0.078 * len(an_ref) + 0.30))
        ref_box = slide.shapes.add_shape(
            MSO_SHAPE.ROUNDED_RECTANGLE,
            Inches(CONTENT_X + CONTENT_W - ref_w),
            Inches(0.13),
            Inches(ref_w),
            Inches(0.22),
        )
        ref_box.adjustments[0] = 0.45
        ref_box.fill.solid()
        ref_box.fill.fore_color.rgb = SOFT_BG
        ref_box.line.color.rgb = BORDER_GRAY
        ref_box.line.width = Pt(0.6)
        rtf = ref_box.text_frame
        rtf.word_wrap = False
        rtf.margin_left = Inches(0.06)
        rtf.margin_right = Inches(0.06)
        rtf.margin_top = Inches(0.01)
        rtf.margin_bottom = Inches(0.01)
        rtf.vertical_anchor = MSO_ANCHOR.MIDDLE
        rp = rtf.paragraphs[0]
        rp.alignment = PP_ALIGN.CENTER
        populate_rich_runs(rp, an_ref, font_size=8.5, color=SLATE, bold_default=True)

    # Slide title (auto-scale slightly if long so it stays on 1 crisp line)
    plain_len = len(re.sub(r"(\*\*|\*|`|_{|}|\^{)", "", title))
    title_pt = 20.0 if plain_len <= 68 else (18.2 if plain_len <= 82 else 16.6)
    add_textbox(
        slide,
        CONTENT_X,
        0.38,
        CONTENT_W,
        0.42,
        title,
        font_size=title_pt,
        color=NAVY,
        bold=True,
        valign=MSO_ANCHOR.MIDDLE,
        line_spacing=1.05,
    )

    # Header divider line
    rule = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(CONTENT_X), Inches(0.84), Inches(CONTENT_W), Inches(0.012)
    )
    rule.fill.solid()
    rule.fill.fore_color.rgb = LIGHT_RULE
    rule.line.fill.background()

    # Footer divider line
    frule = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(CONTENT_X), Inches(7.13), Inches(CONTENT_W), Inches(0.010)
    )
    frule.fill.solid()
    frule.fill.fore_color.rgb = LIGHT_RULE
    frule.line.fill.background()

    # Footer left caption
    add_textbox(
        slide,
        CONTENT_X,
        7.17,
        9.6,
        0.24,
        "STAR Run-19 Au+Au √*s*_{NN} = 200 GeV  ·  Exclusive φ(1020) → K^{+}K^{-} Photoproduction (XnXn)  ·  Xihe Han",
        font_size=8.5,
        color=MUTED,
        valign=MSO_ANCHOR.MIDDLE,
    )
    return slide


def finalize_slide_numbers(prs: Presentation, main_count: int) -> None:
    """Stamp accurate 'k / N' on main slides and 'B# / M (total)' on backup slides."""
    total = len(prs.slides)
    backup_total = max(0, total - main_count)
    for idx, slide in enumerate(prs.slides, start=1):
        if idx == 1:
            continue  # Skip cover slide
        if idx <= main_count:
            label = f"{idx} / {main_count}"
            col = SLATE
        else:
            b_idx = idx - main_count
            label = f"Backup B{b_idx} / B{backup_total}   ({idx})"
            col = TEAL
        add_textbox(
            slide,
            CONTENT_X + CONTENT_W - 2.6,
            7.16,
            2.6,
            0.25,
            f"**{label}**",
            font_size=8.8,
            color=col,
            align=PP_ALIGN.RIGHT,
            valign=MSO_ANCHOR.MIDDLE,
        )


def add_card(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str | None = None,
    fill: RGBColor = SOFT_BG,
    border: RGBColor | None = BORDER_GRAY,
    accent_left: RGBColor | None = None,
    title_color: RGBColor = NAVY,
    title_size: float = 12.2,
    pad_x: float = 0.13,
    pad_y: float = 0.09,
) -> tuple[float, float, float, float]:
    """Draw a clean card container and return inner (ix, iy, iw, ih) bounds."""
    rect = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    rect.adjustments[0] = 0.025
    rect.fill.solid()
    rect.fill.fore_color.rgb = fill
    if border is not None:
        rect.line.color.rgb = border
        rect.line.width = Pt(0.75)
    else:
        rect.line.fill.background()

    left_offset = 0.0
    if accent_left is not None:
        bar_w = 0.055
        bar = slide.shapes.add_shape(
            MSO_SHAPE.RECTANGLE, Inches(x), Inches(y + 0.02), Inches(bar_w), Inches(max(0.05, h - 0.04))
        )
        bar.fill.solid()
        bar.fill.fore_color.rgb = accent_left
        bar.line.fill.background()
        left_offset = bar_w + 0.03

    ix = x + pad_x + left_offset
    iw = w - 2 * pad_x - left_offset
    iy = y + pad_y
    ih = h - 2 * pad_y

    if title:
        th = 0.27
        add_textbox(
            slide,
            ix,
            iy - 0.01,
            iw,
            th,
            title,
            font_size=title_size,
            color=title_color,
            bold=True,
            valign=MSO_ANCHOR.MIDDLE,
        )
        iy += th + 0.03
        ih -= th + 0.03

    return ix, iy, iw, ih


def add_bullets(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    items: Sequence[str | tuple[str, Sequence[str]]],
    font_size: float = 12.4,
    sub_font_size: float | None = None,
    space_after: float = 4.5,
    line_spacing: float = 1.12,
    bullet_color: RGBColor = ACCENT_BLUE,
    bold_color: RGBColor = NAVY,
):
    """Render clean 1- or 2-level rich-text bullet lists with true hanging indents."""
    if sub_font_size is None:
        sub_font_size = max(9.5, font_size - 1.1)
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.02)
    tf.margin_right = Inches(0.03)
    tf.margin_top = Inches(0.01)
    tf.margin_bottom = Inches(0.01)

    first = True
    for entry in items:
        if isinstance(entry, tuple):
            head, subs = entry
        else:
            head, subs = entry, []

        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.line_spacing = line_spacing
        p.space_after = Pt(2.0 if subs else space_after)
        _set_hanging_indent(p, left_in=0.19, hang_in=0.17)

        br = p.add_run()
        br.text = "▸ "
        br.font.name = FONT_SANS
        br.font.size = Pt(font_size)
        br.font.bold = True
        br.font.color.rgb = bullet_color

        populate_rich_runs(
            p, head, font_size=font_size, color=TEXT_DARK, bold_color=bold_color
        )

        for j, sub in enumerate(subs):
            sp = tf.add_paragraph()
            sp.line_spacing = max(1.06, line_spacing - 0.03)
            sp.space_after = Pt(space_after if j == len(subs) - 1 else 2.0)
            _set_hanging_indent(sp, left_in=0.38, hang_in=0.15)

            sbr = sp.add_run()
            sbr.text = "– "
            sbr.font.name = FONT_SANS
            sbr.font.size = Pt(sub_font_size)
            sbr.font.bold = True
            sbr.font.color.rgb = SLATE

            populate_rich_runs(
                sp, sub, font_size=sub_font_size, color=TEXT_DARK, bold_color=bold_color
            )
    return tb


def _place_aspect_locked_image(
    slide, png_path: Path, box_x: float, box_y: float, box_w: float, box_h: float
) -> tuple[float, float, float, float]:
    if not png_path.exists():
        raise FileNotFoundError(f"Missing PNG asset: {png_path}")
    with Image.open(png_path) as im:
        px_w, px_h = im.size
    aspect = px_w / float(px_h)
    if box_w / float(box_h) > aspect:
        draw_h = box_h
        draw_w = box_h * aspect
    else:
        draw_w = box_w
        draw_h = box_w / aspect
    draw_x = box_x + 0.5 * (box_w - draw_w)
    draw_y = box_y + 0.5 * (box_h - draw_h)
    slide.shapes.add_picture(
        str(png_path), Inches(draw_x), Inches(draw_y), Inches(draw_w), Inches(draw_h)
    )
    return draw_x, draw_y, draw_w, draw_h


def add_equation_card(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    eq_key: str,
    note: str | None = None,
    eq_tag: str | None = None,
    fill: RGBColor = BLUE_TINT,
    accent: RGBColor = ACCENT_BLUE,
):
    """Place a Typst-rendered transparent equation inside a clean formula card."""
    ix, iy, iw, ih = add_card(
        slide,
        x,
        y,
        w,
        h,
        title=None,
        fill=fill,
        border=BORDER_GRAY,
        accent_left=accent,
        pad_x=0.10,
        pad_y=0.06,
    )
    note_h = 0.0
    if note:
        chars_per_line = max(40, int(iw * 13.0))
        n_lines = max(1, (len(note) + chars_per_line - 1) // chars_per_line)
        note_h = 0.22 * n_lines + 0.04
    tag_w = 0.88 if (eq_tag and len(eq_tag) > 8) else (0.68 if eq_tag else 0.0)
    eq_w = iw - tag_w
    eq_h = max(0.28, ih - note_h - (0.03 if note else 0.0))
    eq_png = EQS_DIR / f"{eq_key}.png"
    _place_aspect_locked_image(slide, eq_png, ix, iy, eq_w, eq_h)
    if eq_tag:
        add_textbox(
            slide,
            ix + iw - tag_w + 0.02,
            iy,
            tag_w - 0.02,
            eq_h,
            f"**{eq_tag}**",
            font_size=9.2,
            color=SLATE,
            align=PP_ALIGN.RIGHT,
            valign=MSO_ANCHOR.MIDDLE,
        )
    if note:
        add_textbox(
            slide,
            ix,
            iy + ih - note_h,
            iw,
            note_h,
            note,
            font_size=9.8,
            color=SLATE,
            align=PP_ALIGN.CENTER,
            valign=MSO_ANCHOR.MIDDLE,
        )


def add_figure_panel(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    fig_key: str,
    caption: str | None = None,
    border: bool = True,
    pad: float = 0.05,
    caption_size: float = 9.2,
):
    """Place a white-framed scientific plot preserving exact native aspect ratio."""
    if border:
        frame = slide.shapes.add_shape(
            MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h)
        )
        frame.adjustments[0] = 0.018
        frame.fill.solid()
        frame.fill.fore_color.rgb = WHITE
        frame.line.color.rgb = BORDER_GRAY
        frame.line.width = Pt(0.65)

    cap_h = 0.0
    if caption:
        # Estimate lines needed for caption conservatively
        chars_per_line = max(20, int((w - 2 * pad) * 13.2))
        plain_len = len(re.sub(r"(\*\*|\*|`|_{|}|\^{)", "", caption))
        n_lines = max(1, (plain_len + chars_per_line - 1) // chars_per_line)
        cap_h = min(0.68, 0.185 * n_lines + 0.05)

    img_x = x + pad
    img_y = y + pad
    img_w = max(0.3, w - 2 * pad)
    img_h = max(0.3, h - 2 * pad - cap_h)
    _place_aspect_locked_image(slide, FIGS_DIR / f"{fig_key}.png", img_x, img_y, img_w, img_h)

    if caption:
        add_textbox(
            slide,
            x + pad,
            y + h - cap_h - 0.02,
            w - 2 * pad,
            cap_h,
            caption,
            font_size=caption_size,
            color=SLATE,
            align=PP_ALIGN.CENTER,
            valign=MSO_ANCHOR.MIDDLE,
            line_spacing=1.04,
        )


def add_figure_grid(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    cells: Sequence[tuple[str, str | None] | None],
    rows: int,
    cols: int,
    gap_x: float = 0.10,
    gap_y: float = 0.09,
    border: bool = True,
    caption_size: float = 8.8,
):
    """Lay out a rows x cols grid of aspect-locked figures with optional captions."""
    cell_w = (w - (cols - 1) * gap_x) / float(cols)
    cell_h = (h - (rows - 1) * gap_y) / float(rows)
    for idx, item in enumerate(cells):
        if item is None or idx >= rows * cols:
            continue
        r = idx // cols
        c = idx % cols
        cx = x + c * (cell_w + gap_x)
        cy = y + r * (cell_h + gap_y)
        fig_key, cap = item
        add_figure_panel(
            slide,
            cx,
            cy,
            cell_w,
            cell_h,
            fig_key,
            caption=cap,
            border=border,
            pad=0.04,
            caption_size=caption_size,
        )


def add_styled_table(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    headers: Sequence[str],
    rows: Sequence[Sequence[str]],
    col_weights: Sequence[float] | None = None,
    alignments: Sequence[PP_ALIGN] | None = None,
    font_size: float = 10.2,
    header_font_size: float | None = None,
    header_fill: RGBColor = NAVY,
    highlight_rows: set[int] | None = None,
    row_height: float | None = None,
):
    """Create a publication-style editable table with rich text and clean borders."""
    n_rows = len(rows) + 1
    n_cols = len(headers)
    if header_font_size is None:
        header_font_size = font_size
    if highlight_rows is None:
        highlight_rows = set()

    t_shape = slide.shapes.add_table(
        n_rows, n_cols, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    table = t_shape.table

    if col_weights is None:
        col_weights = [1.0] * n_cols
    tot_w = float(sum(col_weights))
    for c_idx, cw in enumerate(col_weights):
        table.columns[c_idx].width = Inches(w * (cw / tot_w))

    each_h = row_height if row_height is not None else (h / float(n_rows))
    for r_idx in range(n_rows):
        table.rows[r_idx].height = Inches(each_h)

    if alignments is None:
        alignments = [PP_ALIGN.LEFT] + [PP_ALIGN.CENTER] * (n_cols - 1)

    # Header row
    for c_idx, h_text in enumerate(headers):
        cell = table.cell(0, c_idx)
        cell.fill.solid()
        cell.fill.fore_color.rgb = header_fill
        cell.vertical_anchor = MSO_ANCHOR.MIDDLE
        cell.margin_left = Inches(0.06)
        cell.margin_right = Inches(0.06)
        cell.margin_top = Inches(0.025)
        cell.margin_bottom = Inches(0.025)
        _clear_cell_borders(cell)
        _set_cell_border(cell, "B", "102A43", 1.2)
        p = cell.text_frame.paragraphs[0]
        p.alignment = alignments[c_idx]
        p.line_spacing = 1.03
        populate_rich_runs(
            p, h_text, font_size=header_font_size, color=WHITE, bold_default=True
        )

    # Body rows
    for r_idx, row_vals in enumerate(rows):
        is_hi = r_idx in highlight_rows
        bg = BLUE_TINT if is_hi else (WHITE if r_idx % 2 == 0 else ZEBRA_BG)
        for c_idx, val in enumerate(row_vals):
            cell = table.cell(r_idx + 1, c_idx)
            cell.fill.solid()
            cell.fill.fore_color.rgb = bg
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            cell.margin_left = Inches(0.06)
            cell.margin_right = Inches(0.06)
            cell.margin_top = Inches(0.02)
            cell.margin_bottom = Inches(0.02)
            _clear_cell_borders(cell)
            border_hex = "9FB3C8" if (r_idx == len(rows) - 1 or is_hi) else "E4EAF1"
            _set_cell_border(cell, "B", border_hex, 0.9 if r_idx == len(rows) - 1 else 0.5)
            p = cell.text_frame.paragraphs[0]
            p.alignment = alignments[c_idx]
            p.line_spacing = 1.04
            populate_rich_runs(
                p,
                val,
                font_size=font_size,
                color=NAVY if is_hi else TEXT_DARK,
                bold_default=is_hi,
                bold_color=NAVY,
            )
    return t_shape


def add_kpi_cards(
    slide,
    x: float,
    y: float,
    w: float,
    h: float,
    cards: Sequence[tuple[str, str, str, RGBColor]],
    gap: float = 0.14,
):
    """Render a horizontal row of (label, big_value, subtext, accent_color) KPI cards."""
    n = len(cards)
    cw = (w - (n - 1) * gap) / float(n)
    for i, (label, big_val, subtext, accent) in enumerate(cards):
        cx = x + i * (cw + gap)
        rect = slide.shapes.add_shape(
            MSO_SHAPE.ROUNDED_RECTANGLE, Inches(cx), Inches(y), Inches(cw), Inches(h)
        )
        rect.adjustments[0] = 0.04
        rect.fill.solid()
        rect.fill.fore_color.rgb = SOFT_BG
        rect.line.color.rgb = BORDER_GRAY
        rect.line.width = Pt(0.75)

        top = slide.shapes.add_shape(
            MSO_SHAPE.RECTANGLE, Inches(cx), Inches(y), Inches(cw), Inches(0.055)
        )
        top.fill.solid()
        top.fill.fore_color.rgb = accent
        top.line.fill.background()

        add_textbox(
            slide,
            cx + 0.10,
            y + 0.08,
            cw - 0.20,
            0.24,
            f"**{label}**",
            font_size=10.2,
            color=accent,
            valign=MSO_ANCHOR.MIDDLE,
        )
        add_textbox(
            slide,
            cx + 0.08,
            y + 0.31,
            cw - 0.16,
            max(0.36, h - 0.58),
            f"**{big_val}**",
            font_size=14.5 if len(big_val) < 16 else (12.8 if len(big_val) < 24 else 11.6),
            color=NAVY,
            valign=MSO_ANCHOR.MIDDLE,
        )
        add_textbox(
            slide,
            cx + 0.08,
            y + h - 0.27,
            cw - 0.16,
            0.24,
            subtext,
            font_size=8.8,
            color=SLATE,
            valign=MSO_ANCHOR.MIDDLE,
        )
