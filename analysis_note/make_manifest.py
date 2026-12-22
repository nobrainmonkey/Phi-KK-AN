#!/usr/bin/env python3
"""Rebuild FIGURE_MANIFEST.md and OUTPUT_CHECKS.tsv from the note sources.

Run from analysis_note/, after the note compiles:

    python3 make_manifest.py

What it does
  1. Asks Typst for every numbered figure and table of main.typ: number, page, label.
  2. Reads the section files in the order of main.typ and collects, for every figure label,
     the image files it includes (in reading order).
  3. Finds the ROOT macro that writes each image file:
       - the table PRODUCERS below (folder and file-name pattern -> macro),
       - else the tables "file | macro | ..." in plots/*/FIGURES.md.
  4. Writes FIGURE_MANIFEST.md (one table per section) and OUTPUT_CHECKS.tsv (one row per image
     file: exists, SHA-256, producer, and whether the producer is newer than the file).

Nothing is run or reproduced here: the manifest says where a figure comes from, not that it was
regenerated. A figure whose macro is newer than its file is marked "macro newer" in the TSV.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import time

NOTE_DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(NOTE_DIR)

# Producers of image files in folders that have no FIGURES.md.
# (path prefix relative to the repository, file-name pattern or None for every file, macro)
# The first match wins, so put the specific patterns first.
PRODUCERS = [
    ("results/incoherent/output/nominal/bbc_efficiency/", None, "results/incoherent/step08_bbc_efficiency.C"),
    ("plots/pileup/", None, "plots/pileup/pileup_figures.C"),
    ("plots/yields/", None, "plots/yields/yield_figures.C"),
    ("plots/efficiency/", r"^bbc_", "plots/efficiency/bbc_study_figures.C"),
    ("plots/efficiency/", r"^pid_tof_samples", "plots/efficiency/pid_tof_samples.C"),
    ("plots/efficiency/", r"^pid_donor_nsigma", "plots/efficiency/pid_donor_figures.C"),
    ("plots/efficiency/", r"^pid_", "plots/efficiency/pid_figures.C"),
    ("plots/efficiency/", r"^nprim_", "plots/efficiency/nprim_figures.C"),
    ("plots/mc/", r"^(run_zdc_weight|weight_closure|vz_generated|vz_weight|vz_closure)", "plots/mc/draw_event_weights.C"),
    ("plots/mc/", r"^(mass_|kaon_|zdc_|vz_selected)", "plots/mc/draw_validation.C"),
    ("plots/mc/", r"^(pt_shape|generated_pt|y_shape)", "plots/mc/draw_shapes.C"),
    ("plots/mc/", r"^(efficiency_|closure_|resolution_)", "plots/mc/draw_efficiency.C"),
    ("plots/mc/", r"^(closure_3A|stress_3B|prior_3C|toys_)", "plots/mc/draw_unfolding_checks.C"),
    ("plots/mc/", r"^vr_data", "plots/mc/vr_data.C"),
    ("plots/mc/", r"^(weights_misplaced|weights_closure|decay_angle|mass_smearing|vr_|min_hits)", "plots/mc/draw_mc_checks.C"),
    ("plots/mc/", r"^(migration_|unfolding_|correction_errors)", "plots/mc/draw_unfolding.C"),
    ("plots/systematics/", r"^fit_variations", "plots/systematics/draw_fit_variations.C"),
    ("plots/systematics/", None, "plots/systematics/draw_systematics.C"),
    ("results/combined/output/", r"^joint_fit", "results/combined/joint_fit.C"),
    ("results/combined/output/", r"^final_", "results/combined/final_plots.C"),
    ("plots/final/", r"^fig1_mass", "plots/final/fig1_mass.C"),
    ("plots/final/", r"^fig2_spectrum", "plots/final/fig2_spectrum.C"),
    ("plots/final/", r"^fig3_incoherent", "plots/final/fig3_incoherent.C"),
    ("plots/final/", r"^fig4_suppression", "plots/final/fig4_suppression.C"),
    ("plots/events/", r"^(all_|zdc_ua)", "plots/events/event_quantities.C"),
    ("plots/events/", r"^(zdc_rate_vs_lumi|lumi_vs_events)", "plots/events/lumi_vs_events.C"),
    ("plots/events/", r"^vz_pion", "plots/events/vz_pion.C"),
    ("plots/events/", r"^vz_", "plots/events/vz.C"),
    ("plots/events/", r"^BBC_veto", "plots/events/BBC_veto.C"),
    ("plots/track/qa/", None, "plots/track/track_qa.C"),
    ("plots/track/PID/phi/", None, "plots/track/kaon_phi.C"),
    ("plots/track/PID/fits/", None, "plots/track/kaon_tof.C"),
    ("plots/track/PID/", r"^nsigmakaon_mean_vs_p", "plots/track/kaon_tof.C"),
    ("plots/track/PID/", None, "plots/track/kaon_tof_qa.C"),
    ("plots/signal/coherent_rap_range/", None, "plots/signal/coherent_rap_range.C"),
    ("plots/signal/coherent/", r"^raw_yield_2d", "plots/signal/coherent/raw_yield_2d.C"),
    ("plots/signal/coherent/", None, "plots/signal/coherent_yield.C"),
    ("plots/signal/incoherent/pid_study/figures/", r"^tof_", "plots/signal/incoherent/pid_study/tof_pool.C"),
    ("plots/signal/incoherent/pid_study/figures/", None, "plots/signal/incoherent/pid_study/pid_plots.C"),
    ("plots/signal/incoherent/", r"^raw_yield_2d", "plots/signal/incoherent/raw_yield_2d.C"),
    ("plots/signal/incoherent/", None, "plots/signal/incoherent/incoherent_yield.C"),
    ("plots/track/qa/pair/", None, "plots/track/track_qa.C"),
]

SECTION_TITLES = {}  # file name -> first heading, filled while reading


def run(cmd, cwd):
    result = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if result.returncode != 0:
        sys.exit("command failed: %s\n%s" % (" ".join(cmd), result.stderr[:2000]))
    return result.stdout


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def typst_figures():
    """Every figure of the compiled note: kind, number, page, label."""
    # Read anchors in main.typ itself. Adding metadata after each figure can
    # change pagination and can place the marker on the following page.
    expression = (
        "query(figure).map(it => (kind: repr(it.kind), page: it.location().page(),"
        " number: counter(figure.where(kind: it.kind)).at(it.location()).first(),"
        ' label: if it.has("label") { str(it.label) } else { "" }))'
    )
    return json.loads(run(["typst", "eval", "--root", "..", "--in", "main.typ",
                           "--format", "json", expression], NOTE_DIR))


def section_files():
    """Section files in the order of main.typ."""
    text = open(os.path.join(NOTE_DIR, "main.typ")).read()
    return re.findall(r'^#include "(sections/[^"]+\.typ)"', text, flags=re.M)


def figures_of_file(relative):
    """[(label, [image paths relative to the repository], line)] of one section file, in order."""
    path = os.path.join(NOTE_DIR, relative)
    text = open(path).read()
    heading = re.search(r"^= (.+?)(?: <[^>]+>)?$", text, flags=re.M)
    SECTION_TITLES[relative] = heading.group(1) if heading else relative
    folder = os.path.dirname(path)
    found = []
    # a figure ends with its label: collect the images between two figure labels
    position = 0
    for match in re.finditer(r"<(fig:[A-Za-z0-9_]+)>", text):
        # only labels that close a figure, not references in prose (those are written @fig:...)
        if text[max(0, match.start() - 1)] == "@":
            continue
        block = text[position:match.start()]
        start = block.rfind("#figure(")
        if start < 0:
            position = match.end()
            continue
        images = re.findall(r'image\("([^"]+)"', block[start:])
        paths = [os.path.relpath(os.path.normpath(os.path.join(folder, image)), REPO) for image in images]
        line = text.count("\n", 0, match.start()) + 1
        found.append((match.group(1), paths, line))
        position = match.end()
    return found


def producers_from_figures_md():
    """image path (relative to the repository) -> macro path, from every plots/*/FIGURES.md."""
    producers = {}
    plots = os.path.join(REPO, "plots")
    for root, _, files in os.walk(plots):
        if "FIGURES.md" not in files:
            continue
        for row in open(os.path.join(root, "FIGURES.md")):
            cells = [c.strip().strip("`") for c in row.strip().strip("|").split("|")]
            if len(cells) < 2 or not cells[0].lower().endswith((".pdf", ".png")):
                continue
            image = os.path.normpath(os.path.join(root, cells[0]))
            macro = cells[1].split()[0].strip("`")
            macro_path = os.path.normpath(os.path.join(root, macro))
            if not os.path.exists(macro_path):  # the macro may be given relative to the repository
                macro_path = os.path.normpath(os.path.join(REPO, macro))
            producers[os.path.relpath(image, REPO)] = os.path.relpath(macro_path, REPO)
    return producers


def producer_of(image, from_md):
    name = os.path.basename(image)
    for prefix, pattern, macro in PRODUCERS:
        if image.startswith(prefix) and (pattern is None or re.search(pattern, name)):
            return macro
    return from_md.get(image, "")


def link(path, text=None):
    return "[%s](../%s)" % (text or os.path.basename(path), path)


def main():
    meta = typst_figures()
    number_of = {}  # label -> (number, page)
    tables = []
    for entry in meta:
        if entry["kind"] == "image" and entry["label"]:
            number_of[entry["label"]] = (entry["number"], entry["page"])
        if entry["kind"] == "table":
            tables.append(entry)
    from_md = producers_from_figures_md()

    lines = []
    checks = []
    n_figures = 0
    n_panels = 0
    macros_used = set()
    missing = []
    for relative in section_files():
        figures = figures_of_file(relative)
        if not figures:
            continue
        name = os.path.basename(relative)
        lines.append("\n## %s\n" % SECTION_TITLES[relative])
        lines.append("Figure declarations are in [%s](%s).\n" % (name, relative))
        lines.append("| Figure | Page | Typst label | ROOT macro | PDF panels in reading order |")
        lines.append("|---:|---:|---|---|---|")
        for label, images, line in figures:
            number, page = number_of.get(label, ("?", "?"))
            macros = []
            for image in images:
                macro = producer_of(image, from_md)
                if macro and macro not in macros:
                    macros.append(macro)
                full = os.path.join(REPO, image)
                exists = os.path.exists(full)
                if not exists:
                    missing.append(image)
                macro_full = os.path.join(REPO, macro) if macro else ""
                state = "missing" if not exists else "ok"
                if exists and (not macro or not os.path.isfile(macro_full)):
                    state = "missing producer"
                elif exists and os.path.getmtime(macro_full) > os.path.getmtime(full) + 1:
                    state = "macro newer"
                checks.append(
                    [
                        image,
                        label,
                        str(number),
                        state,
                        macro,
                        sha256(full) if exists else "",
                        sha256(macro_full) if macro and os.path.exists(macro_full) else "",
                        time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(full))) if exists else "",
                    ]
                )
            macros_used.update(macros)
            n_figures += 1
            n_panels += len(images)
            lines.append(
                "| %s | [p. %s](main.pdf#page=%s) | [%s](%s#L%d) | %s | %s |"
                % (number, page, page, label, relative, line, " · ".join(link(m) for m in macros) or "–", " · ".join(link(i) for i in images))
            )

    # tables
    lines.append("\n## Numbered tables\n")
    lines.append("| Table | Page | Typst label |")
    lines.append("|---:|---:|---|")
    for entry in tables:
        lines.append("| %s | [p. %s](main.pdf#page=%s) | %s |" % (entry["number"], entry["page"], entry["page"], entry["label"] or "–"))

    # plot macros that the note does not use
    unused = []
    for root, _, files in os.walk(os.path.join(REPO, "plots")):
        for name in sorted(files):
            if name.endswith(".C"):
                path = os.path.relpath(os.path.join(root, name), REPO)
                if path not in macros_used:
                    unused.append(path)
    lines.append("\n## Plot macros not used by the note\n")
    lines.append("These macros in `plots/` write no figure of the current note (superseded studies, helpers, or working plots).\n")
    for path in sorted(unused):
        lines.append("- %s" % link(path, path))

    stale = [row for row in checks if row[3] != "ok"]
    header = [
        "# Analysis note figure manifest",
        "",
        "STAR Run 19, Au+Au at 200 GeV · generated %s by `make_manifest.py`" % time.strftime("%d %B %Y"),
        "",
        "Look up a figure by its number or Typst label. Each row links to the page of the compiled note, the",
        "declaration in the section file, the ROOT macro that writes the figure, and the PDF files included.",
        "For a figure with several panels the links follow the printed order.",
        "",
        "| Coverage | Count |",
        "|---|---:|",
        "| Numbered figures | %d |" % n_figures,
        "| PDF panel placements | %d |" % n_panels,
        "| Distinct panel PDFs | %d |" % len({r[0] for r in checks}),
        "| ROOT macros | %d |" % len(macros_used),
        "| Numbered tables | %d |" % len(tables),
        "| Panel files missing | %d |" % len(set(missing)),
        "| Missing producer paths | %d |" % len({r[0] for r in stale if r[3] == "missing producer"}),
        "| Panel files older than their macro | %d |" % len({r[0] for r in stale if r[3] == "macro newer"}),
        "",
        "This manifest records where every figure comes from. It is built from the note sources and from the",
        "`FIGURES.md` tables in `plots/`; it does not rerun the macros. [OUTPUT_CHECKS.tsv](OUTPUT_CHECKS.tsv) has one",
        "row per panel placement with its SHA-256, its producer, and whether the producer was edited after the file was",
        "written. See [Figure audit](FIGURE_AUDIT.md) for the independent ROOT rebuild and rendering checks.",
        "",
        "Style: all figures use the look of `plots/events/PlotStyle.h` / `plots/NoteStyle.h`, except the final result",
        "plots of `results/combined/` (cross sections, combined fit) and `plots/final/` (publication), which keep their own.",
    ]
    with open(os.path.join(NOTE_DIR, "FIGURE_MANIFEST.md"), "w") as f:
        f.write("\n".join(header + lines) + "\n")
    with open(os.path.join(NOTE_DIR, "OUTPUT_CHECKS.tsv"), "w") as f:
        f.write("\t".join(["Repository path", "Typst label", "Figure", "State", "Producer", "File SHA-256", "Producer SHA-256", "File written"]) + "\n")
        for row in checks:
            f.write("\t".join(row) + "\n")
    print("figures %d, panels %d, macros %d, tables %d" % (n_figures, n_panels, len(macros_used), len(tables)))
    if missing:
        print("MISSING panel files:")
        for path in missing:
            print("  " + path)
    no_producer = sorted(set(row[0] for row in checks if not row[4] or row[3] == "missing producer"))
    if no_producer:
        print("no producer found for:")
        for path in no_producer:
            print("  " + path)
    newer = sorted(set(row[0] for row in checks if row[3] == "macro newer"))
    if newer:
        print("%d panel files are older than their macro (see OUTPUT_CHECKS.tsv)" % len(newer))


if __name__ == "__main__":
    main()
