#!/usr/bin/env python3
"""Draw the workflow diagram, light and dark, as PNGs for the README.

Needs a Chromium or Chrome binary to rasterise; it is not part of the analysis and is not
in environment.yml. Run it only when the diagram changes.

The diagram does not number its boxes. A reader who wants step 01 against step 06 has the
table in the README; what a picture can do instead is group six steps into three stages,
and that is the job the colour does:

  outlined   the two archives, drawn as outlines rather than fills because they are the
             only things here we did not make. Neither could do the other's job: the
             consortium table decides WHICH genomes, ENA supplies the sequence
  beige      everything that builds the matrix, including the fan-out into five
             searches and the fan-in back to one table
  tan        the five searches themselves, a shade of the same family
  chocolate  the two questions the matrix is then asked, and the figures that answer them
  neutral    the three stage headings, which are labels about the diagram rather than
             steps inside it, and so wear no step's colour

The fan-out and fan-in is the shape worth seeing. Four tools over the same 200 assemblies
is redundant by construction, and the redundancy is the instrument: the disagreements that
survive reconciliation are the result, not noise to be averaged away.

DRAWING. Flat solid fills, square corners, one warm family. Earlier versions used tinted
fills with hairline borders and rounded corners, which is what every diagram tool emits by
default and reads as nobody's choice. Solid blocks commit to something.

PALETTE, AND WHY IT IS NOT THE FIGURES'. An earlier version reused 06_figures.py's violet
and green here. That was wrong: in those figures violet MEANS XDR and green MEANS non-XDR,
so the same two hues carried two unrelated meanings inside one README. Colour follows the
thing it names, and a diagram of the pipeline names nothing in the data.

Warm neutrals solve it in a way no second hue could. Saturated warm candidates were tried
first and all failed: rust, amber and gold collapse onto the data green under deuteranopia
at Delta E 2.2 to 2.7 against a target of 8, because saturated green reads as yellow-tan to
a deuteranope. Teal cleared the gate but still reads as green beside it. Beige, tan and
chocolate separate by LIGHTNESS rather than by hue, which is exactly the channel that
survives colour blindness: the ramp runs 0.919 to 0.763 to 0.341 OKLCH L, and the worst
separation from either data hue is 8.6 in dark mode and 17.7 in light.

Beige and tan are reused unchanged in both modes; only the chocolate lightens for the dark
page, where a true dark brown would disappear. The two pale fills carry a border because a
beige block on an off-white page is only 1.24:1 against it. Text clears 4.5:1 on every
fill. The stage headings are neutral chips, which keeps a label from wearing a step's
colour.
"""

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

THEME = {
    "light": {
        "surface": "#fcfcfb", "ink": "#0b0b0b", "ink2": "#52514e",
        "edge": "#3a3936", "edge_text": "#ffffff", "arrow": "#4a3222",
        "build": "#ece3d4", "build_text": "#241d14", "build_border": "#c2ad8c",
        "tools": "#c7ae87", "tools_text": "#241d14", "tools_border": "#a8906a",
        "answer": "#4a3222", "answer_text": "#ffffff", "answer_border": "none",
    },
    "dark": {
        "surface": "#1a1a19", "ink": "#f0efec", "ink2": "#c3c2b7",
        "edge": "#c3c2b7", "edge_text": "#1a1a19", "arrow": "#c7ae87",
        "build": "#ece3d4", "build_text": "#241d14", "build_border": "none",
        "tools": "#c7ae87", "tools_text": "#241d14", "tools_border": "none",
        "answer": "#9a6b47", "answer_text": "#ffffff", "answer_border": "none",
    },
}

W, H = 960, 872

# x, y, width, height, title, subtitle, hue  ("edge" draws an outline, not a fill)
NODES = [
    (60, 68, 330, 58, "Typhoid Genomics Consortium", "13,002 genomes, a 7.9 MB table",
     "edge"),
    (570, 68, 330, 58, "ENA", "one assembly per accession, 311 MB", "edge"),
    (295, 202, 370, 58, "select genomes", "Pakistan, 2017–2018, matched on year",
     "build"),
    (295, 300, 370, 58, "download and verify", "every file against ENA's own md5",
     "build"),
    (295, 534, 370, 58, "reconcile and filter", "four naming conventions into one matrix",
     "build"),
    (60, 672, 380, 58, "against the consortium", "1,585 of 1,592 calls agree", "answer"),
    (520, 672, 380, 58, "tool against tool", "same database, different defaults", "answer"),
    (295, 782, 370, 58, "figures", "three, light and dark", "answer"),
]

# x, y, hue, text -- a solid tab per stage, in place of numbering the boxes
TABS = [
    (60, 28, "edge", "where the data comes from"),
    (60, 162, "edge", "building the matrix"),
    (60, 632, "answer", "what it answers"),
]

CHIPS = [
    ("AMRFinderPlus", "genes + mutations"),
    ("ABRicate", "ResFinder"),
    ("ABRicate", "CARD"),
    ("ABRicate", "PlasmidFinder"),
    ("PlasmidFinder", "standalone"),
]
CHIP_X0, CHIP_Y, CHIP_W, CHIP_H, CHIP_GAP = 54, 418, 160, 58, 13


def svg(theme):
    t = THEME[theme]
    out = [
        f'<svg viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" '
        f'xmlns="http://www.w3.org/2000/svg" '
        f'aria-label="Workflow in three stages. Where the data comes from: the Typhoid '
        f'Genomics Consortium table decides which 200 genomes, and ENA supplies their '
        f'assemblies. Building the matrix: the genomes are selected, downloaded and '
        f'verified, then each assembly fans out into five searches across four tools, '
        f'which converge back into one presence matrix. What it answers: whether the '
        f'calls reproduce the consortium’s published set, and where the tools part '
        f'company.">',
        '<defs>',
    ]
    for key in ("arrow", "edge"):
        out.append(f'<marker id="m{key}" viewBox="0 0 10 10" refX="8" refY="5" '
                   f'markerWidth="6" markerHeight="6" orient="auto-start-reverse">'
                   f'<path d="M0,0 L10,5 L0,10 z" fill="{t[key]}"/></marker>')
    out += ['</defs>', f'<rect width="{W}" height="{H}" fill="{t["surface"]}"/>']

    def box(x, y, w, h, title, subtitle, hue, size=15, sub_size=11.5, pad=20):
        """Square corners, flat fill, white text. The archives are outlined instead."""
        if hue == "edge":
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="none" '
                       f'stroke="{t["edge"]}" stroke-width="2.5"/>')
            title_fill, sub_fill, sub_opacity = t["ink"], t["ink2"], "1"
        else:
            # A beige block on an off-white page is 1.24:1 against it, so the pale fills
            # carry a border and the dark one does not need it.
            border = t[hue + "_border"]
            stroke = "" if border == "none" else f' stroke="{border}" stroke-width="1.5"'
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" '
                       f'fill="{t[hue]}"{stroke}/>')
            title_fill = sub_fill = t[hue + "_text"]
            sub_opacity = "0.78"
        out.append(f'<text x="{x + pad}" y="{y + (31 if subtitle else 35)}" '
                   f'font-size="{size}" font-weight="700" fill="{title_fill}">'
                   f'{title}</text>')
        if subtitle:
            out.append(f'<text x="{x + pad}" y="{y + 48}" font-size="{sub_size}" '
                       f'fill="{sub_fill}" opacity="{sub_opacity}">{subtitle}</text>')

    for node in NODES:
        box(*node)

    # Solid tabs. A stage label that is itself a block of the stage's colour, rather than
    # coloured text floating beside the drawing.
    for x, y, hue, text in TABS:
        caps = text.upper()
        width = len(caps) * 8.0 + 28
        fill = t["edge"] if hue == "edge" else t[hue]
        colour = t["edge_text"] if hue == "edge" else "#ffffff"
        out.append(f'<rect x="{x}" y="{y}" width="{width:.0f}" height="26" '
                   f'fill="{fill}"/>')
        out.append(f'<text x="{x + 14}" y="{y + 18}" font-size="11.5" font-weight="700" '
                   f'letter-spacing="0.09em" fill="{colour}">{caps}</text>')

    # The five searches. No container: a row of blocks under one label reads as one step,
    # and a box drawn around boxes is the thing that made the earlier version fussy.
    out.append(f'<text x="60" y="378" font-size="13" font-weight="700" '
               f'letter-spacing="0.03em" fill="{t["arrow"]}">'
               f'FIVE SEARCHES ON EVERY GENOME</text>')
    out.append(f'<text x="906" y="378" text-anchor="end" font-size="11.5" '
               f'fill="{t["ink2"]}">acquired genes, point mutations, '
               f'plasmid replicons</text>')
    centres = []
    for index, (title, subtitle) in enumerate(CHIPS):
        x = CHIP_X0 + index * (CHIP_W + CHIP_GAP)
        centres.append(x + CHIP_W / 2)
        box(x, CHIP_Y, CHIP_W, CHIP_H, title, subtitle, "tools", size=13,
            sub_size=11, pad=14)

    def line(points, hue, width=2.4, arrow=True):
        pts = " ".join(f"{a},{b}" for a, b in points)
        head = f' marker-end="url(#m{hue})"' if arrow else ""
        out.append(f'<polyline points="{pts}" fill="none" stroke="{t[hue]}" '
                   f'stroke-width="{width}"{head}/>')

    def label(x, y, text, colour, anchor="start", weight="400", size=11.5):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
                   f'font-weight="{weight}" fill="{colour}">{text}</text>')

    ink2, accent = t["ink2"], t["arrow"]

    # The two archives do different jobs. That is why the project starts with a 7.9 MB
    # spreadsheet rather than with 311 MB of DNA.
    line([(225, 126), (225, 152), (420, 152), (420, 202)], "edge")
    label(240, 145, "which 200 genomes", ink2)
    line([(735, 126), (735, 329), (665, 329)], "edge")
    label(747, 228, "the sequence itself", ink2)

    line([(480, 260), (480, 300)], "arrow")
    label(492, 285, "200 accessions", ink2)
    line([(480, 358), (480, 398)], "arrow", arrow=False)
    label(492, 374, "200 assemblies", ink2)
    line([(centres[0], 398), (centres[-1], 398)], "arrow", arrow=False)
    for centre in centres:
        line([(centre, 398), (centre, 430)], "arrow", width=2.0)

    # Fan-in: the claim the figure exists to make.
    for centre in centres:
        line([(centre, 488), (centre, 514), (480, 514), (480, 548)], "arrow", width=2.0)
    label(60, 535, "1,000 searches, deliberately overlapping", accent, weight="700")
    label(678, 573, "200 → 199: one assembly is dropped", ink2)
    label(678, 589, "at QC, with 871 contigs", ink2)

    # Two questions of the same matrix.
    line([(480, 606), (480, 634), (250, 634), (250, 686)], "arrow", width=2.8)
    label(258, 627, "does it reproduce?", accent, weight="700")
    line([(480, 606), (480, 634), (710, 634), (710, 686)], "arrow", width=2.8)
    label(702, 627, "where do they part?", accent, anchor="end", weight="700")

    line([(250, 744), (250, 772), (436, 772), (436, 794)], "arrow")
    line([(710, 744), (710, 772), (444, 772), (444, 794)], "arrow")

    out.append('</svg>')
    return "\n".join(out)


def html(theme):
    t = THEME[theme]
    # overflow:hidden matters: without it the window is a few pixels short of the drawing,
    # Chromium shows scrollbars, and the screenshot captures them as grey bars.
    return (f'<!doctype html><meta charset="utf-8">'
            f'<style>html,body{{margin:0;padding:0;overflow:hidden;'
            f'background:{t["surface"]};'
            f'font-family:system-ui,-apple-system,"Segoe UI",sans-serif}}'
            f'svg{{display:block}}</style>'
            f'{svg(theme)}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", default="results/figures", type=Path)
    parser.add_argument("--scale", type=float, default=2.0)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    browser = next((shutil.which(b) for b in
                    ("chromium", "chromium-browser", "google-chrome", "chrome")
                    if shutil.which(b)), None)
    if not browser:
        sys.exit("No Chromium or Chrome binary found; cannot rasterise the diagram.")

    for theme in ("light", "dark"):
        # Written beside the output rather than in /tmp: a snap-packaged Chromium cannot
        # read /tmp, and silently produces a blank image instead of an error.
        page = args.outdir / f".workflow_{theme}.html"
        page.write_text(html(theme))
        png = args.outdir / f"workflow_{theme}.png"
        subprocess.run([browser, "--headless", "--disable-gpu", "--no-sandbox",
                        f"--screenshot={png.resolve()}",
                        f"--window-size={W},{H}",
                        f"--force-device-scale-factor={args.scale}",
                        "--virtual-time-budget=2000",
                        page.resolve().as_uri()],
                       capture_output=True, text=True, timeout=180)
        page.unlink(missing_ok=True)
        if png.exists():
            print(f"  wrote {png}  ({png.stat().st_size / 1024:.0f} KB)")
        else:
            print(f"  FAILED to write {png}", file=sys.stderr)


if __name__ == "__main__":
    main()
