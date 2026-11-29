#!/usr/bin/env python3
"""Three figures, each in a light and a dark variant.

  group_contrast        what separates XDR from non-XDR
  presence_heatmap      every genome against every feature, so the block structure shows
  concordance           our calls against the consortium's

A fourth, on the contig-edge filter, was built and then cut. It defended a rule that
changes the verdict on 19 calls out of 10,419, and the only way to fill a scatter with
that was to plot 345 further hits that were never in question. The rule stays in 04; the
evidence for it is section 12c of DESIGN.md and `results/matrix/calls_long.tsv`, which is
the right weight for it.

Violet and green, deliberately not the blue and orange of the sibling repository: two
projects read on the same profile should not look like the same project. The pair was
validated rather than chosen by eye - OKLCH lightness band, chroma floor, WCAG contrast
against each surface, and OKLab Delta E between slots under Machado-Oliveira-Fernandes
protan and deutan simulation at severity 1.0. Worst CVD Delta E is 29.9 light and 25.4 dark
against a target of 8; worst normal-vision Delta E is 37.4 and 34.5 against a floor of 15;
tritan is 8.8 and 10.8.

Four other pairs were measured first. Aqua against magenta was the one that looked best and
is unusable: deutan Delta E 4.4 light and 0.4 dark, which is two series a deuteranope cannot
separate at all. Violet with yellow and violet with aqua both pass but put a slot below 3:1
on the light surface, which a figure of large fills cannot carry. Violet and green is the
only candidate that clears 3:1 against both surfaces with no relief owed.

Two hues everywhere, never three. Where a figure needs a third and fourth fill it takes a
second *step* of a hue it already uses rather than a new hue, so the extra fills are ordinal
within a series and never ask the reader to tell two colours apart. Each pale step sits
0.32-0.39 OKLCH L from its deep step, against a 0.06 minimum for adjacent ordinal steps, and
the deep/pale contrast is 3.6:1 to 4.5:1 - better than the blue and orange it replaces,
whose light orange pair managed 2.6:1.

These are PNGs for a README, so there is no hover layer and no tooltip. The obligation that
replaces it is a table view, and that already exists: every number in every figure comes
from a TSV in `results/matrix/` or `results/compare/` that ships beside it.

Identity is never carried by colour alone. Every figure labels its groups in text as well,
and the rows that make the argument are labelled directly.
"""

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_rgb
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

THEME = {
    "light": {"surface": "#fcfcfb", "ink": "#0b0b0b", "ink2": "#52514e",
              "muted": "#898781", "grid": "#e1e0d9", "axis": "#c3c2b7",
              "series": ["#6a4ce2", "#008a17"], "tint": ["#e7e2fa", "#d6ecda"],
              "band": "#f3f2ed", "null": "#b8b7b0"},
    "dark": {"surface": "#1a1a19", "ink": "#f0efec", "ink2": "#c3c2b7",
             "muted": "#898781", "grid": "#2c2c2a", "axis": "#383835",
             "series": ["#9887ef", "#0aac23"], "tint": ["#38344c", "#163d1b"],
             "band": "#232321", "null": "#55544f"},
}
GROUPS = ["XDR", "non-XDR"]

# Which matrices make up the feature panel, and which source speaks for each class.
PANEL = [("acquired", "amrfinder"), ("point", "amrfinder"), ("replicon", "plasmidfinder")]
CLASS_LABEL = {"acquired": "acquired resistance genes", "point": "point mutation",
               "replicon": "plasmid replicons"}
SPACER = -1  # a column of page between class blocks, so their headers have room

# Why the two concordance gaps exist. Not derivable from the TSVs: both are conclusions
# drawn in DESIGN.md 12c from evidence outside the comparison itself (AMRFinderPlus's own
# PARTIAL_CONTIG_END tag, and its `[UNKNOWN]` tagging of an observed residue).
REASONS = {
    "sul2": "ResFinder has no contig-end rule,\nso it drops the truncated hits",
    "pare_l416f": "AMRFinderPlus sees F in the same 8,\nbut tags it [UNKNOWN]",
}


def style(ax, t, grid_axis="x"):
    ax.set_facecolor(t["surface"])
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(t["axis"])
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=t["ink2"], labelsize=8.5, length=3, width=0.8)
    if grid_axis:
        ax.grid(axis=grid_axis, color=t["grid"], linewidth=0.7, zorder=0)
        ax.set_axisbelow(True)


def titles(ax, t, title, subtitle, size=13, pad=34):
    """Title above subtitle, with room for both.

    Set by hand because the obvious values collide: a title at the default pad sits in
    the same band as a subtitle placed just above the axes, and matplotlib will not warn
    about it. Checked by rendering.
    """
    ax.set_title(title, fontsize=size, color=t["ink"], loc="left", pad=pad,
                 fontweight="bold")
    ax.text(0, 1.012, subtitle, transform=ax.transAxes, fontsize=8.5, color=t["muted"],
            va="bottom")


def save(fig, path, t):
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.patch.set_facecolor(t["surface"])
    fig.savefig(path, dpi=200, facecolor=t["surface"], bbox_inches="tight",
                pad_inches=0.30)
    plt.close(fig)
    return path


# ---- data ------------------------------------------------------------------------------

def load(matrixdir, comparedir):
    metadata = pd.read_csv(matrixdir / "metadata.tsv", sep="\t")
    metadata = metadata[metadata["in_matrix"]].set_index("sample")
    calls = pd.read_csv(matrixdir / "calls_long.tsv", sep="\t")

    # Display names are taken from the tools' own spelling rather than a hand-kept map,
    # so `blactx-m-15` is shown as blaCTX-M-15 without a table to maintain.
    labels = {}
    for feature, group in calls.groupby("feature"):
        preferred = group[group["source"].isin(["amrfinder", "plasmidfinder"])]
        pool = preferred if len(preferred) else group
        labels[feature] = pool["raw_name"].mode().iat[0]

    panel = {}
    for feature_class, source in PANEL:
        path = matrixdir / f"matrix_{feature_class}_{source}_strict.tsv"
        if not path.exists():
            continue
        table = pd.read_csv(path, sep="\t", index_col="sample")
        if table.shape[1]:
            panel[feature_class] = table.reindex(metadata.index).fillna(0).astype(int)

    compare = {}
    for name in ("consortium_acquired", "consortium_mutations"):
        path = comparedir / f"{name}.tsv"
        if path.exists():
            compare[name] = pd.read_csv(path, sep="\t")
    summary_path = comparedir / "summary.json"
    if summary_path.exists():
        compare["summary"] = json.loads(summary_path.read_text())
    return metadata, calls, labels, panel, compare


def prevalence(panel, metadata):
    """Percent of each group carrying each feature, with its class, gap and zone.

    Zone before gap in the sort order, so that a feature which is in neither group sits
    with the other near-absent rows instead of landing in the middle of the shared block
    on a gap of 1 point.
    """
    rows = []
    for feature_class, table in panel.items():
        for feature in table.columns:
            counts = table[feature].groupby(metadata["group"]).sum()
            sizes = metadata["group"].value_counts()
            percents = {g: 100 * counts.get(g, 0) / sizes.get(g, 1) for g in GROUPS}
            gap = percents["XDR"] - percents["non-XDR"]
            if max(percents.values()) < 10:
                zone = 3
            elif gap >= 40:
                zone = 0
            elif gap <= -40:
                zone = 2
            else:
                zone = 1
            rows.append({"feature": feature, "feature_class": feature_class,
                         "XDR": percents["XDR"], "non-XDR": percents["non-XDR"],
                         "gap": gap, "zone": zone})
    frame = pd.DataFrame(rows).sort_values(["zone", "gap"], ascending=[True, False])
    return frame.reset_index(drop=True)


ZONE_LABEL = {0: "only in XDR", 1: "in both groups", 2: "only in non-XDR",
              3: "in neither"}


# ---- figure 1 --------------------------------------------------------------------------

def zone_layout(prev, gap=1.5):
    """Row positions with a gap between zones, and the extent of each zone.

    The zones are the argument of the figure, so they are given real space rather than
    only a label: a reader should see three blocks before reading a single gene name.
    """
    positions, runs = [], []
    cursor, previous = 0.0, None
    for _, row in prev.iterrows():
        if previous is not None and row["zone"] != previous:
            cursor += gap
        if previous is None or row["zone"] != previous:
            runs.append([int(row["zone"]), cursor, cursor])
        else:
            runs[-1][2] = cursor
        positions.append(cursor)
        previous = row["zone"]
        cursor += 1.0
    return np.array(positions), runs


def cohort_line(metadata):
    """Who the genomes are, read off the metadata rather than typed into the subtitle.

    The consortium's `City` column is empty for all 199, so the country is as specific as
    the place can honestly be.
    """
    sizes = metadata["group"].value_counts()
    years = sorted(int(y) for y in metadata["year"].dropna().unique())
    span = (f"{years[0]}\u2013{years[-1]}"
            if len(years) > 1 and years[-1] - years[0] == len(years) - 1
            else ", ".join(str(y) for y in years))
    places = " and ".join(sorted(metadata["country"].dropna().unique()))
    return (f"{sizes.get('XDR', 0)} XDR against {sizes.get('non-XDR', 0)} non-XDR "
            f"genomes from {places}, {span}.")


def figure_group_contrast(prev, metadata, labels, mode, out):
    t = THEME[mode]
    positions, runs = zone_layout(prev)
    fig, ax = plt.subplots(figsize=(8.6, 0.44 * positions[-1] + 3.0))
    style(ax, t, grid_axis="x")

    height = 0.34
    # A 2px surface gap between the paired bars, per the mark spec.
    offset = height / 2 + 0.02

    # Zone bands, drawn first and tall enough to hold their own heading, so each zone
    # reads as a titled section rather than as a bracket in the margin.
    for zone, top, bottom in runs:
        ax.axhspan(top - 1.30, bottom + 0.52, color=t["band"], zorder=0, linewidth=0)
        ax.text(1.2, top - 1.18, ZONE_LABEL[zone], fontsize=9, color=t["ink2"],
                va="bottom", ha="left", zorder=4)

    # A full-width pale track behind each bar, in that series' own pale step. It gives the
    # row a visible extent even at 0%, so "absent" reads as an empty track rather than as
    # a missing mark, and the deep step is read against its own hue rather than the page.
    for index, group in enumerate(GROUPS):
        base = positions - offset + index * (height + 0.04)
        ax.barh(base, 100, height=height, color=t["tint"][index], zorder=2, linewidth=0)
        ax.barh(base, prev[group], height=height, color=t["series"][index],
                label=group, zorder=3, edgecolor=t["surface"], linewidth=0.8)

    ax.set_yticks(positions)
    ax.set_yticklabels([labels.get(f, f) for f in prev["feature"]],
                       fontsize=9.5, color=t["ink"])
    ax.set_ylim(positions[-1] + 0.9, positions[0] - 1.9)
    ax.set_xlim(0, 112)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("genomes carrying the feature (% of group)", fontsize=9,
                  color=t["ink2"], labelpad=8)

    # Labelled selectively: only the rows that carry the argument. The axis and the
    # shipped TSVs carry the rest.
    story = prev[(prev["gap"].abs() >= 40) | (prev["feature"] == "gyra_s83f")]
    for row_index in story.index:
        row = prev.loc[row_index]
        for index, group in enumerate(GROUPS):
            value = row[group]
            ax.text(value + 2.0, positions[row_index] - offset + index * (height + 0.04),
                    f"{value:.0f}%", va="center", ha="left", fontsize=8,
                    color=t["ink2"], zorder=5)

    titles(ax, t, "What separates XDR from non-XDR", cohort_line(metadata), pad=40)
    # Above the plot: every row is a full-width track, so there is no corner left inside.
    legend = ax.legend(frameon=False, fontsize=9, loc="lower right",
                       bbox_to_anchor=(1.0, 1.004), ncol=2, labelcolor=t["ink"],
                       handlelength=1.1, handleheight=1.1, columnspacing=1.4)
    legend.set_zorder(6)
    return save(fig, out, t)


# ---- figure 2 --------------------------------------------------------------------------

def figure_presence_heatmap(panel, metadata, labels, mode, out):
    t = THEME[mode]
    order = metadata.sort_values(["group", "year"]).index
    blocks, columns, spans = [], [], []
    for feature_class, _source in PANEL:
        table = panel.get(feature_class)
        if table is None:
            continue
        if columns:
            blocks.append(np.full((len(order), 1), SPACER))
            columns.append(None)
        ordered = sorted(table.columns)
        spans.append((feature_class, len(columns), len(columns) + len(ordered)))
        blocks.append(table.loc[order, ordered].to_numpy())
        columns.extend(ordered)
    grid = np.hstack(blocks)
    groups = metadata.loc[order, "group"].to_numpy()

    # Built as RGB rather than through a colormap: each row is painted in its own group's
    # hue, so the two blocks are told apart by colour as well as by position, and "called"
    # is the deep step of whichever hue the row already wears. A colormap cannot do this,
    # because the fill depends on the row as well as on the value.
    rgb = np.zeros(grid.shape + (3,))
    for index, group in enumerate(GROUPS):
        deep = np.array(to_rgb(t["series"][index]))
        pale = np.array(to_rgb(t["tint"][index]))
        rows = groups == group
        rgb[rows] = np.where(grid[rows][:, :, None] == 1, deep, pale)
    rgb[grid == SPACER] = np.array(to_rgb(t["surface"]))

    fig, ax = plt.subplots(figsize=(0.60 * len(columns) + 3.4, 7.8))
    ax.set_facecolor(t["surface"])
    ax.imshow(rgb, aspect="auto", interpolation="nearest")

    # A hairline of the page between every column, so 199 stacked cells read as a column
    # of cells rather than as one poured block.
    for edge in range(1, len(columns)):
        ax.axvline(edge - 0.5, color=t["surface"], linewidth=0.7, zorder=3)

    ticks = [i for i, name in enumerate(columns) if name is not None]
    ax.set_xticks(ticks)
    ax.set_xticklabels([labels.get(columns[i], columns[i]) for i in ticks], rotation=55,
                       ha="right", fontsize=9, color=t["ink"])

    # One tick per group block rather than per genome: 199 row labels would be unreadable.
    start = 0
    yticks, yticklabels, tickcolors = [], [], []
    for index, group in enumerate(GROUPS):
        size = int((groups == group).sum())
        if not size:
            continue
        yticks.append(start + size / 2)
        yticklabels.append(f"{group}\nn={size}")
        tickcolors.append(t["series"][index])
        if start:
            ax.axhline(start - 0.5, color=t["surface"], linewidth=3.0, zorder=4)
        start += size
    ax.set_yticks(yticks)
    ax.set_yticklabels(yticklabels, fontsize=10.5)
    for label, colour in zip(ax.get_yticklabels(), tickcolors):
        label.set_color(colour)
        label.set_fontweight("bold")

    # The class of each column named above it, instead of in the subtitle as prose. Sat
    # on top of the subtitle at the first attempt; the heights are checked by rendering.
    transform = ax.get_xaxis_transform()
    for feature_class, first, last in spans:
        ax.plot([first - 0.42, last - 0.58], [1.062, 1.062], transform=transform,
                color=t["axis"], linewidth=1.4, clip_on=False, solid_capstyle="round")
        ax.text((first + last - 1) / 2, 1.072, CLASS_LABEL.get(feature_class, feature_class),
                transform=transform, ha="center", va="bottom", fontsize=8.5,
                color=t["ink2"], clip_on=False)

    ax.tick_params(length=0, colors=t["ink2"])
    for side in ax.spines:
        ax.spines[side].set_visible(False)
    titles(ax, t, "Every genome, every feature",
           "one row per genome, one column per feature.", pad=78)

    # Two swatches per entry, because the fill for "called" is blue in the upper block and
    # orange in the lower one. A single swatch would have to pick one and mislead.
    handles = [tuple(Patch(facecolor=t["series"][i]) for i in range(2)),
               tuple(Patch(facecolor=t["tint"][i]) for i in range(2))]
    ax.legend(handles, ["called", "not called"],
              handler_map={tuple: HandlerTuple(ndivide=None, pad=0.0)},
              frameon=False, fontsize=9, loc="upper left", bbox_to_anchor=(1.008, 1.0),
              labelcolor=t["ink"], handlelength=2.2, handleheight=1.2)
    return save(fig, out, t)


# ---- figure 4 --------------------------------------------------------------------------

def figure_concordance(compare, labels, mode, out):
    t = THEME[mode]
    acquired = compare.get("consortium_acquired")
    mutations = compare.get("consortium_mutations")
    if acquired is None:
        return None

    panel = pd.concat([x for x in (acquired, mutations) if x is not None])
    panel = panel[panel["informative"]].sort_values("theirs").reset_index(drop=True)

    # A feature we never call has no row in calls_long, so it has no display name there.
    # 05 records the consortium's own spelling in `note`, which is the better label
    # anyway: `parE_L416F`, not `pare_l416f`.
    labels = dict(labels)
    for row in panel.itertuples():
        if row.feature not in labels and isinstance(row.note, str) and ":" in row.note:
            labels[row.feature] = row.note.split(":", 1)[1].strip()

    fig, ax = plt.subplots(figsize=(9.6, 0.50 * max(len(panel), 8) + 2.6))
    style(ax, t, grid_axis="x")
    y = np.arange(len(panel))

    for position in y:
        row = panel.iloc[position]
        if row["ours"] == row["theirs"]:
            continue
        ax.plot([row["theirs"], row["ours"]], [position, position], color=t["axis"],
                linewidth=2.4, zorder=2, solid_capstyle="round")

    # Equal-sized markers would hide one series entirely: the two call sets agree exactly
    # on most of these features, so the second drawn dot covers the first and the figure
    # reads as a single series. The consortium marker is drawn larger, so agreement shows
    # as an orange ring around a blue centre and both are always visible.
    ax.scatter(panel["theirs"], y, s=165, facecolor=t["series"][1],
               edgecolor=t["surface"], linewidth=1.2, zorder=3, label="consortium")
    ax.scatter(panel["ours"], y, s=52, facecolor=t["series"][0],
               edgecolor=t["surface"], linewidth=0.9, zorder=4, label="ours")

    ax.set_yticks(y)
    ax.set_yticklabels([labels.get(f, f) for f in panel["feature"]], fontsize=9.5,
                       color=t["ink"])
    ax.set_ylim(-0.7, len(panel) - 0.3)
    ax.set_xlim(-8, 262)
    ax.set_xticks([0, 50, 100, 150, 199])
    ax.set_xlabel("genomes called positive (of 199)", fontsize=9, color=t["ink2"],
                  labelpad=8)

    # Only the rows that disagree get a number; coincident dots need no annotation.
    for position in y:
        row = panel.iloc[position]
        if row["ours"] == row["theirs"]:
            continue
        reason = REASONS.get(row["feature"], "")
        ax.text(max(row["ours"], row["theirs"]) + 9, position,
                f"{int(abs(row['ours'] - row['theirs']))} apart"
                + (f"\n{reason}" if reason else ""),
                va="center", fontsize=8.4, color=t["ink2"], zorder=5, linespacing=1.4)

    summary = (compare.get("summary") or {}).get("acquired_genes", {})
    # The "agreement, not accuracy" caveat that used to sit here is still carried by
    # `results/compare/summary.json` and section 12c of DESIGN.md.
    counts = (f"{summary['concordant_cells']:,} of {summary['total_cells']:,} "
              f"genome-by-feature calls agree, across {summary['compared']} acquired "
              f"genes." if summary else "")
    titles(ax, t, "Our calls against the consortium's", counts, pad=40)
    # The headline the figure exists to support, set against the title rather than inside
    # the plot: every band of the plot area holds either a marker or its annotation.
    if summary:
        ax.text(1.0, 1.012, f"{summary['concordance_pct']:.2f}%", transform=ax.transAxes,
                fontsize=24, color=t["series"][0], va="bottom", ha="right",
                fontweight="bold")
    ax.legend(frameon=False, fontsize=9, loc="lower right", labelcolor=t["ink"],
              handletextpad=0.6)
    return save(fig, out, t)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrixdir", default=Path("results/matrix"), type=Path)
    parser.add_argument("--comparedir", default=Path("results/compare"), type=Path)
    parser.add_argument("--outdir", default=Path("results/figures"), type=Path)
    parser.add_argument("--modes", default="light,dark")
    args = parser.parse_args()

    if not (args.matrixdir / "calls_long.tsv").exists():
        sys.exit(f"{args.matrixdir} is empty. Run 04_build_matrix.py first.")
    metadata, calls, labels, panel, compare = load(args.matrixdir, args.comparedir)
    if not panel:
        sys.exit("no feature matrices found; run 04_build_matrix.py")
    prev = prevalence(panel, metadata)

    print(f"{len(metadata)} genomes, {sum(t.shape[1] for t in panel.values())} features")
    if not compare:
        print(f"  {args.comparedir} missing, so the concordance figure is skipped; "
              f"run 05_compare_calls.py")

    written = []
    for mode in [m.strip() for m in args.modes.split(",") if m.strip()]:
        if mode not in THEME:
            sys.exit(f"unknown mode {mode}")
        written.append(figure_group_contrast(prev, metadata, labels, mode,
                                            args.outdir / f"group_contrast_{mode}.png"))
        written.append(figure_presence_heatmap(panel, metadata, labels, mode,
                                               args.outdir / f"presence_heatmap_{mode}.png"))
        if compare:
            written.append(figure_concordance(
                compare, labels, mode, args.outdir / f"concordance_{mode}.png"))

    written = [w for w in written if w]
    print(f"\nWrote {len(written)} figure(s) to {args.outdir}:")
    for path in written:
        print(f"  {path.name}  ({path.stat().st_size / 1024:.0f} KB)")
    print("\nEvery number in these comes from a TSV beside them, which is the table view "
          "a\nstatic figure owes the reader in place of a tooltip.")


if __name__ == "__main__":
    main()
