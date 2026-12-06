#!/usr/bin/env python3
"""Draw a cassette profile cartoon from melm-cassettes --json output.

    python3 dev/plot-cassette.py CASSETTE.json [CASSETTE.json ...] --out DIR

For each cassette: conservation (bits) and occupancy per column of the
aligned repeat unit, insertion hot spots, and the units laid out by column
with each ELM class's sites coloured, so periodic motifs show as coloured
columns and one-offs as isolated patches. Needs matplotlib.
"""
import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

# Light background colours by residue property, so composition shows through
GROUPS = {
    "hydrophobic": ("AVILMC", "#f1e3c6"),
    "aromatic": ("FWY", "#e8d5f0"),
    "positive": ("KRH", "#d6e6f7"),
    "negative": ("DE", "#f7d9d9"),
    "polar": ("STNQ", "#dcefdc"),
    "special": ("GP", "#ececec"),
}
BACKGROUND = {aa: colour for letters, colour in GROUPS.values() for aa in letters}
MOTIF_COLOURS = ["#d62728", "#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#7f7f7f"]


def plot(doc, path):
    period = doc["period"]
    units = doc["units"]
    columns = doc["columns"]
    motifs = doc["motifs"][: len(MOTIF_COLOURS)]
    n = len(units)
    height = 2.2 + 0.24 * n
    fig = plt.figure(figsize=(max(7, 0.32 * period + 4.5), height))
    top = fig.add_axes([0.14, 1 - 1.5 / height, 0.6, 1.1 / height])
    grid = fig.add_axes([0.14, 0.25 / height, 0.6, (height - 2.0) / height], sharex=top)

    xs = range(period)
    info = [c["information"] for c in columns]
    occupancy = [c["occupancy"] for c in columns]
    top.bar(xs, info, color="#555555", width=0.8, label="conservation (bits)")
    ax2 = top.twinx()
    ax2.plot(xs, occupancy, color="#e07b00", marker=".", lw=1, label="occupancy")
    ax2.set_ylim(0, 1.05)
    ax2.set_ylabel("occupancy", color="#e07b00", fontsize=8)
    for c, col in enumerate(columns):
        if col["insertions"] >= 0.3:
            top.annotate("ins", (c + 0.5, 0), fontsize=6, color="#1f77b4", ha="center", va="bottom")
    top.set_ylabel("bits", fontsize=8)
    top.set_title(
        f"{doc['cassette']} {doc['start']}-{doc['end']}: {doc['kind']}, period {period}, {n} units, "
        f"{doc['disorder'] * 100:.0f}% predicted disordered",
        fontsize=9,
    )
    top.tick_params(labelbottom=False, labelsize=7)
    ax2.tick_params(labelsize=7)

    # Which residues each motif class covers
    covered = {}
    for k, m in enumerate(motifs):
        for start, end in m["spans"]:
            for pos in range(start, end + 1):
                covered.setdefault(pos, k)

    for row, unit in enumerate(units):
        y = n - 1 - row
        inserted = 0
        for r in unit["residues"]:
            if r["inserted"]:
                inserted += 1
                continue
            x = r["column"]
            k = covered.get(r["pos"])
            face = MOTIF_COLOURS[k] if k is not None else BACKGROUND.get(r["aa"], "white")
            grid.add_patch(Rectangle((x - 0.5, y - 0.5), 1, 1, facecolor=face, edgecolor="white", lw=0.5, alpha=0.85 if k is not None else 1))
            grid.text(x, y, r["aa"], ha="center", va="center", fontsize=7, family="monospace", color="white" if k is not None else "black")
        if inserted:
            grid.text(period - 0.3, y, f"+{inserted}", ha="left", va="center", fontsize=6, color="#1f77b4")
    grid.set_xlim(-0.5, period - 0.5)
    grid.set_ylim(-0.5, n - 0.5)
    grid.set_yticks(range(n))
    grid.set_yticklabels([f"{u['start']}-{u['end']}" for u in reversed(units)], fontsize=6)
    grid.set_xticks(range(0, period, 5 if period > 15 else 1))
    grid.tick_params(labelsize=7)
    grid.set_xlabel("column of the aligned repeat unit", fontsize=8)
    for side in ("top", "right"):
        grid.spines[side].set_visible(False)

    handles = [
        Patch(facecolor=MOTIF_COLOURS[k], label=f"{m['class']}\n  {m['kind']}, {m['units_with']}/{n} units")
        for k, m in enumerate(motifs)
    ]
    handles += [Patch(facecolor=colour, label=name) for name, (_, colour) in GROUPS.items()]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.81, 1 - 0.3 / height), fontsize=6.5, frameon=False)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("json", nargs="+")
    parser.add_argument("--out", default=".")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for path in args.json:
        with open(path) as f:
            doc = json.load(f)
        out = os.path.join(args.out, os.path.basename(path).rsplit(".", 1)[0] + ".png")
        plot(doc, out)
        print("wrote", out)


if __name__ == "__main__":
    main()
