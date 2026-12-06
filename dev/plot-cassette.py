#!/usr/bin/env python3
"""Draw cassette cartoons and protein architectures from melm-cassettes --json output.

    python3 dev/plot-cassette.py CASSETTE.json [NAME_architecture.json ...] --out DIR

A *_architecture.json file is drawn as an end-to-end schematic of the
protein: predicted disorder, cassettes coloured by family with their unit
boundaries, coiled coils, and the strongest motif clusters with their sites.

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


FAMILY_COLOURS = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#76b7b2", "#edc948", "#b07aa1", "#ff9da7", "#9c755f"]


def plot_architecture(doc, path):
    length = doc["length"]
    clusters = doc["clusters"]
    coil_y = -0.5
    span = 2.9 - (coil_y - 0.5 - len(clusters))
    height = 1.3 + 0.36 * span
    fig = plt.figure(figsize=(11, height))
    ax = fig.add_axes([0.16, 0.55 / height, 0.8, 1 - 1.0 / height])
    ax.set_xlim(0, length + 1)
    ax.set_ylim(coil_y - 0.5 - len(clusters), 2.9)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("residue")
    label_x = -0.01 * length

    # Disorder probability
    disorder = doc["disorder"]
    xs = list(range(1, len(disorder) + 1))
    ax.fill_between(xs, 2.1, [2.1 + 0.7 * d for d in disorder], color="#bbbbbb", linewidth=0, step="mid")
    ax.plot([1, length], [2.1 + 0.35, 2.1 + 0.35], color="#888888", linewidth=0.4, linestyle=":")
    ax.text(label_x, 2.45, "disorder", ha="right", va="center", fontsize=8)

    # Backbone and cassettes
    ax.plot([1, length], [1, 1], color="#444444", linewidth=1.5, zorder=1)
    ax.text(label_x, 1, "cassettes", ha="right", va="center", fontsize=8)
    families = []
    for c in doc["cassettes"]:
        if c["family"] and c["family"] not in families:
            families.append(c["family"])
    for c in doc["cassettes"]:
        width = c["end"] - c["start"] + 1
        if c["family"] is None:
            ax.add_patch(Rectangle((c["start"], 0.75), width, 0.5, facecolor="#dddddd", edgecolor="#777777", hatch="///", linewidth=0.6, zorder=2))
            ax.text(c["start"] + width / 2, 1.38, f"structured p{c['period']}", ha="center", va="bottom", fontsize=6.5, color="#555555")
            continue
        colour = FAMILY_COLOURS[families.index(c["family"]) % len(FAMILY_COLOURS)]
        hatch = ".." if c.get("composite") else None
        ax.add_patch(Rectangle((c["start"], 0.7), width, 0.6, facecolor=colour, edgecolor="black", linewidth=0.6, hatch=hatch, zorder=2))
        for unit in (c["units"] or [])[1:]:
            ax.plot([unit[0], unit[0]], [0.7, 1.3], color="white", linewidth=0.5, zorder=3)
        text = f"{c['label']} p{c['period']}×{len(c['units'] or [])}"
        if c.get("composite"):
            text += f" ({c['composite']['parts']}×{c['composite']['sub_period']})"
        ax.text(c["start"] + width / 2, 1.38, text, ha="center", va="bottom", fontsize=7)
        if c["periodic_motifs"]:
            ax.text(c["start"] + width / 2, 0.62, "\n".join(c["periodic_motifs"][:3]), ha="center", va="top", fontsize=5.5, color="#333333")

    # Coiled coils
    ax.text(label_x, coil_y, "coiled coils", ha="right", va="center", fontsize=8)
    ax.plot([1, length], [coil_y, coil_y], color="#dddddd", linewidth=0.6)
    for cc in doc["coiled_coils"]:
        ax.add_patch(Rectangle((cc["start"], coil_y - 0.2), cc["end"] - cc["start"] + 1, 0.4, facecolor="#8cd17d", edgecolor="#2f6b28", linewidth=0.6))

    # Motif clusters: span and sites
    for k, cl in enumerate(clusters):
        y = coil_y - 1 - k
        ax.text(label_x, y, cl["class"], ha="right", va="center", fontsize=7)
        ax.plot([1, length], [y, y], color="#eeeeee", linewidth=0.6)
        ax.plot([cl["start"], cl["end"]], [y, y], color="#999999", linewidth=2.5, solid_capstyle="butt")
        for start, end in cl["sites"]:
            ax.add_patch(Rectangle((start, y - 0.22), max(end - start + 1, length / 400), 0.44, facecolor="#d62728", linewidth=0))

    handles = [Patch(facecolor=FAMILY_COLOURS[i % len(FAMILY_COLOURS)], edgecolor="black", label=f"family {f}") for i, f in enumerate(families)]
    handles += [Patch(facecolor="#dddddd", hatch="///", edgecolor="#777777", label="structured repeat"), Patch(facecolor="white", edgecolor="black", hatch="..", label="composite unit"), Patch(facecolor="#d62728", label="motif site")]
    fig.legend(handles=handles, loc="upper center", ncol=len(handles), fontsize=7, frameon=False, bbox_to_anchor=(0.56, 0.995))
    fig.suptitle(f"{doc['name']} ({doc['protein']}, {length} aa)", x=0.02, y=0.99, ha="left", fontsize=10)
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
        if "disorder" in doc and "cassettes" in doc:
            plot_architecture(doc, out)
        else:
            plot(doc, out)
        print("wrote", out)


if __name__ == "__main__":
    main()
