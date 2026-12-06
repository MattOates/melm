#!/usr/bin/env python3
"""Draw cassette cartoons and protein architectures from melm-cassettes --json output.

    python3 dev/plot-cassette.py CASSETTE.json [NAME_architecture.json ...] --out DIR

A *_architecture.json file is drawn as an end-to-end schematic of the
protein: predicted disorder, cassettes coloured by group with their unit
boundaries, coiled coils, and the strongest motif clusters with their sites.

For each cassette: agreement across units (bits) and occupancy per column of the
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
    top.bar(xs, info, color="#555555", width=0.8, label="agreement across units (bits)")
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


GROUP_COLOURS = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#76b7b2", "#edc948", "#b07aa1", "#ff9da7", "#9c755f"]


def plot_architecture(doc, path, region=None):
    length = doc["length"]
    lo, hi = region or (1, length)
    hi = min(hi, length)
    view = hi - lo + 1
    inside = lambda start, end: start <= hi and lo <= end
    cassettes = [c for c in doc["cassettes"] if inside(c["start"], c["end"])]
    clusters = [cl for cl in doc["clusters"] if any(inside(a, b) for a, b in cl["sites"])]
    coils = [cc for cc in doc["coiled_coils"] if inside(cc["start"], cc["end"])]

    # Rows from the top: disorder, three label levels, cassettes, coils, clusters
    disorder_y, cassette_y, coil_y = 3.0, 1.0, -0.5
    top = disorder_y + 0.8
    bottom = coil_y - 0.5 - len(clusters)
    height = 1.6 + 0.36 * (top - bottom)
    fig = plt.figure(figsize=(11, height))
    ax = fig.add_axes([0.17, 0.55 / height, 0.79, 1 - 1.25 / height])
    ax.set_xlim(lo - 0.5, hi + 0.5)
    ax.set_ylim(bottom, top)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("residue")
    label_x = lo - 0.01 * view
    # Residues per character of 7 pt text, for overlap checks
    per_char = view * 4.0 / (0.79 * 11 * 72)

    disorder = doc["disorder"][lo - 1 : hi]
    xs = list(range(lo, lo + len(disorder)))
    ax.fill_between(xs, disorder_y, [disorder_y + 0.7 * d for d in disorder], color="#bbbbbb", linewidth=0, step="mid")
    ax.plot([lo, hi], [disorder_y + 0.35] * 2, color="#888888", linewidth=0.4, linestyle=":")
    ax.text(label_x, disorder_y + 0.35, "disorder", ha="right", va="center", fontsize=8)

    ax.plot([lo, hi], [cassette_y] * 2, color="#444444", linewidth=1.5, zorder=1)
    ax.text(label_x, cassette_y, "cassettes", ha="right", va="center", fontsize=8)
    groups = []
    for c in doc["cassettes"]:
        if c["group"] and c["group"] not in groups:
            groups.append(c["group"])
    # Low-complexity tracts: thin grey bars on the backbone, not cassettes
    for t in doc.get("tracts", []):
        if inside(t["start"], t["end"]):
            ax.add_patch(Rectangle((t["start"], cassette_y - 0.1), t["end"] - t["start"] + 1, 0.2, facecolor="#9a9a9a", linewidth=0, zorder=1.5))
    levels = [[] for _ in range(3)]  # occupied (start, end) per label level
    below = []  # occupied spans for motif text under the cassettes

    def place(spans, start, end):
        return not any(start < b and a < end for a, b in spans)

    for c in cassettes:
        width = c["end"] - c["start"] + 1
        if c.get("class") == "plain repeat":
            # A repeat with no ELM class in phase: outlined, not filled
            ax.add_patch(Rectangle((c["start"], cassette_y - 0.25), width, 0.5, facecolor="white", edgecolor="#555555", linestyle="--", linewidth=0.8, zorder=2))
            text = f"{c['label']} p{c['period']}×{len(c['units'] or [])}"
            centre, half = c["start"] + width / 2, len(text) * per_char / 2
            for k, spans in enumerate(levels):
                if place(spans, centre - half, centre + half):
                    spans.append((centre - half, centre + half))
                    ax.text(centre, cassette_y + 0.38 + 0.42 * k, text, ha="center", va="bottom", fontsize=7, color="#555555")
                    break
            continue
        if c["group"] is None:
            ax.add_patch(Rectangle((c["start"], cassette_y - 0.25), width, 0.5, facecolor="#dddddd", edgecolor="#777777", hatch="///", linewidth=0.6, zorder=2))
            continue
        colour = GROUP_COLOURS[groups.index(c["group"]) % len(GROUP_COLOURS)]
        ax.add_patch(Rectangle((c["start"], cassette_y - 0.3), width, 0.6, facecolor=colour, edgecolor="black", linewidth=0.6, zorder=2))
        # Unit subtypes: a mixture shades each unit by subtype; a composite
        # shades its sub-units (approximated as equal parts of each unit)
        shade = {"b": 0.45, "c": 0.25}
        if c.get("mixed"):
            for unit, letter in zip(c["units"] or [], c["mixed"]["pattern"]):
                if letter in shade:
                    ax.add_patch(Rectangle((unit[0], cassette_y - 0.3), unit[1] - unit[0] + 1, 0.6, facecolor="white", alpha=shade[letter], linewidth=0, zorder=2.5))
        elif c.get("composite"):
            parts = c["composite"]["parts"]
            for unit in c["units"] or []:
                size = (unit[1] - unit[0] + 1) / parts
                for k in range(1, parts):
                    ax.add_patch(Rectangle((unit[0] + k * size, cassette_y - 0.3), size, 0.6, facecolor="white", alpha=shade["bc"[k - 1]], linewidth=0, zorder=2.5))
        if view / width < 400:
            for unit in (c["units"] or [])[1:]:
                ax.plot([unit[0], unit[0]], [cassette_y - 0.3, cassette_y + 0.3], color="white", linewidth=0.5, zorder=3)
        text = f"{c['label']} p{c['period']}×{len(c['units'] or [])}"
        if c.get("composite"):
            text += f" = {c['composite']['parts']}×{c['composite']['sub_period']}"
        if c.get("mixed"):
            text += f", {c['mixed']['types']} subtypes " + ("in blocks" if c["mixed"].get("arrangement") == "in blocks" else "mixed")
        centre = c["start"] + width / 2
        half = len(text) * per_char / 2
        for k, spans in enumerate(levels):
            if place(spans, centre - half, centre + half):
                spans.append((centre - half, centre + half))
                ax.text(centre, cassette_y + 0.38 + 0.42 * k, text, ha="center", va="bottom", fontsize=7)
                break
        motifs = c["periodic_motifs"][:3]
        if motifs:
            half = max(len(m) for m in motifs) * per_char * 0.8 / 2
            if place(below, centre - half, centre + half):
                below.append((centre - half, centre + half))
                ax.text(centre, cassette_y - 0.38, "\n".join(motifs), ha="center", va="top", fontsize=5.5, color="#333333")

    ax.text(label_x, coil_y, "coiled coils", ha="right", va="center", fontsize=8)
    ax.plot([lo, hi], [coil_y] * 2, color="#dddddd", linewidth=0.6)
    for cc in coils:
        ax.add_patch(Rectangle((cc["start"], coil_y - 0.2), cc["end"] - cc["start"] + 1, 0.4, facecolor="#8cd17d", edgecolor="#2f6b28", linewidth=0.6))

    for k, cl in enumerate(clusters):
        y = coil_y - 1 - k
        ax.text(label_x, y, cl["class"], ha="right", va="center", fontsize=7)
        ax.plot([lo, hi], [y, y], color="#eeeeee", linewidth=0.6)
        array = next((a for a in doc.get("arrays", []) if cl["class"] in [a["class"]] + a.get("same_sites", [])), None)
        ax.plot([max(cl["start"], lo), min(cl["end"], hi)], [y, y], color="#1f4e9c" if array else "#999999", linewidth=4 if array else 2.5, solid_capstyle="butt")
        if array:
            seq_ok, struct_ok = array["flank_p"] <= 0.05, array.get("structure_p", 1) <= 0.05
            short = "array: " + {(True, True): "flanks + structure repeat", (False, True): "structure repeats, sequence not",
                                 (True, False): "flanking sequence repeats", (False, False): "motif only"}[(seq_ok, struct_ok)]
            ax.text(max(cl["start"], lo), y + 0.26, short, ha="left", va="bottom", fontsize=6, color="#1f4e9c")
        for start, end in cl["sites"]:
            if inside(start, end):
                ax.add_patch(Rectangle((start, y - 0.22), max(end - start + 1, view / 400), 0.44, facecolor="#d62728", linewidth=0))

    shown = {c["group"] for c in cassettes}
    handles = [Patch(facecolor=GROUP_COLOURS[i % len(GROUP_COLOURS)], edgecolor="black", label=f"ELM cassette group {f}") for i, f in enumerate(groups) if f in shown]
    handles += [
        Patch(facecolor="white", edgecolor="#555555", linestyle="--", label="plain repeat (no ELM in phase)"),
        Patch(facecolor="#dddddd", hatch="///", edgecolor="#777777", label="structured repeat"),
        Patch(facecolor="#9a9a9a", label="low-complexity tract"),
        Patch(facecolor="#9fb8d3", edgecolor="black", label="lighter: unit subtype b/c"),
        Patch(facecolor="#d62728", label="motif site"),
        Patch(facecolor="#1f4e9c", label="motif-anchored array"),
    ]
    fig.legend(handles=handles, loc="upper left", ncol=min(len(handles), 6), fontsize=7, frameon=False, bbox_to_anchor=(0.01, 1 - 0.38 / height))
    where = f", residues {lo}-{hi}" if region else ""
    fig.suptitle(f"{doc['name']} ({doc['protein']}, {length} aa{where})", x=0.015, y=1 - 0.08 / height, ha="left", va="top", fontsize=10)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("json", nargs="+")
    parser.add_argument("--out", default=".")
    parser.add_argument("--region", help="START-END: draw only this part of each architecture")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for path in args.json:
        with open(path) as f:
            doc = json.load(f)
        out = os.path.join(args.out, os.path.basename(path).rsplit(".", 1)[0] + ".png")
        if "disorder" in doc and "cassettes" in doc:
            region = tuple(int(x) for x in args.region.split("-")) if args.region else None
            if region:
                out = out[: -len(".png")] + f"_{region[0]}-{region[1]}.png"
            plot_architecture(doc, out, region)
        else:
            plot(doc, out)
        print("wrote", out)


if __name__ == "__main__":
    main()
