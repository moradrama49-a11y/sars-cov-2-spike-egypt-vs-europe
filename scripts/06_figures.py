#!/usr/bin/env python3
"""
Step 6 - Figures for the report.

Colour choices follow a validated categorical palette (checked for
colour-vision-deficiency separation and contrast with
dataviz/scripts/validate_palette.js). Three subsets are used, each of which
passed every gate:

    cohorts (2, adjacent)      #257de0 #f47230
    tree tips (3, all-pairs)   #257de0 #f47230 #00b894
    lineage groups (4, stacked)#257de0 #f47230 #00b894 #f2a600

Several of those hues sit below 3:1 contrast on white, so the validator
requires "relief": every figure here carries direct value labels or a legend
with text in the standard text ink, and each figure has a matching CSV in
results/tables/ that acts as its table view.

Figures
-------
    fig01_cohort_design.png     cohort composition: lineage mix and timing
    fig02_nt_composition.png    nucleotide composition per cohort
    fig03_aa_composition.png    amino-acid composition difference
    fig04_identity.png          identity to the European consensus
    fig05_variant_map.png       spike domain map with dissimilar regions
    fig06_variant_heatmap.png   mutation x sequence presence matrix
    fig07_tree.png              neighbour-joining tree with bootstrap support
    fig08_distance_heatmap.png  pairwise p-distance matrix
"""

from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                      # noqa: E402
import numpy as np                                   # noqa: E402
from matplotlib.lines import Line2D                  # noqa: E402
from matplotlib.patches import Rectangle             # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annotation  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
TREES = ROOT / "results" / "trees"
FIGS = ROOT / "results" / "figures"

# validated categorical slots
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
TEXT, TEXT2, GRID = "#191919", "#666666", "#e4e4e4"
COHORT_COLOR = {"europe_reference": BLUE, "egypt_cases": ORANGE}
COHORT_LABEL = {"europe_reference": "Europe (reference)",
                "egypt_cases": "Egypt (cases)"}

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight",
    "font.size": 9, "axes.titlesize": 11, "axes.labelsize": 9.5,
    "axes.edgecolor": "#c9c9c9", "axes.labelcolor": TEXT,
    "text.color": TEXT, "xtick.color": TEXT2, "ytick.color": TEXT2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "figure.facecolor": "white",
})


def read_csv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def style(ax, title: str = "", xlabel: str = "", ylabel: str = "") -> None:
    if title:
        ax.set_title(title, loc="left", fontweight="semibold", pad=9)
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    ax.set_axisbelow(True)


def lineage_group(lin: str) -> str:
    if lin.startswith("B.1.1.7"):
        return "B.1.1.7 (Alpha)"
    if lin.startswith("C.36"):
        return "C.36 / C.36.3"
    if lin.startswith("C.17"):
        return "C.17"
    return "other B.1.*"


LINEAGE_COLOR = {"B.1.1.7 (Alpha)": BLUE, "C.36 / C.36.3": ORANGE,
                 "C.17": AQUA, "other B.1.*": YELLOW}


# --------------------------------------------------------------------------- #
def fig_cohort_design(cohorts: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 3.9),
                             gridspec_kw={"width_ratios": [1, 1.5]})

    # --- lineage composition, stacked ------------------------------------- #
    ax = axes[0]
    groups = ["europe_reference", "egypt_cases"]
    order = ["B.1.1.7 (Alpha)", "C.36 / C.36.3", "C.17", "other B.1.*"]
    counts = {g: Counter(lineage_group(r["pangolin"]) for r in cohorts
                         if r["group"] == g) for g in groups}
    bottom = np.zeros(len(groups))
    for lin in order:
        vals = np.array([counts[g].get(lin, 0) for g in groups], dtype=float)
        if vals.sum() == 0:
            continue
        ax.bar(range(len(groups)), vals, bottom=bottom, width=0.58,
               color=LINEAGE_COLOR[lin], label=lin,
               edgecolor="white", linewidth=2)       # 2px surface gap
        for i, v in enumerate(vals):
            if v:
                ax.text(i, bottom[i] + v / 2, f"{int(v)}", ha="center",
                        va="center", color="white", fontsize=9,
                        fontweight="bold")
        bottom += vals
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([COHORT_LABEL[g].replace(" (", "\n(") for g in groups])
    ax.set_ylim(0, 10.8)
    ax.grid(axis="x", visible=False)
    style(ax, "Lineage composition", ylabel="sequences")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
              fontsize=8)

    # --- collection timing ------------------------------------------------ #
    ax = axes[1]
    for gi, g in enumerate(groups):
        rows = sorted((r for r in cohorts if r["group"] == g),
                      key=lambda r: r["collection_date"])
        xs = [np.datetime64(r["collection_date"]) for r in rows]
        ys = np.full(len(xs), 1 - gi, dtype=float)
        jitter = (np.arange(len(xs)) % 2) * 0.09 - 0.045
        ax.scatter(xs, ys + jitter, s=68, color=COHORT_COLOR[g],
                   edgecolor="white", linewidth=1.6, zorder=3,
                   label=COHORT_LABEL[g])
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["Europe", "Egypt"])
    ax.set_ylim(-0.5, 1.5)
    ax.grid(axis="y", visible=False)
    style(ax, "Collection dates (matched window)")
    ax.tick_params(axis="x", rotation=30)
    for lbl in ax.get_xticklabels():
        lbl.set_horizontalalignment("right")

    fig.suptitle("Study design: 10 spike sequences per region, "
                 "same 3-month window (Mar-May 2021)",
                 x=0.005, ha="left", fontsize=12, fontweight="semibold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(FIGS / "fig01_cohort_design.png")
    plt.close(fig)


def fig_nt_composition(nt: list[dict]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7),
                             gridspec_kw={"width_ratios": [1.45, 1]})
    bases = list("ACGT")

    ax = axes[0]
    width = 0.36
    for gi, g in enumerate(("europe_reference", "egypt_cases")):
        vals = [[float(r[f"pct_{b}"]) for r in nt if r["group"] == g]
                for b in bases]
        means = [np.mean(v) for v in vals]
        xs = np.arange(len(bases)) + (gi - 0.5) * width
        ax.bar(xs, means, width=width * 0.92, color=COHORT_COLOR[g],
               label=COHORT_LABEL[g], edgecolor="white", linewidth=2)
        for x, v, raw in zip(xs, means, vals):
            ax.text(x, v + 0.55, f"{v:.2f}", ha="center", fontsize=8,
                    color=TEXT)
            ax.scatter(np.full(len(raw), x), raw, s=9, color="white",
                       edgecolor=TEXT2, linewidth=0.5, zorder=4)
    ax.set_xticks(range(len(bases)))
    ax.set_xticklabels(bases)
    ax.set_ylim(0, 36)
    ax.grid(axis="x", visible=False)
    style(ax, "Nucleotide composition of the spike CDS",
          xlabel="base", ylabel="% of unambiguous bases")
    ax.legend(loc="upper right", fontsize=8)

    ax = axes[1]
    for gi, g in enumerate(("europe_reference", "egypt_cases")):
        gc = [float(r["pct_GC"]) for r in nt if r["group"] == g]
        gc3 = [float(r["pct_GC3"]) for r in nt if r["group"] == g]
        for xi, (vals, lbl) in enumerate(((gc, "GC"), (gc3, "GC3"))):
            x = xi + (gi - 0.5) * 0.3
            ax.scatter(np.full(len(vals), x), vals, s=46,
                       color=COHORT_COLOR[g], alpha=0.85,
                       edgecolor="white", linewidth=1.2, zorder=3)
            ax.hlines(np.mean(vals), x - 0.1, x + 0.1, color=TEXT,
                      linewidth=2, zorder=4)
            ax.text(x, np.mean(vals) + 0.09, f"{np.mean(vals):.2f}",
                    ha="center", fontsize=8, color=TEXT)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["GC overall", "GC 3rd position"])
    ax.set_xlim(-0.45, 1.45)
    ax.grid(axis="x", visible=False)
    style(ax, "GC content", ylabel="%")

    fig.tight_layout()
    fig.savefig(FIGS / "fig02_nt_composition.png")
    plt.close(fig)


def fig_aa_composition(aa: list[dict], tests: list[dict]) -> None:
    order = list("ACDEFGHIKLMNPQRSTVWY")
    fig, ax = plt.subplots(figsize=(10, 3.9))

    eu = {a: np.mean([float(r[f"pct_{a}"]) for r in aa
                      if r["group"] == "europe_reference"]) for a in order}
    eg = {a: np.mean([float(r[f"pct_{a}"]) for r in aa
                      if r["group"] == "egypt_cases"]) for a in order}
    diff = np.array([eg[a] - eu[a] for a in order])
    # Diverging: blue/red poles about a neutral zero line.
    colors = [BLUE if d < 0 else "#ec4647" for d in diff]
    ax.bar(range(len(order)), diff, width=0.62, color=colors,
           edgecolor="white", linewidth=2)
    ax.axhline(0, color=TEXT2, linewidth=1)
    for i, d in enumerate(diff):
        off = 0.004 if d >= 0 else -0.004
        ax.text(i, d + off, f"{d:+.2f}", ha="center",
                va="bottom" if d >= 0 else "top", fontsize=7, color=TEXT2)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order)
    ax.grid(axis="x", visible=False)
    span = max(abs(diff)) * 1.5 or 0.1
    ax.set_ylim(-span, span)
    style(ax, "Amino-acid composition: Egypt minus Europe",
          xlabel="amino acid", ylabel="difference (percentage points)")

    # The headline caveat belongs on the figure, not only in the text.
    ax.text(0.5, 0.95, "every difference is smaller than 1.3 residues per "
                       "1273-residue protein",
            transform=ax.transAxes, ha="center", va="top", fontsize=8.5,
            color=TEXT2, style="italic")
    ax.legend(handles=[Line2D([], [], marker="s", linestyle="",
                              markersize=8, color=c, label=l)
                       for c, l in ((BLUE, "higher in Europe"),
                                    ("#ec4647", "higher in Egypt"))],
              loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGS / "fig03_aa_composition.png")
    plt.close(fig)


def fig_identity(div: list[dict]) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    for gi, g in enumerate(("europe_reference", "egypt_cases")):
        vals = [float(r["identity_to_consensus"]) for r in div
                if r["group"] == g]
        xs = np.full(len(vals), gi) + np.linspace(-0.11, 0.11, len(vals))
        ax.scatter(xs, vals, s=70, color=COHORT_COLOR[g], alpha=0.9,
                   edgecolor="white", linewidth=1.6, zorder=3)
        med = float(np.median(vals))
        ax.hlines(med, gi - 0.22, gi + 0.22, color=TEXT, linewidth=2.2,
                  zorder=4)
        ax.text(gi + 0.27, med, f"median {med:.3f}%", va="center",
                fontsize=8.5, color=TEXT)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([COHORT_LABEL[g] for g in
                        ("europe_reference", "egypt_cases")])
    ax.set_xlim(-0.5, 1.6)
    ax.grid(axis="x", visible=False)
    style(ax, "Nucleotide identity to the European consensus",
          ylabel="% identity")
    ax.text(0.5, 0.06, "Mann-Whitney U = 87.0, p = 0.0053",
            transform=ax.transAxes, ha="center", fontsize=8.5, color=TEXT2)
    fig.tight_layout()
    fig.savefig(FIGS / "fig04_identity.png")
    plt.close(fig)


def fig_variant_map(freq: list[dict]) -> None:
    """Spike domain track with per-cohort mutation frequency as lollipops."""
    fig, (ax_t, ax) = plt.subplots(
        2, 1, figsize=(11.5, 5.2), sharex=True,
        gridspec_kw={"height_ratios": [1, 3.4], "hspace": 0.12})

    # --- domain track ----------------------------------------------------- #
    shades = ["#eef3f8", "#dce7f2"]
    for i, (start, end, name) in enumerate(annotation.DOMAINS):
        ax_t.add_patch(Rectangle((start, 0.42), end - start, 0.36,
                                 facecolor=shades[i % 2],
                                 edgecolor="white", linewidth=1.2))
    for start, end, name, col in (
            (annotation.RBM[0], annotation.RBM[1], "RBM", AQUA),
            (annotation.FURIN_S1_S2[0], annotation.FURIN_S1_S2[1] + 1,
             "furin S1/S2", "#ec4647")):
        ax_t.add_patch(Rectangle((start, 0.42), max(end - start, 8), 0.36,
                                 facecolor=col, alpha=0.75,
                                 edgecolor="white", linewidth=1.2))
    for label, x in (("NTD", 160), ("RBD", 430), ("SD1/2", 614),
                     ("FP", 797), ("HR1", 948), ("CH", 1010), ("HR2", 1188)):
        ax_t.text(x, 0.60, label, ha="center", va="center", fontsize=8,
                  color=TEXT)
    for a, b in annotation.NTD_SUPERSITE:
        ax_t.add_patch(Rectangle((a, 0.17), b - a, 0.16, facecolor=YELLOW,
                                 edgecolor="none"))
    ax_t.text(300, 0.25, "NTD antigenic supersite", fontsize=7.5,
              color=TEXT2, va="center")
    ax_t.set_ylim(0.05, 0.95)
    ax_t.axis("off")
    ax_t.set_title("Spike domain architecture and where the two regions differ",
                   loc="left", fontweight="semibold", pad=6)

    # --- lollipops -------------------------------------------------------- #
    def readable(row: dict) -> str:
        """Name a difference so the direction is obvious at a glance."""
        if row["change_class"] == "case_retains_ancestral":
            # The reference carries the mutation; the case simply lacks it.
            return f"no {row['consensus_vs_wuhan']}"
        return (row["label_vs_wuhan"] if row["label_vs_wuhan"] != "ancestral"
                else row["label_vs_consensus"])

    to_label: list[tuple[int, float, str]] = []
    max_eu = 0.0
    for row in freq:
        res = row["residue"]
        if not res:
            continue
        res = int(res)
        eu, eg = float(row["europe_pct"]), float(row["egypt_pct"])
        max_eu = max(max_eu, eu)
        ax.vlines(res, 0, eg, color=ORANGE, linewidth=1.6, alpha=0.75, zorder=2)
        ax.vlines(res, 0, -eu, color=BLUE, linewidth=1.6, alpha=0.75, zorder=2)
        if eg:
            ax.scatter(res, eg, s=42, color=ORANGE, edgecolor="white",
                       linewidth=1.3, zorder=3)
        if eu:
            ax.scatter(res, -eu, s=42, color=BLUE, edgecolor="white",
                       linewidth=1.3, zorder=3)
        if abs(eg - eu) >= 40:
            to_label.append((res, eg if eg >= eu else -eu, readable(row)))

    # Stagger labels that would otherwise collide: del69 and del70 are two
    # residues apart and would print on top of each other.
    to_label.sort()
    last_x, tier = -999, 0
    for res, y, text in to_label:
        tier = (tier + 1) % 3 if res - last_x < 55 else 0
        last_x = res
        dy = (11 + tier * 11) if y > 0 else -(17 + tier * 11)
        ax.annotate(text, (res, y), textcoords="offset points",
                    xytext=(0, dy), ha="center", fontsize=7.5, color=TEXT,
                    rotation=38)

    ax.axhline(0, color=TEXT2, linewidth=1)
    ax.set_xlim(0, 1290)
    lower = -max(28.0, max_eu * 2.1)
    ax.set_ylim(lower, 158)
    ticks = [t for t in (-100, -50, -25, 0, 50, 100) if t >= lower]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{abs(t)}%" if t else "0" for t in ticks])
    ax.grid(axis="x", visible=False)
    style(ax, xlabel="spike residue (Wuhan-Hu-1 numbering)",
          ylabel="% of cohort carrying the difference")
    ax.text(1282, 120, "Egypt", ha="right", color=ORANGE, fontsize=10,
            fontweight="bold")
    ax.text(1282, lower * 0.72, "Europe", ha="right", color=BLUE, fontsize=10,
            fontweight="bold")
    ax.text(0.5, 1.055, 'a label reading "no X" means the European reference '
                        'carries mutation X and the Egyptian sequences do not',
            transform=ax.transAxes, ha="center", fontsize=8, color=TEXT2,
            style="italic")
    fig.savefig(FIGS / "fig05_variant_map.png")
    plt.close(fig)


def fig_variant_heatmap(variants: list[dict], cohorts: list[dict]) -> None:
    seqs = [r for r in cohorts]
    seqs.sort(key=lambda r: (r["group"] != "europe_reference",
                             r["pangolin"], r["accession"]))
    seq_ids = [r["accession"] for r in seqs]

    present: dict[tuple[str, str], str] = {}
    res_of: dict[str, int] = {}
    for v in variants:
        if not v["residue"]:
            continue
        label = (v["label_vs_wuhan"] if v["label_vs_wuhan"] != "ancestral"
                 else v["label"])
        present[(v["accession"], label)] = v["change_class"]
        res_of[label] = int(v["residue"])

    labels = sorted(res_of, key=lambda l: res_of[l])
    grid = np.zeros((len(seq_ids), len(labels)))
    for i, acc in enumerate(seq_ids):
        for j, lbl in enumerate(labels):
            cls = present.get((acc, lbl))
            if cls is None:
                grid[i, j] = 0
            elif cls == "case_retains_ancestral":
                grid[i, j] = 1
            else:
                grid[i, j] = 2

    fig, ax = plt.subplots(figsize=(max(10.0, len(labels) * 0.40),
                                    len(seq_ids) * 0.30 + 1.9))
    for i in range(len(seq_ids)):
        for j in range(len(labels)):
            val = grid[i, j]
            if val == 0:
                continue
            ax.add_patch(Rectangle((j + 0.06, i + 0.06), 0.88, 0.88,
                                   facecolor=AQUA if val == 1 else ORANGE,
                                   edgecolor="white", linewidth=1.4))
    ax.set_xlim(0, len(labels))
    ax.set_ylim(len(seq_ids), 0)
    ax.set_xticks(np.arange(len(labels)) + 0.5)
    ax.set_xticklabels(labels, rotation=90, fontsize=7.5)
    ax.set_yticks(np.arange(len(seq_ids)) + 0.5)
    ax.set_yticklabels([f"{r['accession']}   {r['pangolin']}" for r in seqs],
                       fontsize=7.5)
    ax.tick_params(axis="y", pad=2)

    # Cohorts are named in text on the left rather than shown as colour
    # swatches: orange already means "derived change" inside the grid, so a
    # second orange key would make the legend ambiguous.
    n_eu = sum(1 for r in seqs if r["group"] == "europe_reference")
    ax.axhline(n_eu, color=TEXT, linewidth=1.5)
    for label, lo, hi, col in (("EUROPE", 0, n_eu, BLUE),
                               ("EGYPT", n_eu, len(seq_ids), ORANGE)):
        # far enough left to clear the accession + lineage tick labels
        ax.text(-0.185, 1 - (lo + hi) / 2 / len(seq_ids), label,
                transform=ax.transAxes, rotation=90, ha="center", va="center",
                fontsize=9.5, fontweight="bold", color=col)
    ax.grid(False)
    ax.set_title("Differences from the European consensus, per sequence",
                 loc="left", fontweight="semibold", pad=8)
    ax.set_xlabel("change (Wuhan-Hu-1 notation where the case is derived)")
    ax.legend(handles=[
        Line2D([], [], marker="s", linestyle="", markersize=9, color=ORANGE,
               label="carries a derived change the reference lacks"),
        Line2D([], [], marker="s", linestyle="", markersize=9, color=AQUA,
               label="retains the ancestral residue the reference has mutated")],
        loc="upper left", bbox_to_anchor=(0, -0.26), ncol=1, fontsize=8.5)
    fig.savefig(FIGS / "fig06_variant_heatmap.png")
    plt.close(fig)


def fig_tree(cohorts: list[dict]) -> None:
    from Bio import Phylo
    path = TREES / "nj_tree_support.newick"
    if not path.exists():
        print("  (no tree; skipping fig07)")
        return
    tree = Phylo.read(path, "newick")
    meta = {r["accession"]: r for r in cohorts}

    def info(name: str | None) -> tuple[str, str]:
        if not name:
            return "", "#9c9c9c"
        if name.startswith("NC_045512"):
            return "Wuhan-Hu-1 (outgroup)", AQUA
        if name.startswith("CONSENSUS"):
            return "EUROPEAN CONSENSUS (reference)", "#191919"
        acc = name.split("_")[0]
        m = meta.get(acc, {})
        return (f"{acc}  {m.get('country', '')}  {m.get('pangolin', '')}",
                COHORT_COLOR.get(m.get("group", ""), "#9c9c9c"))

    fig, ax = plt.subplots(figsize=(9.6, 6.6))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: "",
               show_confidence=False)

    # Re-label the tips directly, coloured by cohort.
    for text in list(ax.texts):
        text.remove()
    ypos = {}
    for i, tip in enumerate(tree.get_terminals(), start=1):
        ypos[tip.name] = i
    for tip in tree.get_terminals():
        x = tree.distance(tree.root, tip)
        label, color = info(tip.name)
        ax.text(x + 0.00012, ypos[tip.name], " " + label, va="center",
                fontsize=8, color=color,
                fontweight="bold" if "CONSENSUS" in label else "normal")
    for clade in tree.get_nonterminals():
        if clade.confidence is None:
            continue
        support = float(clade.confidence)
        if support < 70:        # 70% is the conventional reporting threshold;
            continue            # below it the labels only add clutter
        xs = tree.distance(tree.root, clade)
        tips = [ypos[t.name] for t in clade.get_terminals()]
        ax.text(xs - 0.00006, (min(tips) + max(tips)) / 2,
                f"{support:.0f}", fontsize=7.5, color=TEXT2,
                ha="right", va="center")

    ax.set_title("Neighbour-joining tree of the spike CDS "
                 "(1000-replicate bootstrap, rooted on Wuhan-Hu-1)",
                 loc="left", fontweight="semibold", pad=10)
    ax.set_xlabel("substitutions per site")
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.grid(False)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-0.0002, ax.get_xlim()[1] * 1.42)
    ax.legend(handles=[
        Line2D([], [], marker="o", linestyle="", markersize=8, color=BLUE,
               label="Europe (reference)"),
        Line2D([], [], marker="o", linestyle="", markersize=8, color=ORANGE,
               label="Egypt (cases)"),
        Line2D([], [], marker="o", linestyle="", markersize=8, color=AQUA,
               label="outgroup")], loc="lower right", fontsize=8.5)
    fig.savefig(FIGS / "fig07_tree.png")
    plt.close(fig)


def fig_distance_heatmap(cohorts: list[dict]) -> None:
    rows = read_csv(TABLES / "distance_matrix.csv")
    names = [k for k in rows[0] if k][0:]
    names = list(rows[0].keys())[1:]
    mat = np.array([[float(r[n]) for n in names] for r in rows])
    meta = {r["accession"]: r for r in cohorts}

    def short(n: str) -> str:
        if n.startswith("NC_045512"):
            return "Wuhan-Hu-1"
        if n.startswith("CONSENSUS"):
            return "CONSENSUS"
        acc = n.split("_")[0]
        return f"{acc} {meta.get(acc, {}).get('pangolin', '')}"

    order = sorted(range(len(names)), key=lambda i: (
        0 if names[i].startswith("NC_045512") else
        1 if names[i].startswith("CONSENSUS") else
        2 if meta.get(names[i].split("_")[0], {}).get("group") ==
        "europe_reference" else 3,
        meta.get(names[i].split("_")[0], {}).get("pangolin", ""),
        names[i]))
    mat = mat[np.ix_(order, order)]
    labels = [short(names[i]) for i in order]

    fig, ax = plt.subplots(figsize=(8.6, 7.4))
    # Sequential single-hue ramp: light (identical) -> dark (divergent)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "blues", ["#f5f9ff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be",
                  "#0e3d7e"])
    im = ax.imshow(mat * 100, cmap=cmap, interpolation="nearest")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=90, fontsize=7)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=7)
    # Cohort markers are positioned in axes fractions horizontally and data
    # units vertically, so they sit clear of the tick labels at any figure size.
    from matplotlib.transforms import blended_transform_factory
    marker_tf = blended_transform_factory(ax.transAxes, ax.transData)
    for i, idx in enumerate(order):
        n = names[idx]
        g = meta.get(n.split("_")[0], {}).get("group", "")
        col = COHORT_COLOR.get(g, AQUA if n.startswith("NC_045512") else TEXT)
        ax.add_patch(Rectangle((-0.30, i - 0.4), 0.022, 0.8, facecolor=col,
                               edgecolor="none", clip_on=False,
                               transform=marker_tf))
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.72, pad=0.02)
    cb.set_label("p-distance (% of compared sites)", fontsize=8.5)
    cb.outline.set_visible(False)
    ax.set_title("Pairwise distance between all spike sequences",
                 loc="left", fontweight="semibold", pad=10)
    fig.savefig(FIGS / "fig08_distance_heatmap.png")
    plt.close(fig)


# --------------------------------------------------------------------------- #
def main() -> int:
    FIGS.mkdir(parents=True, exist_ok=True)
    cohorts = read_csv(PROC / "cohorts_annotated.csv")
    nt = [r for r in read_csv(TABLES / "nucleotide_composition.csv")
          if r["group"] in COHORT_COLOR]
    aa = [r for r in read_csv(TABLES / "aa_composition.csv")
          if r["group"] in COHORT_COLOR]
    tests = read_csv(TABLES / "composition_tests.csv")
    div = read_csv(TABLES / "per_sequence_divergence.csv")
    freq = read_csv(TABLES / "variant_frequency.csv")
    variants = read_csv(TABLES / "variants_vs_consensus.csv")

    steps = [
        ("fig01 cohort design", fig_cohort_design, (cohorts,)),
        ("fig02 nt composition", fig_nt_composition, (nt,)),
        ("fig03 aa composition", fig_aa_composition, (aa, tests)),
        ("fig04 identity", fig_identity, (div,)),
        ("fig05 variant map", fig_variant_map, (freq,)),
        ("fig06 variant heatmap", fig_variant_heatmap, (variants, cohorts)),
        ("fig07 tree", fig_tree, (cohorts,)),
        ("fig08 distance heatmap", fig_distance_heatmap, (cohorts,)),
    ]
    for name, fn, args in steps:
        try:
            fn(*args)
            print(f"  {name}")
        except Exception as exc:                      # noqa: BLE001
            import traceback
            print(f"  {name}: FAILED {type(exc).__name__}: {exc}")
            traceback.print_exc()

    print(f"\nFigures -> {FIGS}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
