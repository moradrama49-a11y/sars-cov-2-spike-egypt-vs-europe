#!/usr/bin/env python3
"""
Step 5 - Phylogenetic analysis of the 22 aligned spike sequences.

  * pairwise p-distance matrix (pairwise deletion of gaps/ambiguous sites)
  * neighbour-joining and UPGMA trees, rooted on Wuhan-Hu-1 as the outgroup
  * bootstrap support from 1000 column-resampled replicates
  * within/between-cohort distance summary
  * a test of whether each cohort forms its own clade

Distances are uncorrected p-distances. At the divergence seen here (<0.5%) a
Jukes-Cantor or Kimura correction changes the values by less than 0.001%, far
below bootstrap resolution, so the correction is not applied.

Why bootstrap support matters here: the sequences differ at only a few dozen
positions out of 3822, so a tree can be drawn confidently while individual
branches rest on one or two substitutions. The support values say which
groupings can actually be trusted.

Outputs
-------
    results/trees/nj_tree.newick, upgma_tree.newick
    results/trees/nj_tree_support.newick     (bootstrap values as node labels)
    results/trees/nj_tree_ascii.txt
    results/tables/distance_matrix.csv
    results/tables/distance_summary.csv
    results/tables/clade_composition.csv
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
TREES = ROOT / "results" / "trees"

ANCHOR = "NC_045512.2_Wuhan_Hu_1"
CONSENSUS = "CONSENSUS_EUROPE"
N_BOOTSTRAP = 1000
RNG_SEED = 20210301          # fixed so the support values are reproducible

CODE = {"A": 0, "C": 1, "G": 2, "T": 3}        # anything else -> 4 (not comparable)


def encode(alignment) -> tuple[list[str], np.ndarray]:
    names = [rec.id for rec in alignment]
    matrix = np.full((len(names), alignment.get_alignment_length()), 4,
                     dtype=np.int8)
    for i, rec in enumerate(alignment):
        for j, ch in enumerate(str(rec.seq).upper()):
            matrix[i, j] = CODE.get(ch, 4)
    return names, matrix


def p_distances(matrix: np.ndarray, columns: np.ndarray | None = None
                ) -> np.ndarray:
    """Pairwise p-distance with pairwise deletion of non-ACGT sites."""
    data = matrix if columns is None else matrix[:, columns]
    n = data.shape[0]
    valid = data < 4
    dist = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            both = valid[i] & valid[j]
            denom = int(both.sum())
            if denom == 0:
                d = np.nan
            else:
                d = float((data[i][both] != data[j][both]).sum()) / denom
            dist[i, j] = dist[j, i] = d
    return dist


def to_biopython(names: list[str], dist: np.ndarray) -> DistanceMatrix:
    lower = [[float(dist[i, j]) for j in range(i + 1)] for i in range(len(names))]
    return DistanceMatrix(names=list(names), matrix=lower)


def build_tree(names: list[str], dist: np.ndarray, method: str,
               outgroup: str | None = None):
    """Build an NJ or UPGMA tree, optionally rooted on an outgroup.

    Rooting has to happen here, for the bootstrap replicates as well as the
    target tree. Biopython scores support by comparing the *sets of leaves*
    below each node, and those sets depend on where the tree is rooted; so
    comparing a rooted target tree against unrooted replicates collapses the
    support values to near zero even for groupings every replicate recovers.
    """
    ctor = DistanceTreeConstructor()
    dm = to_biopython(names, dist)
    tree = ctor.nj(dm) if method == "nj" else ctor.upgma(dm)
    for clade in tree.find_clades():
        if clade.name and clade.name.startswith("Inner"):
            clade.name = None          # keep internal labels free for support
    if outgroup:
        try:
            tree.root_with_outgroup({"name": outgroup})
        except Exception:                             # noqa: BLE001
            pass
    return tree


def main() -> int:
    TREES.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    aln_path = TABLES / "alignment_nt.fasta"
    if not aln_path.exists():
        print(f"ERROR: {aln_path} missing; run step 4 first.", file=sys.stderr)
        return 1
    alignment = AlignIO.read(aln_path, "fasta")
    names, matrix = encode(alignment)
    print(f"alignment: {len(names)} sequences x "
          f"{alignment.get_alignment_length()} columns")

    meta: dict[str, dict] = {}
    cohort_path = PROC / "cohorts_annotated.csv"
    if cohort_path.exists():
        with cohort_path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                meta[row["accession"]] = row

    def group_of(name: str) -> str:
        if name == ANCHOR:
            return "anchor"
        if name == CONSENSUS:
            return "consensus"
        return meta.get(name.split("_")[0], {}).get("group", "?")

    def lineage_of(name: str) -> str:
        if name == ANCHOR:
            return "A (reference)"
        if name == CONSENSUS:
            return "consensus"
        return meta.get(name.split("_")[0], {}).get("pangolin", "?")

    # ---------------- distances ------------------------------------------- #
    dist = p_distances(matrix)
    with (TABLES / "distance_matrix.csv").open("w", newline="",
                                               encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([""] + names)
        for i, name in enumerate(names):
            w.writerow([name] + [f"{dist[i, j]:.6f}" for j in range(len(names))])

    idx = {n: i for i, n in enumerate(names)}
    eu = [n for n in names if group_of(n) == "europe_reference"]
    eg = [n for n in names if group_of(n) == "egypt_cases"]

    def mean_within(members: list[str]) -> float:
        vals = [dist[idx[a], idx[b]]
                for i, a in enumerate(members) for b in members[i + 1:]]
        return float(np.nanmean(vals)) if vals else float("nan")

    def mean_between(a_set: list[str], b_set: list[str]) -> float:
        vals = [dist[idx[a], idx[b]] for a in a_set for b in b_set]
        return float(np.nanmean(vals)) if vals else float("nan")

    within_eu, within_eg = mean_within(eu), mean_within(eg)
    between = mean_between(eu, eg)
    print(f"\nmean p-distance")
    print(f"  within Europe : {within_eu:.6f} ({within_eu * 3822:.1f} nt)")
    print(f"  within Egypt  : {within_eg:.6f} ({within_eg * 3822:.1f} nt)")
    print(f"  between       : {between:.6f} ({between * 3822:.1f} nt)")

    with (TABLES / "distance_summary.csv").open("w", newline="",
                                                encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["comparison", "mean_p_distance", "mean_nt_differences",
                    "n_pairs"])
        w.writerow(["within_europe", f"{within_eu:.6f}",
                    f"{within_eu * 3822:.2f}", len(eu) * (len(eu) - 1) // 2])
        w.writerow(["within_egypt", f"{within_eg:.6f}",
                    f"{within_eg * 3822:.2f}", len(eg) * (len(eg) - 1) // 2])
        w.writerow(["between_cohorts", f"{between:.6f}",
                    f"{between * 3822:.2f}", len(eu) * len(eg)])

    # ---------------- trees ----------------------------------------------- #
    nj_tree = build_tree(names, dist, "nj", outgroup=ANCHOR)
    upgma_tree = build_tree(names, dist, "upgma", outgroup=ANCHOR)

    Phylo.write(nj_tree, TREES / "nj_tree.newick", "newick")
    Phylo.write(upgma_tree, TREES / "upgma_tree.newick", "newick")

    # ---------------- bootstrap ------------------------------------------- #
    print(f"\nbootstrapping ({N_BOOTSTRAP} replicates, seed {RNG_SEED})")
    rng = np.random.default_rng(RNG_SEED)
    n_cols = matrix.shape[1]
    replicates = []
    for r in range(N_BOOTSTRAP):
        cols = rng.integers(0, n_cols, size=n_cols)
        rep_dist = p_distances(matrix, cols)
        if np.isnan(rep_dist).any():
            continue
        replicates.append(build_tree(names, rep_dist, "nj",
                                     outgroup=ANCHOR))
        if (r + 1) % 200 == 0:
            print(f"  {r + 1}/{N_BOOTSTRAP}")

    from Bio.Phylo.Consensus import get_support
    support_tree = get_support(nj_tree, replicates)
    Phylo.write(support_tree, TREES / "nj_tree_support.newick", "newick")

    supports = sorted((c.confidence for c in support_tree.get_nonterminals()
                       if c.confidence is not None), reverse=True)
    strong = sum(1 for s in supports if s >= 70)
    print(f"  internal branches: {len(supports)}, "
          f"{strong} with support >= 70%")

    with (TREES / "nj_tree_ascii.txt").open("w", encoding="utf-8") as fh:
        fh.write("Neighbour-joining tree of the spike CDS, rooted on "
                 "Wuhan-Hu-1.\nNode labels are bootstrap support "
                 f"(% of {len(replicates)} replicates).\n\n")
        Phylo.draw_ascii(support_tree, file=fh, column_width=90)

    # ---------------- does each cohort form its own clade? ---------------- #
    print("\nclade composition of the NJ tree")
    rows_out = []
    for clade in support_tree.get_nonterminals():
        leaves = [t.name for t in clade.get_terminals()]
        if len(leaves) < 2 or len(leaves) == len(names):
            continue
        groups = Counter(group_of(n) for n in leaves)
        lineages = Counter(lineage_of(n) for n in leaves)
        rows_out.append({
            "n_leaves": len(leaves),
            "support": clade.confidence if clade.confidence is not None else "",
            "groups": dict(groups),
            "lineages": dict(lineages),
            "leaves": "; ".join(sorted(leaves)),
        })

    with (TABLES / "clade_composition.csv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["n_leaves", "support", "groups",
                                           "lineages", "leaves"])
        w.writeheader()
        for row in sorted(rows_out, key=lambda r: -r["n_leaves"]):
            w.writerow(row)

    eu_leaves, eg_leaves = set(eu), set(eg)
    eu_mono = any(set(t.name for t in c.get_terminals()) == eu_leaves
                  for c in support_tree.get_nonterminals())
    eg_mono = any(set(t.name for t in c.get_terminals()) == eg_leaves
                  for c in support_tree.get_nonterminals())
    print(f"  European cohort monophyletic: {eu_mono}")
    print(f"  Egyptian cohort monophyletic: {eg_mono}")

    # Mixed clades are the interesting ones: they indicate movement of a
    # lineage between the two regions rather than independent evolution.
    mixed = [r for r in rows_out
             if r["groups"].get("europe_reference", 0) > 0
             and r["groups"].get("egypt_cases", 0) > 0]
    print(f"  clades containing sequences from BOTH regions: {len(mixed)}")
    for r in sorted(mixed, key=lambda r: r["n_leaves"])[:4]:
        print(f"    {r['n_leaves']} leaves, support={r['support']}, "
              f"{r['groups']}, lineages={r['lineages']}")

    print(f"\nTrees -> {TREES}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
