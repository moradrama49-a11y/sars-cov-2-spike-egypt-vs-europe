#!/usr/bin/env python3
"""
Step 4 - Compare the 10 Egyptian case sequences against the European consensus.

Produces every comparison the assignment asks for except the tree (step 5):

  * multiple sequence alignment of all 21 sequences (consensus + 20 cohort)
  * nucleotide composition (%A/C/G/T, GC, GC3) per sequence and per cohort
  * amino-acid composition of the translated spike protein
  * pairwise percent-identity matrix
  * extraction of the dissimilar regions relative to the consensus reference,
    with the functional interpretation of each

Variant naming
--------------
The comparison is made against the European consensus, as required. Positions
are *reported* in Wuhan-Hu-1 numbering, because that is the convention for
naming spike variants (D614G and so on) and it is what the functional
annotation in `annotation.py` is keyed to. The consensus itself carries two
deletions relative to Wuhan-Hu-1 (H69/V70 and Y144), so a case sequence that
simply retains those residues is correctly reported as differing from the
consensus by an insertion.

Outputs
-------
    results/tables/alignment_nt.fasta         21-sequence nucleotide MSA
    results/tables/alignment_aa.fasta         21-sequence protein MSA
    results/tables/nucleotide_composition.csv
    results/tables/aa_composition.csv
    results/tables/composition_tests.csv
    results/tables/identity_matrix_nt.csv
    results/tables/variants_vs_consensus.csv  every difference, per sequence
    results/tables/variant_frequency.csv      per-mutation cohort frequencies
    results/tables/dissimilar_regions.csv     clustered regions + interpretation
    results/summary.json
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annotation  # noqa: E402
import msa  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
RESULTS = ROOT / "results"

GAP = "-"
STOP = "*"
AA_ORDER = list("ACDEFGHIKLMNPQRSTVWY")
# Residues flanking a gap are ignored when grouping differences into regions.
REGION_GAP_TOLERANCE = 12     # nt: differences closer than this join one region


# --------------------------------------------------------------------------- #
# loading
# --------------------------------------------------------------------------- #
def read_fasta(path: Path) -> dict[str, str]:
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(path, "fasta")}


def load_cohorts() -> dict[str, dict]:
    path = PROC / "cohorts_annotated.csv"
    if not path.exists():
        path = PROC / "cohorts.csv"
        print(f"NOTE: using {path.name} (no lineage calls; run step 3 for those)")
    with path.open(encoding="utf-8") as fh:
        return {r["accession"]: r for r in csv.DictReader(fh)}


def accession_of(fasta_name: str) -> str:
    """'MW828620.1_Egypt_2021-03-01' -> 'MW828620.1'"""
    return fasta_name.split("_")[0]


# --------------------------------------------------------------------------- #
# composition
# --------------------------------------------------------------------------- #
def nucleotide_composition(seq: str) -> dict[str, float]:
    clean = seq.replace(GAP, "")
    n = len(clean)
    counts = Counter(clean)
    acgt = sum(counts[b] for b in "ACGT")
    third = clean[2::3]                      # third codon positions
    gc3_den = sum(1 for c in third if c in "ACGT")
    gc3_num = sum(1 for c in third if c in "GC")
    out = {
        "length": n,
        "A": counts["A"], "C": counts["C"], "G": counts["G"], "T": counts["T"],
        "ambiguous": n - acgt,
    }
    for base in "ACGT":
        out[f"pct_{base}"] = 100.0 * counts[base] / acgt if acgt else float("nan")
    out["pct_GC"] = (100.0 * (counts["G"] + counts["C"]) / acgt
                     if acgt else float("nan"))
    out["pct_AT"] = (100.0 * (counts["A"] + counts["T"]) / acgt
                     if acgt else float("nan"))
    out["pct_GC3"] = 100.0 * gc3_num / gc3_den if gc3_den else float("nan")
    return out


def aa_composition(protein: str) -> dict[str, float]:
    body = protein[:-1] if protein.endswith(STOP) else protein
    counts = Counter(body)
    known = sum(counts[a] for a in AA_ORDER)
    out = {"length_aa": len(body), "unknown_aa": len(body) - known}
    for aa in AA_ORDER:
        out[f"pct_{aa}"] = 100.0 * counts[aa] / known if known else float("nan")
    return out


def compare_groups(rows: dict[str, dict], groups: dict[str, list[str]],
                   metrics: list[str]) -> list[dict]:
    """Mann-Whitney U per metric, with a Holm correction over the metric family.

    Mann-Whitney is used rather than a t-test because n=10 per cohort gives no
    useful check of normality. Holm is applied because testing 4 nucleotides or
    20 amino acids at once would otherwise inflate the false-positive rate.
    """
    a_names, b_names = groups["europe_reference"], groups["egypt_cases"]
    raw: list[dict] = []
    for metric in metrics:
        a = [rows[n][metric] for n in a_names if rows[n].get(metric) == rows[n].get(metric)]
        b = [rows[n][metric] for n in b_names if rows[n].get(metric) == rows[n].get(metric)]
        if len(a) < 3 or len(b) < 3 or (len(set(a)) == 1 and len(set(b)) == 1):
            raw.append({"metric": metric, "europe_median": _median(a),
                        "egypt_median": _median(b), "u": "", "p_raw": "",
                        "p_holm": "", "diff_pct_points": _median(b) - _median(a),
                        "europe_spread": (max(a) - min(a)) if a else float("nan"),
                        "egypt_spread": (max(b) - min(b)) if b else float("nan"),
                        "note": "not testable"})
            continue
        u, p = mannwhitneyu(a, b, alternative="two-sided")
        raw.append({"metric": metric, "europe_median": _median(a),
                    "egypt_median": _median(b), "u": u, "p_raw": p,
                    "p_holm": None,
                    "diff_pct_points": _median(b) - _median(a),
                    "europe_spread": max(a) - min(a),
                    "egypt_spread": max(b) - min(b),
                    "note": ""})

    testable = [r for r in raw if r["p_raw"] != ""]
    m = len(testable)
    for rank, row in enumerate(sorted(testable, key=lambda r: r["p_raw"])):
        row["p_holm"] = min(1.0, row["p_raw"] * (m - rank))
    # enforce monotonicity of Holm-adjusted values
    running = 0.0
    for row in sorted(testable, key=lambda r: r["p_raw"]):
        running = max(running, row["p_holm"])
        row["p_holm"] = running
    return raw


def _median(values: list[float]) -> float:
    if not values:
        return float("nan")
    s = sorted(values)
    mid = len(s) // 2
    return s[mid] if len(s) % 2 else (s[mid - 1] + s[mid]) / 2


# --------------------------------------------------------------------------- #
# variant calling against the consensus
# --------------------------------------------------------------------------- #
def call_nt_variants(consensus_row: str, query_row: str,
                     coord: list[int | None]) -> list[dict]:
    """Differences between two aligned rows, in Wuhan-Hu-1 coordinates."""
    out: list[dict] = []
    for i, (c, q) in enumerate(zip(consensus_row, query_row)):
        if c == q or q in msa.AMBIG:
            continue                       # ambiguous base is missing data, not a variant
        if c == GAP and q == GAP:
            continue
        pos = coord[i]
        if c == GAP:
            kind = "insertion"
        elif q == GAP:
            kind = "deletion"
        else:
            kind = "substitution"
        out.append({"column": i + 1, "ref_pos": pos, "consensus": c,
                    "query": q, "type": kind})
    return out


def _wuhan_label(res: int | None, wuhan_aa: str, other_aa: str) -> str:
    """Name a residue's state in standard Wuhan-Hu-1-relative notation."""
    tag = res if res is not None else "?"
    if other_aa == GAP:
        return f"del{tag}"
    if wuhan_aa == GAP:
        return f"ins{tag}{other_aa}"
    if other_aa == wuhan_aa:
        return "ancestral"
    return f"{wuhan_aa}{tag}{other_aa}"


def call_aa_variants(cons_prot: str, query_prot: str, anchor_prot: str,
                     coord: list[int | None]) -> list[dict]:
    """Protein differences from the consensus, named against both references.

    Two naming schemes are reported for every difference, because they answer
    different questions:

    `label_vs_consensus`
        The literal difference from this study's reference, which is what the
        assignment asks for. Because the European consensus is Alpha-dominated,
        these labels often look reversed: an Egyptian sequence carrying the
        original Wuhan residue at 501 is reported as Y501N.

    `label_vs_wuhan`
        The same residue in the standard notation used in the literature
        (N501Y, L452R, ...). This is what the functional annotation is keyed
        to, and it is what makes the result comparable to published work.

    `change_class` then says which sequence is the derived one:
        case_derived            - the case carries a change the reference lacks
        case_retains_ancestral  - the reference carries a change the case lacks
        both_derived_differently- both differ from Wuhan-Hu-1, in different ways
    """
    out: list[dict] = []
    for i, (c, q) in enumerate(zip(cons_prot, query_prot)):
        if c == q or q == "X":
            continue
        res = coord[i]
        w = anchor_prot[i] if i < len(anchor_prot) else GAP

        if c == GAP:
            kind = "insertion"
        elif q == GAP:
            kind = "deletion"
        else:
            kind = "substitution"

        label_cons = (f"ins{res or '?'}{q}" if c == GAP else
                      f"del{res or '?'}" if q == GAP else
                      f"{c}{res or '?'}{q}")
        query_vs_wuhan = _wuhan_label(res, w, q)
        cons_vs_wuhan = _wuhan_label(res, w, c)

        if query_vs_wuhan == "ancestral":
            change_class = "case_retains_ancestral"
            note = annotation.note_for(cons_vs_wuhan)
            if note:
                note = ("The case sequence does NOT carry the reference's "
                        f"{cons_vs_wuhan}. " + note)
        elif cons_vs_wuhan == "ancestral":
            change_class = "case_derived"
            note = annotation.note_for(query_vs_wuhan)
        else:
            change_class = "both_derived_differently"
            note = annotation.note_for(query_vs_wuhan)

        out.append({"column": i + 1, "residue": res, "consensus_aa": c,
                    "query_aa": q, "wuhan_aa": w, "type": kind,
                    "label": label_cons, "label_vs_wuhan": query_vs_wuhan,
                    "consensus_vs_wuhan": cons_vs_wuhan,
                    "change_class": change_class, "note": note})
    return out


def merge_regions(variants: list[dict], tolerance: int) -> list[dict]:
    """Group nearby differences into contiguous dissimilar regions.

    Clustering matters biologically: adjacent differences usually represent one
    event (a multi-nucleotide deletion, or a codon hit twice) rather than
    several independent ones, and lineage-defining changes cluster in the NTD
    and RBD.
    """
    ordered = sorted(variants, key=lambda v: v["column"])
    regions: list[dict] = []
    for v in ordered:
        if regions and v["column"] - regions[-1]["end_column"] <= tolerance:
            r = regions[-1]
            r["end_column"] = v["column"]
            r["variants"].append(v)
        else:
            regions.append({"start_column": v["column"], "end_column": v["column"],
                            "variants": [v]})
    return regions


# --------------------------------------------------------------------------- #
def main() -> int:
    TABLES.mkdir(parents=True, exist_ok=True)

    consensus = next(iter(read_fasta(PROC / "consensus_europe_spike.fasta").values()))
    anchor = next(iter(read_fasta(PROC / "anchor_spike.fasta").values()))
    europe = read_fasta(PROC / "europe_spike.fasta")
    egypt = read_fasta(PROC / "egypt_spike.fasta")
    cohorts = load_cohorts()

    print(f"consensus {len(consensus)} nt | anchor {len(anchor)} nt | "
          f"europe {len(europe)} | egypt {len(egypt)}")

    # ---------------- nucleotide MSA (everything anchored on Wuhan) -------- #
    to_align = {"CONSENSUS_EUROPE": consensus}
    to_align.update(europe)
    to_align.update(egypt)
    rows, coord = msa.build_msa(anchor, to_align,
                                anchor_name="NC_045512.2_Wuhan_Hu_1",
                                include_anchor=True)
    print(f"nucleotide MSA: {len(rows)} rows x "
          f"{len(next(iter(rows.values())))} columns")

    with (TABLES / "alignment_nt.fasta").open("w", encoding="utf-8",
                                              newline="\n") as fh:
        for name, row in rows.items():
            fh.write(f">{name}\n")
            for i in range(0, len(row), 70):
                fh.write(row[i:i + 70] + "\n")

    # ---------------- protein MSA ----------------------------------------- #
    proteins = {name: msa.translate_cds(seq) for name, seq in to_align.items()}
    anchor_prot = msa.translate_cds(anchor)
    prot_rows, prot_coord = msa.build_msa(anchor_prot, proteins,
                                          anchor_name="NC_045512.2_Wuhan_Hu_1",
                                          include_anchor=True)
    print(f"protein MSA:    {len(prot_rows)} rows x "
          f"{len(next(iter(prot_rows.values())))} columns")

    with (TABLES / "alignment_aa.fasta").open("w", encoding="utf-8",
                                              newline="\n") as fh:
        for name, row in prot_rows.items():
            fh.write(f">{name}\n")
            for i in range(0, len(row), 70):
                fh.write(row[i:i + 70] + "\n")

    # ---------------- composition ----------------------------------------- #
    groups = {"europe_reference": list(europe), "egypt_cases": list(egypt)}
    nt_rows = {name: nucleotide_composition(seq) for name, seq in to_align.items()}
    aa_rows = {name: aa_composition(proteins[name]) for name in to_align}

    nt_fields = (["name", "group", "country", "collection_date", "pangolin",
                  "length", "A", "C", "G", "T", "ambiguous"]
                 + [f"pct_{b}" for b in "ACGT"]
                 + ["pct_GC", "pct_AT", "pct_GC3"])
    with (TABLES / "nucleotide_composition.csv").open("w", newline="",
                                                      encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=nt_fields)
        w.writeheader()
        for name, comp in nt_rows.items():
            meta = cohorts.get(accession_of(name), {})
            w.writerow({"name": name,
                        "group": meta.get("group", "consensus"),
                        "country": meta.get("country", ""),
                        "collection_date": meta.get("collection_date", ""),
                        "pangolin": meta.get("pangolin", ""),
                        **{k: (f"{v:.4f}" if isinstance(v, float) else v)
                           for k, v in comp.items()}})

    aa_fields = (["name", "group", "country", "pangolin", "length_aa", "unknown_aa"]
                 + [f"pct_{a}" for a in AA_ORDER])
    with (TABLES / "aa_composition.csv").open("w", newline="",
                                              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=aa_fields)
        w.writeheader()
        for name, comp in aa_rows.items():
            meta = cohorts.get(accession_of(name), {})
            w.writerow({"name": name, "group": meta.get("group", "consensus"),
                        "country": meta.get("country", ""),
                        "pangolin": meta.get("pangolin", ""),
                        **{k: (f"{v:.4f}" if isinstance(v, float) else v)
                           for k, v in comp.items()}})

    nt_metrics = [f"pct_{b}" for b in "ACGT"] + ["pct_GC", "pct_GC3"]
    aa_metrics = [f"pct_{a}" for a in AA_ORDER]
    tests = (compare_groups(nt_rows, groups, nt_metrics)
             + compare_groups(aa_rows, groups, aa_metrics))
    with (TABLES / "composition_tests.csv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["metric", "europe_median",
                                           "egypt_median", "diff_pct_points",
                                           "europe_spread", "egypt_spread",
                                           "u", "p_raw", "p_holm", "note"])
        w.writeheader()
        for row in tests:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v)
                        for k, v in row.items()})

    sig = [t for t in tests if t["p_holm"] not in ("", None) and t["p_holm"] < 0.05]
    print(f"\ncomposition: {len(sig)} of {len(tests)} metrics reach "
          f"Holm-adjusted p < 0.05")
    spike_aa = 1273
    for t in sorted(sig, key=lambda r: r["p_holm"])[:8]:
        residues = abs(t["diff_pct_points"]) / 100.0 * spike_aa
        print(f"  {t['metric']:<10} europe={t['europe_median']:.4f} "
              f"egypt={t['egypt_median']:.4f}  "
              f"diff={t['diff_pct_points']:+.4f} pp "
              f"(~{residues:.2f} residues)  p_holm={t['p_holm']:.4g}")

    # Guard against over-reading these p-values. The European cohort is
    # near-clonal, so its within-group variance is almost zero and a shift of a
    # fraction of one residue can clear the significance threshold.
    tiny = [t for t in sig if abs(t["diff_pct_points"]) / 100.0 * spike_aa < 1.0]
    if tiny:
        print(f"  CAUTION: {len(tiny)} of these {len(sig)} significant results "
              f"correspond to a difference of less than one residue per "
              f"protein -- statistically detectable, biologically negligible.")

    # ---------------- pairwise identity ----------------------------------- #
    names = list(rows)
    with (TABLES / "identity_matrix_nt.csv").open("w", newline="",
                                                  encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([""] + names)
        for a in names:
            w.writerow([a] + [f"{msa.pct_identity(rows[a], rows[b]):.4f}"
                              for b in names])

    cons_row = rows["CONSENSUS_EUROPE"]
    eu_id = [msa.pct_identity(cons_row, rows[n]) for n in europe]
    eg_id = [msa.pct_identity(cons_row, rows[n]) for n in egypt]
    print(f"\nidentity to the European consensus")
    print(f"  europe cohort: median {_median(eu_id):.4f}%  "
          f"range {min(eu_id):.4f}-{max(eu_id):.4f}%")
    print(f"  egypt cohort : median {_median(eg_id):.4f}%  "
          f"range {min(eg_id):.4f}-{max(eg_id):.4f}%")
    u_id, p_id = mannwhitneyu(eu_id, eg_id, alternative="two-sided")
    print(f"  Mann-Whitney U={u_id:.1f}, p={p_id:.4g}")

    # ---------------- variants vs the consensus --------------------------- #
    cons_prot_row = prot_rows["CONSENSUS_EUROPE"]
    anchor_prot_row = prot_rows["NC_045512.2_Wuhan_Hu_1"]
    variant_rows: list[dict] = []
    per_seq_counts: dict[str, dict] = {}

    for name in list(europe) + list(egypt):
        meta = cohorts.get(accession_of(name), {})
        group = meta.get("group", "?")
        nt_vars = call_nt_variants(cons_row, rows[name], coord)
        aa_vars = call_aa_variants(cons_prot_row, prot_rows[name],
                                   anchor_prot_row, prot_coord)

        per_seq_counts[name] = {
            "group": group,
            "country": meta.get("country", ""),
            "pangolin": meta.get("pangolin", ""),
            "nt_substitutions": sum(v["type"] == "substitution" for v in nt_vars),
            "nt_deletions": sum(v["type"] == "deletion" for v in nt_vars),
            "nt_insertions": sum(v["type"] == "insertion" for v in nt_vars),
            "aa_changes": len(aa_vars),
            "identity_to_consensus": msa.pct_identity(cons_row, rows[name]),
        }

        for v in aa_vars:
            res = v["residue"]
            variant_rows.append({
                "name": name, "accession": accession_of(name), "group": group,
                "country": meta.get("country", ""),
                "pangolin": meta.get("pangolin", ""),
                "level": "protein", "residue": res, "label": v["label"],
                "label_vs_wuhan": v["label_vs_wuhan"],
                "consensus_vs_wuhan": v["consensus_vs_wuhan"],
                "change_class": v["change_class"], "type": v["type"],
                "consensus": v["consensus_aa"], "query": v["query_aa"],
                "wuhan": v["wuhan_aa"],
                "domain": annotation.domain_of(res) if res else "",
                "sites": "; ".join(annotation.sites_of(res)) if res else "",
                "note": v["note"],
            })

    with (TABLES / "variants_vs_consensus.csv").open("w", newline="",
                                                     encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["name", "accession", "group",
                                           "country", "pangolin", "level",
                                           "residue", "label",
                                           "label_vs_wuhan",
                                           "consensus_vs_wuhan",
                                           "change_class", "type",
                                           "consensus", "query", "wuhan",
                                           "domain", "sites", "note"])
        w.writeheader()
        w.writerows(variant_rows)

    with (TABLES / "per_sequence_divergence.csv").open("w", newline="",
                                                       encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "group", "country", "pangolin", "nt_substitutions",
                    "nt_deletions", "nt_insertions", "aa_changes",
                    "identity_to_consensus"])
        for name, c in per_seq_counts.items():
            w.writerow([name, c["group"], c["country"], c["pangolin"],
                        c["nt_substitutions"], c["nt_deletions"],
                        c["nt_insertions"], c["aa_changes"],
                        f"{c['identity_to_consensus']:.4f}"])

    # ---------------- per-mutation cohort frequency ----------------------- #
    freq: dict[str, dict] = defaultdict(
        lambda: {"europe": 0, "egypt": 0, "residue": None, "type": "",
                 "domain": "", "sites": "", "note": "", "vs_wuhan": "",
                 "cons_vs_wuhan": "", "change_class": ""})
    for row in variant_rows:
        f = freq[row["label"]]
        f["residue"] = row["residue"]
        f["type"] = row["type"]
        f["domain"] = row["domain"]
        f["sites"] = row["sites"]
        f["note"] = row["note"]
        f["vs_wuhan"] = row["label_vs_wuhan"]
        f["cons_vs_wuhan"] = row["consensus_vs_wuhan"]
        f["change_class"] = row["change_class"]
        if row["group"] == "europe_reference":
            f["europe"] += 1
        elif row["group"] == "egypt_cases":
            f["egypt"] += 1

    n_eu, n_eg = len(europe), len(egypt)
    with (TABLES / "variant_frequency.csv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["label_vs_consensus", "label_vs_wuhan",
                    "consensus_vs_wuhan", "change_class",
                    "residue", "type", "europe_n", "europe_pct",
                    "egypt_n", "egypt_pct", "delta_pct", "domain", "sites",
                    "note"])
        for label, f in sorted(freq.items(),
                               key=lambda kv: (-(kv[1]["egypt"] / n_eg
                                                 - kv[1]["europe"] / n_eu),
                                               kv[1]["residue"] or 0)):
            eu_pct = 100.0 * f["europe"] / n_eu
            eg_pct = 100.0 * f["egypt"] / n_eg
            w.writerow([label, f["vs_wuhan"], f["cons_vs_wuhan"],
                        f["change_class"],
                        f["residue"], f["type"], f["europe"],
                        f"{eu_pct:.1f}", f["egypt"], f"{eg_pct:.1f}",
                        f"{eg_pct - eu_pct:+.1f}", f["domain"], f["sites"],
                        f["note"]])

    print(f"\nprotein-level differences from the consensus: "
          f"{len(variant_rows)} calls, {len(freq)} distinct changes")
    eu_tot = sum(c["aa_changes"] for n, c in per_seq_counts.items()
                 if c["group"] == "europe_reference")
    eg_tot = sum(c["aa_changes"] for n, c in per_seq_counts.items()
                 if c["group"] == "egypt_cases")
    print(f"  europe cohort: {eu_tot} total ({eu_tot / n_eu:.1f} per sequence)")
    print(f"  egypt cohort : {eg_tot} total ({eg_tot / n_eg:.1f} per sequence)")

    # ---------------- dissimilar regions (case cohort vs consensus) ------- #
    egypt_variants = [r for r in variant_rows if r["group"] == "egypt_cases"]
    by_residue: dict[int, dict] = {}
    for r in egypt_variants:
        res = r["residue"]
        if res is None:
            continue
        entry = by_residue.setdefault(res, {
            "column": res, "residue": res, "labels": Counter(),
            "wuhan_labels": Counter(), "classes": Counter(),
            "notes": {}, "n": 0, "types": Counter()})
        entry["labels"][r["label"]] += 1
        entry["wuhan_labels"][r["label_vs_wuhan"]] += 1
        entry["classes"][r["change_class"]] += 1
        entry["types"][r["type"]] += 1
        entry["n"] += 1
        if r["note"]:
            entry["notes"][r["label"]] = r["note"]

    regions = merge_regions(list(by_residue.values()),
                            tolerance=max(1, REGION_GAP_TOLERANCE // 3))
    with (TABLES / "dissimilar_regions.csv").open("w", newline="",
                                                  encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["region", "start_residue", "end_residue", "span_aa",
                    "n_positions", "max_cohort_frequency_pct",
                    "mutations_vs_consensus", "mutations_vs_wuhan",
                    "change_classes", "domain", "functional_sites",
                    "interpretation"])
        for i, reg in enumerate(regions, start=1):
            res_a = reg["variants"][0]["residue"]
            res_b = reg["variants"][-1]["residue"]
            labels, wuhan_labels, classes = Counter(), Counter(), Counter()
            notes: dict[str, str] = {}
            max_n = 0
            for v in reg["variants"]:
                labels.update(v["labels"])
                wuhan_labels.update(v["wuhan_labels"])
                classes.update(v["classes"])
                notes.update(v["notes"])
                max_n = max(max_n, v["n"])
            doms = sorted({annotation.domain_of(v["residue"])
                           for v in reg["variants"]})
            sites = sorted({s for v in reg["variants"]
                            for s in annotation.sites_of(v["residue"])})
            interp = " ".join(notes[k] for k in sorted(notes)) or (
                "No documented phenotype for these changes; "
                "reported for completeness.")
            w.writerow([f"R{i}", res_a, res_b, (res_b or 0) - (res_a or 0) + 1,
                        len(reg["variants"]), f"{100.0 * max_n / n_eg:.0f}",
                        "; ".join(sorted(labels)),
                        "; ".join(sorted(k for k in wuhan_labels
                                         if k != "ancestral")) or "ancestral",
                        "; ".join(sorted(classes)),
                        "; ".join(doms), "; ".join(sites), interp])

    print(f"\ndissimilar regions in the case cohort: {len(regions)}")
    annotated = sum(1 for r in egypt_variants if r["note"])
    print(f"  {annotated}/{len(egypt_variants)} case differences carry a "
          f"documented functional annotation")

    summary = {
        "design": {
            "reference_region": "Europe (Austria, Italy, Netherlands, Poland, Spain)",
            "case_region": "Egypt",
            "gene": "SARS-CoV-2 spike (S) CDS",
            "collection_window": "2021-03-01..2021-05-31",
            "n_reference": n_eu, "n_case": n_eg,
            "anchor": "NC_045512.2 (Wuhan-Hu-1)",
        },
        "consensus": {
            "length_nt": len(consensus),
            "length_aa": len(consensus) // 3 - 1,
            "identity_to_wuhan_pct": round(
                msa.pct_identity(anchor, msa.build_msa(
                    anchor, {"c": consensus}, include_anchor=False)[0]["c"]), 4),
        },
        "identity_to_consensus": {
            "europe_median_pct": round(_median(eu_id), 4),
            "egypt_median_pct": round(_median(eg_id), 4),
            "mannwhitney_u": float(u_id), "mannwhitney_p": float(p_id),
        },
        "divergence": {
            "europe_aa_changes_total": eu_tot,
            "egypt_aa_changes_total": eg_tot,
            "europe_aa_changes_per_sequence": round(eu_tot / n_eu, 2),
            "egypt_aa_changes_per_sequence": round(eg_tot / n_eg, 2),
        },
        "distinct_aa_changes": len(freq),
        "dissimilar_regions": len(regions),
        "lineages": {
            g: dict(Counter(r.get("pangolin", "") for r in cohorts.values()
                            if r.get("group") == g))
            for g in ("europe_reference", "egypt_cases")
        },
        "composition_metrics_significant_holm": [
            t["metric"] for t in sig],
    }
    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2),
                                          encoding="utf-8")
    print(f"\nWrote tables to {TABLES}\nSummary -> {RESULTS / 'summary.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
