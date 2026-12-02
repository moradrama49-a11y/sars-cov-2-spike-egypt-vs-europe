#!/usr/bin/env python3
"""
Step 7 - Check each sequence's spike genotype against its Pangolin lineage.

Why this check exists
---------------------
Two Egyptian genomes in the case cohort carry the lineage label B.1.1.7 while
lacking several of the spike changes that define Alpha. Those two are also the
sequences that fall inside the European Alpha clade in the tree, so the
interpretation of the whole study's headline result -- that Alpha had begun to
reach Egypt -- depends on whether those labels are trustworthy.

Pangolin assigns a lineage from the whole genome, so a genome can legitimately
be B.1.1.7 outside the spike. This script does not try to re-assign anything.
It simply reports, per sequence, how many Alpha-defining spike markers are
present, so the report can state the discordance with numbers rather than
asserting it.

Output
------
    results/tables/alpha_marker_concordance.csv
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"

ANCHOR = "NC_045512.2_Wuhan_Hu_1"

# Spike changes that define B.1.1.7 (Alpha), in Wuhan-Hu-1 numbering.
# D614G is included for completeness but is not diagnostic: by 2021 it was
# present in essentially every circulating lineage.
ALPHA_MARKERS: list[tuple[str, int, str, str]] = [
    # (label, residue, wuhan_aa, alpha_aa)   "-" means the residue is deleted
    ("del69", 69, "H", "-"),
    ("del70", 70, "V", "-"),
    ("del144", 144, "Y", "-"),
    ("N501Y", 501, "N", "Y"),
    ("A570D", 570, "A", "D"),
    ("D614G", 614, "D", "G"),
    ("P681H", 681, "P", "H"),
    ("T716I", 716, "T", "I"),
    ("S982A", 982, "S", "A"),
    ("D1118H", 1118, "D", "H"),
]
DIAGNOSTIC = [m for m in ALPHA_MARKERS if m[0] != "D614G"]


def main() -> int:
    aln = TABLES / "alignment_aa.fasta"
    if not aln.exists():
        print(f"ERROR: {aln} missing; run step 4 first.", file=sys.stderr)
        return 1
    rows = {r.id: str(r.seq) for r in SeqIO.parse(aln, "fasta")}
    anchor = rows[ANCHOR]

    # Map Wuhan residue number -> alignment column.
    col: dict[int, int] = {}
    res = 0
    for i, ch in enumerate(anchor):
        if ch != "-":
            res += 1
            col[res] = i

    meta: dict[str, dict] = {}
    with (PROC / "cohorts_annotated.csv").open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            meta[r["accession"]] = r

    out: list[dict] = []
    for name, seq in rows.items():
        acc = name.split("_")[0]
        if name.startswith("NC_045512"):
            group, lineage = "anchor", "A (reference)"
        elif name.startswith("CONSENSUS"):
            group, lineage = "consensus", "consensus"
        else:
            m = meta.get(acc, {})
            group, lineage = m.get("group", "?"), m.get("pangolin", "?")

        present, absent, unresolved = [], [], []
        for label, residue, _wuhan, alpha in ALPHA_MARKERS:
            aa = seq[col[residue]]
            if aa == "X":
                unresolved.append(label)
            elif aa == alpha:
                present.append(label)
            else:
                absent.append(label)

        n_diag = sum(1 for lbl, *_ in DIAGNOSTIC if lbl in present)
        out.append({
            "accession": acc, "group": group, "pangolin": lineage,
            "alpha_markers_present": n_diag,
            "alpha_markers_total": len(DIAGNOSTIC),
            "has_D614G": "D614G" in present,
            "present": ";".join(present),
            "absent": ";".join(absent),
            "unresolved": ";".join(unresolved),
            "labelled_alpha": lineage.startswith("B.1.1.7"),
            "discordant": (lineage.startswith("B.1.1.7")
                           and n_diag < len(DIAGNOSTIC)),
        })

    out.sort(key=lambda r: (r["group"], -r["alpha_markers_present"]))
    with (TABLES / "alpha_marker_concordance.csv").open(
            "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    n_diag_total = len(DIAGNOSTIC)
    print(f"Alpha-defining spike markers present "
          f"(out of {n_diag_total} diagnostic; D614G excluded)\n")
    for r in out:
        flag = "  <-- labelled Alpha but incomplete" if r["discordant"] else ""
        print(f"  {r['accession']:<13} {r['group']:<18} {r['pangolin']:<10} "
              f"{r['alpha_markers_present']}/{n_diag_total}{flag}")

    disc = [r for r in out if r["discordant"]]
    print(f"\n{len(disc)} sequence(s) labelled B.1.1.7 lack at least one "
          f"diagnostic spike marker:")
    for r in disc:
        print(f"  {r['accession']} ({r['group']}): missing {r['absent']}")
        if r["unresolved"]:
            print(f"    unresolved (X): {r['unresolved']}")
        else:
            print("    no ambiguous residues at these positions -- the "
                  "absence is in the deposited sequence, not a coverage gap")

    print("\nPangolin assigns lineages genome-wide, so a discordant spike "
          "genotype\nis not proof of misassignment; it may also reflect "
          "recombination or\nreference-filled assembly gaps. It cannot be "
          "resolved from the\nconsensus sequence alone.")
    print(f"\nWrote {TABLES / 'alpha_marker_concordance.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
