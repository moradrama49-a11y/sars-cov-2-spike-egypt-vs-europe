#!/usr/bin/env python3
"""
Step 2 - Extract the spike (S) CDS, apply QC, and build the reference consensus.

    GenBank candidates
        -> locate the annotated S CDS in each genome
        -> QC (length, ambiguity, reading frame)
        -> final selection of 10 per cohort
        -> centre-star MSA of the 10 EUROPEAN sequences
        -> majority-rule consensus  ==  the reference for this study

The consensus is produced by `msa.majority_consensus`, written for this
assignment: at each aligned position the most dominant nucleotide across the
10 European sequences is taken.

Outputs
-------
    data/processed/consensus_europe_spike.fasta   the reference sequence
    data/processed/europe_spike.fasta             10 reference-region CDSs
    data/processed/egypt_spike.fasta              10 case CDSs
    data/processed/anchor_spike.fasta             Wuhan-Hu-1 S CDS
    data/processed/cohorts.csv                    final cohort + QC metadata
    results/tables/qc_all_candidates.csv          QC for every candidate
    results/tables/consensus_columns.csv          per-column consensus audit
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import msa  # noqa: E402  (local module)

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"

N_FINAL = 10
REF_SPIKE_LEN = 3822          # Wuhan-Hu-1 S CDS, including the stop codon
LEN_TOLERANCE = 60            # accept small indels (e.g. Alpha's 9 nt deletion)
MAX_AMBIG_FRAC = 0.01         # reject a CDS that is >1% N

EUROPE_COUNTRIES = ["Austria", "Italy", "Netherlands", "Poland", "Spain"]
PER_COUNTRY = 2               # 5 countries x 2 = 10 European sequences


# --------------------------------------------------------------------------- #
def load_metadata() -> dict[str, dict]:
    path = RAW / "candidate_metadata.csv"
    with path.open(encoding="utf-8") as fh:
        return {r["accession"]: r for r in csv.DictReader(fh)}


def extract_spike(record, ref_cds: str | None = None) -> tuple[str | None, str]:
    """Return (S CDS, how it was obtained).

    Preference is always the submitter's own annotation. When a genome carries
    no S CDS feature, the gene is recovered by homology to the anchor instead,
    which keeps otherwise-good genomes in the study.
    """
    for feat in record.features:
        if feat.type != "CDS":
            continue
        gene = feat.qualifiers.get("gene", [])
        product = feat.qualifiers.get("product", [""])[0].lower()
        if "S" in gene or "surface glycoprotein" in product:
            return str(feat.extract(record.seq)).upper(), "annotation"

    if ref_cds:
        found = msa.locate_cds_by_homology(str(record.seq), ref_cds)
        if found:
            return found, "homology"
    return None, "none"


def qc(accession: str, cds: str | None, source: str = "") -> dict:
    """Score one candidate; `passed` is True only if every check succeeds."""
    row = {
        "accession": accession, "cds_source": source, "cds_length": 0,
        "ambiguous": 0, "ambiguous_frac": "", "starts_atg": False,
        "in_frame": False, "internal_stops": "", "passed": False, "reason": "",
    }
    if cds is None:
        row["reason"] = "no S CDS found (annotation or homology)"
        return row

    n_amb = sum(ch in msa.AMBIG for ch in cds)
    frac = n_amb / len(cds) if cds else 1.0
    protein = msa.translate_cds(cds)
    internal = protein[:-1].count("*") if protein else -1

    row.update({
        "cds_length": len(cds),
        "ambiguous": n_amb,
        "ambiguous_frac": f"{frac:.5f}",
        "starts_atg": cds.startswith("ATG"),
        "in_frame": len(cds) % 3 == 0,
        "internal_stops": internal,
    })

    problems = []
    if abs(len(cds) - REF_SPIKE_LEN) > LEN_TOLERANCE:
        problems.append(f"length {len(cds)} off reference by >{LEN_TOLERANCE}")
    if frac > MAX_AMBIG_FRAC:
        problems.append(f"{frac:.2%} ambiguous")
    if not row["starts_atg"]:
        problems.append("no ATG start")
    if not row["in_frame"]:
        problems.append("length not a multiple of 3")
    if internal > 0:
        problems.append(f"{internal} internal stop codon(s)")

    row["passed"] = not problems
    row["reason"] = "; ".join(problems) or "ok"
    return row


def gather(gb_path: Path, meta: dict[str, dict],
           ref_cds: str) -> tuple[list[dict], list[dict]]:
    """Parse a cohort file into QC rows and passing candidate records."""
    qc_rows, good = [], []
    for rec in SeqIO.parse(gb_path, "genbank"):
        acc = rec.id
        cds, source = extract_spike(rec, ref_cds)
        row = qc(acc, cds, source)
        info = meta.get(acc, {})
        row["country"] = info.get("country", "?")
        row["collection_date"] = info.get("collection_date", "?")
        qc_rows.append(row)
        if row["passed"]:
            good.append({
                "accession": acc,
                "country": row["country"],
                "collection_date": row["collection_date"],
                "cds": cds,
                "cds_length": len(cds),
                "ambiguous": row["ambiguous"],
                "cds_source": source,
            })
    return qc_rows, good


def pick_europe(candidates: list[dict]) -> list[dict]:
    """Two sequences per European country, earliest collection dates first."""
    by_country: dict[str, list[dict]] = {}
    for rec in candidates:
        by_country.setdefault(rec["country"], []).append(rec)
    for recs in by_country.values():
        recs.sort(key=lambda r: (r["collection_date"], r["accession"]))

    chosen: list[dict] = []
    for slot in range(PER_COUNTRY):
        for country in EUROPE_COUNTRIES:
            pool = by_country.get(country, [])
            if slot < len(pool):
                chosen.append(pool[slot])

    # Backfill from the largest remaining pools if a country came up short.
    if len(chosen) < N_FINAL:
        taken = {r["accession"] for r in chosen}
        extra = sorted((r for r in candidates if r["accession"] not in taken),
                       key=lambda r: (r["collection_date"], r["accession"]))
        chosen.extend(extra[: N_FINAL - len(chosen)])
    return chosen[:N_FINAL]


def pick_cases(candidates: list[dict]) -> list[dict]:
    """Spread the 10 cases evenly across the collection window."""
    pool = sorted(candidates, key=lambda r: (r["collection_date"], r["accession"]))
    if len(pool) <= N_FINAL:
        return pool
    idx = sorted({round(i * (len(pool) - 1) / (N_FINAL - 1)) for i in range(N_FINAL)})
    return [pool[i] for i in idx]


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i:i + 70] + "\n")


# --------------------------------------------------------------------------- #
def main() -> int:
    PROC.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    meta = load_metadata()

    anchor_rec = next(SeqIO.parse(RAW / "anchor_wuhan.gb", "genbank"))
    anchor_cds, _ = extract_spike(anchor_rec)
    if anchor_cds is None or len(anchor_cds) != REF_SPIKE_LEN:
        print("ERROR: could not read the anchor spike CDS.", file=sys.stderr)
        return 1
    print(f"Anchor  {anchor_rec.id}  spike CDS {len(anchor_cds)} nt "
          f"-> {len(anchor_cds) // 3 - 1} aa")

    eu_qc, eu_good = gather(RAW / "europe_reference.gb", meta, anchor_cds)
    eg_qc, eg_good = gather(RAW / "egypt_cases.gb", meta, anchor_cds)

    with (TABLES / "qc_all_candidates.csv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        fields = ["accession", "country", "collection_date", "cds_source",
                  "cds_length", "ambiguous", "ambiguous_frac", "starts_atg",
                  "in_frame", "internal_stops", "passed", "reason"]
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in eu_qc + eg_qc:
            w.writerow({k: row.get(k, "") for k in fields})

    print(f"\nQC  Europe {len(eu_good)}/{len(eu_qc)} passed   "
          f"Egypt {len(eg_good)}/{len(eg_qc)} passed")
    for label, rows in (("Europe", eu_qc), ("Egypt", eg_qc)):
        bad = Counter(r["reason"] for r in rows if not r["passed"])
        if bad:
            print(f"  {label} rejections: {dict(bad)}")

    if len(eu_good) < N_FINAL or len(eg_good) < N_FINAL:
        print(f"\nERROR: need {N_FINAL} per cohort after QC; have "
              f"europe={len(eu_good)} egypt={len(eg_good)}. "
              f"Raise N_CANDIDATES in step 1.", file=sys.stderr)
        return 1

    europe = pick_europe(eu_good)
    egypt = pick_cases(eg_good)

    print(f"\nFinal reference cohort (Europe, n={len(europe)}): "
          f"{dict(Counter(r['country'] for r in europe))}")
    for r in europe:
        print(f"  {r['accession']:<14} {r['country']:<12} {r['collection_date']}"
              f"  {r['cds_length']} nt")
    print(f"\nFinal case cohort (Egypt, n={len(egypt)}):")
    for r in egypt:
        print(f"  {r['accession']:<14} {r['country']:<12} {r['collection_date']}"
              f"  {r['cds_length']} nt")

    # ---- consensus from the European cohort only ------------------------- #
    print("\nBuilding centre-star MSA of the European cohort "
          f"(anchor = {anchor_rec.id})")
    eu_seqs = {r["accession"]: r["cds"] for r in europe}
    # include_anchor=True puts Wuhan-Hu-1 into the same column space so it can
    # break ties; it is then removed so it never votes in the consensus.
    all_rows, coord = msa.build_msa(anchor_cds, eu_seqs,
                                    anchor_name="__anchor__", include_anchor=True)
    anchor_in_cols = all_rows.pop("__anchor__")
    rows = all_rows
    print(f"  alignment width {len(anchor_in_cols)} columns "
          f"({sum(c is None for c in coord)} insertion columns)")

    consensus, audit = msa.majority_consensus(rows, tie_breaker=anchor_in_cols)
    print(f"  consensus length {len(consensus)} nt "
          f"-> {len(consensus) // 3 - 1} aa")

    ties = sum(1 for a in audit if a["tied"])
    split = sum(1 for a in audit if a["support"] < len(europe))
    print(f"  columns needing a tie-break: {ties}")
    print(f"  columns where the cohort disagreed: {split}")

    protein = msa.translate_cds(consensus)
    stops = protein[:-1].count("*")
    print(f"  consensus translates cleanly: "
          f"{'yes' if stops == 0 else f'NO ({stops} internal stops)'}; "
          f"ends with stop: {protein.endswith('*')}")

    # Identity is measured in the shared column space, so indels line up.
    cons_cols, _ = msa.build_msa(anchor_cds, {"consensus": consensus},
                                 include_anchor=False)
    print(f"  identity to Wuhan-Hu-1: "
          f"{msa.pct_identity(anchor_cds, cons_cols['consensus']):.3f}%")

    with (TABLES / "consensus_columns.csv").open("w", newline="",
                                                 encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["column", "anchor_position", "winner", "support", "depth",
                    "tied", "counts"])
        for a, c in zip(audit, coord):
            w.writerow([a["column"], c if c is not None else "insertion",
                        a["winner"], a["support"], a["depth"], a["tied"],
                        ";".join(f"{k}:{v}" for k, v in sorted(a["counts"].items()))])

    write_fasta(PROC / "consensus_europe_spike.fasta",
                [("consensus_europe_spike_S", consensus)])
    write_fasta(PROC / "europe_spike.fasta",
                [(f"{r['accession']}_{r['country']}_{r['collection_date']}", r["cds"])
                 for r in europe])
    write_fasta(PROC / "egypt_spike.fasta",
                [(f"{r['accession']}_{r['country']}_{r['collection_date']}", r["cds"])
                 for r in egypt])
    write_fasta(PROC / "anchor_spike.fasta", [(f"{anchor_rec.id}_Wuhan_Hu_1", anchor_cds)])

    with (PROC / "cohorts.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["group", "accession", "country", "collection_date",
                    "cds_length", "ambiguous", "cds_source"])
        for group, cohort in (("europe_reference", europe), ("egypt_cases", egypt)):
            for r in cohort:
                w.writerow([group, r["accession"], r["country"],
                            r["collection_date"], r["cds_length"],
                            r["ambiguous"], r["cds_source"]])

    print(f"\nWrote reference consensus and cohort FASTAs to {PROC}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
