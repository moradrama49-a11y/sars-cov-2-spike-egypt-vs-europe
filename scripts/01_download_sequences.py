#!/usr/bin/env python3
"""
Step 1 - Retrieve SARS-CoV-2 genome records from NCBI Nucleotide.

Study design
------------
  Reference region : Europe (Austria, Poland, Italy, Spain, Netherlands)
                     -> 10 genomes, used to BUILD the consensus spike sequence
  Case region      : Egypt
                     -> 10 genomes, compared against that consensus
  Anchor           : Wuhan-Hu-1 (NC_045512.2) for coordinates/annotation only

Both cohorts are restricted to the SAME collection window (2021-03-01 ..
2021-05-31) so that differences reflect geography rather than which variant
happened to be circulating at the time.

Two traps this script works around
----------------------------------
1. NCBI Nucleotide does not index a "[Country]"/"[geo]" field. `Egypt[Country]`
   is silently rewritten to `Egypt[All Fields]`, which also matches the
   submitting laboratory's address -- that query returns records whose /country
   qualifier is actually "South Africa". The search is therefore used only as a
   wide net, and the authoritative /country qualifier is re-checked here.

2. Screening only the first few hundred hits is misleading. For Egypt, the first
   300 candidates contained 1 genuine Egyptian genome; screening all 5,517
   candidates found 1,107. Budgets below are deliberately generous.

More candidates are downloaded than are finally needed; step 2 applies
sequence-level QC and makes the final selection of 10 per cohort.

Usage
-----
    python 01_download_sequences.py --survey    # availability report only
    python 01_download_sequences.py            # download candidate cohorts
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TAXON = "txid2697049[Organism]"
LEN_FILTER = "29000:30000[SLEN]"
TOOL = "comparative-genomics-coursework"   # generic client id; no personal data sent
PAUSE = 0.35                               # stay under NCBI's 3 requests/second

ANCHOR_ACC = "NC_045512.2"

# Collection window shared by both cohorts.
DATE_MIN, DATE_MAX = "2021-03-01", "2021-05-31"

# Europe reference region. Candidate budget per country for the ESummary screen.
EUROPE: dict[str, int] = {
    "Austria": 4000, "Poland": 4000, "Italy": 4000,
    "Spain": 4000, "Netherlands": 4000,
}
# Used only if one of the above cannot supply its share.
EUROPE_FALLBACK: dict[str, int] = {"Czech Republic": 4000, "Serbia": 4000}
CASES: dict[str, int] = {"Egypt": 20000}

N_FINAL = 10        # sequences per cohort in the final study
N_CANDIDATES = 25   # downloaded per cohort, to survive step-2 QC


# --------------------------------------------------------------------------- #
# E-utilities helpers
# --------------------------------------------------------------------------- #
def _get(url: str, tries: int = 4) -> bytes:
    last: Exception | None = None
    for attempt in range(tries):
        try:
            with urlopen(url, timeout=120) as fh:
                return fh.read()
        except Exception as exc:                      # noqa: BLE001
            last = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"request failed after {tries} tries: {url}\n{last}") from last


def esearch(term: str, retmax: int) -> list[str]:
    url = (f"{EUTILS}/esearch.fcgi?db=nuccore&retmode=json&tool={TOOL}"
           f"&retmax={retmax}&term={quote(term)}")
    ids = json.loads(_get(url))["esearchresult"].get("idlist", [])
    time.sleep(PAUSE)
    return ids


def esummary_docs(uids: list[str]):
    for i in range(0, len(uids), 200):
        url = (f"{EUTILS}/esummary.fcgi?db=nuccore&retmode=json&tool={TOOL}"
               f"&id={','.join(uids[i:i + 200])}")
        res = json.loads(_get(url)).get("result", {})
        for uid in res.get("uids", []):
            yield res[uid]
        time.sleep(PAUSE)


def efetch_genbank(accessions: list[str], dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with dest.open("w", encoding="utf-8", newline="\n") as out:
        for i in range(0, len(accessions), 5):
            chunk = accessions[i:i + 5]
            url = (f"{EUTILS}/efetch.fcgi?db=nuccore&rettype=gb&retmode=text"
                   f"&tool={TOOL}&id={','.join(chunk)}")
            out.write(_get(url).decode("utf-8", errors="replace"))
            print(f"      {min(i + 5, len(accessions))}/{len(accessions)}")
            time.sleep(PAUSE)


# --------------------------------------------------------------------------- #
# metadata
# --------------------------------------------------------------------------- #
def qualifiers(doc: dict) -> dict[str, str]:
    """ESummary packs source qualifiers into parallel 'subtype'/'subname' lists."""
    return dict(zip((doc.get("subtype") or "").split("|"),
                    (doc.get("subname") or "").split("|")))


def in_window(date: str) -> bool:
    """Require a full YYYY-MM-DD inside the window (year-only values rejected)."""
    date = (date or "").strip()
    return len(date) == 10 and DATE_MIN <= date <= DATE_MAX


def harvest(country: str, budget: int) -> list[dict]:
    """Wide text search, then keep only records whose /country really matches."""
    uids = esearch(f"{TAXON} AND {country}[All Fields] AND {LEN_FILTER}", budget)
    kept = []
    for doc in esummary_docs(uids):
        q = qualifiers(doc)
        if q.get("country", "").split(":")[0].strip() != country:
            continue                      # affiliation hit, not a sample from there
        kept.append({
            "accession": doc.get("accessionversion", ""),
            "country": country,
            "collection_date": (q.get("collection_date") or "").strip(),
            "length": int(doc.get("slen") or 0),
        })
    return kept


def spread(records: list[dict], n: int) -> list[dict]:
    """Pick n records evenly spaced across the date-sorted pool.

    Taking the first n would cluster on one submission batch (often a single
    outbreak or sequencing run); even spacing samples the whole window.
    """
    pool = sorted(records, key=lambda r: (r["collection_date"], r["accession"]))
    if len(pool) <= n:
        return pool
    idx = sorted({round(i * (len(pool) - 1) / (n - 1)) for i in range(n)})
    return [pool[i] for i in idx]


# --------------------------------------------------------------------------- #
# modes
# --------------------------------------------------------------------------- #
def survey() -> None:
    print(f"Availability survey (window {DATE_MIN} .. {DATE_MAX})\n")
    for label, group in (("CASES", CASES), ("EUROPE", EUROPE),
                         ("EUROPE-FALLBACK", EUROPE_FALLBACK)):
        print(f"--- {label} ---")
        for country, budget in group.items():
            recs = harvest(country, budget)
            win = [r for r in recs if in_window(r["collection_date"])]
            months = Counter(r["collection_date"][:7] for r in win)
            print(f"  {country:<16} verified={len(recs):<6} in-window={len(win):<5} "
                  f"{dict(sorted(months.items()))}")
        print()


def collect(group: dict[str, int]) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for country, budget in group.items():
        win = [r for r in harvest(country, budget) if in_window(r["collection_date"])]
        print(f"  {country:<16} {len(win)} in-window")
        if win:
            out[country] = win
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", action="store_true")
    args = ap.parse_args()

    if args.survey:
        survey()
        return 0

    RAW.mkdir(parents=True, exist_ok=True)

    print("Screening EUROPE (reference region)")
    eu_pool = collect(EUROPE)
    if len(eu_pool) < len(EUROPE):
        print("  topping up from fallback countries")
        eu_pool.update(collect(EUROPE_FALLBACK))

    print("\nScreening EGYPT (case region)")
    case_pool = collect(CASES)

    if not eu_pool or not case_pool:
        print("\nERROR: a cohort has no usable records.", file=sys.stderr)
        return 1

    # Europe: equal share per country so no single country dominates the region.
    per_country = math.ceil(N_CANDIDATES / len(eu_pool))
    europe = []
    for country, recs in sorted(eu_pool.items()):
        europe.extend(spread(recs, per_country))
    europe = sorted(europe, key=lambda r: (r["collection_date"], r["accession"]))

    egypt = spread([r for recs in case_pool.values() for r in recs], N_CANDIDATES)

    if len(europe) < N_FINAL or len(egypt) < N_FINAL:
        print(f"\nERROR: need >= {N_FINAL} candidates per cohort, got "
              f"europe={len(europe)} egypt={len(egypt)}.", file=sys.stderr)
        return 1

    all_meta: list[dict] = []
    for label, cohort in (("europe_reference", europe), ("egypt_cases", egypt)):
        print(f"\n{label}: {len(cohort)} candidates "
              f"({Counter(r['country'] for r in cohort)})")
        efetch_genbank([r["accession"] for r in cohort], RAW / f"{label}.gb")
        all_meta += [{"group": label, **r} for r in cohort]

    print(f"\nAnchor {ANCHOR_ACC}")
    efetch_genbank([ANCHOR_ACC], RAW / "anchor_wuhan.gb")

    meta_path = RAW / "candidate_metadata.csv"
    with meta_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["group", "accession", "country",
                                           "collection_date", "length"])
        w.writeheader()
        w.writerows(all_meta)

    print(f"\nDone.\n  GenBank  -> {RAW}\n  Metadata -> {meta_path}")
    print(f"  Window   -> {DATE_MIN} .. {DATE_MAX}")
    print(f"  Next: step 2 applies QC and picks the final {N_FINAL} per cohort.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
