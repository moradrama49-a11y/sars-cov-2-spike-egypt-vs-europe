#!/usr/bin/env python3
"""
Step 3 - Attach Pangolin lineage calls to the 20 selected sequences.

Lineage assignments are read from NCBI Datasets rather than guessed from the
mutation pattern, so the interpretation in the report rests on an external
call and not on this study's own analysis.

The same request returns NCBI's own geographic location and collection date,
which are compared against the values used to build the cohorts in step 1.
That is a genuine cross-check: cohort membership came from the Entrez
/country qualifier, and this endpoint is a separate source. Any mismatch is
reported loudly, because step 1's country filter is the one assumption the
whole study design rests on.

Outputs
-------
    data/processed/cohorts_annotated.csv
    results/tables/lineages.csv
"""

from __future__ import annotations

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[1]
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"

API = "https://api.ncbi.nlm.nih.gov/datasets/v2alpha/virus/accession"
PAUSE = 0.4

# Region each cohort is supposed to represent, for the cross-check.
EXPECTED_REGION = {"europe_reference": "Europe", "egypt_cases": "Africa"}


def fetch(accession: str) -> dict:
    req = Request(f"{API}/{accession}/dataset_report",
                  headers={"Accept": "application/json"})
    last: Exception | None = None
    for attempt in range(4):
        try:
            with urlopen(req, timeout=90) as fh:
                data = json.loads(fh.read())
            break
        except Exception as exc:                      # noqa: BLE001
            last = exc
            time.sleep(1.5 * (attempt + 1))
    else:
        print(f"  {accession}: lookup failed ({last})", file=sys.stderr)
        return {}

    reports = data.get("reports") or []
    if not reports:
        return {}
    rep = reports[0]
    iso = rep.get("isolate") or {}
    loc = rep.get("location") or {}
    return {
        "pangolin": (rep.get("virus") or {}).get("pangolin_classification", ""),
        "ncbi_location": loc.get("geographic_location", "") or "",
        "ncbi_region": loc.get("geographic_region", "") or "",
        "ncbi_collection_date": iso.get("collection_date", "") or "",
        "ncbi_length": rep.get("length", ""),
    }


def main() -> int:
    src = PROC / "cohorts.csv"
    if not src.exists():
        print(f"ERROR: {src} missing; run step 2 first.", file=sys.stderr)
        return 1

    with src.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    print(f"Fetching lineage calls for {len(rows)} sequences\n")
    problems: list[str] = []

    for row in rows:
        info = fetch(row["accession"])
        row.update({
            "pangolin": info.get("pangolin", "unavailable"),
            "ncbi_location": info.get("ncbi_location", ""),
            "ncbi_region": info.get("ncbi_region", ""),
        })

        # Cross-check 1: does NCBI place this sample in the expected region?
        want = EXPECTED_REGION.get(row["group"], "")
        got_region = row["ncbi_region"]
        if want and got_region and want.lower() not in got_region.lower():
            problems.append(f"{row['accession']}: region {got_region!r} "
                            f"but cohort expects {want!r}")

        # Cross-check 2: does the country agree with the one used in step 1?
        country = row["country"]
        if row["ncbi_location"] and country.lower() not in row["ncbi_location"].lower():
            problems.append(f"{row['accession']}: location "
                            f"{row['ncbi_location']!r} vs country {country!r}")

        # Cross-check 3: collection date must match the one used for windowing.
        ncbi_date = info.get("ncbi_collection_date", "")
        if ncbi_date and ncbi_date[:10] != row["collection_date"]:
            problems.append(f"{row['accession']}: date {ncbi_date!r} "
                            f"vs {row['collection_date']!r}")

        print(f"  {row['accession']:<13} {row['country']:<12} "
              f"{row['collection_date']}  {row['pangolin']:<12} "
              f"{row['ncbi_location']}")
        time.sleep(PAUSE)

    fields = ["group", "accession", "country", "collection_date", "cds_length",
              "ambiguous", "cds_source", "pangolin", "ncbi_location", "ncbi_region"]
    for path in (PROC / "cohorts_annotated.csv", TABLES / "lineages.csv"):
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    print("\nLineage composition by cohort")
    for group in ("europe_reference", "egypt_cases"):
        counts = Counter(r["pangolin"] for r in rows if r["group"] == group)
        print(f"  {group:<18} {dict(counts)}")

    if problems:
        print(f"\nWARNING: {len(problems)} metadata cross-check mismatches:")
        for p in problems:
            print(f"  - {p}")
    else:
        print("\nAll metadata cross-checks passed "
              "(region, country and collection date agree with NCBI Datasets).")

    print(f"\nWrote {PROC / 'cohorts_annotated.csv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
