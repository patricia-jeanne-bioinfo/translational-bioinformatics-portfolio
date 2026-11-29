"""AFND API diagnostics and Brazilian pilot data acquisition."""

import json
import time
import hashlib
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode
from collections import defaultdict

BASE = (
    "https://www.allelefrequencies.net"
    "/api/hla/allele-frequencies/search"
)

LOCI = ["A", "B", "DRB1", "DQB1"]

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"

STAMP = datetime.now(timezone.utc).strftime(
    "%Y%m%dT%H%M%S%fZ"
)

OUT = RAW / f"brazil_pilot_{STAMP}"
OUT.mkdir(parents=True, exist_ok=False)

def fetch(locus="A", **extra):

    params = {
        "country": "Brazil",
        "populationStandard": "goldOnly",
        "sortBy": "allele",
        "locus": locus,
        **extra
    }

    url = BASE + "?" + urlencode(params)

    request = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "HLA-research-portfolio/0.2"
        }
    )

    try:
        with urlopen(request, timeout=60) as response:
            raw = response.read()

        payload = json.loads(raw)
        records = payload["content"]

        metadata = {
            "url": url,
            "sha256": hashlib.sha256(raw).hexdigest(),
            "retrieved_utc": datetime.now(
                timezone.utc
            ).isoformat()
        }

        return payload, records, raw, metadata

    finally:
        time.sleep(2)

def fingerprint(records):

    return hashlib.sha256(
        json.dumps(
            records,
            sort_keys=True
        ).encode()
    ).hexdigest()[:16]

def describe(payload, records):

    print("Total:", payload.get("totalElements"))
    print("Page:", payload.get("currentPage"))
    print("Size:", payload.get("size"))
    print("Pages:", payload.get("totalPages"))
    print("Returned:", len(records))
    print("Fingerprint:", fingerprint(records))

def complete(payload, records):

    return (
        len(records) > 0
        and len(records) == payload.get("totalElements")
        and payload.get("totalPages") == 1
    )

print("=" * 60)
print("AFND BRAZIL PILOT")
print("=" * 60)

datasets = {}

# Test whether a larger response size is supported.

for locus in LOCI:

    print("\nLOCUS:", locus)

    try:
        payload, records, raw, meta = fetch(
            locus, size=1000
        )

        describe(payload, records)

        (OUT / f"HLA_{locus}.json").write_bytes(raw)

        meta["complete_response"] = complete(
            payload, records
        )

        (OUT / f"HLA_{locus}_metadata.json").write_text(
            json.dumps(meta, indent=2)
        )

        if complete(payload, records):

            datasets[locus] = records
            print("STATUS: COMPLETE RESPONSE")

        else:
            print("STATUS: PAGINATION REQUIRED")

    except Exception as exc:
        print("ERROR:", exc)

# Diagnose pagination if any locus is incomplete.

if len(datasets) != len(LOCI):

    print("\n" + "=" * 60)
    print("PAGINATION DIAGNOSTICS")
    print("=" * 60)

    try:
        base, rows, _, _ = fetch("A", size=10)

        reference = fingerprint(rows)

        print("Baseline fingerprint:", reference)

        probes = [
            {"currentPage": 2},
            {"pageNumber": 2},
            {"pageNumber": 1},
            {"pageIndex": 1},
            {"pageIndex": 2},
            {"offset": 10},
        ]

        for probe in probes:

            print("\nPARAMETER:", probe)

            try:
                p, r, _, _ = fetch(
                    "A", size=10, **probe
                )

                describe(p, r)

                if (
                    r
                    and fingerprint(r) != reference
                    and p.get("currentPage") == 2
                ):
                    print("POSSIBLE VALID PAGINATION")
                    break

                print("PAGINATION NOT CONFIRMED")

            except Exception as exc:
                print("ERROR:", exc)

    except Exception as exc:
        print("DIAGNOSTIC ERROR:", exc)

# Population inventory, only for complete responses.

print("\n" + "=" * 60)
print("POPULATION INVENTORY")
print("=" * 60)

populations = defaultdict(
    lambda: {"name": "", "loci": set()}
)

for locus, records in datasets.items():

    for row in records:

        pid = str(row.get("populationId") or "")

        if not pid:
            continue

        populations[pid]["name"] = row.get(
            "population", ""
        )

        populations[pid]["loci"].add(locus)

    unique = {
        row["populationId"]
        for row in records
        if row.get("populationId")
    }

    print(
        f"HLA-{locus}: "
        f"{len(records)} records; "
        f"{len(unique)} populations"
    )

if len(datasets) == len(LOCI):

    shared = [
        (pid, info)
        for pid, info in populations.items()
        if set(LOCI).issubset(info["loci"])
    ]

    print("\nPOPULATIONS WITH ALL FOUR LOCI:")

    for pid, info in sorted(shared):
        print(pid, "|", info["name"])

    print("\nTOTAL UNIQUE POPULATIONS:",
          len(populations))

    print("POPULATIONS WITH FOUR LOCI:",
          len(shared))

    print("NOTE: Coverage only. QC still required.")

else:
    print("\nIncomplete acquisition.")
    print("No definitive four-locus inventory yet.")

print("\nSaved files:", OUT)
print("Pilot finished.")

