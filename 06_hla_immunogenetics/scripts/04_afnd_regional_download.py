#!/usr/bin/env python3
"""Download AFND Gold allele-frequency records by region, with completeness checks.
Raw data and reports are local. A complete API response is not scientific QC.
"""
import argparse
import csv
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

BASE = 'https://www.allelefrequencies.net/api/hla/allele-frequencies/search'
LOCI = ('A', 'B', 'DRB1', 'DQB1')
REGIONS = ('North Africa', 'Sub-Saharan Africa', 'Western Asia', 'Central Asia',
           'Europe', 'South Asia', 'North-East Asia', 'South-East Asia',
           'Australia', 'Oceania', 'North America', 'South and Central America')
AMERICAS = REGIONS[-2:]


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def check(payload, locus):
    rows = payload['content']
    total = payload['totalElements']
    if not isinstance(rows, list) or not isinstance(total, int) or total < 0:
        raise ValueError('Unexpected response schema')
    if any(not isinstance(r, dict) or not r.get('populationId') or
           not str(r.get('allele', '')).startswith(locus + '*') or
           str(r.get('populationStandard', '')).lower() != 'gold' for r in rows):
        raise ValueError('Missing population ID, unexpected locus or non-Gold record')
    if len(rows) > total:
        raise ValueError('Returned records exceed reported total')
    complete = len(rows) == total and payload['totalPages'] == 1 and payload['currentPage'] == 1
    if total == 0:
        complete = not rows and payload['totalPages'] in (0, 1) and payload['currentPage'] in (0, 1)
    if len({json.dumps(r, sort_keys=True) for r in rows}) != len(rows):
        raise ValueError('Identical records repeated; review required')
    return rows, total, complete


def request(region, locus, size, folder):
    params = dict(geographicalRegion=region, locus=locus,
                  populationStandard='goldOnly', sortBy='allele', size=size)
    url = BASE + '?' + urlencode(params)
    stem = f'HLA_{locus}_size{size}'
    path = folder / (stem + '.json')
    meta_path = folder / (stem + '_metadata.json')
    if path.exists() and meta_path.exists():
        raw = path.read_bytes()
        meta = json.loads(meta_path.read_text())
        if meta['url'] != url or meta['sha256'] != sha(raw):
            raise ValueError('Cached response provenance mismatch')
    else:
        req = Request(url, headers={'Accept': 'application/json',
                                     'User-Agent': 'HLA-research-portfolio/0.3'})
        try:
            with urlopen(req, timeout=90) as response:
                raw = response.read()
            meta = dict(url=url, sha256=sha(raw),
                        retrieved_utc=datetime.now(timezone.utc).isoformat())
            json.loads(raw)
            path.write_bytes(raw)
            meta_path.write_text(json.dumps(meta, indent=2), encoding='utf-8')
        finally:
            time.sleep(3)
    payload = json.loads(raw)
    rows, total, complete = check(payload, locus)
    return rows, total, complete, path.name


def write_tsv(path, columns, rows):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(columns)
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scope', choices=['americas', 'global'], default='americas')
    parser.add_argument('--max-size', type=int, default=5000)
    parser.add_argument('--run', default='regional_v1')
    args = parser.parse_args()
    if not 1000 <= args.max_size <= 10000:
        parser.error('--max-size must be between 1000 and 10000')
    if not args.run.isalnum() and not all(c.isalnum() or c in '_-' for c in args.run):
        parser.error('Invalid run name')
    root = Path(__file__).resolve().parents[1] / 'data' / 'raw' / args.run
    root.mkdir(parents=True, exist_ok=True)
    regions = AMERICAS if args.scope == 'americas' else REGIONS
    summary, inventory = [], []
    owners = {}
    for region in regions:
        folder = root / region.replace(' ', '_')
        folder.mkdir(exist_ok=True)
        complete_loci = {}
        print(f'\n{region}', flush=True)
        for locus in LOCI:
            try:
                rows, total, done, source = request(region, locus, 1000, folder)
                if not done and 1000 < total <= args.max_size:
                    rows, total, done, source = request(region, locus, total, folder)
                status = 'COMPLETE' if done else 'INCOMPLETE'
                if done:
                    complete_loci[locus] = rows
                summary.append((region, locus, total, len(rows), status, source))
                print(f'  {locus}: {len(rows)}/{total} {status}', flush=True)
            except Exception as e:
                summary.append((region, locus, '', '', 'ERROR', str(e)))
                print(f'  {locus}: ERROR {e}', flush=True)
        if set(complete_loci) != set(LOCI):
            print('  Coverage inventory withheld: incomplete region', flush=True)
            continue
        by_locus = {l: {str(r['populationId']) for r in rows}
                    for l, rows in complete_loci.items()}
        shared = set.intersection(*by_locus.values())
        union = set.union(*by_locus.values())
        for pid in union:
            owners.setdefault(pid, set()).add(region)
        for pid in sorted(shared):
            records = [r for rows in complete_loci.values() for r in rows
                       if str(r['populationId']) == pid]
            names = sorted({str(r.get('population') or '') for r in records})
            codes = sorted({str(r.get('countryCode') or '') for r in records})
            sizes = [';'.join(sorted({str(r.get('sampleSize')) for r in complete_loci[l]
                                      if str(r['populationId']) == pid})) for l in LOCI]
            inventory.append((region, pid, ';'.join(names), ';'.join(codes), *sizes))
        print(f'  Populations: {len(union)}; all four loci: {len(shared)}', flush=True)
    write_tsv(root / 'query_summary.tsv',
              ['region', 'locus', 'reported_total', 'retrieved', 'status', 'source_or_error'], summary)
    write_tsv(root / 'coverage_inventory.tsv',
              ['afnd_region', 'population_id', 'population', 'country_code',
               'n_A', 'n_B', 'n_DRB1', 'n_DQB1'], inventory)
    overlaps = [(pid, ';'.join(sorted(regs))) for pid, regs in owners.items() if len(regs) > 1]
    write_tsv(root / 'region_overlap.tsv', ['population_id', 'regions'], sorted(overlaps))
    if overlaps:
        print(f'WARNING: {len(overlaps)} IDs in multiple regions; verify filters and metadata.')
    if args.scope == 'americas' or args.scope == 'global':
        south = {r[1] for r in inventory if r[0] == 'South and Central America'}
        missing = {'3727', '3728', '3729', '3730', '3731'} - south
        print('Brazil pilot cross-check:', 'PASS' if not missing else f'REVIEW missing IDs {sorted(missing)}')
    print(f'\nComplete queries: {sum(r[4] == "COMPLETE" for r in summary)}/{len(summary)}')
    print(f'Coverage candidates (before scientific QC): {len(inventory)}')
    print('Local output:', root)


if __name__ == '__main__':
    main()
