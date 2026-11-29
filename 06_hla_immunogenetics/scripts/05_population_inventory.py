#!/usr/bin/env python3
"""Offline AFND inventory audit. No network requests; no final eligibility claims."""
import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

LOCI = ('A', 'B', 'DRB1', 'DQB1')
REGIONS = ('North Africa', 'Sub-Saharan Africa', 'Western Asia', 'Central Asia',
           'Europe', 'South Asia', 'North-East Asia', 'South-East Asia',
           'Australia', 'Oceania', 'North America', 'South and Central America')
MACRO = dict(zip(REGIONS, ('Africa', 'Africa', 'Western + Central Asia',
    'Western + Central Asia', 'Europe', 'South Asia', 'North-East Asia',
    'South-East Asia', 'Oceania + Australia', 'Oceania + Australia', 'Americas', 'Americas')))
KNOWN_PAIRS = [('2634','3564'),('1450','3235'),('2703','3617'),('3727','3731'),
               ('3729','3730'),('3750','3841'),('3751','3849')]


def read_tsv(path):
    with path.open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def load_query(root, entry):
    region, locus = entry['region'], entry['locus']
    if entry['status'] != 'COMPLETE':
        raise ValueError(f'Incomplete query {region}/{locus}')
    name = entry['source_or_error']
    if not re.fullmatch(rf'HLA_{locus}_size\d+\.json', name):
        raise ValueError(f'Unexpected source filename: {name}')
    path = root / region.replace(' ', '_') / name
    raw = path.read_bytes()
    meta = json.loads(path.with_name(path.stem + '_metadata.json').read_text())
    digest = hashlib.sha256(raw).hexdigest()
    if digest != meta['sha256']:
        raise ValueError(f'Checksum mismatch: {path}')
    url = urlsplit(meta['url'])
    params = parse_qs(url.query)
    expected = {'geographicalRegion': region, 'locus': locus,
                'populationStandard': 'goldOnly', 'size': re.search(r'size(\d+)',name)[1]}
    if (url.scheme != 'https' or url.hostname != 'www.allelefrequencies.net' or
        url.path != '/api/hla/allele-frequencies/search' or
        any(params.get(k) != [v] for k,v in expected.items())):
        raise ValueError(f'Provenance mismatch: {path}')
    payload = json.loads(raw)
    rows = payload['content']
    total = int(entry['reported_total'])
    if not isinstance(rows, list) or len(rows) != total or total != payload['totalElements'] or total != int(entry['retrieved']):
        raise ValueError(f'Count mismatch: {path}')
    if total and (payload['totalPages'] != 1 or payload['currentPage'] != 1):
        raise ValueError(f'Incomplete response: {path}')
    if not total and (payload['totalPages'] not in (0,1) or payload['currentPage'] not in (0,1)):
        raise ValueError(f'Invalid empty response: {path}')
    if len({json.dumps(r, sort_keys=True) for r in rows}) != len(rows):
        raise ValueError(f'Identical API records repeated: {path}')
    for r in rows:
        if not r.get('populationId') or not str(r.get('allele','')).startswith(locus+'*') or str(r.get('populationStandard','')).lower() != 'gold':
            raise ValueError(f'Unexpected record in {path}')
    return rows, {'region':region, 'locus':locus, 'rows':total, 'file':str(path.relative_to(root)),
                  'sha256':digest, 'retrieved_utc':meta['retrieved_utc'], 'url':meta['url']}


def valid_frequency(x):
    return isinstance(x, (int,float)) and not isinstance(x,bool) and math.isfinite(x) and 0 <= x <= 1


def sample_size(x):
    if isinstance(x, bool) or not re.fullmatch(r'\d+', str(x)):
        return None
    n = int(x)
    return n if n > 0 else None


def distinct(rows, field):
    return sorted({str(r.get(field)) for r in rows if r.get(field) not in (None,'')})


def audit_locus(rows, locus):
    flags = []
    if not rows:
        return {'n_rows':0,'sample_sizes':'','frequency_sum':'','invalid_frequency':0,
                'nonstandard_labels':0,'duplicate_labels':0,'calculated_present':0,
                'status':'MISSING','flags':'missing_locus'}
    ns = [sample_size(r.get('sampleSize')) for r in rows]
    f = [r.get('geneFrequency') for r in rows]
    labels = [str(r.get('allele','')) for r in rows]
    invalid = sum(not valid_frequency(x) for x in f)
    total = math.fsum(x for x in f if valid_frequency(x))
    regex = re.compile(rf'{locus}\*\d{{2,3}}:\d{{2,3}}(?::\d{{2,3}}){{0,2}}[NLSCAQ]?')
    nonstandard = [a for a in labels if not regex.fullmatch(a)]
    duplicates = [a for a,n in Counter(labels).items() if n > 1]
    calculated = sum(r.get('calculatedFrequency') is not None for r in rows)
    if None in ns or len(set(ns)) != 1: flags.append('sample_size_inconsistent_or_missing')
    if any(n is not None and n < 50 for n in ns): flags.append('N_lt_50')
    if invalid: flags.append('invalid_gene_frequency')
    if not 0.985 <= total <= 1.015: flags.append('frequency_sum_outside_tolerance')
    if nonstandard: flags.append('resolution_or_syntax_review')
    if duplicates: flags.append('duplicate_allele_labels')
    if calculated: flags.append('calculated_frequency_present_review')
    # Even passing syntax is not validation against IPD-IMGT/HLA.
    return {'n_rows':len(rows),'sample_sizes':';'.join(distinct(rows,'sampleSize')),
            'frequency_sum':f'{total:.9f}','invalid_frequency':invalid,
            'nonstandard_labels':len(nonstandard),'duplicate_labels':len(duplicates),
            'calculated_present':calculated,'status':'REVIEW' if flags else 'PASS_PRELIMINARY',
            'flags':';'.join(flags)}


def run(root):
    queries = read_tsv(root/'query_summary.tsv')
    keys = [(q['region'],q['locus']) for q in queries]
    if len(keys)!=48 or set(keys)!={(r,l) for r in REGIONS for l in LOCI}:
        raise ValueError('Expected exactly 48 distinct global queries')
    groups = defaultdict(lambda: defaultdict(list))
    provenance=[]
    for q in queries:
        rows, prov = load_query(root,q)
        provenance.append(prov)
        for r in rows:
            groups[(q['region'],str(r['populationId']))][q['locus']].append(r)
    observed = {(reg,pid) for (reg,pid),data in groups.items() if all(data.get(l) for l in LOCI)}
    original = read_tsv(root/'coverage_inventory.tsv')
    original_keys = [(r['afnd_region'],r['population_id']) for r in original]
    if len(original_keys)!=len(set(original_keys)) or set(original_keys)!=observed:
        raise ValueError('Coverage inventory does not reconcile with raw JSON')
    owners=defaultdict(set)
    for reg,pid in groups: owners[pid].add(reg)
    inventory=[]; qc=[]; candidates=[]; region_counts=[]
    for (reg,pid),data in sorted(groups.items()):
        combined=[r for l in LOCI for r in data.get(l,[])]
        rec={'afnd_region':reg,'macro_region_provisional':MACRO[reg],'population_id':pid,
             'population':';'.join(distinct(combined,'population')),
             'country_code':';'.join(distinct(combined,'countryCode')),
             'study_type':';'.join(distinct(combined,'typeStudy')),
             'dataset':';'.join(distinct(combined,'dataset')),
             'sample_year':';'.join(distinct(combined,'sampleYear')),
             'afnd_ethnicity_original':';'.join(distinct(combined,'ethnicity')),
             'loci_present':';'.join(l for l in LOCI if data.get(l)),
             'n_loci':sum(bool(data.get(l)) for l in LOCI)}
        inventory.append(rec)
        per=[]
        for l in LOCI:
            a=audit_locus(data.get(l,[]),l)
            qc.append({'afnd_region':reg,'population_id':pid,'locus':l,**a})
            per.append(a)
        if (reg,pid) not in observed: continue
        flags=[]
        if any(a['status']!='PASS_PRELIMINARY' for a in per): flags.append('locus_QC_review')
        if len({a['sample_sizes'] for a in per})!=1: flags.append('cross_locus_N_differs')
        if len(owners[pid])>1: flags.append('multi_region_ID')
        if len(distinct(combined,'population'))!=1 or len(distinct(combined,'countryCode'))!=1: flags.append('metadata_conflict')
        candidates.append({**rec,**{f'n_{l}':a['sample_sizes'] for l,a in zip(LOCI,per)},
            'preliminary_QC':'REVIEW' if flags else 'PASS_PRELIMINARY','flags':';'.join(flags),
            'reference_review':'PENDING','cohort_independence':'PENDING','same_cohort_all_loci':'PENDING',
            'ipd_nomenclature_review':'PENDING','final_eligibility':'PENDING'})
    for reg in REGIONS:
        inv=[r for r in inventory if r['afnd_region']==reg]
        cand=[r for r in candidates if r['afnd_region']==reg]
        region_counts.append({'afnd_region':reg,'all_population_entries':len(inv), 'four_loci':len(cand),
            'preliminary_pass':sum(r['preliminary_QC']=='PASS_PRELIMINARY' for r in cand),
            'review':sum(r['preliminary_QC']=='REVIEW' for r in cand)})
    pairs=[]
    ids={r['population_id'] for r in candidates}
    for a,b in KNOWN_PAIRS:
        if a in ids and b in ids:
            pairs.append({'id_1':a,'id_2':b,'reason':'manual_metadata_similarity_flag','decision':'PENDING_REFERENCE_REVIEW'})
    out=root/'audit_v1'; out.mkdir(exist_ok=True)
    write_tsv(out/'provenance_manifest.tsv',provenance,list(provenance[0]))
    write_tsv(out/'all_population_inventory.tsv',inventory,list(inventory[0]))
    write_tsv(out/'population_locus_qc.tsv',qc,list(qc[0]))
    write_tsv(out/'four_locus_candidates.tsv',candidates,list(candidates[0]))
    write_tsv(out/'regional_qc_summary.tsv',region_counts,list(region_counts[0]))
    write_tsv(out/'cohort_review_pairs.tsv',pairs,['id_1','id_2','reason','decision'])
    print('Verified queries:',len(provenance))
    print('Verified records:',sum(r['rows'] for r in provenance))
    print('Population-region entries:',len(inventory))
    print('Unique population IDs:',len(owners))
    print('Four-locus candidates:',len(candidates))
    print('Preliminary pass:',sum(r['preliminary_QC']=='PASS_PRELIMINARY' for r in candidates))
    print('Preliminary review:',sum(r['preliminary_QC']=='REVIEW' for r in candidates))
    print('Final eligibility: PENDING for all candidates')
    for r in region_counts: print(r['afnd_region'],r['four_loci'],r['preliminary_pass'],r['review'],sep=' | ')
    print('Outputs:',out)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=Path(__file__).resolve().parents[1]/'data/raw/regional_v1')
    args=p.parse_args(); run(args.input)

if __name__=='__main__': main()
