#!/usr/bin/env python3
"""Offline QC diagnostics and exploratory cohort similarity; never auto-deduplicates."""
import argparse
import csv
import itertools
import math
import re
import runpy
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCI = ('A', 'B', 'DRB1', 'DQB1')


def read_tsv(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def comparison_distribution(rows, locus):
    """Conservative two-field comparison, not official nomenclature harmonization."""
    labels = set()
    parsed = []
    bins = defaultdict(float)
    for row in rows:
        label = str(row.get('allele', ''))
        f = row.get('geneFrequency')
        # Do not silently collapse expression suffixes or G/P groups.
        m = re.fullmatch(rf'{locus}\*(\d{{2,3}}(?::\d{{2,3}}){{1,3}})', label)
        if not m:
            return None, 'non_plain_two_field_or_higher_label'
        if label in labels:
            return None, 'duplicate_original_label'
        labels.add(label)
        if (not isinstance(f, (int, float)) or isinstance(f, bool)
                or not math.isfinite(f) or not 0 <= f <= 1):
            return None, 'invalid_frequency'
        if row.get('calculatedFrequency') is not None:
            return None, 'calculated_frequency_requires_review'
        fields = tuple(m[1].split(':'))
        parsed.append(fields)
        bins[locus + '*' + ':'.join(fields[:2])] += f
    # A lower-resolution label alongside one of its descendants is ambiguous.
    field_set = set(parsed)
    if any(t[:k] in field_set for t in parsed for k in range(2, len(t))):
        return None, 'overlapping_resolution_prefix'
    total = math.fsum(bins.values())
    if not 0.985 <= total <= 1.015:
        return None, 'frequency_sum_outside_tolerance'
    return {a: f / total for a, f in bins.items()}, 'OK'


def total_variation(a, b):
    return 0.5 * math.fsum(abs(a.get(k, 0) - b.get(k, 0)) for k in a.keys() | b.keys())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, default=ROOT/'data/raw/regional_v1')
    p.add_argument('--threshold', type=float, default=0.02,
                   help='Exploratory maximum TV at every locus; not a duplicate decision')
    args = p.parse_args()
    if not 0 <= args.threshold <= 1:
        p.error('threshold must be in [0,1]')
    base = args.input
    audit = base/'audit_v1'
    out = base/'cohort_review_v1'
    out.mkdir(exist_ok=True)
    # Reuse the verified source reader from stage 05, without executing its CLI.
    helpers = runpy.run_path(str(Path(__file__).with_name('05_population_inventory.py')))
    load_query = helpers['load_query']
    audit_locus = helpers['audit_locus']
    queries = read_tsv(base/'query_summary.tsv')
    expected = {(r,l) for r in helpers['REGIONS'] for l in LOCI}
    if len(queries) != len(expected) or {(q['region'],q['locus']) for q in queries} != expected:
        raise ValueError('Incomplete or duplicated query inventory')
    cand = read_tsv(audit/'four_locus_candidates.tsv')
    meta = {r['population_id']: r for r in cand}
    if len(meta) != len(cand):
        raise ValueError('Nonunique candidate IDs; resolve before comparisons')
    known = {tuple(sorted((r['id_1'],r['id_2']))) for r in read_tsv(audit/'cohort_review_pairs.tsv')}
    groups = defaultdict(list)
    for q in queries:
        rows, _ = load_query(base, q)
        for r in rows:
            pid = str(r['populationId'])
            if pid in meta:
                if q['region'] != meta[pid]['afnd_region']:
                    raise ValueError(f'Region mismatch: {pid}')
                groups[pid,q['locus']].append(r)
    distributions = {}
    issues = []
    flag_counts = Counter()
    for pid in sorted(meta):
        for locus in LOCI:
            rows = groups[pid,locus]
            if not rows:
                raise ValueError(f'Missing candidate data: {pid}/{locus}')
            qc = audit_locus(rows,locus)
            dist, reason = comparison_distribution(rows,locus)
            distributions[pid,locus] = dist,reason
            if qc['flags'] or reason != 'OK':
                issues.append({'population_id':pid,'population':meta[pid]['population'],
                    'locus':locus,'n':qc['sample_sizes'],'sum':qc['frequency_sum'],
                    'flags':qc['flags'],'comparison_status':reason,
                    'nonstandard_labels':qc['nonstandard_labels'],
                    'calculated_present':qc['calculated_present']})
                flag_counts.update(qc['flags'].split(';') if qc['flags'] else [])
    scores = []
    for a,b in itertools.combinations(sorted(meta),2):
        values = {}
        reasons = []
        for locus in LOCI:
            da,ra = distributions[a,locus]
            db,rb = distributions[b,locus]
            if da is None or db is None:
                values[locus] = None
                reasons.append(f'{locus}:{ra}|{rb}')
            else:
                values[locus] = total_variation(da,db)
        valid = [v for v in values.values() if v is not None]
        complete = len(valid)==len(LOCI)
        manual = (a,b) in known
        similar = complete and max(valid) <= args.threshold
        if not (manual or similar):
            continue
        scores.append({'id_1':a,'id_2':b,'population_1':meta[a]['population'],
            'population_2':meta[b]['population'],'country_1':meta[a]['country_code'],
            'country_2':meta[b]['country_code'],'manual_flag':int(manual),
            'similarity_flag':int(similar),'comparable_loci':len(valid),
            **{f'tv_{l}':f'{values[l]:.8f}' if values[l] is not None else '' for l in LOCI},
            'max_tv':f'{max(valid):.8f}' if complete else '',
            'comparison_notes':';'.join(reasons),'decision':'PENDING_REFERENCE_REVIEW'})
    fields = ['id_1','id_2','population_1','population_2','country_1','country_2','manual_flag',
              'similarity_flag','comparable_loci',*[f'tv_{l}' for l in LOCI],
              'max_tv','comparison_notes','decision']
    write_tsv(out/'flagged_pairs.tsv',scores,fields)
    write_tsv(out/'locus_review_details.tsv',issues,['population_id','population','locus','n','sum',
        'flags','comparison_status','nonstandard_labels','calculated_present'])
    review_fields = ['population_id','population','afnd_region','country_code','study_type',
        'sample_year','dataset','preliminary_QC','reference_doi_or_url','typing_method',
        'recruitment_location','population_description_as_reported','healthy_or_donor_confirmed',
        'same_cohort_all_loci','independence_status','ipd_review','decision','evidence_notes']
    template = out/'reference_review.tsv'
    if not template.exists():
        rows = [{**{k:r.get(k,'') for k in review_fields},'decision':'PENDING'} for r in cand]
        write_tsv(template,rows,review_fields)
    print('Candidates:',len(cand))
    print('Pair comparisons attempted:',math.comb(len(cand),2))
    print('Manual pairs retained:',sum(r['manual_flag'] for r in scores))
    print('Four-locus similarity flags:',sum(r['similarity_flag'] for r in scores))
    print('Pairs flagged (union):',len(scores))
    print('Locus QC flag counts:',dict(flag_counts))
    print('Locus review rows (QC or comparison):',len(issues))
    print('Final exclusions applied: 0')
    print('Outputs:',out)


if __name__ == '__main__':
    main()
