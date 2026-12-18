#!/usr/bin/env python3
"""Conservative, expression-aware candidate harmonization; no final cohort eligibility.

Positive-frequency records alone contribute to distributions. Zero records remain
in source and audit. No imputation, automatic de-duplication or clinical matching.
"""
import argparse
import itertools
import math
import re
import runpy
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCI = ('A', 'B', 'DRB1', 'DQB1')
PAT = re.compile(r'([A-Z0-9]+)\*(\d{2,3}(?::\d{2,3}){1,3})([NLSCAQ]?)')


def target(label):
    m = PAT.fullmatch(label)
    if not m:
        return None
    gene, fields, suffix = m.groups()
    return gene + '*' + ':'.join(fields.split(':')[:2]) + suffix


def map_label(label, names, prefixes, groups):
    # A reported unsuffixed label is not proof of normal expression.
    if label in groups:
        members = groups[label]
        targets = {target(x) for x in members}
        if (not members or not members <= names or None in targets
                or len(targets) != 1):
            return None, set(), 'ambiguous_or_unverified_group'
        return next(iter(targets)), set(members), 'single_target_group'
    m = PAT.fullmatch(label)
    if not m:
        return None, set(), 'nonstandard_or_low_resolution'
    if m[3]:
        if label not in names:
            return None, set(), 'unverified_expression_suffix'
        return target(label), {label}, 'expression_suffix_preserved'
    members = set(prefixes.get(label, ()))
    if label in names:
        members.add(label)
    if not members:
        return None, set(), 'not_in_pinned_ipd'
    return target(label), members, 'exact_or_reported_prefix'


def valid_freq(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) and 0 <= x <= 1


def audit(rows, locus, names, prefixes, groups):
    reasons = set()
    zeros, positives, invalid = 0, [], 0
    bins = defaultdict(float)
    owners = {}
    positive_labels = Counter()
    detail = []
    for r in rows:
        label, f = str(r.get('allele', '')), r.get('geneFrequency')
        if not valid_freq(f):
            invalid += 1
            reasons.add('invalid_gene_frequency')
            detail.append((label, f, '', 'invalid_gene_frequency'))
            continue
        # Calculated frequencies need source review even if geneFrequency is zero.
        if r.get('calculatedFrequency') is not None:
            reasons.add('calculated_frequency_requires_review')
        if f == 0:
            zeros += 1
            detail.append((label, f, '', 'zero_not_used'))
            continue
        positives.append(f)
        positive_labels[label] += 1
        t, members, method = map_label(label, names, prefixes, groups)
        if not label.startswith(locus+'*') or (t and not t.startswith(locus+'*')):
            reasons.add('locus_mismatch')
            t = None
        if t is None:
            reasons.add(method)
            detail.append((label, f, '', method))
            continue
        # Overlapping positive labels may be nested or ambiguous; do not choose one.
        if any(x in owners and owners[x] != label for x in members):
            reasons.add('positive_ipd_membership_overlap')
        for x in members:
            owners[x] = label
        bins[t] += f
        detail.append((label, f, t, method))
    if any(n > 1 for n in positive_labels.values()):
        reasons.add('duplicate_positive_label')
    total = math.fsum(positives)
    mapped = math.fsum(bins.values())
    if not 0.985 <= total <= 1.015:
        reasons.add('frequency_sum_outside_tolerance')
    if not math.isclose(mapped, total, rel_tol=0, abs_tol=1e-10):
        reasons.add('unmapped_positive_mass')
    if not positives:
        reasons.add('no_positive_records')
    ns = {str(r.get('sampleSize')) for r in rows}
    if len(ns) != 1 or not all(re.fullmatch(r'\d+', n) and int(n)>0 for n in ns):
        reasons.add('invalid_or_inconsistent_sample_size')
        n = None
    else:
        n = int(next(iter(ns)))
    if n is not None and n < 50:
        reasons.add('N_lt_50')
    # Normalization is an explicitly labelled exploratory sensitivity transform.
    dist = {a:f/total for a,f in bins.items()} if not reasons else None
    return dict(n=n, raw_records=len(rows), zero_records=zeros,
                positive_records=len(positives), invalid_records=invalid,
                positive_sum=total, mapped_sum=mapped,
                unmapped_mass=max(0.0,total-mapped),
                flags=';'.join(sorted(reasons)), distribution=dist, bins=bins, detail=detail)


def tvd(a,b):
    return 0.5*math.fsum(abs(a.get(k,0)-b.get(k,0)) for k in a.keys()|b.keys())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT/'data/raw/regional_v1')
    p.add_argument('--ipd',type=Path,default=ROOT/'data/raw/ipd_3660')
    p.add_argument('--self-test',action='store_true')
    args=p.parse_args()
    if args.self_test:
        self_test(); return
    base=args.input
    helpers=runpy.run_path(str(Path(__file__).with_name('05_population_inventory.py')))
    ipd_helpers=runpy.run_path(str(Path(__file__).with_name('07_hla_nomenclature_audit.py')))
    read,write=helpers['read_tsv'],helpers['write_tsv']
    names,prefixes,groups=ipd_helpers['read_ipd'](args.ipd)
    candidates=read(base/'audit_v1/four_locus_candidates.tsv')
    meta={r['population_id']:r for r in candidates}
    if len(meta)!=len(candidates): raise ValueError('Duplicate candidate IDs')
    queries=read(base/'query_summary.tsv')
    keys=[(q['region'],q['locus']) for q in queries]
    if len(keys)!=48 or set(keys)!={(r,l) for r in helpers['REGIONS'] for l in LOCI}:
        raise ValueError('Expected all 48 global queries')
    raw=defaultdict(list)
    for q in queries:
        records,_=helpers['load_query'](base,q)
        for r in records:
            pid=str(r['populationId'])
            if pid in meta:
                if q['region']!=meta[pid]['afnd_region']: raise ValueError('Region conflict')
                raw[pid,q['locus']].append(r)
    out=base/'harmonization_v1'; out.mkdir(exist_ok=True)
    summary=[]; all_details=[]; frequencies=[]; distributions={}; cohort_rows=[]
    for pid in sorted(meta):
        for locus in LOCI:
            rows=raw[pid,locus]
            if not rows: raise ValueError(f'Missing {pid}/{locus}')
            x=audit(rows,locus,names,prefixes,groups)
            dist=x.pop('distribution'); bins=x.pop('bins'); details=x.pop('detail')
            distributions[pid,locus]=dist
            summary.append(dict(population_id=pid,population=meta[pid]['population'],locus=locus,**x,
                status='EXPLORATORY_READY' if dist is not None else 'REVIEW'))
            for label,f,t,method in details:
                all_details.append(dict(population_id=pid,locus=locus,original_allele=label,gene_frequency=f,
                    mapped_label=t,mapping_status=method))
            if dist is not None:
                for a,f in sorted(dist.items()):
                    frequencies.append(dict(population_id=pid,locus=locus,allele_two_field_expression=a,
                        aggregated_original_frequency=bins[a],normalized_frequency=f,
                        original_sum=x['positive_sum'],normalization_factor=1/x['positive_sum']))
        ready=[l for l in LOCI if distributions[pid,l] is not None]
        cohort_rows.append(dict(population_id=pid,population=meta[pid]['population'],afnd_region=meta[pid]['afnd_region'],
             n_ready_loci=len(ready),ready_loci=';'.join(ready),final_eligibility='PENDING'))
    known={tuple(sorted((r['id_1'],r['id_2']))) for r in read(base/'audit_v1/cohort_review_pairs.tsv')}
    pair_rows=[]; count=Counter(); similar_count=0
    for a,b in itertools.combinations(sorted(meta),2):
        values={l:tvd(distributions[a,l],distributions[b,l]) if distributions[a,l] is not None and distributions[b,l] is not None else None for l in LOCI}
        valid=[v for v in values.values() if v is not None]; count[len(valid)]+=1
        similar=len(valid)==4 and max(valid)<=0.02
        similar_count+=similar
        if (a,b) in known or similar:
            pair_rows.append(dict(id_1=a,id_2=b,comparable_loci=len(valid),manual_flag=int((a,b) in known),similarity_flag=int(similar),
                **{f'tv_{l}':f'{v:.8f}' if v is not None else '' for l,v in values.items()},decision='PENDING_REFERENCE_REVIEW'))
    write(out/'locus_summary.tsv',summary,list(summary[0]))
    write(out/'allele_mapping.tsv',all_details,list(all_details[0]))
    write(out/'cohort_summary.tsv',cohort_rows,list(cohort_rows[0]))
    write(out/'exploratory_frequencies.tsv',frequencies,['population_id','locus','allele_two_field_expression','aggregated_original_frequency','normalized_frequency','original_sum','normalization_factor'])
    write(out/'flagged_pairs.tsv',pair_rows,['id_1','id_2','comparable_loci','manual_flag','similarity_flag',*[f'tv_{l}' for l in LOCI],'decision'])
    print('Candidates:',len(meta))
    print('Candidate records:',len(all_details))
    print('Zero-frequency records:',sum(r['zero_records'] for r in summary))
    print('Positive-frequency records:',sum(r['positive_records'] for r in summary))
    print('Invalid records:',sum(r['invalid_records'] for r in summary))
    print('Exploratory-ready loci:',sum(r['status']=='EXPLORATORY_READY' for r in summary),'/',len(summary))
    print('Cohorts with four exploratory-ready loci:',sum(r['n_ready_loci']==4 for r in cohort_rows))
    print('Comparable loci per pair:',dict(sorted(count.items())))
    print('Four-locus similarity flags:',similar_count)
    print('Flagged pairs:',len(pair_rows))
    print('Review reasons:',dict(Counter(f for r in summary for f in r['flags'].split(';') if f)))
    print('\nFocused diagnostics:')
    for r in summary:
        if r['population_id'] in {'1450','3235','2634','3564','3098','3844','2224','3846'}:
            print(r['population_id'],r['locus'],f"positive={r['positive_records']}",f"zero={r['zero_records']}",f"sum={r['positive_sum']:.9f}",r['status'],r['flags'],sep=' | ')
    print('Final eligibility remains PENDING for all cohorts.')
    print('Outputs:',out)


def self_test():
    names={'A*01:01:01','A*01:01:02','A*02:01:01','A*02:01:02N'}
    prefixes={'A*01:01':{'A*01:01:01','A*01:01:02'},'A*02:01':{'A*02:01:01','A*02:01:02N'}}
    groups={'A*01:01:01G':{'A*01:01:01','A*01:01:02'},'A*02:01:01G':{'A*02:01:01','A*02:01:02N'}}
    def row(a,f,n=100,cal=None): return dict(allele=a,geneFrequency=f,sampleSize=n,calculatedFrequency=cal)
    def check(*rows): return audit(rows,'A',names,prefixes,groups)
    cases=[
      (check(row('A*01:01',1),row('A*99',0))['distribution']=={'A*01:01':1},'ignore zero mass'),
      (check(row('A*01:01',.5),row('A*01:01:01',.5))['distribution'] is None,'block prefix overlap'),
      (check(row('A*01:01:01',.4),row('A*01:01:02',.6))['distribution']=={'A*01:01':1},'aggregate disjoint variants'),
      (check(row('A*02:01:02N',1))['distribution']=={'A*02:01N':1},'preserve expression'),
      (check(row('A*01:01:01G',1))['distribution']=={'A*01:01':1},'single-target group'),
      (check(row('A*02:01:01G',1))['distribution'] is None,'block ambiguous group'),
      (check(row('A*01:01',.879))['distribution'] is None,'block missing mass'),
      (check(row('A*01:01',1,38))['distribution'] is None,'sample threshold'),
      (check(row('A*01:01',1),row('A*99',0,cal=.01))['distribution'] is None,'calculated frequency review'),
      (check(row('A*01:01',.5),row('A*01:01',.5))['distribution'] is None,'positive duplicate'),
      (check(row('A*01:01',.999))['distribution']=={'A*01:01':1},'explicit normalization'),
      (tvd({'A':.6,'B':.4},{'A':.4,'B':.6})<.2000000001,'TVD')]
    for ok,desc in cases:
        if not ok: raise AssertionError(desc)
        print('PASS:',desc)
    print(f'{len(cases)} tests passed')


if __name__=='__main__': main()
