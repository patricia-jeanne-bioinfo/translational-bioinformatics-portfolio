#!/usr/bin/env python3
"""Read-only nomenclature audit of AFND candidate cohorts against a pinned IPD release."""
import argparse
import csv
import hashlib
import itertools
import math
import re
import runpy
from collections import Counter, defaultdict
from pathlib import Path

LOCI = ('A','B','DRB1','DQB1')
ROOT = Path(__file__).resolve().parents[1]
PLAIN = re.compile(r'([A-Z0-9]+)\*(\d{2,3}(?::\d{2,3}){1,3})([NLSCAQ]?)')

def read_ipd(folder):
    version = (folder/'release_version.txt').read_text()
    if not re.search(r'IPD-IMGT/HLA 3\.66\.0\b',version):
        raise ValueError('Expected IPD-IMGT/HLA 3.66.0')
    names=set()
    with (folder/'Allelelist.txt').open(encoding='utf-8-sig') as f:
        for row in csv.reader(line for line in f if not line.startswith('#')):
            if len(row)>=2 and '*' in row[1]:
                names.add(row[1].strip())
    if len(names)<10000:
        raise ValueError('Unexpectedly small IPD allele list')
    prefixes=defaultdict(set)
    for name in names:
        m=PLAIN.fullmatch(name)
        if m:
            gene,fields,suffix=m.groups(); parts=fields.split(':')
            for k in range(1,len(parts)+1):
                prefixes[gene+'*'+':'.join(parts[:k])].add(name)
    groups={}
    for kind in ('g','p'):
        file=folder/f'hla_nom_{kind}.txt'
        text=file.read_text(encoding='utf-8-sig')
        if '3.66.0' not in '\n'.join(text.splitlines()[:8]):
            raise ValueError(f'Unexpected IPD version in {file}')
        for line in text.splitlines():
            if not line or line.startswith('#'): continue
            gene,members,group=line.split(';')[:3]
            if group:
                groups[gene+group]={gene+x for x in members.split('/') if x}
    if not groups: raise ValueError('No IPD groups loaded')
    return names,prefixes,groups

def classify(label,names,prefixes,groups):
    if label in groups:
        members=groups[label]
        parsed=[PLAIN.fullmatch(x) for x in members]
        targets={m[1]+'*'+':'.join(m[2].split(':')[:2]) for m in parsed if m}
        if any(m is None or m[3] for m in parsed):
            return 'IPD_GROUP_EXPRESSION_OR_MEMBER_REVIEW',len(members),';'.join(sorted(targets))
        return ('IPD_GROUP_SINGLE_TWO_FIELD' if len(targets)==1 else 'IPD_GROUP_MULTIPLE_TWO_FIELD',len(members),';'.join(sorted(targets)))
    m=PLAIN.fullmatch(label)
    if m:
        gene,fields,suffix=m.groups(); parts=fields.split(':')
        if suffix:
            return ('IPD_EXPRESSION_SUFFIX' if label in names else 'EXPRESSION_SUFFIX_REVIEW',int(label in names),'')
        if label in names:
            return 'IPD_EXACT',1,gene+'*'+':'.join(parts[:2])
        if label in prefixes:
            return 'IPD_PREFIX_ONLY',len(prefixes[label]),gene+'*'+':'.join(parts[:2])
        return 'NOT_IN_CURRENT_IPD_REVIEW',0,''
    if re.fullmatch(r'[A-Z0-9]+\*\d{2,3}',label):
        return 'LOW_RESOLUTION',len(prefixes.get(label,())),''
    return 'NONSTANDARD_OR_HISTORICAL_REVIEW',0,''

def run(base,ipd):
    helpers=runpy.run_path(str(Path(__file__).with_name('05_population_inventory.py')))
    compare=runpy.run_path(str(Path(__file__).with_name('06_duplicate_detection.py')))
    read=helpers['read_tsv']; write=helpers['write_tsv']
    names,prefixes,ipdgroups=read_ipd(ipd)
    candidates=read(base/'audit_v1/four_locus_candidates.tsv')
    meta={r['population_id']:r for r in candidates}
    if len(meta)!=len(candidates): raise ValueError('Duplicate candidate IDs')
    queries=read(base/'query_summary.tsv')
    expected={(r,l) for r in helpers['REGIONS'] for l in LOCI}
    if len(queries)!=len(expected) or {(r['region'],r['locus']) for r in queries}!=expected:
        raise ValueError('Invalid query inventory')
    groups=defaultdict(list)
    for q in queries:
        rows,_=helpers['load_query'](base,q)
        for row in rows:
            pid=str(row['populationId'])
            if pid in meta:
                if q['region']!=meta[pid]['afnd_region']: raise ValueError('Region conflict')
                groups[pid,q['locus']].append(row)
    out=base/'nomenclature_audit_v1'; out.mkdir(exist_ok=True)
    detailed=[]; summaries=[]; overlap=[]; coverage={}; stats=Counter()
    for pid in sorted(meta):
        for locus in LOCI:
            rows=groups[pid,locus]
            if not rows: raise ValueError(f'Missing {pid}/{locus}')
            qc=helpers['audit_locus'](rows,locus)
            dist,reason=compare['comparison_distribution'](rows,locus)
            coverage[pid,locus]=dist is not None
            labels={str(r['allele']) for r in rows}
            pairs=[]
            for label in sorted(labels):
                m=PLAIN.fullmatch(label)
                if not m or m[3]: continue
                parts=m[2].split(':')
                for k in range(1,len(parts)):
                    parent=m[1]+'*'+':'.join(parts[:k])
                    if parent in labels: pairs.append((parent,label))
            frequencies=defaultdict(list)
            for row in rows: frequencies[str(row['allele'])].append(row.get('geneFrequency'))
            for parent,child in pairs:
                overlap.append(dict(population_id=pid,locus=locus,parent=parent,child=child,parent_frequency=str(frequencies[parent]),child_frequency=str(frequencies[child])))
            local=Counter()
            for row in rows:
                label=str(row['allele']); category,n,targets=classify(label,names,prefixes,ipdgroups)
                local[category]+=1; stats[category]+=1
                detailed.append(dict(population_id=pid,population=meta[pid]['population'],locus=locus,original_allele=label,gene_frequency=row.get('geneFrequency'),calculated_frequency=row.get('calculatedFrequency'),phenotype_frequency=row.get('phenoFrequency'),category=category,ipd_member_count=n,candidate_two_field=targets,notes=row.get('notes',''),comparison_status=reason))
            summaries.append(dict(population_id=pid,population=meta[pid]['population'],locus=locus,n=qc['sample_sizes'],frequency_sum=qc['frequency_sum'],qc_flags=qc['flags'],comparison_status=reason,prefix_pairs=len(pairs),label_categories=';'.join(f'{k}:{v}' for k,v in sorted(local.items()))))
    pairs_by_n=Counter(sum(coverage[a,l] and coverage[b,l] for l in LOCI) for a,b in itertools.combinations(sorted(meta),2))
    write(out/'allele_label_audit.tsv',detailed,list(detailed[0]))
    write(out/'locus_nomenclature_summary.tsv',summaries,list(summaries[0]))
    write(out/'prefix_overlap.tsv',overlap,['population_id','locus','parent','child','parent_frequency','child_frequency'])
    problems=[r for r in detailed if r['category']!='IPD_EXACT' or r['comparison_status']!='OK']
    write(out/'review_labels.tsv',problems,list(detailed[0]))
    manifest=[]
    for name in ('release_version.txt','Allelelist.txt','hla_nom_g.txt','hla_nom_p.txt','source_commit.txt'):
        p=ipd/name
        if p.exists(): manifest.append(dict(file=name,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    write(out/'ipd_manifest.tsv',manifest,['file','sha256'])
    print('IPD release: 3.66.0')
    print('Candidates:',len(meta))
    print('Locus distributions:',len(summaries))
    print('Candidate records:',len(detailed))
    print('Label categories:',dict(stats))
    print('Prefix overlap pairs:',len(overlap))
    print('Comparable loci per pair:',dict(sorted(pairs_by_n.items())))
    print('Cohorts comparable across all four loci:',sum(all(coverage[p,l] for l in LOCI) for p in meta))
    print('No changes to raw frequencies or eligibility.')
    print('Outputs:',out)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT/'data/raw/regional_v1')
    p.add_argument('--ipd',type=Path,default=ROOT/'data/raw/ipd_3660')
    args=p.parse_args(); run(args.input,args.ipd)

if __name__=='__main__': main()
