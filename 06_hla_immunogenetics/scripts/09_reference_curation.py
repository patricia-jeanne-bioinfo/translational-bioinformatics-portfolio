#!/usr/bin/env python3
"""Build a local AFND evidence queue; optional paced population-page retrieval.

No automatic inclusion/exclusion, no allele edits, no genotype downloads.
HTML extraction is diagnostic; all fields need verification against primary sources.
"""
import argparse
import csv
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urljoin, urlsplit
from urllib.request import Request, urlopen
import zipfile

ROOT = Path(__file__).resolve().parents[1]
BASE_URL = 'https://www.allelefrequencies.net/afnd-legacy/pop6001c.asp?pop_id='
LOCI = ('A','B','DRB1','DQB1')


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write(path, rows, fields):
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)


def clean(s):
    return ' '.join(s.split())


class Page(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.parts=[]; self.links=[]; self.skip=0; self.anchor=None
    def handle_starttag(self, tag, attrs):
        d=dict(attrs)
        if tag in ('script','style'): self.skip+=1
        if tag in ('p','div','tr','td','br','h1','h2','h3','li'): self.parts.append(' ')
        if tag=='a': self.anchor=[d.get('href',''),[]]
    def handle_endtag(self,tag):
        if tag in ('script','style') and self.skip: self.skip-=1
        if tag in ('p','div','tr','td','h1','h2','h3','li'): self.parts.append(' ')
        if tag=='a' and self.anchor is not None:
            self.links.append((self.anchor[0],clean(''.join(self.anchor[1])))); self.anchor=None
    def handle_data(self,data):
        if not self.skip:
            self.parts.append(data)
            if self.anchor is not None: self.anchor[1].append(data)


def extract(html, url, name):
    p=Page(); p.feed(html); text=clean(''.join(p.parts))
    if 'publication details' not in text.lower() or clean(name).casefold() not in text.casefold():
        raise ValueError('Population name or page heading not verified; inspect HTML manually')
    labels=['Sample Size','Test date','Method(s)','Source','Loci typed','Additional notes','Bibliographic Reference','Author(s)','Publication details','Author\'s e-mail','Frequency Data']
    pattern=r'(?i)\b(?:'+'|'.join(re.escape(x) for x in labels)+r')\s*:?'
    def field(label):
        m=re.search(r'(?i)\b'+re.escape(label)+r'\s*:\s*',text)
        if not m: return ''
        tail=text[m.end():]; nxt=re.search(pattern,tail)
        return clean(tail[:nxt.start()] if nxt else tail[:1800])
    links=[]
    for href,label in p.links:
        u=urljoin(url,href); s=urlsplit(u)
        if s.scheme in ('http','https') and s.hostname in ('www.allelefrequencies.net','allelefrequencies.net') and re.search(r'genotype|haplotype|download csv',label,re.I):
            links.append({'label':label,'url':u})
    sample=field('Sample Size'); notes=field('Additional notes')
    return dict(sample_size_text=sample, typing_method_text=field('Method(s)'), test_date_text=field('Test date'),
                study_source_text=field('Source'), loci_typed_text=field('Loci typed'), additional_notes_text=notes,
                publication_text=field('Publication details'), possible_locus_specific_n=int(bool(re.search(r'\b(?:A|B|C|DRB1|DQB1|DQA1)\s*=\s*[\d,]+|individuals typed|only\s+\d',sample+' '+notes,re.I))),
                genotype_link_present=int(any('genotype' in x['label'].lower() for x in links)),
                haplotype_link_present=int(any('haplotype' in x['label'].lower() for x in links)),
                evidence_links_json=json.dumps(links,ensure_ascii=False), text=text)


def retrieve(pid,name,cache,delay):
    url=BASE_URL+pid; htmlpath=cache/f'{pid}.html'; mp=cache/f'{pid}.json'
    if htmlpath.exists() and mp.exists():
        raw=htmlpath.read_bytes(); meta=json.loads(mp.read_text())
        if hashlib.sha256(raw).hexdigest()!=meta['sha256'] or meta['url']!=url: raise ValueError('Cache integrity failure')
    else:
        req=Request(url,headers={'User-Agent':'HLA-research-portfolio/0.3 (academic population metadata review)','Accept':'text/html'})
        try:
            with urlopen(req,timeout=40) as r:
                raw=r.read(2_000_001); final=r.geturl(); charset=r.headers.get_content_charset() or 'utf-8'
            if len(raw)>2_000_000: raise ValueError('Unexpectedly large page')
            if urlsplit(final).hostname not in ('www.allelefrequencies.net','allelefrequencies.net'): raise ValueError('Unexpected redirect')
            meta=dict(url=url,final_url=final,sha256=hashlib.sha256(raw).hexdigest(),charset=charset,retrieved_utc=datetime.now(timezone.utc).isoformat())
            htmlpath.write_bytes(raw); mp.write_text(json.dumps(meta,indent=2),encoding='utf-8')
        finally:
            time.sleep(delay)
    result=extract(raw.decode(meta.get('charset','utf-8'),errors='replace'),url,name)
    (cache/f'{pid}.txt').write_text(result.pop('text'),encoding='utf-8')
    return {**result,'sha256':meta['sha256'],'retrieved_utc':meta['retrieved_utc']}


def run(base, fetch, limit, delay):
    meta={r['population_id']:r for r in read(base/'audit_v1/four_locus_candidates.tsv')}
    h=base/'harmonization_v1'
    cohorts={r['population_id']:r for r in read(h/'cohort_summary.tsv')}
    if set(meta)!=set(cohorts): raise ValueError('Candidate inventories disagree')
    if any(not re.fullmatch(r'\d+',pid) for pid in meta): raise ValueError('Invalid population ID')
    pair=read(h/'flagged_pairs.tsv'); pair_ids={r[k] for r in pair for k in ('id_1','id_2')}
    ls=read(h/'locus_summary.tsv'); issues=defaultdict(list)
    for r in ls:
        if r['status']!='EXPLORATORY_READY': issues[r['population_id']].append(r['locus']+':'+r['flags'])
    if len(ls)!=4*len(meta) or len({(r['population_id'],r['locus']) for r in ls})!=len(ls): raise ValueError('Locus inventory mismatch')
    out=base/'reference_curation_v1'; out.mkdir(exist_ok=True); cache=out/'pages'; cache.mkdir(exist_ok=True)
    queue=[]
    for pid,m in meta.items():
        flags=[]
        if pid in pair_ids: flags.append('PAIR_REVIEW')
        if issues[pid]: flags.append('HARMONIZATION_REVIEW')
        if m.get('dataset')=='Unpublished': flags.append('UNPUBLISHED')
        if m.get('study_type') in ('Controls for Disease Study','Other'): flags.append('HEALTH_STATUS_REVIEW')
        priority=1 if pid in pair_ids else 2 if issues[pid] else 3 if flags else 4
        queue.append(dict(population_id=pid,population=m['population'],afnd_region=m['afnd_region'],country_code=m['country_code'],study_type=m['study_type'],dataset=m.get('dataset',''),sample_year=m.get('sample_year',''),**{f'api_n_{l}':m[f'n_{l}'] for l in LOCI},n_ready_loci=cohorts[pid]['n_ready_loci'],priority=priority,review_flags=';'.join(flags),locus_review='|'.join(issues[pid]),afnd_url=BASE_URL+pid))
    queue.sort(key=lambda r:(r['priority'],int(r['population_id'])))
    write(out/'curation_queue.tsv',queue,list(queue[0]))
    manual=out/'manual_decisions.tsv'
    if not manual.exists():
        fields=['population_id','primary_doi_or_pmid','reference_evidence_url','typing_method_verified','recruitment_location','population_description_as_reported',*[f'effective_n_{l}' for l in LOCI],'same_cohort_all_loci','healthy_or_donor_confirmed','independence_status','harmonization_review','decision','evidence_notes']
        write(manual,[{'population_id':r['population_id'],'decision':'PENDING'} for r in queue],fields)
    fields=['population_id','population','afnd_url','fetch_status','sample_size_text','typing_method_text','test_date_text','study_source_text','loci_typed_text','additional_notes_text','publication_text','possible_locus_specific_n','genotype_link_present','haplotype_link_present','evidence_links_json','sha256','retrieved_utc','error']
    results=[]; new_attempts=0; halted=False
    for q in queue:
        pid=q['population_id']; row={k:q[k] for k in ('population_id','population','afnd_url')}
        cached=(cache/f'{pid}.html').exists() and (cache/f'{pid}.json').exists()
        if not cached and (not fetch or halted or new_attempts>=limit):
            row['fetch_status']='PENDING'
        else:
            if not cached: new_attempts+=1
            try:
                row.update(retrieve(pid,q['population'],cache,delay)); row['fetch_status']='EXTRACTED_REVIEW_REQUIRED'
            except Exception as e:
                row.update(fetch_status='ERROR_REVIEW',error=str(e)); print(pid,'ERROR:',e,flush=True)
                if isinstance(e,HTTPError) and e.code in (403,429,503):
                    print('Server restriction; stopping new requests.',flush=True); halted=True
            if row['fetch_status']=='EXTRACTED_REVIEW_REQUIRED': print(pid,'metadata retrieved' if not cached else 'metadata cached',flush=True)
        results.append(row)
    write(out/'metadata_evidence.tsv',results,fields)
    # Keep a small local archive for review; no HTML, genotypes or full AFND raw JSON.
    with zipfile.ZipFile(out/'review_bundle.zip','w',zipfile.ZIP_DEFLATED) as z:
        for path in (out/'curation_queue.tsv',manual,out/'metadata_evidence.tsv',h/'cohort_summary.tsv',h/'locus_summary.tsv',h/'flagged_pairs.tsv'):
            z.write(path,path.name)
    print('Candidates:',len(queue)); print('Metadata status:',dict(Counter(r['fetch_status'] for r in results)))
    print('Potential locus-specific N:',sum(r.get('possible_locus_specific_n',0) for r in results))
    print('Genotype link candidates:',sum(r.get('genotype_link_present',0) for r in results))
    print('Haplotype link candidates:',sum(r.get('haplotype_link_present',0) for r in results))
    print('New requests attempted:',new_attempts); print('No final decisions applied. Outputs:',out)


def self_test():
    html='''<h1>Publication Details</h1><h2>Test Population</h2><div>Sample Size: 98 (A = 74, B = 73)</div><div>Test date: 2009</div><div>Method(s): SBT</div><div>Source: Anthropology Study</div><div>Loci typed: A B DRB1 DQB1</div><div>Additional notes: Only 74 individuals typed</div><div>Bibliographic Reference</div><div>Publication details: Example paper</div><div>Author's e-mail: person@example.org</div><div>Frequency Data <a href="genotype.asp">Genotype Data</a><a href="haplotype.asp">Haplotype Frequencies</a></div>'''
    x=extract(html,BASE_URL+'123','Test Population')
    assert x['sample_size_text']=='98 (A = 74, B = 73)'
    assert x['typing_method_text']=='SBT' and x['publication_text']=='Example paper'
    assert x['possible_locus_specific_n']==x['genotype_link_present']==x['haplotype_link_present']==1
    assert 'person@example.org' not in x['publication_text']
    try: extract(html,BASE_URL+'123','Wrong Population')
    except ValueError: pass
    else: raise AssertionError('identity check failed')
    print('PASS: sample-size extraction, reference extraction, data-link detection and identity guard')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--input',type=Path,default=ROOT/'data/raw/regional_v1'); p.add_argument('--fetch',action='store_true'); p.add_argument('--limit',type=int,default=15); p.add_argument('--delay',type=float,default=3); p.add_argument('--self-test',action='store_true'); a=p.parse_args()
    if a.self_test: self_test()
    else:
        if not 0<=a.limit<=101 or a.delay<2: p.error('limit must be 0..101; delay must be at least 2 seconds')
        run(a.input,a.fetch,a.limit,a.delay)
