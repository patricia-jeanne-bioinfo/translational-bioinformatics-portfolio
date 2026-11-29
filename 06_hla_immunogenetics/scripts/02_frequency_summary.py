"""Summarize manually verified, complete two-field HLA frequency distributions."""
import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCI = {'A', 'B', 'C', 'DRB1', 'DQB1', 'DPB1'}

def summarize(rows):
    groups = defaultdict(dict)
    denominators = defaultdict(set)
    for row in rows:
        pop, locus, allele = (row[k].strip() for k in ('population_id', 'locus', 'allele'))
        if not pop or locus not in LOCI or not re.fullmatch(re.escape(locus) + r'\*\d{2,3}:\d{2,3}[NLSCAQ]?', allele):
            raise ValueError(f'Invalid ID, locus or two-field allele: {row}')
        p, n = float(row['frequency']), int(row['n_individuals'])
        key = (pop, locus)
        if not math.isfinite(p) or not 0 <= p <= 1 or n < 50 or allele in groups[key]:
            raise ValueError(f'Invalid frequency, N or duplicate allele: {row}')
        groups[key][allele] = p
        denominators[key].add(n)
    if not groups:
        raise ValueError('No frequency records')
    result = []
    for (pop, locus), freqs in sorted(groups.items()):
        total = math.fsum(freqs.values())
        if abs(total-1) > 0.015 + 1e-12 or len(denominators[(pop,locus)]) != 1:
            raise ValueError(f'Frequency sum or denominator failed QC: {pop}, {locus}, sum={total}')
        homozygosity = math.fsum((p/total)**2 for p in freqs.values())
        result.append({'population_id':pop,'locus':locus,'n_individuals':next(iter(denominators[(pop,locus)])), 'original_frequency_sum':total,'reported_positive_alleles':sum(p>0 for p in freqs.values()),'expected_gene_diversity':1-homozygosity,'effective_alleles':1/homozygosity})
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=ROOT/'data'/'curated_frequencies.csv')
    parser.add_argument('--output', type=Path, default=ROOT/'tables'/'frequency_summary.csv')
    args = parser.parse_args()
    with args.input.open(encoding='utf-8-sig', newline='') as fh:
        result = summarize(csv.DictReader(fh))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', encoding='utf-8', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=list(result[0])); writer.writeheader(); writer.writerows(result)
    print(f'{len(result)} population-locus summaries saved to {args.output}')

if __name__ == '__main__':
    main()
