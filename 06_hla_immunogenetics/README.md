# Global HLA Diversity and Donor Matching

**Status:** protocol and data acquisition pilot; no empirical results yet.

## Research question
How does worldwide HLA variation relate to genetic coverage and modeled unrelated hematopoietic stem cell donor matching?

## Design
The target is 80 independently sampled populations across eight study-defined macroregions. The core panel comprises HLA-A, -B, -DRB1 and -DQB1. HLA-C and -DPB1 are additional loci when suitable data exist. The clinical 8/8 module requires A, B, C and DRB1; it is distinct from the core panel.

## Data and methods
- AFND public allele frequency records, with original study citations and locus-specific quality checks.
- Python: API acquisition, provenance, quality control and frequency summaries.
- R: frequency-based diversity, distances, ordination and visualization.
- PyPop and Arlequin: genotype or haplotype analyses only when suitable input is available.
- Donor matching: exploratory haplotype-based modeling on eligible subsets; not a clinical prediction tool.

See [study protocol](docs/protocol.md), [data dictionary](data/README.md) and [candidate inventory](data/population_candidates.tsv).

## Quick start
From this project directory, run `python3 scripts/01_afnd_probe.py`. The script saves a small raw API response and a request manifest locally. The API response schema and completeness must be checked before implementing bulk acquisition. Run `python3 -m unittest discover -s tests -v` to verify the frequency summary module. The tests use synthetic frequencies.

## Data policy
No institutional patient or donor records are included. Check source-specific reuse permissions before redistributing data. Raw downloads remain local. Cite AFND and the original publications. Results are research demonstrations and must not be used for patient-level donor selection.
