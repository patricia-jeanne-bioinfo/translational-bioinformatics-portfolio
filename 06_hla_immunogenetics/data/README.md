# Data and provenance

`population_candidates.tsv` lists preliminary AFND catalog candidates, not accepted cohorts. Catalog N is not necessarily the denominator at each locus. Verify per-locus Gold status, full frequency distributions, independent sampling, source study and permissions. Preserve original population labels and describe them carefully.

For the frequency summary script, create `data/curated_frequencies.csv` locally with columns `population_id,locus,allele,frequency,n_individuals`. Each row contains a single two-field allele frequency, expressed as a proportion, in a verified complete distribution. The allele column uses `A*01:01`-style notation (expression suffixes may be retained). `n_individuals` must be the locus-specific denominator. This schema is ours, not a claim about the API response schema. Before using the script, complete the screening and harmonization steps described in the protocol.

Keep raw data and curated input files local unless redistribution is permitted. The probe writes to `data/raw/`.
