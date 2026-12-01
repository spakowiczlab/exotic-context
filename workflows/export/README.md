# Export wrappers

Preserve native outputs and produce documented standardized tables.

[`species_prevalence_by_body_site.R`](species_prevalence_by_body_site.R) rebuilds [`releases/hmp1/exotic-002/species_prevalence_by_body_site.tsv`](../../releases/hmp1/exotic-002/species_prevalence_by_body_site.tsv) from the Bracken count matrix and `datasets/hmp1/samples.tsv`. Each cell is the percent of passing samples at that body site with a count greater than zero. Run it from the repository root with `Rscript workflows/export/species_prevalence_by_body_site.R`.

Avoid hard-coded cluster paths or credentials in new wrappers. Site-specific settings belong in local configuration.
