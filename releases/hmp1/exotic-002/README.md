# HMP multi-site {exotic} products (draft)

Species matrices and QC tables from the run recorded in [`workflows/process/exotic/hmp_1939_pipeline_scripts/`](../../../workflows/process/exotic/hmp_1939_pipeline_scripts/). Step 6 of that pipeline (`06_qc_update_and_matrix_rebuild.sh`) writes these files into the cluster `downstream/` directory. Processing conditions that could be read from the scripts are in [`profiles/exotic-002.yaml`](../../../profiles/exotic-002.yaml). Sample identity and the public HMP runs are in [`datasets/hmp1/`](../../../datasets/hmp1/). Join `sample_id` there to the matrix column names. The usage steps are in the [repository README](../../../README.md#using-the-multi-site-hmp-tables). Database checksums are still unknown, so this remains a draft.

A sample passes when its Bracken species table exists and `total_reads` is at least 10,000. The matrix columns are those passing samples, in the same order as `qc_all_samples.tsv`. Counts are Bracken `new_est_reads`. Each relative-abundance value is that count divided by the sample's sum of species counts. Unclassified reads are not in the denominator, and host taxonomy IDs are not removed from the tables. Human reads were removed earlier by the Bowtie2 step.

The QC table has 2,146 SRS samples, of which 2,135 pass and 11 are excluded. Every exclusion in this table is `no_bracken_output`. The species tables have 9,937 taxonomy rows. The Slurm scripts are arrayed over 1,939 tasks, which does not match this sample count.

| File | Contents |
| --- | --- |
| `qc_all_samples.tsv` | One row per SRS sample: body site, read counts, species count, pass flag, and exclusion reason |
| `qc_excluded_samples.tsv` | The 11 samples with `qc_pass` false |
| `qc_site_summary.tsv` | Pass counts and median Bracken species reads by body site, plus a total row |
| `bracken_species_counts.tsv` | Species by taxonomy ID, with one column per passing sample |
| `bracken_species_relabund.tsv` | Same layout as the count matrix, as fractions of each sample's species-read total |
| `species_prevalence_by_body_site.tsv` | One row per species. Each body-site column is the percent of passing samples at that site with a count above zero. Rebuilt by [`workflows/export/species_prevalence_by_body_site.R`](../../../workflows/export/species_prevalence_by_body_site.R) |

SHA-256 checksums are in [`manifest.yaml`](manifest.yaml).
