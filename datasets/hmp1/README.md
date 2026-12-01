# HMP-A shotgun dataset (draft)

This directory is the sample catalog for the multi-site {exotic} release [`releases/hmp1/exotic-002/`](../../releases/hmp1/exotic-002/). The cohort is HMP Core Microbiome Sampling Protocol A shotgun sequencing from BioProject PRJNA48479. How to join the catalog to the species matrices is in the [repository README](../../README.md#using-the-multi-site-hmp-tables).

| File | Contents |
| --- | --- |
| `dataset.yaml` | Study accessions, assay, inclusion rules, and the 2026-12-01 retrieval date |
| `samples.tsv` | One row per SRS sample in the QC table, including samples that failed QC |
| `runs.tsv` | Public WGS runs from PRJNA48479 for those samples |
| `metadata_mapping.tsv` | Source field, standard field, and the pipeline-site to body-site pairs |

`samples.tsv` `sample_id` matches the Bracken matrix columns and `qc_all_samples.tsv` `sample`. Use `body_site` for the submitted anatomical label and `subject_id` to keep repeated samples from one person together. `pipeline_site` collapses the three vaginal sites, and the left and right retroauricular creases, into one label each.

`runs.tsv` uses `layout=paired_archive` when both mates are in the single SRA file named by `read_1_url`. The cluster `all_SRR.list` was not deposited, so this table is the public production-phase run set rather than a confirmed list of the runs merged into the matrices.

Still unknown: visit, collection time, FASTQ checksums, and the KrakenUniq, Bracken, and database versions in [`profiles/exotic-002.yaml`](../../profiles/exotic-002.yaml). Clinical fields from dbGaP phs000228 are not in these tables. The gut run under `releases/hmp1/exotic-001/` is separate.

Regenerate the tables with `python3 scripts/retrieve_hmp1_metadata.py`. That needs network access to NCBI and overwrites `samples.tsv`, `runs.tsv`, and `metadata_mapping.tsv`.

Source discovery: https://www.hmpdacc.org/ and https://www.ncbi.nlm.nih.gov/sra
