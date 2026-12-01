# exotic-context <img src="man/figures/exotic-context-hex.png" align="right" width="150" alt="exotic-context hex sticker" />

**Public microbiome data reprocessed with {exotic}’s custom databases and contaminant filters.**

exotic-context is a shared collection of public microbiome datasets reprocessed with [{exotic}](https://github.com/spakowiczlab/exotic)’s custom reference databases and contaminant filters. It gives lab members reusable reference data for putting new results in context, without repeating the work of finding inputs, reconstructing metadata, and processing the same studies for each project.

The project’s focus is making public reference data available under the same {exotic} database and contaminant-filtering choices used for lab analyses. It brings together dataset descriptions, analysis code, processing configurations, and links to reusable outputs. It is organized as a data resource and workflow repository; an installable R package is not currently provided.

## Goals

- **Make public data comparable.** Apply {exotic}’s custom reference databases, contaminant filters, and versioned processing settings consistently across studies.
- **Process once and reuse.** Make curated metadata, abundance tables, and quality-control information available for recurring lab analyses.
- **Keep results traceable.** Record source samples and sequencing runs, pipeline revisions, database releases, parameters, and output checksums.
- **Make updates explicit.** Preserve released products and create new processing profiles when software, databases, or analytical conventions change.

Consistent processing does not eliminate differences caused by sample collection, extraction, library preparation, sequencing, or study design. Those factors remain relevant when selecting comparison datasets and interpreting results.

## Processing tracks and current data

The initial focus is Human Microbiome Project (HMP) data processed through [{exotic}](https://github.com/spakowiczlab/exotic). Outputs from [bioBakery workflows](https://github.com/biobakery/biobakery_workflows) provide a companion comparison track. Each track retains its own feature definitions and output conventions. Comparisons across studies should use the same processing profile; cross-pipeline mappings require their own documented transformations.

The submitted HMP gut {exotic} analysis code is in [`workflows/process/exotic/`](workflows/process/exotic/). The multi-site scripts, covering download through species-matrix rebuild, are in [`workflows/process/exotic/hmp_1939_pipeline_scripts/`](workflows/process/exotic/hmp_1939_pipeline_scripts/). Both sets retain their original HPC settings and run-specific assumptions; see each workflow README before running them.

The multi-site QC tables and Bracken species matrices are the draft release [`releases/hmp1/exotic-002/`](releases/hmp1/exotic-002/), processed under [`profiles/exotic-002.yaml`](profiles/exotic-002.yaml). The sample catalog and the public HMP production runs for those samples are [`datasets/hmp1/samples.tsv`](datasets/hmp1/samples.tsv) and [`datasets/hmp1/runs.tsv`](datasets/hmp1/runs.tsv). Join and filter them as described in [Using the multi-site HMP tables](#using-the-multi-site-hmp-tables).

The [HMP gut species count matrix](releases/hmp1/exotic-001/HMP_gut_species_counts_nonhost.tsv) and [renormalized non-host relative abundance matrix](releases/hmp1/exotic-001/HMP_gut_species_relative_abundance_nonhost_renormalized.tsv) are stored alongside the draft gut release manifest. The gut profile, the bioBakery profile, and those release manifests remain draft templates awaiting the original run details. The reported bioBakery “v4” label still needs to be resolved into exact tool and database versions.

## Repository structure

```text
exotic-context/
├── datasets/
│   └── hmp1/                   # HMP-A sample catalog and public WGS runs
│       ├── dataset.yaml        # Study scope, accessions, and selection criteria
│       ├── samples.tsv        # Biological samples and subject metadata
│       ├── runs.tsv           # Sequencing runs, input URLs, and checksums
│       └── metadata_mapping.tsv
├── profiles/                   # Pipeline, software, database, and parameter records
│   ├── exotic-001.yaml         # Gut run; provenance still incomplete
│   ├── exotic-002.yaml         # Multi-site run in hmp_1939_pipeline_scripts
│   └── biobakery-001.yaml
├── workflows/
│   ├── download/               # Reserved for input retrieval and verification
│   ├── process/
│   │   └── exotic/             # Submitted HMP {exotic} code and run snapshots
│   │       └── hmp_1939_pipeline_scripts/ # Multi-site download-to-matrix scripts
│   └── export/                 # Standardized tables, including species prevalence
├── releases/                   # Manifests linking each run to its outputs
│   └── hmp1/
│       ├── exotic-001/         # Gut draft manifest
│       ├── exotic-002/         # Multi-site QC tables and species matrices
│       └── biobakery-001/      # bioBakery draft manifest
├── schemas/                    # JSON Schema contracts for metadata and releases
├── scripts/                    # Metadata validation utilities
├── tests/fixtures/             # Small synthetic metadata examples
├── docs/                       # Guides for preparing, processing, and using data
└── man/figures/                # README artwork
```

A **dataset** defines the source study and selected samples. A **processing profile** defines how those inputs are processed, including software and reference databases. A **release** ties the inputs and profile to specific output files and processing outcomes.

Pipeline development belongs in the upstream pipeline repositories. This repository holds dataset-specific execution code and provenance needed to reproduce and reuse the resulting data.

## Using the multi-site HMP tables

Start with [`datasets/hmp1/samples.tsv`](datasets/hmp1/samples.tsv). Its `sample_id` is the SRS accession and is the join key for `releases/hmp1/exotic-002/qc_all_samples.tsv` (`sample`) and for the column names of both Bracken matrices. Field definitions are in [`datasets/hmp1/metadata_mapping.tsv`](datasets/hmp1/metadata_mapping.tsv). The cohort is HMP Core Microbiome Sampling Protocol A shotgun data from BioProject [PRJNA48479](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA48479), retrieved from NCBI on 2026-12-01.

**Choose samples from `samples.tsv`.**

- `matrix_column=yes` marks the 2,135 samples that are columns of the species matrices. Those columns follow the order of the `yes` rows in `samples.tsv`. The 11 `matrix_column=no` rows failed processing (`exclude_reason=no_bracken_output`). Keep them when you report who was excluded.
- Filter anatomy with `body_site`. That value is the BioSample isolation source. `pipeline_site` is the coarser label used by the scripts: `vagina` combines posterior fornix, mid-vagina, and vaginal introitus, and `retroauricular` combines the left and right retroauricular creases.
- Group repeated samples with `subject_id` (the public HMP submitted subject id) before treating columns as independent people. The table has 231 subjects, and 192 of them contribute more than one body site. `gap_subject_id` is the separate dbGaP identifier. `visit` and `collection_time` are `unknown`; the public BioSample record used here has no visit, and the repository sample number was not decoded into one.
- `host_sex` and `study_group` (`Control Set`) come from the same BioSample record.

**Read the matrices in `releases/hmp1/exotic-002/`.**

- Rows are species (`taxonomy_id`, `species_name`). Columns are the passing SRS samples.
- `bracken_species_counts.tsv` holds Bracken `new_est_reads`. `bracken_species_relabund.tsv` divides each count by that sample's sum of species counts. A species missing from a sample is stored as `0`. Unclassified reads are not in the denominator, and host taxonomy ids were not removed after the earlier Bowtie2 step.
- QC read counts for every SRS, passing or not, are in `qc_all_samples.tsv`. `qc_site_summary.tsv` rolls those up with the pipeline's site labels.
- [`releases/hmp1/exotic-002/species_prevalence_by_body_site.tsv`](releases/hmp1/exotic-002/species_prevalence_by_body_site.tsv) has one row per species. Each later column is a `body_site`, and the cell is the percent of passing samples at that site with a count greater than zero. The column header includes the denominator, such as `G_DNA_Stool (n=463)`. A count above zero is the same detection rule as a relative abundance above zero, because absent species were stored as zero. Sites with one sample can only be 0 or 100. Rebuild it with [`workflows/export/species_prevalence_by_body_site.R`](workflows/export/species_prevalence_by_body_site.R).
- Use the matrices for comparisons inside this release. Pool them with the gut files under `releases/hmp1/exotic-001/`, or with a later {exotic} rerun, only after `profiles/exotic-002.yaml` records the KrakenUniq version, the Bracken version, and the database checksums. Those values are still unknown.

**Find the reads in `datasets/hmp1/runs.tsv`.**

- Each row is one public WGS run from PRJNA48479 for one of these samples. Amplicon runs are omitted. Several runs can belong to one SRS; the pipeline concatenated runs up to the sample.
- `layout=paired_archive` means both mates are inside the one SRA archive at `read_1_url`. There is no separate read-2 file, and both SHA-256 columns are `unknown` because the run table did not provide them. `layout=single` is a single-end archive in that same column.
- `library_source` is `METAGENOMIC` for 10,234 runs and `GENOMIC` for 974 runs inside this same BioProject. Samples annotated only as `GENOMIC` are still part of the catalog.
- `runs.tsv` lists the public production-phase runs for these accessions. The cluster file `all_SRR.list` was not deposited, and the Slurm arrays contain 1,939 tasks while the QC table contains 2,146 samples, so use the table to locate candidate reads rather than as proof that every listed run was merged into the matrix. `other_wgs_bioprojects` names other public WGS studies that mention 143 of these SRS accessions, including a crAssphage survey (PRJNA510571) and an oral study (PRJEB14383). Those runs are omitted from `runs.tsv`.

## Preparing and using data

Start with the [HMP dataset notes](datasets/hmp1/README.md), or follow the guide to [add a dataset](docs/adding-datasets.md). Record exact processing details in the corresponding [processing profile](docs/processing-profiles.md), then inventory the outputs in a release manifest. Keep unknown provenance explicitly marked until it can be recovered.

For this multi-site release, follow the section above. For another analysis, select a published release and follow the [data-use guide](docs/using-the-data.md). Release products should include sample metadata, feature tables and annotations, per-sample QC, processing outcomes, and provenance. Draft manifests other than the multi-site HMP release are placeholders rather than published data releases.

Store FASTQs, reference databases, intermediates, and large result tables in durable external storage. Record their URLs, byte sizes, and checksums in manifests. Keep code, small curated metadata, and configurations in Git. Local staging directories `data/`, `results/`, and `scratch/` are ignored.

## Validation

```sh
python3 scripts/validate_metadata.py
```

The validator uses the Python standard library and checks required table headers, unique identifiers, sample/run relationships, and basic run-field consistency. It also checks a synthetic fixture. It does not verify external files, processing environments, or release readiness. The JSON Schemas describe parsed TSV rows and release manifests for additional validation.

## Releases and attribution

Published releases identify the dataset selection, processing profile, source commit, and external output files. Preserve published manifests and data; subsequent corrections or additions receive a new release ID. Changes to processing conditions require a new profile.

Code is [MIT licensed](LICENSE); source datasets retain their original terms. Cite the original datasets, pipelines, reference databases, and the specific exotic-context release used. See [CITATION.cff](CITATION.cff).
