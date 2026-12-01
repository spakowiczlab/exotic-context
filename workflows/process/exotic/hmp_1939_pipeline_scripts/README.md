# {exotic}: HMP multi-site processing

Slurm scripts for the Human Microbiome Project run under `/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129`. The scripts classify reads with KrakenUniq and Bracken against the {exotic} KrakenUniq database. Recovered tool and database details are in [`profiles/exotic-002.yaml`](../../../../profiles/exotic-002.yaml). KrakenUniq, Bracken, and database checksums are not recorded in these scripts.

The folder name and the Slurm arrays use 1,939 tasks. The QC table produced from this work directory has 2,146 SRS samples. That difference is unresolved.

| Path | Purpose |
| --- | --- |
| `run_all_1939.sh` | Reminder to submit steps 1–6 only after the previous step finishes |
| `01_download_sra.slurm` | Prefetch one SRA run per array task |
| `02_preprocess_trim_srr.slurm` | Convert SRA to FASTQ, run FastQC, and trim with Trimmomatic |
| `03_merge_srr_to_srs.slurm` | Concatenate trimmed runs that belong to one SRS sample |
| `04_human_removal.slurm` | Remove GRCh38p14-aligned reads with Bowtie2 and Samtools |
| `05_krakenuniq_bracken.slurm` | KrakenUniq plus species-level Bracken (`-l S`, read length 100) |
| `06_qc_update_and_matrix_rebuild.sh` | Apply the read-count filter and rebuild the species matrices |

Step 6 reads and writes `downstream/` in the cluster work directory. The copies kept with this release are under [`releases/hmp1/exotic-002/`](../../../../releases/hmp1/exotic-002/).

These scripts retain their original HPC account, paths, module versions, and array limits. Relocation does not make them portable. Inspect and configure them before execution. No jobs were submitted as part of this move.
