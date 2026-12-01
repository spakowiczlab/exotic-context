#!/bin/bash
set -euo pipefail

# 1,939サンプルを順番に投入するヘルパー（各ステップ完了後に次を投入してください）
# 1. SRAダウンロード
# sbatch 01_download_sra.slurm
#
# 2. FASTQ展開・FastQC・Trimmomatic
# sbatch 02_preprocess_trim_srr.slurm
#
# 3. SRR -> SRS マージ
# sbatch 03_merge_srr_to_srs.slurm
#
# 4. ヒト配列除去（bowtie2 + samtools）
# sbatch 04_human_removal.slurm
#
# 5. KrakenUniq + Bracken（-l S）
# sbatch 05_krakenuniq_bracken.slurm
#
# 6. QC更新（total_reads >= 10,000）＆ 結合マトリクス再構築・検証
# bash 06_qc_update_and_matrix_rebuild.sh

echo "Please run each step sequentially after confirming the previous step completes."
