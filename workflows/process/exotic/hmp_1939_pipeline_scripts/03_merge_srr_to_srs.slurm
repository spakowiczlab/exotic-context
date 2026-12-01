#!/bin/bash
#SBATCH --job-name=HMP_merge
#SBATCH --account=PAS1695
#SBATCH --array=1-1939%20
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --output=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/merge/%A_%a.out
#SBATCH --error=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/merge/%A_%a.err

set -euo pipefail

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
TRIM="$WORK/preprocess/full/trimmed"
OUT="$WORK/preprocess/srs_merged"

SRS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$WORK/metadata/all_SRS.list")
MAN="$WORK/metadata/srs_manifests/${SRS}.tsv"
DONE="$WORK/done/merge/${SRS}.done"

mkdir -p "$OUT" "$(dirname "$DONE")" "$WORK/logs/merge"

if [[ -s "$DONE" ]]; then
    echo "Already complete: $SRS"
    exit 0
fi

r1s=()
r2s=()
singles=()

while IFS=$'\t' read -r SRR LAYOUT; do

    if [[ "$LAYOUT" == "PE" ]]; then

        R1="$TRIM/${SRR}_R1_paired.fastq.gz"
        R2="$TRIM/${SRR}_R2_paired.fastq.gz"
        U1="$TRIM/${SRR}_R1_unpaired.fastq.gz"
        U2="$TRIM/${SRR}_R2_unpaired.fastq.gz"

        test -s "$R1"
        test -s "$R2"

        r1s+=("$R1")
        r2s+=("$R2")

        [[ -s "$U1" ]] && singles+=("$U1")
        [[ -s "$U2" ]] && singles+=("$U2")

    elif [[ "$LAYOUT" == "SE" ]]; then

        SE="$TRIM/${SRR}.fastq.gz"
        test -s "$SE"
        singles+=("$SE")

    else
        echo "ERROR unknown layout: $SRR $LAYOUT" >&2
        exit 1
    fi

done < "$MAN"

if (( ${#r1s[@]} > 0 )); then
    cat "${r1s[@]}" > "$OUT/${SRS}_R1_paired.fastq.gz"
    cat "${r2s[@]}" > "$OUT/${SRS}_R2_paired.fastq.gz"

    gzip -t "$OUT/${SRS}_R1_paired.fastq.gz"
    gzip -t "$OUT/${SRS}_R2_paired.fastq.gz"
fi

if (( ${#singles[@]} > 0 )); then
    cat "${singles[@]}" > "$OUT/${SRS}_singletons.fastq.gz"
    gzip -t "$OUT/${SRS}_singletons.fastq.gz"
fi

date > "$DONE"

echo "[$(date)] DONE $SRS"
echo "paired SRRs=${#r1s[@]}"
echo "singleton inputs=${#singles[@]}"
