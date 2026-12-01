#!/bin/bash
#SBATCH --job-name=HMP_human
#SBATCH --account=PAS1695
#SBATCH --array=1-1939%20
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/human/%A_%a.out
#SBATCH --error=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/human/%A_%a.err

set -euo pipefail

module load bowtie2/2.5.1
module load samtools/1.21

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
IN="$WORK/preprocess/srs_merged"
OUT="$WORK/preprocess/posthuman"
LOG="$WORK/logs/human"
IDX=/fs/ess/PAS1695/db/bowtie2_human_GRCh38p14/GRCh38p14

SRS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$WORK/metadata/all_SRS.list")

R1="$IN/${SRS}_R1_paired.fastq.gz"
R2="$IN/${SRS}_R2_paired.fastq.gz"
SIN="$IN/${SRS}_singletons.fastq.gz"

DONE="$WORK/done/human/${SRS}.done"
TMP="$WORK/tmp/human/$SRS"

mkdir -p "$TMP" "$OUT" "$LOG" "$(dirname "$DONE")"

if [[ -s "$DONE" ]]; then
    echo "Already complete: $SRS"
    exit 0
fi

ARGS=()

if [[ -s "$R1" && -s "$R2" ]]; then
    ARGS+=( -1 "$R1" -2 "$R2" )
fi

if [[ -s "$SIN" ]]; then
    ARGS+=( -U "$SIN" )
fi

if (( ${#ARGS[@]} == 0 )); then
    echo "ERROR: no input FASTQ for $SRS" >&2
    exit 1
fi

echo "[$(date)] START $SRS"

bowtie2 \
    --very-sensitive \
    -x "$IDX" \
    -p 12 \
    "${ARGS[@]}" \
    2> "$LOG/${SRS}.bowtie2.log" \
| samtools view \
    -u \
    -f 4 \
    -F 0x900 \
    - \
| samtools sort \
    -n \
    -@ 4 \
    -m 2G \
    -T "$TMP/namesort" \
    -o "$TMP/unmapped.namesort.bam" \
    -

samtools flagstat \
    -@ 4 \
    "$TMP/unmapped.namesort.bam" \
    > "$LOG/${SRS}.nonhuman.flagstat.txt"

samtools fastq \
    -@ 4 \
    -c 1 \
    -n \
    -1 "$OUT/${SRS}_R1_nonhuman.fastq.gz" \
    -2 "$OUT/${SRS}_R2_nonhuman.fastq.gz" \
    -s "$TMP/${SRS}_orphan_nonhuman.fastq.gz" \
    -0 "$TMP/${SRS}_original_single_nonhuman.fastq.gz" \
    "$TMP/unmapped.namesort.bam" \
    2> "$LOG/${SRS}.samtools_fastq.log"

cat \
    "$TMP/${SRS}_orphan_nonhuman.fastq.gz" \
    "$TMP/${SRS}_original_single_nonhuman.fastq.gz" \
    > "$OUT/${SRS}_singletons_nonhuman.fastq.gz"

gzip -t "$OUT/${SRS}_R1_nonhuman.fastq.gz"
gzip -t "$OUT/${SRS}_R2_nonhuman.fastq.gz"
gzip -t "$OUT/${SRS}_singletons_nonhuman.fastq.gz"

rm -rf "$TMP"

date > "$DONE"

echo "[$(date)] DONE $SRS"
