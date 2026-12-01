#!/bin/bash
#SBATCH --job-name=HMP_pre
#SBATCH --account=PAS1695
#SBATCH --array=1-1939%20
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/preprocess/%A_%a.out
#SBATCH --error=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/preprocess/%A_%a.err

set -euo pipefail

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
LIST="$WORK/metadata/all_SRR.list"

FQD=/users/PAS1695/nishiwaki/.conda/envs/sra341/bin/fasterq-dump

module load fastqc/0.12.1
module load trimmomatic/0.38

SRR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
SRA="$WORK/sra/$SRR/$SRR.sra"

TMP="$WORK/preprocess/full/tmp/$SRR"
OUT="$WORK/preprocess/full/trimmed"
RAWQC="$WORK/preprocess/full/raw_fastqc"
TRIMQC="$WORK/preprocess/full/trimmed_fastqc"
DONE="$WORK/done/preprocess/${SRR}.done"

mkdir -p "$TMP" "$OUT" "$RAWQC" "$TRIMQC" "$(dirname "$DONE")" "$WORK/logs/preprocess"

if [[ -s "$DONE" ]]; then
    echo "Already complete: $SRR"
    exit 0
fi

test -s "$SRA"

TBIN=$(readlink -f "$(command -v trimmomatic)")
TROOT=$(dirname "$(dirname "$TBIN")")

ADAPTER_PE=$(find "$TROOT" -type f -name 'TruSeq3-PE*.fa' 2>/dev/null | head -1 || true)
ADAPTER_SE=$(find "$TROOT" -type f -name 'TruSeq3-SE*.fa' 2>/dev/null | head -1 || true)

if [[ -z "$ADAPTER_PE" ]]; then
    ADAPTER_PE=$(find /apps/trimmomatic -type f -name 'TruSeq3-PE*.fa' 2>/dev/null | head -1 || true)
fi
if [[ -z "$ADAPTER_SE" ]]; then
    ADAPTER_SE=$(find /apps/trimmomatic -type f -name 'TruSeq3-SE*.fa' 2>/dev/null | head -1 || true)
fi

[[ -n "$ADAPTER_PE" ]]
[[ -n "$ADAPTER_SE" ]]

rm -f "$TMP"/*.fastq

echo "[$(date)] START $SRR"

"$FQD" "$SRA" \
    --split-files \
    --threads "$SLURM_CPUS_PER_TASK" \
    --temp "$TMP" \
    --outdir "$TMP"

if [[ -s "$TMP/${SRR}_1.fastq" && -s "$TMP/${SRR}_2.fastq" ]]; then

    echo "layout=PAIRED"

    fastqc -t 4 -o "$RAWQC" \
        "$TMP/${SRR}_1.fastq" \
        "$TMP/${SRR}_2.fastq"

    trimmomatic PE \
        -threads "$SLURM_CPUS_PER_TASK" \
        -phred33 \
        "$TMP/${SRR}_1.fastq" \
        "$TMP/${SRR}_2.fastq" \
        "$OUT/${SRR}_R1_paired.fastq.gz" \
        "$OUT/${SRR}_R1_unpaired.fastq.gz" \
        "$OUT/${SRR}_R2_paired.fastq.gz" \
        "$OUT/${SRR}_R2_unpaired.fastq.gz" \
        ILLUMINACLIP:"$ADAPTER_PE":2:30:10 \
        MINLEN:50 \
        2> "$WORK/logs/preprocess/${SRR}.trim.log"

    fastqc -t 4 -o "$TRIMQC" \
        "$OUT/${SRR}_R1_paired.fastq.gz" \
        "$OUT/${SRR}_R2_paired.fastq.gz" \
        "$OUT/${SRR}_R1_unpaired.fastq.gz" \
        "$OUT/${SRR}_R2_unpaired.fastq.gz"

elif [[ -s "$TMP/${SRR}_2.fastq" && ! -s "$TMP/${SRR}_1.fastq" ]]; then

    echo "layout=SINGLE_TECHNICAL_SPLIT_R2"

    IN="$TMP/${SRR}_2.fastq"

    fastqc -t 4 -o "$RAWQC" "$IN"

    trimmomatic SE \
        -threads "$SLURM_CPUS_PER_TASK" \
        -phred33 \
        "$IN" \
        "$OUT/${SRR}.fastq.gz" \
        MINLEN:50 \
        2> "$WORK/logs/preprocess/${SRR}.trim.log"

    fastqc -t 4 -o "$TRIMQC" \
        "$OUT/${SRR}.fastq.gz"

elif [[ -s "$TMP/${SRR}.fastq" ]]; then

    echo "layout=SINGLE"

    IN="$TMP/${SRR}.fastq"

    fastqc -t 4 -o "$RAWQC" "$IN"

    trimmomatic SE \
        -threads "$SLURM_CPUS_PER_TASK" \
        -phred33 \
        "$IN" \
        "$OUT/${SRR}.fastq.gz" \
        ILLUMINACLIP:"$ADAPTER_SE":2:30:10 \
        MINLEN:50 \
        2> "$WORK/logs/preprocess/${SRR}.trim.log"

    fastqc -t 4 -o "$TRIMQC" \
        "$OUT/${SRR}.fastq.gz"

else
    echo "ERROR: unexpected FASTQ layout for $SRR" >&2
    find "$TMP" -maxdepth 1 -type f -ls >&2
    exit 1
fi

rm -f "$TMP"/*.fastq
rm -rf "$TMP"

date > "$DONE"

echo "[$(date)] DONE $SRR"
