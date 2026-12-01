#!/bin/bash
#SBATCH --job-name=HMP_KU
#SBATCH --account=PAS1695
#SBATCH -p nextgen
#SBATCH --array=1-1939%50
#SBATCH --cpus-per-task=117
#SBATCH --mem=460G
#SBATCH --time=12:00:00
#SBATCH --output=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/HMP_kuniq_brk_%A_%a.out
#SBATCH --error=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/HMP_kuniq_brk_%A_%a.err

set -euo pipefail

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
DB=/fs/ess/PAS1695/globus/exorien_dbs/krakenuniq_exotic

KRAKEN=/users/PAS1695/nishiwaki/.conda/envs/krakenuniq_env/bin/krakenuniq
BRACKEN=/users/PAS1695/nishiwaki/.conda/envs/krakenuniq_env/bin/bracken

MANIFEST="$WORK/manifest_all.tsv"
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$MANIFEST")
SRS=$(echo "$LINE" | awk -F'\t' '{print $1}')
SITE=$(echo "$LINE" | awk -F'\t' '{print $2}')

R1="$WORK/preprocess/posthuman/${SRS}_R1_nonhuman.fastq.gz"
R2="$WORK/preprocess/posthuman/${SRS}_R2_nonhuman.fastq.gz"
SE="$WORK/preprocess/posthuman/${SRS}_singletons_nonhuman.fastq.gz"

REPORT="$WORK/reports/${SITE}/${SRS}.k2compat.report.tsv"
BRACK="$WORK/bracken/${SITE}/${SRS}.bracken.S.tsv"
DONE="$WORK/done/${SITE}__${SRS}.done"

mkdir -p "$(dirname "$REPORT")" "$(dirname "$BRACK")" "$(dirname "$DONE")" "$WORK/logs"

if [[ -s "$DONE" ]]; then
    echo "Already complete: $SRS ($SITE)"
    exit 0
fi

test -s "$R1"
test -s "$R2"
test -s "$SE"

echo "[$(date)] START $SRS ($SITE)"

"$KRAKEN" \
    --db "$DB" \
    --threads "$SLURM_CPUS_PER_TASK" \
    --report-file "$REPORT" \
    --output off \
    "$R1" "$R2" "$SE"

test -s "$REPORT"

echo "[$(date)] Bracken $SRS ($SITE)"

"$BRACKEN" \
    -d "$DB" \
    -i "$REPORT" \
    -o "$BRACK" \
    -r 100 \
    -l S

test -s "$BRACK"

date > "$DONE"

echo "[$(date)] DONE $SRS ($SITE)"
wc -l "$REPORT" "$BRACK"
