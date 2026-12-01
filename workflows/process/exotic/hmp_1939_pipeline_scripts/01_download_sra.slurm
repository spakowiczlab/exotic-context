#!/bin/bash
#SBATCH --job-name=HMP_dl
#SBATCH --account=PAS1695
#SBATCH --array=1-1939%20
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/download_%A_%a.out
#SBATCH --error=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129/logs/download_%A_%a.err

set -euo pipefail

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
LIST="$WORK/metadata/all_SRR.list"

module load sratoolkit/3.0.2

TASK_HOME="$WORK/ncbi_home/${SLURM_ARRAY_TASK_ID}"
mkdir -p "$TASK_HOME/.ncbi" "$WORK/sra" "$(dirname "${WORK}/logs/download_test.out")"

cp /users/PAS1695/nishiwaki/.ncbi/user-settings.mkfg    "$TASK_HOME/.ncbi/user-settings.mkfg"

export HOME="$TASK_HOME"
export NCBI_SETTINGS="$TASK_HOME/.ncbi/user-settings.mkfg"

SRR=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$LIST")
SRA="$WORK/sra/$SRR/$SRR.sra"

echo "[$(date)] START $SRR"

if [[ -s "$SRA" ]]; then
    echo "Already exists: $SRA"
    exit 0
fi

prefetch "$SRR" \
    --max-size u \
    --output-directory "$WORK/sra"

test -s "$SRA"

echo "[$(date)] DONE $SRR"
