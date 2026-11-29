#!/bin/bash
#SBATCH --job-name=enamine_fp
#SBATCH --account=maom99          # <-- set your cluster account
#SBATCH --partition=standard       # <-- set your partition
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --output=logs/01_fingerprint_%j.out
#SBATCH --error=logs/01_fingerprint_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ymanasa@umich.edu

# ── Environment ───────────────────────────────────────────────────────────────
# Activate conda env — adjust path/name to match your cluster setup
source /nfs/turbo/umms-maom/ymanasa/miniconda3/etc/profile.d/conda.sh
conda activate boltz_analysis_env

# ── Paths ─────────────────────────────────────────────────────────────────────
SCRIPT_DIR="/home/ymanasa/turbo/ymanasa/campaigns/tgcpl-martin-campaign/scripts/enamine-builder"
DATA_DIR="${DATA_DIR:-${SCRIPT_DIR}/../../Data/ENAMINE/20261022}"   # override with: DATA_DIR=/path/to/data sbatch ...
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/results/fingerprints}"

mkdir -p "${OUT_DIR}" "${SCRIPT_DIR}/logs"

echo "SCRIPT_DIR : ${SCRIPT_DIR}"
echo "DATA_DIR   : ${DATA_DIR}"
echo "OUT_DIR    : ${OUT_DIR}"
echo "Host       : $(hostname)"
echo "Started    : $(date)"

# ── Run ───────────────────────────────────────────────────────────────────────
python3 "${SCRIPT_DIR}/1_fingerprint.py" \
    --input   "${DATA_DIR}/enamine_ligands.csv" \
    --out_dir "${OUT_DIR}" \
    ${RESUME:+--resume}

echo "Finished : $(date)"
