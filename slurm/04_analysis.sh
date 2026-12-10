#!/bin/bash
#SBATCH --job-name=enamine_analysis
#SBATCH --account=ACCOUNT
#SBATCH --partition=standard
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/04_analysis_%j.out
#SBATCH --error=logs/04_analysis_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ymanasa@umich.edu

source /nfs/turbo/umms-maom/ymanasa/miniconda3/etc/profile.d/conda.sh
conda activate boltz_analysis_env

SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

# Input: docking predictions CSV from BoltzCov run
# Edit INPUT_CSV to point at your docking results file
INPUT_CSV="${INPUT_CSV:-${SCRIPT_DIR}/results/docking/predictions.csv}"

# Output directory
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/results/analysis}"
mkdir -p "${OUT_DIR}" "${SCRIPT_DIR}/logs"

# How many top-scoring hits to analyse  (override: TOP_N=50 sbatch ...)
TOP_N="${TOP_N:-200}"

# Set ENAMINE=1 to also fetch pricing from the ENAMINE Store API
#   ENAMINE=1 sbatch slurm/04_analysis.sh
ENAMINE_FLAG=""
if [[ "${ENAMINE:-0}" == "1" ]]; then
    ENAMINE_FLAG="--enamine"
fi

python3 "${SCRIPT_DIR}/4_analysis.py" \
    --input   "${INPUT_CSV}" \
    --output  "${OUT_DIR}/tgcpl_top${TOP_N}_analysis.xlsx" \
    --top-n   "${TOP_N}" \
    ${ENAMINE_FLAG}
