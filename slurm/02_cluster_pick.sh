#!/bin/bash
#SBATCH --job-name=enamine_cluster
#SBATCH --account=ACCOUNT          # <-- set your cluster account
#SBATCH --partition=standard       # <-- set your partition
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8          # UMAP and KMeans use threading
#SBATCH --mem=64G
#SBATCH --output=logs/02_cluster_pick_%j.out
#SBATCH --error=logs/02_cluster_pick_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=ymanasa@umich.edu

# ── Environment ───────────────────────────────────────────────────────────────
source /nfs/turbo/umms-maom/ymanasa/miniconda3/etc/profile.d/conda.sh
conda activate boltz_analysis_env

# ── Paths ─────────────────────────────────────────────────────────────────────
SCRIPT_DIR="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
SIM_DIR="${SIM_DIR:-${SCRIPT_DIR}/results/reference_filter}"   # output of step 01b
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/results/cluster_pick}"

mkdir -p "${OUT_DIR}" "${SCRIPT_DIR}/logs"

echo "SCRIPT_DIR : ${SCRIPT_DIR}"
echo "SIM_DIR    : ${SIM_DIR}"
echo "OUT_DIR    : ${OUT_DIR}"
echo "CPUS       : ${SLURM_CPUS_PER_TASK}"
echo "Host       : $(hostname)"
echo "Started    : $(date)"

# ── Run ───────────────────────────────────────────────────────────────────────
# Input: ~20.6M novel scaffold compounds from novelty filter (Tanimoto < 0.50)
# --subsample 200000: randomly take 200k before PCA/UMAP (safe for 64G RAM;
#                     combinatorial library diversity well-captured by this subset)
# --n_clusters 2500:  2,500 diverse picks → manageable Glide SP docking campaign
python3 "${SCRIPT_DIR}/2_cluster_pick.py" \
    --fingerprints "${SIM_DIR}/similar_fps.npy" \
    --ligands      "${SIM_DIR}/similar_ligands.csv" \
    --out_dir      "${OUT_DIR}" \
    --subsample    200000 \
    --n_clusters   2500 \
    --seed         42

echo "Finished : $(date)"
