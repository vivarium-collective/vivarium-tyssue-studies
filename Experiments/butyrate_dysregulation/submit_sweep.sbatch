#!/bin/bash
# Butyrate dysregulation sweep as a SLURM job array: one (condition, replicate) per task.
# 7 conditions x REPS replicates -> array 0..(7*REPS-1). Check the mapping with
#   python butyrate_dysregulation.py --list --reps $REPS
# Submit from this directory, e.g.:
#   REPS=5 TF=300 sbatch --array=0-34 submit_sweep.sbatch
#SBATCH --job-name=butyrate_sweep
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%A_%a.log

set -euo pipefail
mkdir -p logs
# Single-threaded BLAS: same-seed runs otherwise diverge through T1 flips.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE

# Adjust to the cluster's conda setup.
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate vivarium-tyssue

python butyrate_dysregulation.py --task "${SLURM_ARRAY_TASK_ID}" \
    --reps "${REPS:-5}" --tf "${TF:-300}"
