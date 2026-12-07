#!/bin/bash
# ------------------------------------------------------------------------------
# Fit the three time-scale models as a SLURM job array (one model per task).
#   1 = ssit_dis_ts        (zdis effects)
#   2 = ssit_na_ts         (zdis effects)
#   3 = ssit_dis_ts_notip  (constrained: no zdis effects)
# Submit from the project root on the cluster:
#   sbatch cluster/fit_models.sbatch              # all three
#   sbatch --array=3 cluster/fit_models.sbatch    # just one
# ------------------------------------------------------------------------------
#SBATCH --job-name=dis_ctsem
#SBATCH --account=seungju7-ic
#SBATCH --partition=IllinoisComputes
#SBATCH --array=1-3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=96G
#SBATCH --time=72:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=seungju7@illinois.edu

set -euo pipefail
if [[ -z "${SLURM_JOB_ID:-}" ]]; then
  echo "This file is for the cluster: run 'sbatch cluster/fit_models.sbatch' there, not 'bash' on your Mac." >&2
  exit 1
fi
cd "$SLURM_SUBMIT_DIR"
source cluster/env.sh

echo "Node: $(hostname) | task ${SLURM_ARRAY_TASK_ID} | ${SLURM_CPUS_PER_TASK} cores"
Rscript --max-connections=256 cluster/fit_model.R
