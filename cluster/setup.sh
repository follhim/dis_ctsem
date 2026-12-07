#!/bin/bash
# One-time setup. Run from the project root on the cluster, ideally in an
# interactive job so compiling doesn't load the login node:
#   srun --account=seungju7-ic --partition=IllinoisComputes --cpus-per-task=8 \
#        --mem=16G --time=02:00:00 --pty bash
#   bash cluster/setup.sh
set -euo pipefail
source cluster/env.sh
mkdir -p logs model_objects
Rscript cluster/setup.R
