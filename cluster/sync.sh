#!/bin/bash
# Run on the Mac from the project root.
#   bash cluster/sync.sh up     # send code + data to the cluster
#   bash cluster/sync.sh down   # fetch fitted models and logs back
# Logs in once (one password prompt) and reuses that connection for every copy.
set -euo pipefail
REMOTE="seungju7@cc-login.campuscluster.illinois.edu"
RDIR="/scratch/seungju7/dis_ctsem"

SOCK="$HOME/.ssh/cm-dis_ctsem"
OPTS=(-o ControlMaster=auto -o ControlPath="$SOCK" -o ControlPersist=10m)
ssh "${OPTS[@]}" -fN "$REMOTE"          # the one login; later commands ride on it

case "${1:-}" in
  up)
    ssh "${OPTS[@]}" "$REMOTE" "mkdir -p $RDIR/data $RDIR/R $RDIR/cluster $RDIR/logs $RDIR/model_objects"
    scp "${OPTS[@]}" data/kemp_2023.csv "$REMOTE:$RDIR/data/"
    scp "${OPTS[@]}" R/prep_data.R R/models.R "$REMOTE:$RDIR/R/"
    scp "${OPTS[@]}" cluster/*.R cluster/*.sh cluster/*.sbatch "$REMOTE:$RDIR/cluster/"
    echo "Uploaded to $REMOTE:$RDIR"
    ;;
  down)
    mkdir -p model_objects logs
    scp "${OPTS[@]}" "$REMOTE:$RDIR/model_objects/*_me*_samp.rds" "$REMOTE:$RDIR/model_objects/*_me*_loo.rds" model_objects/ || true
    scp "${OPTS[@]}" "$REMOTE:$RDIR/logs/*" logs/ || true
    echo "Downloaded into model_objects/ and logs/"
    ;;
  *) echo "usage: bash cluster/sync.sh up|down"; exit 1 ;;
esac
