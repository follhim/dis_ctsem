# Environment shared by setup and the batch job.
# R is pinned so packages installed by setup keep matching (the default can change).
module purge
module load R/4.5.1

export R_LIBS_USER="$HOME/R/dis_ctsem-lib"
mkdir -p "$R_LIBS_USER"
export CTSEM_JULIA_AGREE=yes           # lets ctsem install Julia non-interactively
export OPENBLAS_NUM_THREADS=1          # Julia threads do the parallel work
export NTFY_TOPIC="sj-models-x7k2q9"   # phone notifications; set to "" to turn off
