options(repos = c(CRAN = "https://cloud.r-project.org"))
# One-time setup on the cluster (run via cluster/setup.sh).
repos <- "https://cloud.r-project.org"
lib   <- Sys.getenv("R_LIBS_USER")
need  <- c("remotes", "readr", "dplyr", "lubridate",
           "digest", "ps", "withr", "future", "diagis", "loo")   # ctsem extras the Julia backend uses
miss  <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, lib = lib, repos = repos)

# Same ctsem as on the Mac (GitHub master, Julia backend)
if (!requireNamespace("ctsem", quietly = TRUE))
  remotes::install_github("cdriveraus/ctsem", lib = lib, upgrade = "never")

library(ctsem)
ctJuliaInstall(agree = TRUE)          # Julia + engine packages, under ~/.local/share/R/ctsem
print(ctJuliaStatus())

# Smoke test: data prep + model build (no fitting)
source("R/prep_data.R"); source("R/ts_model.R")
d <- prep_data()
cat(sprintf("Data OK: %d surveys, %d persons\n", nrow(d), length(unique(d$id))))
for (m in names(ts_models)) {
  invisible(build_ts_model(ts_models[[m]]$y, ts_models[[m]]$tipred))
  cat("Model OK:", m, "\n")
}
