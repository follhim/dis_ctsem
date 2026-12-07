# Fit one time-scale model by sampling (no separate optimisation step).
# Run from the project root:
#   Rscript cluster/fit_model.R ssit_dis_ts
#   Rscript cluster/fit_model.R ssit_na_ts
#   Rscript cluster/fit_model.R ssit_dis_ts_notip
# Or with no argument inside a SLURM array: model = names(ts_models)[SLURM_ARRAY_TASK_ID]

suppressPackageStartupMessages(library(ctsem))
source("R/prep_data.R")
source("R/ts_model.R")

# ---- which model -------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
task <- Sys.getenv("SLURM_ARRAY_TASK_ID")
model_name <- if (length(args)) args[1] else if (nzchar(task)) names(ts_models)[as.integer(task)] else
  stop("Give a model name: ", paste(names(ts_models), collapse = ", "))
if (!model_name %in% names(ts_models)) stop("Unknown model '", model_name, "'")
spec <- ts_models[[model_name]]

ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "10"))
out    <- file.path("model_objects", paste0(model_name, "_samp.rds"))
dir.create("model_objects", showWarnings = FALSE)

notify <- function(msg) {          # phone notification; never fails the job
  topic <- Sys.getenv("NTFY_TOPIC")
  if (nzchar(topic)) try(system2("curl", c("-s", "-d", shQuote(msg),
                                           paste0("https://ntfy.sh/", topic)),
                                 stdout = FALSE, stderr = FALSE), silent = TRUE)
}

cat(sprintf("[%s] model = %s | outcome = %s | zdis effects = %s | cores = %d\n",
            format(Sys.time()), model_name, spec$y, spec$tipred, ncores))

# ---- data + model --------------------------------------------------------------
data <- prep_data("data/kemp_2023.csv")
cat(sprintf("Data: %d surveys from %d persons\n", nrow(data), length(unique(data$id))))

mod <- build_ts_model(spec$y, tipred = spec$tipred)
pars <- mod$pars[!is.na(mod$pars$param), ]
print(pars[!duplicated(pars$param),
           c("matrix", "row", "col", "param", "indvarying", grep("^zdis", names(pars), value = TRUE))])

# ---- fit: sample the posterior directly ------------------------------------------
ctJuliaSetup(threads = ncores, force = TRUE)
t0 <- Sys.time()
fit <- tryCatch(
  ctFit(data, mod,
        optimize      = FALSE,
        priors        = TRUE,
        cores         = ncores,
        sampleControl = ts_sample_control),
        # no verbose = 1: its end-of-optimisation report crashed (PosDefException) on ssit_dis_ts_notip
  error = function(e) { notify(paste(model_name, "FAILED:", conditionMessage(e))); stop(e) }
)
saveRDS(fit, out)
elapsed <- format(round(difftime(Sys.time(), t0, units = "hours"), 2))
cat(sprintf("[%s] saved %s (%s)\n", format(Sys.time()), out, elapsed))
print(summary(fit))

# ---- PSIS-LOO (subjects left out), used to compare the zdis vs no-zdis DIS models ----
loo <- tryCatch(ctLOO(fit, method = "psis", cores = ncores),
                error = function(e) { message("ctLOO failed: ", conditionMessage(e)); NULL })
if (!is.null(loo)) {
  saveRDS(loo, file.path("model_objects", paste0(model_name, "_loo.rds")))
  print(loo)
}

notify(sprintf("%s done (%s)", model_name, elapsed))
