# Cross-process time-scale model (used by analysis.qmd and cluster/fit_model.R)
# -----------------------------------------------------------------------------
# Each cross-effect runs through its own latent "cross-process" with its own
# auto-effect = the TIME SCALE of that cross-effect:
#
#   stress  --(1)-->  cpsy  --(Stress->Outcome effect)-->  outcome
#   outcome --(1)-->  cpys  --(Outcome->Stress effect)-->  stress
#
#   d cpsy = (ssit + ts_sy * cpsy) dt     ts_sy < 0: time scale of Stress -> Outcome
#   d cpys = (y    + ts_ys * cpys) dt     ts_ys < 0: time scale of Outcome -> Stress
#
# Cross-processes have no indicators, no noise, and start at 0. A large negative
# time scale = the effect arrives almost at once (like a direct cross-effect);
# closer to 0 = delayed/slower. Unlike the standard 2-process model, the two
# cross-effect curves can now differ in timing. Time scales are equal across people.
#
# Latent order: ssit (1), outcome (2), cpsy (3), cpys (4)
#   DRIFT[2,3] = Stress -> Outcome      DRIFT[1,4] = Outcome -> Stress
#   DRIFT[3,3] = ts_sy                  DRIFT[4,4] = ts_ys
#
# y      : "dis" or "na"
# tipred : TRUE  = zdis predicts the 4 auto/cross effects and the 2 intercepts
#          FALSE = constrained model, no zdis effects at all
# -----------------------------------------------------------------------------

build_ts_syntax <- function(y, tipred = TRUE) {
  syn <- '
  # Measurement: one censored indicator per observed process
  ssit =~ esm24
  Y    =~ esm_Y
  esm24 ~~ 0*esm24
  esm_Y ~~ 0*esm_Y

  # Observed processes: own auto-effect + cross-effect arriving via a cross-process
  # ("a ~ b" = effect of b on the rate of change of a)
  ssit ~ ssit_ssit*ssit + ssit_Y*cpys        # Outcome -> Stress (via cpys)
  Y    ~ Y_Y*Y          + Y_ssit*cpsy        # Stress -> Outcome (via cpsy)

  # Time scales: cross-processes driven by the source (fixed 1), own auto-effect
  cpsy ~ 1*ssit + ts_sy*cpsy                 # time scale of Stress -> Outcome
  cpys ~ 1*Y    + ts_ys*cpys                 # time scale of Outcome -> Stress

  # Cross-processes are deterministic: no noise, start at 0
  cpsy ~~ 0*cpsy
  cpys ~~ 0*cpys
  cpsy ~~ 0*ssit
  cpsy ~~ 0*Y
  cpys ~~ 0*ssit
  cpys ~~ 0*Y
  cpsy ~~ 0*cpys
  T0m_cpsy ~ 0*1
  T0m_cpys ~ 0*1
  T0var_cpsy ~ 0*1
  T0var_cpys ~ 0*1
  T0var_cpsy_ssit ~ 0*1
  T0var_cpsy_Y    ~ 0*1
  T0var_cpys_ssit ~ 0*1
  T0var_cpys_Y    ~ 0*1
  T0var_cpys_cpsy ~ 0*1

  # Person-varying auto- and cross-effects
  ssit_ssit ~~ ssit_ssit
  ssit_Y    ~~ ssit_Y
  Y_ssit    ~~ Y_ssit
  Y_Y       ~~ Y_Y

  # Person-varying diffusion (noise) SDs of the observed processes
  diff_ssit ~~ diff_ssit
  diff_Y    ~~ diff_Y

  # Initial means of observed processes fixed at 0 (levels carried by the intercepts)
  T0m_ssit ~ 0*1
  T0m_Y    ~ 0*1
  '
  tip <- '
  # zdis moderates each auto- and cross-effect
  ssit_ssit ~ zdis
  ssit_Y    ~ zdis
  Y_ssit    ~ zdis
  Y_Y       ~ zdis

  # Indicator intercepts (person-varying by default): zdis predicts them
  mm_esm24 ~ zdis
  mm_esm_Y ~ zdis
  '
  if (tipred) syn <- paste0(syn, tip)
  gsub("Y", y, syn, fixed = TRUE)
}

build_ts_model <- function(y, tipred = TRUE) {
  args <- list(
    build_ts_syntax(y, tipred),
    type = "ct", id = "id", time = "time_hour",
    manifestNames = c("esm24", paste0("esm_", y)),
    latentNames   = c("ssit", y, "cpsy", "cpys"),
    manifesttype  = c(4, 4), censormin = c(1, 1), censormax = c(7, 7),
    RESPONSE = matrix(c(0.5, 1,     # esm24: single item, steps of 1    -> halfwidth 1/2
                        1/6, 1),    # outcome: mean of 3, steps of 1/3  -> halfwidth 1/6
                      2, 2, byrow = TRUE)
  )
  if (tipred) args <- c(args, list(TIpredNames = "zdis", tipredDefault = FALSE))
  do.call(ctModelLavaan, args)
}

# The three models fitted in this project
ts_models <- list(
  ssit_dis_ts       = list(y = "dis", tipred = TRUE),
  ssit_na_ts        = list(y = "na",  tipred = TRUE),
  ssit_dis_ts_notip = list(y = "dis", tipred = FALSE)   # constrained: no zdis effects
)

# Sampler settings shared by the notebook and the cluster job
ts_sample_control <- list(
  chains     = 4,
  maxDraws   = 40000,
  minESS     = 200,
  rhatTarget = 1.01,
  target_accept = 0.95,
  processes  = TRUE,
  seed       = 2026
)
