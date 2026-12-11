# Model builder (used by analysis.qmd and cluster/fit_model.R)
# -----------------------------------------------------------------------------
# Standard 2-process continuous-time model: stress (ssit) and an outcome
# (dis or na), each with one censored indicator, direct cross-effects.
#
# Latent order: ssit (1), outcome (2)
#   DRIFT[2,1] = Stress -> Outcome      DRIFT[1,2] = Outcome -> Stress
#
# y      : "dis" or "na"
# tipred : TRUE  = zdis predicts the 4 auto/cross effects and the 2 intercepts
#          FALSE = constrained model, no zdis effects at all
# -----------------------------------------------------------------------------

build_syntax <- function(y, tipred = TRUE) {
  syn <- '
  # Measurement: one censored indicator per process (loading fixed to 1)
  ssit =~ esm24
  Y    =~ esm_Y
  esm24 ~~ 0*esm24
  esm_Y ~~ 0*esm_Y

  # Drift ("a ~ b" = effect of b on the rate of change of a)
  ssit ~ ssit_ssit*ssit + ssit_Y*Y           # Outcome -> Stress
  Y    ~ Y_ssit*ssit    + Y_Y*Y              # Stress -> Outcome

  # Person-varying auto- and cross-effects
  ssit_ssit ~~ ssit_ssit
  ssit_Y    ~~ ssit_Y
  Y_ssit    ~~ Y_ssit
  Y_Y       ~~ Y_Y

  # Person-varying diffusion (noise) SDs; noise covariance free, not varying
  diff_ssit ~~ diff_ssit
  diff_Y    ~~ diff_Y

  # Initial means fixed at 0 (levels carried by the intercepts)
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

build_model <- function(y, tipred = TRUE) {
  args <- list(
    build_syntax(y, tipred),
    type = "ct", id = "id", time = "time_hour",
    manifestNames = c("esm24", paste0("esm_", y)),
    latentNames   = c("ssit", y),
    manifesttype  = c(4, 4), censormin = c(1, 1), censormax = c(7, 7),
    RESPONSE = matrix(c(0.5, 1,     # esm24: single item, steps of 1    -> halfwidth 1/2
                        1/6, 1),    # outcome: mean of 3, steps of 1/3  -> halfwidth 1/6
                      2, 2, byrow = TRUE)
  )
  if (tipred) args <- c(args, list(TIpredNames = "zdis", tipredDefault = FALSE))
  do.call(ctModelLavaan, args)
}

# The three models fitted in this project
ct_models <- list(
  ssit_dis_me       = list(y = "dis", tipred = TRUE),
  ssit_na_me        = list(y = "na",  tipred = TRUE),
  ssit_dis_me_notip = list(y = "dis", tipred = FALSE),  # constrained: no zdis effects
  ssit_na_me_notip  = list(y = "na",  tipred = FALSE)   # constrained: no zdis effects
)

# Sampler settings shared by the notebook and the cluster job
ct_sample_control <- list(
  chains     = 4,
  maxDraws   = 40000,
  minESS     = 200,
  rhatTarget = 1.01,
  target_accept = 0.95,
  processes  = TRUE,
  seed       = 2026
)
