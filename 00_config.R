# ============================================================
# Study configuration and common functions
# ============================================================

library(survival)
library(cmprsk)
library(splines)
library(glmnet)
library(regmedint)

options(stringsAsFactors = FALSE)

input_dir <- Sys.getenv("UKB_INPUT_DIR")
output_dir <- Sys.getenv("UKB_OUTPUT_DIR")

if (!nzchar(input_dir) || !nzchar(output_dir)) {
  stop("Specify local UKB_INPUT_DIR and UKB_OUTPUT_DIR.")
}

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Parameters reported in the manuscript

cfg <- list(
  protein_missing_threshold = 0.20,
  fdr_threshold = 0.05,
  interaction_alpha = 0.05 / 17,
  location_alpha = 0.05 / 8,
  score_knot_probs = c(0.10, 0.50, 0.90),
  landmark_years = c(2, 5),
  time_cuts = c(5, 10),
  lasso_seeds = 1:1000,
  lasso_folds = 10L,
  bootstrap_n = 5000L,
  string_score = 400L
)

# Confirm the following settings against study records.
# Values are intentionally not invented.

cfg$extent_knots <- NULL
cfg$elastic_alpha <- NULL
cfg$elastic_seeds <- NULL
cfg$elastic_min_frequency <- NULL
cfg$penalized_missing_method <- NULL
cfg$bootstrap_seed <- NULL
cfg$bootstrap_ci_method <- NULL
cfg$tnie_p_method <- NULL
cfg$score_spline_population <- NULL
cfg$mediation_sd_population <- NULL
cfg$penalized_covariates <- NULL
cfg$age_model_confirmed <- FALSE
cfg$followup_confirmed <- FALSE
cfg$location_bonferroni_confirmed <- FALSE

required_setting <- function(x, name) {
  if (is.null(x) || length(x) == 0L || anyNA(x)) {
    stop(
      paste("Study-specific setting requires confirmation:", name)
    )
  }
  x
}

save_table <- function(x, filename) {
  write.csv(
    x,
    file.path(output_dir, filename),
    row.names = FALSE,
    na = ""
  )
}

sites <- c(
  "headache",
  "facial",
  "neck",
  "back",
  "abdominal",
  "hip",
  "knee",
  "generalized"
)

duration_fields <- c(
  "f3799",
  "f4067",
  "f3404",
  "f3571",
  "f3741",
  "f3414",
  "f3773",
  "f2956"
)

acute_vars <- paste0("acute_", sites)
chronic_vars <- paste0("chronic_", sites)

pain_vars <- c(acute_vars, chronic_vars)

model1 <- c(
  "age", "sex", "race"
)

model2 <- c(
  model1,
  "education", "tdi", "bmi_group"
)

model3 <- c(
  model2,
  "smoking", "alcohol", "met_group",
  "diabetes", "hearing", "eye",
  "depression", "hypertension",
  "vascular", "analgesic"
)

model4 <- c(model3, "apoe4")

stopifnot(
  length(pain_vars) == 16L,
  length(model4) == 17L
)

models <- list(
  Model1 = model1,
  Model2 = model2,
  Model3 = model3,
  Model4 = model4
)

cox_formula <- function(terms,
                        response = "Surv(time, event)") {
  reformulate(terms, response = response)
}

fit_cox <- function(dat, terms,
                    response = "Surv(time, event)") {

  fit <- coxph(
    cox_formula(terms, response),
    data = dat,
    ties = "efron",
    x = TRUE,
    y = TRUE,
    na.action = na.fail
  )

  if (anyNA(coef(fit))) {
    stop("Non-estimable Cox coefficient detected.")
  }

  fit
}

extract_cox <- function(fit, terms = names(coef(fit))) {

  b <- coef(fit)[terms]
  se <- sqrt(diag(vcov(fit)))[terms]

  stopifnot(
    all(is.finite(b)),
    all(is.finite(se)),
    all(se > 0)
  )

  z <- qnorm(0.975)

  data.frame(
    term = terms,
    beta = unname(b),
    SE = unname(se),
    HR = unname(exp(b)),
    lower = unname(exp(b - z * se)),
    upper = unname(exp(b + z * se)),
    P = unname(2 * pnorm(-abs(b / se))),
    N = fit$n,
    events = fit$nevent
  )
}

lrt <- function(reduced, full) {

  if (nobs(reduced) != nobs(full)) {
    stop("Nested models have different event counts.")
  }

  ll0 <- logLik(reduced)
  ll1 <- logLik(full)

  df <- attr(ll1, "df") - attr(ll0, "df")
  statistic <- 2 * as.numeric(ll1 - ll0)

  if (df <= 0 || statistic < -1e-6) {
    stop("Invalid nested-model comparison.")
  }

  pchisq(max(statistic, 0), df, lower.tail = FALSE)
}
