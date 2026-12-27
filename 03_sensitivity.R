# ============================================================
# Sensitivity analyses
# ============================================================

strat_vars <- c(
  "education", "diabetes", "eye", "met_group"
)

strat_term <- paste0(
  "strata(",
  paste(strat_vars, collapse = ","),
  ")"
)

other_cov <- setdiff(
  model4,
  c("age", strat_vars)
)

ph_extract <- function(fit, exposure_terms) {

  ph <- cox.zph(
    fit,
    transform = "km",
    terms = FALSE
  )

  data.frame(
    term = exposure_terms,
    PH_chisq = ph$table[exposure_terms, "chisq"],
    PH_P = ph$table[exposure_terms, "p"],
    global_chisq = ph$table["GLOBAL", "chisq"],
    global_P = ph$table["GLOBAL", "p"]
  )
}

extended_cox <- function(z, exposure_terms) {

  if (!isTRUE(cfg$age_model_confirmed)) {
    stop("Confirm the interval-specific baseline age model.")
  }

  z$age_c <- z$age - mean(z$age)

  s <- survSplit(
    Surv(time, event) ~ .,
    data = z,
    cut = cfg$time_cuts,
    episode = "period",
    start = "tstart"
  )

  for (k in 1:3) {
    s[[paste0("age_", k)]] <-
      s$age_c * (s$period == k)
  }

  st <- paste0(
    "strata(",
    paste(c(strat_vars, "period"), collapse = ","),
    ")"
  )

  rhs0 <- c(
    exposure_terms, "age_c", other_cov, st
  )

  rhs1 <- c(
    exposure_terms,
    paste0("age_", 1:3),
    other_cov, st
  )

  response <- "Surv(tstart, time, event)"

  fit0 <- fit_cox(s, rhs0, response)
  fit1 <- fit_cox(s, rhs1, response)

  list(
    fit = fit1,
    age_time_P = lrt(fit0, fit1),
    split_data = s,
    strata = st
  )
}

run_ph <- function(z, rhs, coef_names, labels) {

  ordinary <- fit_cox(z, c(rhs, model4))

  stratified <- fit_cox(
    z,
    c(rhs, "age", other_cov, strat_term)
  )

  extended <- extended_cox(z, rhs)

  p0 <- ph_extract(ordinary, coef_names)
  ps <- ph_extract(stratified, coef_names)
  pe <- ph_extract(extended$fit, coef_names)

  a <- extract_cox(ordinary, coef_names)
  b <- extract_cox(extended$fit, coef_names)

  data.frame(
    exposure = labels,
    N = nrow(z),
    events = sum(z$event),
    conventional_chisq = p0$PH_chisq,
    conventional_PH_P = p0$PH_P,
    conventional_global_chisq = p0$global_chisq,
    conventional_global_P = p0$global_P,
    stratified_global_P = ps$global_P,
    extended_global_P = pe$global_P,
    extended_PH_P = pe$PH_P,
    age_time_P = extended$age_time_P,
    conventional_HR = a$HR,
    conventional_lower = a$lower,
    conventional_upper = a$upper,
    extended_HR = b$HR,
    extended_lower = b$lower,
    extended_upper = b$upper,
    HR_change_percent = 100 * (b$HR - a$HR) / a$HR
  )
}

ph_exposures <- c(
  pain_vars, "acute", "chronic"
)

ph_results <- do.call(
  rbind,
  lapply(ph_exposures, function(v) {

    z <- exposure_data(d, v)

    run_ph(z, "x", "x", v)
  })
)

ph_chronic <- run_ph(
  dc,
  "chronic_group",
  c("chronic_groupSCP", "chronic_groupMCP"),
  c("SCP", "MCP")
)

ph_results <- rbind(ph_results, ph_chronic)

save_table(
  ph_results,
  "PH_and_HR_comparison.csv"
)

# ------------------------------------------------------------
# Piecewise Cox models
# ------------------------------------------------------------

piecewise_cox <- function(dat, exposure) {

  z <- exposure_data(dat, exposure)

  ext <- extended_cox(z, "x")

  s <- ext$split_data

  for (k in 1:3) {
    s[[paste0("x_", k)]] <- s$x * (s$period == k)
  }

  base_terms <- c(
    paste0("age_", 1:3),
    other_cov,
    ext$strata
  )

  resp <- "Surv(tstart, time, event)"

  reduced <- fit_cox(
    s,
    c("x", base_terms),
    resp
  )

  full <- fit_cox(
    s,
    c(paste0("x_", 1:3), base_terms),
    resp
  )

  a <- extract_cox(full, paste0("x_", 1:3))

  a$exposure <- exposure

  a$interval <- c(
    "0-5",
    ">5-10",
    ">10"
  )

  a$time_interaction_P <- lrt(reduced, full)

  a$participants_at_risk <- as.numeric(
    table(factor(s$period, levels = 1:3))
  )

  a$interval_events <- sapply(
    1:3,
    function(k) sum(s$event[s$period == k])
  )

  a$exposed_events <- sapply(
    1:3,
    function(k) {
      sum(s$event[s$period == k & s$x == 1])
    }
  )

  # Remove row counts from the split dataset.
  a$N <- NULL
  a$events <- NULL

  a
}

piecewise_targets <- ph_results$exposure[
  ph_results$extended_PH_P < 0.05
]

if (length(piecewise_targets)) {

  pw <- do.call(
    rbind,
    lapply(
      piecewise_targets,
      function(v) piecewise_cox(d, v)
    )
  )

  save_table(pw, "piecewise_cox.csv")
}

# ------------------------------------------------------------
# Fine-Gray competing risk regression
# ------------------------------------------------------------

fine_gray <- function(z, rhs, coef_names, labels) {

  X <- model.matrix(
    reformulate(c(rhs, model4)),
    data = z
  )[, -1, drop = FALSE]

  fg <- cmprsk::crr(
    ftime = z$time,
    fstatus = z$competing_status,
    cov1 = X,
    failcode = 1,
    cencode = 0
  )

  if (!isTRUE(fg$converged)) {
    stop("Fine-Gray model failed to converge.")
  }

  idx <- match(coef_names, names(fg$coef))

  stopifnot(!anyNA(idx))

  b <- fg$coef[idx]
  se <- sqrt(diag(fg$var))[idx]

  data.frame(
    exposure = labels,
    N = nrow(z),
    events = sum(z$competing_status == 1),
    deaths = sum(z$competing_status == 2),
    sHR = exp(b),
    lower = exp(b - qnorm(.975) * se),
    upper = exp(b + qnorm(.975) * se),
    P = 2 * pnorm(-abs(b / se))
  )
}

fg_results <- do.call(
  rbind,
  lapply(ph_exposures, function(v) {

    z <- exposure_data(d, v)

    fine_gray(z, "x", "x", v)
  })
)

fg_chronic <- fine_gray(
  dc,
  "chronic_group",
  c("chronic_groupSCP", "chronic_groupMCP"),
  c("SCP", "MCP")
)

save_table(
  rbind(fg_results, fg_chronic),
  "Fine_Gray.csv"
)

# ------------------------------------------------------------
# Landmark analyses
# ------------------------------------------------------------

landmark_analysis <- function(dat, exposure, landmark) {

  z <- exposure_data(dat, exposure)

  z <- droplevels(z[z$time > landmark, ])

  z$time <- z$time - landmark

  fit <- fit_cox(z, c("x", model4))

  a <- extract_cox(fit, "x")

  a$exposure <- exposure
  a$landmark <- landmark

  a
}

landmark_results <- do.call(
  rbind,
  lapply(cfg$landmark_years, function(L) {

    do.call(
      rbind,
      lapply(
        pain_vars,
        function(v) landmark_analysis(d, v, L)
      )
    )
  })
)

save_table(
  landmark_results,
  "landmark_analysis.csv"
)
