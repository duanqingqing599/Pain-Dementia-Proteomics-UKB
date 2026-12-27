# ============================================================
# Regression-based mediation analysis for survival outcomes
# ============================================================

boot_seed <- required_setting(
  cfg$bootstrap_seed,
  "bootstrap_seed"
)

ci_method <- required_setting(
  cfg$bootstrap_ci_method,
  "bootstrap_ci_method"
)

p_method <- required_setting(
  cfg$tnie_p_method,
  "tnie_p_method"
)

sd_population <- required_setting(
  cfg$mediation_sd_population,
  "mediation_sd_population"
)

if (ci_method != "percentile") {
  stop("Implement the confirmed bootstrap CI method.")
}

if (!p_method %in% c(
  "regmedint_wald",
  "bootstrap_two_sided"
)) {
  stop("Unconfirmed TNIE P-value method.")
}

if (!sd_population %in% c(
  "proteomic_subset",
  "protein_complete_case"
)) {
  stop("Unconfirmed score standardization population.")
}

mediation_one <- function(protein_name) {

  keep <- !is.na(Z[, protein_name])

  dat <- droplevels(dp[keep, ])

  dat$M <- as.numeric(
    Z[keep, protein_name]
  )

  reference_score <- if (
    sd_population == "proteomic_subset"
  ) {
    dp$pain_score
  } else {
    dat$pain_score
  }

  dat$A <- (
    dat$pain_score - mean(reference_score)
  ) / sd(reference_score)

  cov_mat <- model.matrix(
    reformulate(model4),
    data = dat
  )[, -1, drop = FALSE]

  colnames(cov_mat) <- make.names(
    colnames(cov_mat),
    unique = TRUE
  )

  cv <- colnames(cov_mat)

  med_dat <- data.frame(
    A = dat$A,
    M = dat$M,
    time = dat$time,
    event = dat$event,
    cov_mat,
    check.names = FALSE
  )

  stopifnot(
    all(complete.cases(med_dat)),
    sd(med_dat$A) > 0
  )

  c_ref <- unname(colMeans(cov_mat))

  fit_med <- function(x) {

    regmedint::regmedint(
      data = x,
      yvar = "time",
      avar = "A",
      mvar = "M",
      cvar = cv,
      eventvar = "event",
      a0 = -0.5,
      a1 = 0.5,
      m_cde = 0,
      c_cond = c_ref,
      mreg = "linear",
      yreg = "survCox",
      interaction = FALSE,
      casecontrol = FALSE
    )
  }

  effect_names <- c(
    "tnde", "tnie", "te", "pm"
  )

  fit <- fit_med(med_dat)

  point <- coef(fit)[effect_names]

  if (any(!is.finite(point))) {
    stop("Invalid mediation point estimate.")
  }

  n <- nrow(med_dat)

  boot_mat <- vapply(
    seq_len(cfg$bootstrap_n),

    function(b) {

      idx <- sample.int(
        n,
        size = n,
        replace = TRUE
      )

      fit_b <- fit_med(
        med_dat[idx, , drop = FALSE]
      )

      est <- coef(fit_b)[effect_names]

      if (any(!is.finite(est))) {
        stop("Invalid bootstrap estimate.")
      }

      est
    },

    FUN.VALUE = setNames(
      numeric(4),
      effect_names
    )
  )

  ci <- t(
    apply(
      boot_mat,
      1,
      quantile,
      probs = c(0.025, 0.975),
      type = 7,
      names = FALSE
    )
  )

  if (p_method == "regmedint_wald") {

    p_tnie <- coef(
      summary(fit)
    )["tnie", "p"]

  } else {

    b <- boot_mat["tnie", ]

    p_tnie <- min(
      1,
      2 * min(
        (sum(b <= 0) + 1) / (length(b) + 1),
        (sum(b >= 0) + 1) / (length(b) + 1)
      )
    )
  }

  data.frame(
    protein = protein_name,
    N = n,
    events = sum(med_dat$event),

    TNDE = unname(point["tnde"]),
    TNDE_lower = ci["tnde", 1],
    TNDE_upper = ci["tnde", 2],

    TNIE = unname(point["tnie"]),
    TNIE_lower = ci["tnie", 1],
    TNIE_upper = ci["tnie", 2],

    TE = unname(point["te"]),
    TE_lower = ci["te", 1],
    TE_upper = ci["te", 2],

    PM = 100 * unname(point["pm"]),
    PM_lower = 100 * ci["pm", 1],
    PM_upper = 100 * ci["pm", 2],

    TNIE_P = unname(p_tnie)
  )
}

set.seed(boot_seed)

mediation_results <- do.call(
  rbind,
  lapply(
    sort(candidate_proteins),
    mediation_one
  )
)

stopifnot(
  nrow(mediation_results) ==
    length(candidate_proteins),
  !anyNA(mediation_results$TNIE_P)
)

mediation_results$FDR <- p.adjust(
  mediation_results$TNIE_P,
  method = "BH"
)

significant_mediators <- subset(
  mediation_results,
  FDR < cfg$fdr_threshold
)

positive_mediators <- subset(
  significant_mediators,
  TNIE > 0
)

negative_mediators <- subset(
  significant_mediators,
  TNIE < 0
)

save_table(
  mediation_results,
  "Supplementary_Table18.csv"
)

save_table(
  significant_mediators,
  "significant_indirect_effects.csv"
)

save_table(
  positive_mediators,
  "positive_indirect_effects.csv"
)

save_table(
  negative_mediators,
  "negative_indirect_effects.csv"
)
