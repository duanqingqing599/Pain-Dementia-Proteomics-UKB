# ============================================================
# Proteomic quality control and association screening
# ============================================================

P <- readRDS(
  file.path(input_dir, "protein_NPX.rds")
)

stopifnot(
  is.matrix(P),
  is.numeric(P),
  !is.null(rownames(P)),
  !is.null(colnames(P)),
  !anyDuplicated(rownames(P)),
  !anyDuplicated(colnames(P))
)

d$proteomic_subset <- factor(
  as.character(d$eid) %in% rownames(P),
  levels = c(FALSE, TRUE),
  labels = c("Without", "With")
)

save_table(
  baseline_summary(d, "proteomic_subset"),
  "proteomic_baseline_characteristics.csv"
)

dp <- droplevels(
  d[d$proteomic_subset == "With", ]
)

P <- P[
  match(as.character(dp$eid), rownames(P)),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(P),
    as.character(dp$eid)
  )
)

if (any(is.infinite(P))) {
  stop("Infinite NPX measurements detected.")
}

missing_rate <- colMeans(is.na(P))

keep_protein <- missing_rate <=
  cfg$protein_missing_threshold

save_table(
  data.frame(
    protein = names(missing_rate),
    missing_rate = missing_rate,
    retained = keep_protein
  ),
  "protein_QC.csv"
)

P <- P[, keep_protein, drop = FALSE]

protein_sd <- apply(P, 2, sd, na.rm = TRUE)

if (any(!is.finite(protein_sd)) ||
    any(protein_sd <= 0)) {
  stop("Invalid protein standard deviation.")
}

Z <- scale(P, center = TRUE, scale = TRUE)

screen_protein <- function(j) {

  keep <- !is.na(Z[, j])

  z <- droplevels(dp[keep, ])

  z$protein <- as.numeric(Z[keep, j])

  # Protein as continuous outcome.
  # Composite pain score as exposure.

  fit_lm <- lm(
    reformulate(
      c("pain_score", model4),
      response = "protein"
    ),
    data = z,
    na.action = na.fail
  )

  lm_summary <- summary(fit_lm)$coefficients

  lm_ci <- confint(
    fit_lm,
    parm = "pain_score",
    level = 0.95
  )

  # Protein as exposure for incident dementia.

  fit_surv <- fit_cox(
    z,
    c("protein", model4)
  )

  cox_result <- extract_cox(
    fit_surv,
    "protein"
  )

  data.frame(
    protein = colnames(Z)[j],
    N = nrow(z),
    events = sum(z$event),
    pain_beta = lm_summary["pain_score", "Estimate"],
    pain_lower = lm_ci[1],
    pain_upper = lm_ci[2],
    pain_P = lm_summary["pain_score", "Pr(>|t|)"],
    dementia_beta = cox_result$beta,
    dementia_HR = cox_result$HR,
    dementia_lower = cox_result$lower,
    dementia_upper = cox_result$upper,
    dementia_P = cox_result$P
  )
}

protein_results <- do.call(
  rbind,
  lapply(seq_len(ncol(Z)), screen_protein)
)

stopifnot(
  nrow(protein_results) == ncol(Z),
  !anyNA(protein_results$pain_P),
  !anyNA(protein_results$dementia_P)
)

# BH correction across all QC-retained proteins.

protein_results$pain_FDR <- p.adjust(
  protein_results$pain_P,
  method = "BH"
)

protein_results$dementia_FDR <- p.adjust(
  protein_results$dementia_P,
  method = "BH"
)

pain_proteins <- subset(
  protein_results,
  pain_FDR < cfg$fdr_threshold
)

dementia_proteins <- subset(
  protein_results,
  dementia_FDR < cfg$fdr_threshold
)

save_table(
  protein_results,
  "all_protein_associations.csv"
)

save_table(
  pain_proteins,
  "Supplementary_Data1.csv"
)

save_table(
  dementia_proteins,
  "Supplementary_Data2.csv"
)

# ------------------------------------------------------------
# Penalized regression
# ------------------------------------------------------------

selected_names <- pain_proteins$protein

Xp <- Z[, selected_names, drop = FALSE]

missing_method <- required_setting(
  cfg$penalized_missing_method,
  "penalized_missing_method"
)

if (missing_method == "complete_case") {

  keep <- complete.cases(Xp)

  Xp <- Xp[keep, , drop = FALSE]
  yp <- dp$pain_score[keep]
  penalized_dat <- droplevels(dp[keep, ])

} else {

  stop(
    paste(
      "Implement the verified missing-data method",
      "for multivariable penalized regression."
    )
  )
}

include_covariates <- required_setting(
  cfg$penalized_covariates,
  "penalized_covariates"
)

if (isTRUE(include_covariates)) {

  Xc <- model.matrix(
    reformulate(model4),
    data = penalized_dat
  )[, -1, drop = FALSE]

  Xmodel <- cbind(Xp, Xc)

  penalty_factor <- c(
    rep(1, ncol(Xp)),
    rep(0, ncol(Xc))
  )

} else {

  Xmodel <- Xp
  penalty_factor <- rep(1, ncol(Xp))
}

stopifnot(
  all(is.finite(Xmodel)),
  all(is.finite(yp)),
  nrow(Xmodel) >= cfg$lasso_folds
)

penalized_selection <- function(
    alpha, seeds, minimum_frequency) {

  stopifnot(
    alpha > 0,
    alpha <= 1,
    minimum_frequency > 0,
    minimum_frequency <= 1
  )

  selected_count <- setNames(
    integer(length(selected_names)),
    selected_names
  )

  for (seed in seeds) {

    set.seed(seed)

    cvfit <- cv.glmnet(
      x = Xmodel,
      y = yp,
      family = "gaussian",
      alpha = alpha,
      nfolds = cfg$lasso_folds,
      type.measure = "mse",
      standardize = TRUE,
      penalty.factor = penalty_factor
    )

    co <- as.matrix(
      coef(cvfit, s = "lambda.min")
    )

    hit <- rownames(co)[co[, 1] != 0]

    hit <- intersect(hit, selected_names)

    selected_count[hit] <-
      selected_count[hit] + 1L

    if (seed == seeds[1]) {

      pdf(
        file.path(
          output_dir,
          paste0("penalty_diagnostics_", alpha, ".pdf")
        )
      )

      plot(cvfit$glmnet.fit, xvar = "lambda")
      plot(cvfit)

      dev.off()
    }
  }

  frequency <- selected_count / length(seeds)

  data.frame(
    protein = names(selected_count),
    selections = unname(selected_count),
    frequency = unname(frequency),
    retained = unname(
      frequency >= minimum_frequency
    )
  )
}

lasso_result <- penalized_selection(
  alpha = 1,
  seeds = cfg$lasso_seeds,
  minimum_frequency = 1
)

save_table(
  lasso_result,
  "lasso_selection_frequency.csv"
)

elastic_alpha <- required_setting(
  cfg$elastic_alpha,
  "elastic_alpha"
)

stopifnot(
  elastic_alpha > 0,
  elastic_alpha < 1
)

elastic_result <- penalized_selection(
  alpha = elastic_alpha,
  seeds = required_setting(
    cfg$elastic_seeds,
    "elastic_seeds"
  ),
  minimum_frequency = required_setting(
    cfg$elastic_min_frequency,
    "elastic_min_frequency"
  )
)

save_table(
  elastic_result,
  "elastic_net_selection_frequency.csv"
)

lasso_set <- subset(
  lasso_result,
  retained
)$protein

elastic_set <- subset(
  elastic_result,
  retained
)$protein

representative <- intersect(
  lasso_set,
  elastic_set
)

candidate_proteins <- intersect(
  representative,
  dementia_proteins$protein
)

candidate_results <- protein_results[
  match(
    candidate_proteins,
    protein_results$protein
  ),
]

save_table(
  candidate_results,
  "Supplementary_Table16.csv"
)

save_table(
  data.frame(
    N_proteomic = nrow(dp),
    N_penalized = nrow(Xmodel),
    proteins_retained = ncol(Z),
    pain_associated = nrow(pain_proteins),
    dementia_associated = nrow(dementia_proteins),
    lasso_selected = length(lasso_set),
    elastic_selected = length(elastic_set),
    common_selected = length(representative),
    candidates = length(candidate_proteins)
  ),
  "protein_selection_summary.csv"
)
