# ============================================================
# Main Cox regression analyses
# ============================================================

exposure_data <- function(dat, exposure) {

  z <- droplevels(
    dat[
      dat$pain_free == 1 |
        dat[[exposure]] == 1,
      ,
      drop = FALSE
    ]
  )

  z$x <- as.integer(z[[exposure]])

  stopifnot(
    all(z$x %in% c(0, 1)),
    all(z$pain_free == 1 - z$x)
  )

  z
}

analyse_binary <- function(dat, exposure) {

  z <- exposure_data(dat, exposure)

  result <- lapply(names(models), function(m) {

    fit <- fit_cox(z, c("x", models[[m]]))

    a <- extract_cox(fit, "x")

    cbind(
      exposure = exposure,
      model = m,
      exposed_N = sum(z$x),
      exposed_events = sum(z$event[z$x == 1]),
      reference_N = sum(z$x == 0),
      reference_events = sum(z$event[z$x == 0]),
      a
    )
  })

  do.call(rbind, result)
}

location_results <- do.call(
  rbind,
  lapply(
    pain_vars,
    function(v) analyse_binary(d, v)
  )
)

if (isTRUE(cfg$location_bonferroni_confirmed)) {

  location_results$significant_bonferroni <-
    location_results$P < cfg$location_alpha
}

save_table(
  location_results,
  "Supplementary_Table4.csv"
)

overall_results <- do.call(
  rbind,
  lapply(
    c("acute", "chronic", "SAP", "MAP"),
    function(v) analyse_binary(d, v)
  )
)

# SCP and MCP are levels of one categorical exposure.

dc <- droplevels(
  d[d$pain_free == 1 | d$chronic == 1, ]
)

dc$chronic_group <- factor(
  ifelse(
    dc$pain_free == 1, "PF",
    ifelse(dc$SCP == 1, "SCP", "MCP")
  ),
  levels = c("PF", "SCP", "MCP")
)

chronic_results <- do.call(
  rbind,
  lapply(names(models), function(m) {

    fit <- fit_cox(
      dc,
      c("chronic_group", models[[m]])
    )

    a <- extract_cox(
      fit,
      c("chronic_groupSCP", "chronic_groupMCP")
    )

    a$model <- m

    a
  })
)

save_table(
  overall_results,
  "overall_and_acute_pain.csv"
)

save_table(
  chronic_results,
  "SCP_MCP.csv"
)

dc$extent_group <- factor(
  dc$extent,
  levels = 0:4
)

extent_fit <- fit_cox(
  dc,
  c("extent_group", model4)
)

save_table(
  extract_cox(
    extent_fit,
    paste0("extent_group", 1:4)
  ),
  "chronic_extent.csv"
)

# ------------------------------------------------------------
# Mutually adjusted model
# ------------------------------------------------------------

mutual_fit <- fit_cox(
  d,
  c(pain_vars, model4)
)

mutual_results <- extract_cox(
  mutual_fit,
  pain_vars
)

save_table(
  mutual_results,
  "Figure4_mutual_model.csv"
)

# ------------------------------------------------------------
# Generalized variance inflation factors
# ------------------------------------------------------------

calculate_gvif <- function(fit) {

  V <- vcov(fit)
  R <- cov2cor(V)

  term_index <- fit$assign

  logdet <- function(A) {

    if (!length(A)) return(0)

    a <- determinant(A, logarithm = TRUE)

    if (a$sign <= 0) {
      stop("Non-positive-definite correlation matrix.")
    }

    as.numeric(a$modulus)
  }

  out <- lapply(names(term_index), function(v) {

    idx <- term_index[[v]]
    rest <- setdiff(seq_len(ncol(R)), idx)

    gvif <- exp(
      logdet(R[idx, idx, drop = FALSE]) +
        logdet(R[rest, rest, drop = FALSE]) -
        logdet(R)
    )

    data.frame(
      variable = v,
      GVIF = gvif,
      df = length(idx),
      adjusted_GVIF = gvif^(1 / (2 * length(idx)))
    )
  })

  do.call(rbind, out)
}

covariate_fit <- fit_cox(d, model4)

save_table(
  calculate_gvif(covariate_fit),
  "covariate_GVIF.csv"
)

gv <- calculate_gvif(mutual_fit)

save_table(
  gv[gv$variable %in% pain_vars, ],
  "Supplementary_Table12.csv"
)
