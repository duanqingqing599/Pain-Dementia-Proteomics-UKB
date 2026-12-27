# ============================================================
# Weighted composite pain score
# ============================================================

beta <- coef(mutual_fit)[pain_vars]

stopifnot(
  length(beta) == 16L,
  all(is.finite(beta))
)

Xpain <- as.matrix(d[pain_vars])

denominator <- sum(beta)

if (!is.finite(denominator) || denominator <= 0) {
  stop("Review normalization and interpretation of score.")
}

d$pain_score <- as.numeric(
  Xpain %*% beta / denominator
)

stopifnot(
  all(d$pain_score[d$pain_free == 1] == 0)
)

save_table(
  data.frame(
    phenotype = names(beta),
    beta = unname(beta),
    HR = unname(exp(beta))
  ),
  "score_weights.csv"
)

with_pain <- d$pain_free == 0

cutoffs <- quantile(
  d$pain_score[with_pain],
  probs = c(1/3, 2/3),
  na.rm = FALSE,
  names = FALSE,
  type = 7
)

if (cutoffs[1] >= cutoffs[2]) {
  stop("Tertile cutoffs are not distinct.")
}

score_group <- rep("PF", nrow(d))

score_group[
  with_pain & d$pain_score < cutoffs[1]
] <- "Lower"

score_group[
  with_pain &
    d$pain_score >= cutoffs[1] &
    d$pain_score <= cutoffs[2]
] <- "Middle"

score_group[
  with_pain & d$pain_score > cutoffs[2]
] <- "Higher"

d$score_group <- factor(
  score_group,
  levels = c("PF", "Lower", "Middle", "Higher")
)

save_table(
  data.frame(
    lower_cutoff = cutoffs[1],
    upper_cutoff = cutoffs[2],
    minimum_score = min(d$pain_score),
    maximum_score = max(d$pain_score)
  ),
  "score_distribution_checks.csv"
)

score_counts <- aggregate(
  cbind(
    N = rep(1L, nrow(d)),
    events = d$event
  ),
  list(group = d$score_group),
  sum
)

save_table(
  score_counts,
  "score_group_counts.csv"
)

score_results <- do.call(
  rbind,
  lapply(names(models), function(m) {

    fit <- fit_cox(
      d,
      c("score_group", models[[m]])
    )

    a <- extract_cox(
      fit,
      paste0(
        "score_group",
        c("Lower", "Middle", "Higher")
      )
    )

    a$model <- m
    a
  })
)

save_table(
  score_results,
  "composite_score_cox.csv"
)

# ------------------------------------------------------------
# Restricted cubic spline using a natural spline basis
# ------------------------------------------------------------

rcs_analysis <- function(dat, variable, knots, ref = 0) {

  x <- dat[[variable]]

  stopifnot(
    all(is.finite(x)),
    length(knots) >= 3,
    all(diff(knots) > 0)
  )

  basis <- splines::ns(
    x,
    knots = knots[-c(1, length(knots))],
    Boundary.knots = range(knots),
    intercept = FALSE
  )

  nm <- paste0("spline_", seq_len(ncol(basis)))

  dat[nm] <- as.data.frame(basis)

  dat$linear_term <- x

  null_fit <- fit_cox(dat, model4)

  linear_fit <- fit_cox(
    dat,
    c("linear_term", model4)
  )

  spline_fit <- fit_cox(
    dat,
    c(nm, model4)
  )

  p_overall <- lrt(null_fit, spline_fit)
  p_nonlinear <- lrt(linear_fit, spline_fit)

  grid <- sort(unique(c(
    seq(min(x), max(x), length.out = 200),
    ref
  )))

  B <- predict(basis, newx = grid)

  B0 <- predict(basis, newx = ref)

  contrast <- sweep(
    B, 2, as.numeric(B0), "-"
  )

  b <- coef(spline_fit)[nm]
  V <- vcov(spline_fit)[nm, nm, drop = FALSE]

  lp <- as.numeric(contrast %*% b)

  se <- sqrt(pmax(
    rowSums((contrast %*% V) * contrast),
    0
  ))

  data.frame(
    value = grid,
    HR = exp(lp),
    lower = exp(lp - qnorm(.975) * se),
    upper = exp(lp + qnorm(.975) * se),
    overall_P = p_overall,
    nonlinear_P = p_nonlinear
  )
}

extent_knots <- required_setting(
  cfg$extent_knots, "extent_knots"
)

extent_curve <- rcs_analysis(
  dc,
  "extent",
  extent_knots,
  ref = 0
)

save_table(
  extent_curve,
  "Figure3C_spline.csv"
)

spline_population <- required_setting(
  cfg$score_spline_population,
  "score_spline_population"
)

if (!spline_population %in% c("all", "pain_only")) {
  stop("Choose all or pain_only.")
}

ds <- if (spline_population == "all") {
  d
} else {
  d[with_pain, ]
}

score_knots <- quantile(
  ds$pain_score,
  cfg$score_knot_probs,
  names = FALSE
)

score_curve <- rcs_analysis(
  ds,
  "pain_score",
  score_knots,
  ref = 0
)

save_table(
  score_curve,
  "Figure4D_spline.csv"
)
