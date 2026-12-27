# ============================================================
# Effect modification and subgroup analyses
# ============================================================

interaction_exposures <- c(
  pain_vars,
  "acute", "SCP", "MCP"
)

get_modifier <- function(dat, v) {

  if (v == "age") {
    return(
      factor(
        ifelse(dat$age <= 60, "<=60", ">60"),
        levels = c("<=60", ">60")
      )
    )
  }

  if (v == "tdi") {
    return(
      factor(
        ifelse(dat$tdi <= 0, "<=0", ">0"),
        levels = c("<=0", ">0")
      )
    )
  }

  droplevels(factor(dat[[v]]))
}

analyse_interaction <- function(dat, exposure, modifier) {

  z <- exposure_data(dat, exposure)

  z$group <- get_modifier(z, modifier)

  covs <- setdiff(model4, modifier)

  reduced <- fit_cox(
    z,
    c("x", "group", covs)
  )

  full <- fit_cox(
    z,
    c("x", "group", "x:group", covs)
  )

  p_interaction <- lrt(reduced, full)

  result <- lapply(levels(z$group), function(g) {

    s <- droplevels(
      z[z$group == g, , drop = FALSE]
    )

    if (length(unique(s$x)) < 2L) {
      stop("Empty exposure or reference subgroup.")
    }

    fit <- fit_cox(s, c("x", covs))

    a <- extract_cox(fit, "x")

    data.frame(
      exposure = exposure,
      modifier = modifier,
      subgroup = g,
      reference_N = sum(s$x == 0),
      reference_events = sum(
        s$event[s$x == 0]
      ),
      exposed_N = sum(s$x == 1),
      exposed_events = sum(
        s$event[s$x == 1]
      ),
      HR = a$HR,
      lower = a$lower,
      upper = a$upper,
      P = a$P,
      interaction_P = p_interaction,
      interaction_P_bonferroni =
        min(p_interaction * 17, 1),
      significant =
        p_interaction < cfg$interaction_alpha
    )
  })

  do.call(rbind, result)
}

interaction_results <- do.call(
  rbind,
  lapply(interaction_exposures, function(v) {

    do.call(
      rbind,
      lapply(
        model4,
        function(m) analyse_interaction(d, v, m)
      )
    )
  })
)

save_table(
  interaction_results,
  "all_interactions_and_subgroups.csv"
)

response_subgroups <- subset(
  interaction_results,

  (
    exposure == "acute_generalized" &
      modifier == "depression"
  ) |

  (
    exposure == "chronic_facial" &
      modifier %in% c(
        "depression", "sex", "analgesic"
      )
  ) |

  (
    exposure == "chronic_headache" &
      modifier == "education"
  )
)

save_table(
  response_subgroups,
  "reviewer_subgroup_results.csv"
)
