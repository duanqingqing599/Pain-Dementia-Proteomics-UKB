# ============================================================
# Internal consistency checks
# ============================================================

count_binary <- function(dat, v) {

  idx <- dat[[v]] == 1

  data.frame(
    exposure = v,
    N = sum(idx),
    events = sum(dat$event[idx])
  )
}

counts <- do.call(
  rbind,
  lapply(
    c(
      "pain_free", "acute", "chronic",
      "SAP", "MAP", "SCP", "MCP",
      pain_vars
    ),
    function(v) count_binary(d, v)
  )
)

save_table(
  counts,
  "validation_pain_counts.csv"
)

stopifnot(
  sum(d$pain_free) +
    sum(d$acute) +
    sum(d$chronic) == nrow(d)
)

stopifnot(
  sum(d$event[d$pain_free == 1]) +
    sum(d$event[d$acute == 1]) +
    sum(d$event[d$chronic == 1]) ==
    sum(d$event)
)

stopifnot(
  sum(d$SCP) + sum(d$MCP) ==
    sum(d$chronic)
)

stopifnot(
  sum(d$event[d$SCP == 1]) +
    sum(d$event[d$MCP == 1]) ==
    sum(d$event[d$chronic == 1])
)

stopifnot(
  sum(d$SAP) + sum(d$MAP) ==
    sum(d$acute)
)

stopifnot(
  sum(d$event[d$SAP == 1]) +
    sum(d$event[d$MAP == 1]) ==
    sum(d$event[d$acute == 1])
)

# Mutually exclusive chronic pain extent categories.

extent_counts <- aggregate(
  cbind(
    N = rep(1L, nrow(dc)),
    events = dc$event
  ),
  list(extent = dc$extent),
  sum
)

save_table(
  extent_counts,
  "validation_chronic_extent.csv"
)

stopifnot(
  sum(extent_counts$N[
    extent_counts$extent >= 2
  ]) == sum(d$MCP)
)

stopifnot(
  sum(extent_counts$events[
    extent_counts$extent >= 2
  ]) == sum(d$event[d$MCP == 1])
)

# Location-specific events must cover all chronic cases.

location_chronic_events <- sum(
  vapply(
    chronic_vars,
    function(v) {
      sum(d$event[d[[v]] == 1])
    },
    numeric(1)
  )
)

stopifnot(
  location_chronic_events >=
    sum(d$event[d$chronic == 1])
)

# Acute and chronic pain cannot coexist at the same site.

for (j in seq_along(sites)) {

  stopifnot(
    all(
      d[[acute_vars[j]]] +
        d[[chronic_vars[j]]] <= 1
    )
  )
}

# Generalized pain is mutually exclusive
# with specific anatomical pain locations.

generalized <- d$acute_generalized +
  d$chronic_generalized

anatomic <- rowSums(
  d[c(acute_vars[1:7], chronic_vars[1:7])]
)

stopifnot(
  all(generalized == 0 | anatomic == 0)
)

# Exact relationship between Cox coefficients and HRs.

stopifnot(
  isTRUE(
    all.equal(
      mutual_results$HR,
      exp(mutual_results$beta),
      tolerance = 1e-12
    )
  )
)

# Score-group totals.

stopifnot(
  sum(score_counts$N) == nrow(d),
  sum(score_counts$events) == sum(d$event)
)

# Check the mathematical range of the normalized score.

ba <- beta[acute_vars]
bc <- beta[chronic_vars]

upper_anatomic <- sum(
  pmax(0, ba[1:7], bc[1:7])
)

lower_anatomic <- sum(
  pmin(0, ba[1:7], bc[1:7])
)

upper_bound <- max(
  upper_anatomic, ba[8], bc[8], 0
) / denominator

lower_bound <- min(
  lower_anatomic, ba[8], bc[8], 0
) / denominator

stopifnot(
  min(d$pain_score) >= lower_bound - 1e-10,
  max(d$pain_score) <= upper_bound + 1e-10
)

# Check BH-adjusted P values.

check_bh <- function(p, q) {

  expected <- p.adjust(p, method = "BH")

  stopifnot(
    isTRUE(
      all.equal(
        expected,
        q,
        tolerance = 1e-10
      )
    )
  )

  idx <- order(p)

  stopifnot(
    all(diff(q[idx]) >= -1e-12)
  )
}

check_bh(
  protein_results$pain_P,
  protein_results$pain_FDR
)

check_bh(
  protein_results$dementia_P,
  protein_results$dementia_FDR
)

check_bh(
  mediation_results$TNIE_P,
  mediation_results$FDR
)

stopifnot(
  setequal(
    candidate_results$protein,
    mediation_results$protein
  )
)

stopifnot(
  all(
    significant_mediators$protein %in%
      candidate_results$protein
  )
)

stopifnot(
  nrow(positive_mediators) +
    nrow(negative_mediators) ==
    nrow(significant_mediators)
)

# Compare computed results with the submitted manuscript.
# These values are validation targets, not model inputs.

validation <- data.frame(
  variable = c(
    "Main cohort",
    "Dementia events",
    "Pain-free",
    "Overall acute pain",
    "Overall chronic pain",
    "SCP",
    "MCP",
    "Proteomic subset",
    "QC-retained proteins",
    "Pain-associated proteins",
    "Dementia-associated proteins",
    "LASSO proteins",
    "Elastic net proteins",
    "Candidate proteins",
    "Significant indirect effects",
    "Positive indirect effects",
    "Negative indirect effects"
  ),

  manuscript = c(
    307445, 5335,
    118321, 66717, 122407,
    75294, 47113,
    33004, 2901,
    769, 129, 71, 78, 53,
    39, 31, 8
  ),

  calculated = c(
    nrow(d),
    sum(d$event),
    sum(d$pain_free),
    sum(d$acute),
    sum(d$chronic),
    sum(d$SCP),
    sum(d$MCP),
    nrow(dp),
    ncol(Z),
    nrow(pain_proteins),
    nrow(dementia_proteins),
    length(lasso_set),
    length(elastic_set),
    length(candidate_proteins),
    nrow(significant_mediators),
    nrow(positive_mediators),
    nrow(negative_mediators)
  )
)

validation$agreement <-
  validation$manuscript == validation$calculated

save_table(
  validation,
  "manuscript_validation.csv"
)

print(validation)

if (any(!validation$agreement)) {
  warning("Differences from the manuscript require review.")
}

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo.txt"
  )
)
