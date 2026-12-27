# ============================================================
# Cohort construction
# ============================================================

u <- readRDS(file.path(input_dir, "cohort.rds"))

stopifnot(
  is.data.frame(u),
  !anyDuplicated(u$eid)
)

pain_fields <- paste0("f6159_", 0:6)

demo_fields <- c(
  "f130836", "f130838",
  "f130840", "f130842",
  "f131036",
  "f42018", "f42020",
  "f42022", "f42024"
)

vascular_fields <- paste0(
  "f",
  c(
    seq(131296, 131306, 2),
    seq(131360, 131378, 2)
  )
)

hypertension_fields <- paste0(
  "f", seq(131286, 131294, 2)
)

diabetes_fields <- c("f130706", "f130708")

required_columns <- c(
  "eid", "withdrawn", "f53", "f40000",
  "censor_date", "f21003", "f21001",
  "f22189", "f22040", "f130894",
  "sex", "race", "education",
  "smoking", "alcohol",
  "hearing", "eye", "analgesic", "apoe4",
  pain_fields, duration_fields,
  demo_fields, vascular_fields,
  hypertension_fields, diabetes_fields
)

missing_columns <- setdiff(required_columns, names(u))

if (length(missing_columns)) {
  stop(paste(missing_columns, collapse = ", "))
}

if (!isTRUE(cfg$followup_confirmed)) {
  stop("Confirm the original censoring algorithm first.")
}

# Remove withdrawn participants before analysis.

u <- u[!is.na(u$withdrawn) & u$withdrawn == 0, ]

date_fields <- unique(c(
  "f53", "f40000", "censor_date",
  "f130894", demo_fields,
  vascular_fields,
  hypertension_fields,
  diabetes_fields
))

for (v in date_fields) {
  u[[v]] <- as.Date(u[[v]])
}

first_date <- function(dat, vars) {
  do.call(pmin, c(unname(as.list(dat[vars])),
                  list(na.rm = TRUE)))
}

u$baseline <- u$f53
u$death_date <- u$f40000

u$dementia_date <- first_date(u, demo_fields)

keep <- !is.na(u$baseline) &
  !is.na(u$censor_date) &
  (
    is.na(u$dementia_date) |
      u$dementia_date > u$baseline
  )

u <- u[keep, ]

# ------------------------------------------------------------
# Pain classification
# ------------------------------------------------------------

q <- as.matrix(u[pain_fields])

if (!is.numeric(q)) {
  stop("Pain questionnaire fields must be numeric.")
}

selected <- sapply(
  1:8,
  function(k) rowSums(q == k, na.rm = TRUE) > 0
)

colnames(selected) <- sites

none <- rowSums(q == -7, na.rm = TRUE) > 0

invalid <- rowSums(
  q == -3 | q == -1,
  na.rm = TRUE
) > 0

invalid <- invalid |
  (rowSums(selected) == 0 & !none)

invalid <- invalid |
  (none & rowSums(selected) > 0)

invalid <- invalid |
  (selected[, 8] & rowSums(selected[, 1:7]) > 0)

dur <- as.matrix(u[duration_fields])

if (!is.numeric(dur)) {
  stop("Pain duration fields must be numeric.")
}

for (j in seq_along(sites)) {

  invalid <- invalid |
    (
      selected[, j] &
        !(dur[, j] %in% c(0, 1))
    )
}

valid <- !invalid

u <- u[valid, ]
selected <- selected[valid, , drop = FALSE]
dur <- dur[valid, , drop = FALSE]

for (j in seq_along(sites)) {

  u[[acute_vars[j]]] <- as.integer(
    selected[, j] & dur[, j] == 0
  )

  u[[chronic_vars[j]]] <- as.integer(
    selected[, j] & dur[, j] == 1
  )
}

u$n_acute_anatomic <- rowSums(u[acute_vars[1:7]])
u$n_chronic_anatomic <- rowSums(u[chronic_vars[1:7]])

u$pain_free <- as.integer(
  rowSums(u[pain_vars]) == 0
)

u$chronic <- as.integer(
  rowSums(u[chronic_vars]) > 0
)

u$acute <- as.integer(
  rowSums(u[acute_vars]) > 0 &
    u$chronic == 0
)

u$SCP <- as.integer(
  u$n_chronic_anatomic == 1 &
    u$chronic_generalized == 0
)

u$MCP <- as.integer(
  u$n_chronic_anatomic >= 2 |
    u$chronic_generalized == 1
)

u$SAP <- as.integer(
  u$acute == 1 &
    u$n_acute_anatomic == 1 &
    u$acute_generalized == 0
)

u$MAP <- as.integer(
  u$acute == 1 &
    (
      u$n_acute_anatomic >= 2 |
        u$acute_generalized == 1
    )
)

u$extent <- pmin(u$n_chronic_anatomic, 4)

u$extent[u$chronic_generalized == 1] <- 4
u$extent[u$acute == 1] <- NA_integer_

stopifnot(
  all(u$pain_free + u$acute + u$chronic == 1),
  all(u$SCP + u$MCP == u$chronic),
  all(u$SAP + u$MAP == u$acute)
)

u$pain_status <- factor(
  ifelse(
    u$pain_free == 1, "Pain-free",
    ifelse(
      u$acute == 1, "Acute",
      ifelse(u$SCP == 1, "SCP", "MCP")
    )
  ),
  levels = c("Pain-free", "Acute", "SCP", "MCP")
)

# ------------------------------------------------------------
# Covariate definition
# ------------------------------------------------------------

u$age <- u$f21003
u$tdi <- u$f22189

u$bmi_group <- cut(
  u$f21001,
  breaks = c(-Inf, 18.5, 25, Inf),
  right = FALSE,
  labels = c(
    "Underweight",
    "Normal",
    "Overweight_or_obesity"
  )
)

u$bmi_group <- relevel(u$bmi_group, ref = "Normal")

u$met_group <- factor(
  ifelse(
    u$f22040 < 1104, "Low",
    ifelse(u$f22040 <= 2820, "Moderate", "High")
  ),
  levels = c("Low", "Moderate", "High")
)

baseline_history <- function(dat, vars) {

  dx <- first_date(dat, vars)

  as.integer(
    !is.na(dx) & dx <= dat$baseline
  )
}

u$depression <- baseline_history(u, "f130894")
u$vascular <- baseline_history(u, vascular_fields)

u$hypertension <- baseline_history(
  u, hypertension_fields
)

u$diabetes <- baseline_history(
  u, diabetes_fields
)

categorical_vars <- setdiff(
  model4, c("age", "tdi")
)

for (v in categorical_vars) {
  u[[v]] <- factor(u[[v]])
}

# ------------------------------------------------------------
# Outcome and follow-up
# ------------------------------------------------------------

u$end_date <- pmin(
  u$dementia_date,
  u$death_date,
  u$censor_date,
  na.rm = TRUE
)

u$time <- as.numeric(
  u$end_date - u$baseline
) / 365.25

# Same-day dementia/death ties require adjudication.

ties_death <- with(
  u,
  !is.na(dementia_date) &
    !is.na(death_date) &
    dementia_date == death_date &
    dementia_date <= censor_date
)

if (any(ties_death)) {
  stop("Confirm the same-day dementia/death rule.")
}

u$event <- as.integer(
  !is.na(u$dementia_date) &
    u$dementia_date == u$end_date
)

u$competing_status <- ifelse(
  u$event == 1, 1L,
  ifelse(
    !is.na(u$death_date) &
      u$death_date == u$end_date,
    2L,
    0L
  )
)

cc <- complete.cases(
  u[, c(
    model4, pain_vars, "time",
    "event", "competing_status"
  )]
)

d <- droplevels(
  u[cc & is.finite(u$time) & u$time > 0, ]
)

stopifnot(
  !anyDuplicated(d$eid),
  all(d$time > 0)
)

# ------------------------------------------------------------
# Baseline characteristics
# ------------------------------------------------------------

d$tdi_group <- factor(
  ifelse(
    d$tdi < -3.22, "Lower",
    ifelse(d$tdi <= 0.79, "Middle", "Higher")
  ),
  levels = c("Lower", "Middle", "Higher")
)

baseline_summary <- function(dat, group) {

  groups <- c(
    list(Overall = seq_len(nrow(dat))),
    split(seq_len(nrow(dat)), dat[[group]])
  )

  result <- lapply(names(groups), function(g) {

    x <- dat[groups[[g]], , drop = FALSE]

    out <- data.frame(
      group = g,
      variable = c("N", "Age_mean", "Age_SD"),
      level = "",
      value = c(
        nrow(x),
        mean(x$age),
        sd(x$age)
      ),
      percent = NA_real_
    )

    for (v in c(categorical_vars, "tdi_group")) {

      a <- table(x[[v]])

      out <- rbind(
        out,
        data.frame(
          group = g,
          variable = v,
          level = names(a),
          value = as.numeric(a),
          percent = 100 * as.numeric(a) / nrow(x)
        )
      )
    }

    out
  })

  do.call(rbind, result)
}

save_table(
  baseline_summary(d, "pain_status"),
  "Table1.csv"
)

save_table(
  data.frame(
    N = nrow(d),
    dementia_events = sum(d$event),
    median_followup = median(d$time),
    mean_age = mean(d$age),
    SD_age = sd(d$age)
  ),
  "cohort_summary.csv"
)
