# 90_checkpoints.R — explicit checks against production nursing incident data
#
# Compare derived variables and cohort counts with known measured r19 values to
# catch drift in cohort definitions, severity, and model covariates before regression.
# Run from the repository root:
#   Rscript projects/nursing_incidents/analysis/90_checkpoints.R
# Output: projects/nursing_incidents/output/prod_checkpoints.md

# Resolve the root using the .safemaster-root marker.
root <- normalizePath(".")
while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root)
  root <- dirname(root)
PROJ    <- file.path(root, "projects", "nursing_incidents")
OUTDIR  <- file.path(PROJ, "output")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
REPORT  <- file.path(OUTDIR, "prod_checkpoints.md")

prod <- TRUE
options(warn = 1)   # Show warnings immediately; capture and log them below

# Capture warnings while sourcing derivations to check that no [safe_cols] warnings occur.
warnings_caught <- character(0)
withCallingHandlers(
  {
    source(file.path(PROJ, "analysis", "derive_cohort.R"))
  },
  warning = function(w) {
    warnings_caught <<- c(warnings_caught, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
safe_cols_warnings <- grep("\\[safe_cols\\]", warnings_caught, value = TRUE)

# Record expected and observed values and evaluate PASS/FAIL.
results <- list()
add_check <- function(name, expected, actual, note = "") {
  ok <- tryCatch(isTRUE(all.equal(expected, actual, tolerance = 1e-8)), error = function(e) FALSE)
  if (is.na(ok) || is.null(ok)) ok <- FALSE
  results[[length(results) + 1]] <<- list(
    name = name, expected = expected, actual = actual, pass = isTRUE(ok), note = note
  )
  invisible(ok)
}
fmt_val <- function(x) {
  if (is.logical(x)) return(as.character(x))
  if (is.numeric(x)) return(formatC(x, big.mark = ",", format = "d"))
  as.character(x)
}

# Primary checkpoints: compare with known values measured in production r19.
add_check("Total reports", 54310L, n_all)
add_check("All 事業区分 == 1", TRUE,
          all(num(col_first(d, "事業区分")) == 1, na.rm = TRUE))
add_check("Cohort A (any party is nurse)", 27926L, n_cohort_any)
add_check("Excluded, accident severity unknown (code 6)", 909L, n_excl_unk)
add_check("Main analysis N", 27017L, N)
add_check("Severe (primary)", 7176L, n_severe)
add_check("Death", 1547L, n_death)
add_check("Severe_a (secondary, 事故の程度 in {1,2})", 3792L, n_severe_a)
add_check("治療の程度 missing in main set", 4948L, sum(co$tx_missing))
add_check("sev_ambiguous", 1530L, sum(co$sev_ambiguous))
add_check("種類 levels with n>=50", 55L, nrow(build_fig1_data(min_n = 50)))
add_check("発生場面 levels with n>=50", 19L,
          length(setdiff(levels(co$basho_f), c("Pooled scenes (n<50)", "Unknown"))))
add_check("cohort_wide (nurse + associate nurse + midwife, before severity exclusion)",
          28300L, sum(d2$cohort_wide, na.rm = TRUE))
add_check("nurse_slot1 (party 1 is nurse, before severity exclusion)",
          25935L, sum(d2$nurse_slot1, na.rm = TRUE))
add_check("single_staff_nurse (sole recorded party is nurse, before severity exclusion)",
          23402L, sum(d2$single_staff_nurse, na.rm = TRUE))

# Structural assertions check properties rather than hard-coded counts.
model_covariates <- c("age_grp2", "sex2", "night_grp", "wkhours_grp", "exp_grp",
                      "tenure_grp", "work_shift", "setting", "time_shift",
                      "daytype", "gaiyo_f")
for (cv in model_covariates) {
  x <- co[[cv]]
  if (is.null(x)) {
    add_check(sprintf("%s: column exists", cv), TRUE, FALSE,
               note = "column not found on co")
    next
  }
  na_n  <- sum(is.na(x))
  lvsum <- sum(table(x, useNA = "no"))
  add_check(sprintf("%s: zero NA", cv), 0L, na_n)
  add_check(sprintf("%s: level counts sum to N", cv), N, lvsum,
            note = sprintf("N=%s", fmt_val(N)))
}

add_check("basho_f: zero NA", 0L, sum(is.na(co$basho_f)))
add_check("basho_f: level counts sum to N", N, sum(table(co$basho_f, useNA = "no")))

add_check("No safe_cols warnings emitted during run", 0L, length(safe_cols_warnings),
          note = if (length(safe_cols_warnings))
            gsub("\\|", "/", paste(safe_cols_warnings, collapse = "; ")) else "none observed")

add_check("severe_lower <= severe_upper (counts)", TRUE,
          sum(co$severe_lower) <= sum(co$severe_upper))
add_check("severe_upper - severe_lower == 1530", 1530L,
          sum(co$severe_upper) - sum(co$severe_lower))

# Check raw time_code (1-12) against the displayed time_shift groups. Imputation
# uses raw codes directly: reverse-mapping display labels could silently produce NA
# if labels change. Each non-NA code must map to its expected shift bucket;
# missing time_code and Unknown time_shift must identify exactly the same rows.
tc_check <- co$time_code
ts_check <- co$time_shift
add_check("time_code: is.na(time_code) matches time_shift == \"Unknown\" exactly", TRUE,
          all(is.na(tc_check) == (ts_check == "Unknown")))
expected_shift <- ifelse(is.na(tc_check), "Unknown",
                   ifelse(tc_check %in% 5:8, "Day (08:00-15:59)",
                   ifelse(tc_check %in% 9:12, "Evening (16:00-23:59)",
                   ifelse(tc_check %in% 1:4, "Night (00:00-07:59)", NA_character_))))
add_check("time_code: every non-NA value falls in the time_shift bucket it implies", TRUE,
          all(as.character(ts_check) == expected_shift))

# Diagnostic counts per covariate level identify sparse levels that may cause
# unstable or non-estimable logistic coefficients. This is informational only and
# does not contribute to PASS/FAIL counts.
sparse_covariates <- c(model_covariates, "basho_f")
sparse_rows <- do.call(rbind, lapply(sparse_covariates, function(cv) {
  x  <- co[[cv]]
  lv <- levels(x)
  n_tab   <- table(x)[lv]
  sev_tab <- tapply(co$severe, x, sum)[lv]
  data.frame(
    covariate = cv, level = lv,
    n = as.integer(n_tab),
    severe_events = as.integer(ifelse(is.na(sev_tab), 0L, sev_tab)),
    stringsAsFactors = FALSE
  )
}))
sparse_rows$severe_pct <- ifelse(sparse_rows$n == 0, 0, 100 * sparse_rows$severe_events / sparse_rows$n)
sparse_flag <- sparse_rows[sparse_rows$severe_events < 10, ]

# Write the report.
lines <- c(
  "# Production checkpoints — nursing_incidents (`90_checkpoints.R`)",
  "",
  sprintf("Run against production r19 (`data/safemaster_r19_text.rds`). Generated %s.",
          format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "Each row: checkpoint name, expected value, measured (actual) value, PASS/FAIL. A FAIL",
  "here means a derived variable or cohort count has drifted from the values verified",
  "against production r19 for this project (known counts) — fix before",
  "moving on to `fit_models.R`.",
  "",
  "| Checkpoint | Expected | Actual | Status | Note |",
  "|---|---:|---:|:--:|---|"
)
for (r in results) {
  status <- if (r$pass) "PASS" else "**FAIL**"
  lines <- c(lines, sprintf("| %s | %s | %s | %s | %s |",
                            r$name, fmt_val(r$expected), fmt_val(r$actual), status,
                            if (nzchar(r$note)) r$note else ""))
}

n_fail <- sum(!vapply(results, function(r) r$pass, logical(1)))
n_pass <- length(results) - n_fail
lines <- c(lines, "",
           sprintf("## Summary: %d / %d checks passed (%d failed).", n_pass, length(results), n_fail),
           "")
if (n_fail > 0) {
  lines <- c(lines, "**RESULT: FAIL** — one or more checkpoints did not match the expected value. See table above.")
} else {
  lines <- c(lines, "**RESULT: PASS** — all checkpoints matched the expected value.")
}

lines <- c(lines, "",
           "### Warnings observed during `source(derive_cohort.R)`",
           if (length(warnings_caught) == 0) "- none" else paste0("- ", warnings_caught))

lines <- c(lines, "",
           "### Model covariate level counts (sparse-level check)",
           "",
           "Diagnostic only — informational, not an assertion; does not affect the PASS/FAIL",
           "counts above. One row per level of every model covariate (plus `basho_f`), measured",
           "on the main analysis cohort `co`, with the primary outcome `severe` as the event",
           "count. Use this to spot levels too sparse for `fit_models.R` to estimate stably.",
           "",
           "| covariate | level | n | severe events | severe % |",
           "|---|---|---:|---:|---:|")
for (i in seq_len(nrow(sparse_rows))) {
  r <- sparse_rows[i, ]
  lines <- c(lines, sprintf("| %s | %s | %s | %s | %.1f |",
                            r$covariate, r$level, fmt_val(r$n),
                            fmt_val(r$severe_events), r$severe_pct))
}
lines <- c(lines, "",
           sprintf("**%d level(s) with fewer than 10 severe events** (at risk of unstable or non-estimable coefficients):",
                   nrow(sparse_flag)))
if (nrow(sparse_flag) == 0) {
  lines <- c(lines, "- none")
} else {
  lines <- c(lines, sprintf("- `%s` = \"%s\": n=%s, severe events=%d",
                            sparse_flag$covariate, sparse_flag$level,
                            fmt_val(sparse_flag$n), sparse_flag$severe_events))
}

con <- file(REPORT, open = "w", encoding = "UTF-8")
writeLines(lines, con)
close(con)

message(sprintf("[90_checkpoints] wrote %s (%d/%d passed, %d failed)",
                REPORT, n_pass, length(results), n_fail))

# Stop on failures after writing, so the diagnostic report remains available.
stopifnot("One or more production checkpoints FAILed — see output/prod_checkpoints.md" = n_fail == 0)
