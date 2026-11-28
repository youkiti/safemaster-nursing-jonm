# fit_models.R — fit and cache primary regression models (Tables 3-4)
#
# Fit Model 1-3 and the Table 4 model once using binomial glm. Cache odds ratios,
# Wald 95% CIs, p-values, empirically standardized probabilities with delta-method
# CIs, diagnostics, and an aliasing note in an RDS with source fingerprints.
# Cached models contain coef_table/std_probs/diagnostics, but no glm fit object.
#
# Models: Model 1 (severe ~ gaiyo_f); Model 2 adds patient state, experience,
# work schedules, and timing; exploratory Model 3 adds four contributing-factor
# groups; Table 4 uses the Model 2 covariates with secondary outcome severe_a.
# Standardize each gaiyo_f level over the empirical cohort distribution. An
# equal-weight reference grid would instead describe a hypothetical uniform
# population. Use empirical averaging with delta-method CIs.
#
# Run from the repository root:
#   Rscript projects/nursing_incidents/analysis/fit_models.R
#   Rscript projects/nursing_incidents/analysis/fit_models.R --synth
# Synthetic estimates are for pipeline checks only.
# Outputs in projects/nursing_incidents/output/:
#   prod_models.rds / synth_models.rds
#   prod_model_diagnostics.md / synth_model_diagnostics.md
#
# Model-specific recoding is kept separate from cohort derivations:
# - Merge Four-shift (n=8, severe=2) into Three-shift as Three-/four-shift because
#   the four-shift group is too sparse for its own parameter. Keep work_shift intact.
# - Use reporting year as a 12-level factor: severe-outcome rates are not monotonic.
# - Set reference levels here without changing the derivation-level order:
#   gaiyo_f: Care/ADL support (largest group, 16,430); age_grp2: Adult (20-69);
#   sex2: Male; exp_grp: >=11 years; tenure_grp: >=6 years; work_shift_m: Two-shift;
#   night_grp: 0; wkhours_grp: <=40; setting: Ward; time_shift: Day (08:00-15:59);
#   daytype: Weekday; year_f: 2013; vuln_* and fac_*: No.
#
# Age and sex are unknown for exactly the same rows (no age-only or sex-only
# missingness). Their indicator columns are perfectly collinear, so glm aliases
# one coefficient to NA. Detect its name using is.na(coef(fit)) and record it in
# both diagnostics and the cache rather than modifying data to hide aliasing.
#
# To load definitions without fitting:
#   source("fit_models.R")
#   models <- load_models(prod = params$prod)
# The sys.nframe() guard runs main() only for direct script execution. Cached
# results are in models$models$model1/model2/model3/table4; aliasing_note holds
# its explanation, and fingerprint records provenance. load_models() stops if
# either derive_cohort.R or fit_models.R has changed.

# Resolve paths using the .safemaster-root marker.
find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}

project_paths <- function(root) {
  proj <- file.path(root, "projects", "nursing_incidents")
  list(
    derive = file.path(proj, "analysis", "derive_cohort.R"),
    fit    = file.path(proj, "analysis", "fit_models.R"),
    outdir = file.path(proj, "output")
  )
}

# Hash script bytes after removing CR (0x0D), normalizing CRLF to LF so line-ending
# changes alone do not invalidate a cache. Use a temporary file for md5sum().
# A literal CR inside a string is also removed from the fingerprint input, but this
# does not affect execution; these scripts contain no literal CR characters.
script_md5 <- function(path) {
  raw <- readBin(path, what = "raw", n = file.info(path)$size)
  raw <- raw[raw != as.raw(13L)]
  tf <- tempfile(fileext = ".R")
  on.exit(unlink(tf), add = TRUE)
  writeBin(raw, tf)
  unname(tools::md5sum(tf))
}

compute_source_hashes <- function(root = find_root()) {
  p <- project_paths(root)
  list(
    derive_cohort_md5 = script_md5(p$derive),
    fit_models_md5    = script_md5(p$fit)
  )
}

# Map coefficient names to (variable, level); all models use factor main effects without interactions.
map_term_level <- function(fit) {
  xl <- fit$xlevels
  nm <- names(coef(fit))
  vars <- names(xl)[order(-nchar(names(xl)))]   # Match longer variable names first to prevent partial-name matches
  term <- character(length(nm)); level <- character(length(nm))
  for (i in seq_along(nm)) {
    n <- nm[i]
    if (n == "(Intercept)") { term[i] <- "(Intercept)"; level[i] <- "(Intercept)"; next }
    matched <- FALSE
    for (v in vars) {
      if (startsWith(n, v)) {
        lvl <- substring(n, nchar(v) + 1)
        if (lvl %in% xl[[v]]) { term[i] <- v; level[i] <- lvl; matched <- TRUE; break }
      }
    }
    if (!matched) { term[i] <- n; level[i] <- NA_character_ }
  }
  data.frame(term = term, level = level, stringsAsFactors = FALSE)
}

# Empirically standardized probabilities (G-computation) with delta-method CIs.
# For each level L, fix the exposure to L for every row and average predictions over
# cohort covariates: mu_L(beta) = mean_i[invlogit(x_iL' beta)].
# grad = mean_i[invlogit'(x_iL' beta) * x_iL]; Var(mu_L) = grad' V grad, V=vcov(fit).
# Remove aliased coefficients and matching covariance rows/columns with the same
# indices, matching prediction for a rank-deficient fit. Construct CIs on the logit
# scale and back-transform to keep them inside (0,1); probability-scale +/-1.96*SE
# can exceed the bounds. The delta method avoids costly bootstrapping over 27k rows
# and multiple models while providing the intended MLE uncertainty estimate.
std_probs <- function(fit, data, exposure_var) {
  # glm() always sets drop.unused.levels=TRUE internally, so a level with zero observations
  # in `data` will not appear in fit$xlevels even though it is a defined level of the factor.
  # Standardize only to levels the fitted model actually retains (fit$xlevels), not the full
  # pre-fit factor levels — otherwise model.matrix() below would choke on a level glm() never saw.
  lv  <- fit$xlevels[[exposure_var]]
  tt  <- delete.response(terms(fit))
  est <- coef(fit)
  est_idx <- which(!is.na(est))
  V   <- vcov(fit)[est_idx, est_idx, drop = FALSE]
  z975 <- qnorm(0.975)

  rows <- lapply(lv, function(L) {
    nd <- data
    nd[[exposure_var]] <- factor(L, levels = lv)
    X <- model.matrix(tt, data = nd, xlev = fit$xlevels)
    stopifnot("model.matrix columns must match coef(fit) exactly" =
                identical(colnames(X), names(est)))
    Xe  <- X[, est_idx, drop = FALSE]
    eta <- as.vector(Xe %*% est[est_idx])
    p   <- plogis(eta)
    mu  <- mean(p)
    w   <- p * (1 - p)
    grad <- colMeans(w * Xe)
    var_mu <- as.numeric(t(grad) %*% V %*% grad)
    se_mu  <- sqrt(var_mu)
    # Construct CIs on the logit scale and back-transform into (0,1); clamp extreme mu for stability.
    mu_c <- min(max(mu, 1e-10), 1 - 1e-10)
    logit_mu <- log(mu_c / (1 - mu_c))
    se_logit <- se_mu / (mu_c * (1 - mu_c))
    data.frame(level = L, std_prob = mu,
               ci_lower = plogis(logit_mu - z975 * se_logit),
               ci_upper = plogis(logit_mu + z975 * se_logit),
               se = se_mu, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Crude counts, events, and rates per exposure level for comparison with standardized values.
exposure_summary <- function(data, exposure_var, outcome_vec) {
  x <- data[[exposure_var]]
  lv <- levels(x)
  n_tab  <- table(x)[lv]
  ev_tab <- tapply(outcome_vec, x, sum)[lv]
  data.frame(level = lv,
             n = as.integer(n_tab),
             events = as.integer(ifelse(is.na(ev_tab), 0L, ev_tab)),
             crude_rate = as.integer(ifelse(is.na(ev_tab), 0L, ev_tab)) / as.integer(n_tab),
             stringsAsFactors = FALSE)
}

# Per-level counts and events for each model term to diagnose sparse levels.
build_level_counts <- function(term_labels, data, outcome_vec) {
  rows <- lapply(term_labels, function(v) {
    x <- data[[v]]
    if (!is.factor(x)) return(NULL)
    lv <- levels(x)
    n_tab  <- table(x)[lv]
    ev_tab <- tapply(outcome_vec, x, sum)[lv]
    data.frame(covariate = v, level = lv,
               n = as.integer(n_tab),
               events = as.integer(ifelse(is.na(ev_tab), 0L, ev_tab)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Detect levels dropped entirely, separately from aliased (NA) coefficients.
# glm uses drop.unused.levels=TRUE, so levels with zero observations never get a
# design column. In production, Unknown has n=0 for exp_grp/tenure_grp/daytype.
# Record such levels explicitly so their absence from coefficients remains visible.
find_dropped_levels <- function(fit, data, term_labels) {
  rows <- lapply(term_labels, function(v) {
    x <- data[[v]]
    if (!is.factor(x)) return(NULL)
    dropped <- setdiff(levels(x), fit$xlevels[[v]])
    if (length(dropped) == 0) return(NULL)
    data.frame(covariate = v, level = dropped, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# Describe age/sex collinearity for model footnotes, using measured counts rather than constants.
build_aliasing_note <- function(data) {
  age_unk <- data$age_grp2 == "Unknown"
  sex_unk <- data$sex2 == "Unknown"
  n_age <- sum(age_unk); n_sex <- sum(sex_unk)
  n_both <- sum(age_unk & sex_unk)
  n_age_only <- sum(age_unk & !sex_unk)
  n_sex_only <- sum(!age_unk & sex_unk)
  sprintf(paste(
    "Patient age (`age_grp2` = \"Unknown\", n=%s) and sex (`sex2` = \"Unknown\", n=%s) are missing",
    "in exactly the same %s reports in this cohort (age-only missing: %s; sex-only missing: %s).",
    "Their indicator columns are therefore perfectly collinear in Model 2, Model 3, and the Table 4",
    "model, and glm() aliases one of the two to NA (see \"Aliased coefficient(s)\" in each model's",
    "diagnostics for which one). Only one unknown-demographics indicator is estimable in each of",
    "those models; report it as representing \"age and sex both unknown\" jointly, and note the",
    "other as structurally non-identifiable (collinearity, not a data error)."
  ), formatC(n_age, big.mark = ","), formatC(n_sex, big.mark = ","),
     formatC(n_both, big.mark = ","), n_age_only, n_sex_only)
}

# Build a single model fit, coefficient table, standardized probabilities, and diagnostics.
build_model_result <- function(label, formula, outcome_name, data, exposure_var = "gaiyo_f") {
  # glm uses drop.unused.levels=TRUE. A factor with only one observed level makes
  # contr.treatment() fail: contrasts require at least two levels. Catch the error so
  # a degenerate synthetic cohort can finish the pipeline. Production is not expected
  # to trigger this branch; nobs becomes NA and the production nobs==27017 assertion
  # still fails explicitly.
  fit <- tryCatch(
    glm(formula, data = data, family = binomial(link = "logit"),
        model = FALSE, x = FALSE, y = TRUE),
    error = function(e) e
  )

  if (!inherits(fit, "error")) {
    # glm() unconditionally attaches (a) a full copy of the `data` argument as fit$data and
    # (b) the calling environment (main()'s frame, which holds d/d2/co/model_data — tens of MB)
    # on both fit$terms and fit$formula, REGARDLESS of model=FALSE/x=FALSE (this is a documented
    # base-R quirk, not something model=FALSE controls). Neither is used anywhere downstream: we
    # always pass `data`/`newdata` explicitly to model.matrix()/predict() (never relying on the
    # formula's environment or on fit$data), and model_data is cached exactly once at the top
    # level of the cache object. Stripping both cut a 245MB production RDS (verified empirically:
    # a toy case with an unrelated ~10MB object living in the fitting frame shrank from ~10.8MB to
    # ~0.18MB serialized once both were stripped) down to a small fraction of that, without
    # changing any coefficient/prediction/diagnostic — model.matrix() below always resolves
    # variables from the explicitly supplied `data`, never falling back to the terms' environment.
    fit$data <- NULL
    environment(fit$terms)   <- globalenv()
    environment(fit$formula) <- globalenv()
  }

  if (inherits(fit, "error")) {
    diagnostics <- list(
      label = label, formula = paste(deparse(formula), collapse = " "), outcome_name = outcome_name,
      fit_error = conditionMessage(fit),
      nobs = NA_integer_, n_events = NA_integer_, converged = NA, iterations = NA_integer_,
      rank = NA_integer_, ncol_design = NA_integer_, aliased_names = character(0),
      dropped_levels = NULL, min_fitted = NA_real_, max_fitted = NA_real_,
      flagged_coefs = data.frame(coef_name = character(0), estimate = numeric(0), se = numeric(0)),
      level_counts = NULL,
      self_check = list(observed_rate = NA_real_, predicted_rate_at_observed = NA_real_, diff = NA_real_)
    )
    return(list(label = label, fit = NULL, coef_table = data.frame(), std_probs = data.frame(),
                diagnostics = diagnostics))
  }

  outcome_vec <- as.numeric(data[[outcome_name]])

  # Coefficient table: term, level, OR, Wald 95% CI, and p-value using model-based vcov.
  est  <- coef(fit)
  se   <- sqrt(diag(vcov(fit)))
  z975 <- qnorm(0.975)
  tl   <- map_term_level(fit)
  coef_tab <- data.frame(
    coef_name = names(est), term = tl$term, level = tl$level,
    estimate = unname(est), se = unname(se),
    or        = exp(unname(est)),
    ci_lower  = exp(unname(est) - z975 * unname(se)),
    ci_upper  = exp(unname(est) + z975 * unname(se)),
    p_value   = 2 * pnorm(-abs(unname(est) / unname(se))),
    aliased   = is.na(unname(est)),
    stringsAsFactors = FALSE
  )

  # Standardized probabilities (G-computation, delta-method CI) and crude summaries.
  # sp covers only fit$xlevels retained by glm; es covers all data levels, including
  # zero counts. Left-join so non-estimable levels remain visible as NA rather than
  # silently disappearing.
  sp <- std_probs(fit, data, exposure_var)
  es <- exposure_summary(data, exposure_var, outcome_vec)
  std_tab <- merge(es, sp, by = "level", all.x = TRUE, all.y = FALSE)
  ord <- match(levels(data[[exposure_var]]), std_tab$level)
  std_tab <- std_tab[ord, c("level", "n", "events", "crude_rate", "std_prob", "ci_lower", "ci_upper", "se")]
  rownames(std_tab) <- NULL

  # Self-check: mean fitted probability at observed exposures should reproduce the
  # crude event rate within about 1e-6, by the logistic MLE score equation with an intercept.
  observed_rate <- mean(outcome_vec)
  predicted_rate_at_observed <- mean(fitted(fit))
  self_check <- list(observed_rate = observed_rate,
                      predicted_rate_at_observed = predicted_rate_at_observed,
                      diff = predicted_rate_at_observed - observed_rate)

  # Diagnostics.
  aliased_names <- names(est)[is.na(est)]
  flagged_idx <- which(abs(est) > 10 | se > 10)
  flagged <- data.frame(coef_name = names(est)[flagged_idx],
                        estimate = unname(est)[flagged_idx],
                        se = unname(se)[flagged_idx], stringsAsFactors = FALSE)
  term_labels    <- attr(terms(fit), "term.labels")
  level_counts   <- build_level_counts(term_labels, data, outcome_vec)
  dropped_levels <- find_dropped_levels(fit, data, term_labels)

  diagnostics <- list(
    label = label,
    formula = paste(deparse(formula), collapse = " "),
    outcome_name = outcome_name,
    nobs = nobs(fit),
    n_events = sum(outcome_vec),
    converged = isTRUE(fit$converged),
    iterations = fit$iter,
    rank = fit$rank,
    ncol_design = length(est),
    aliased_names = aliased_names,
    dropped_levels = dropped_levels,
    min_fitted = min(fitted(fit)),
    max_fitted = max(fitted(fit)),
    flagged_coefs = flagged,
    level_counts = level_counts,
    self_check = self_check
  )

  list(label = label, fit = fit, coef_table = coef_tab, std_probs = std_tab, diagnostics = diagnostics)
}

# Assemble the diagnostic Markdown, including source fingerprints at the end.
render_diagnostics_md <- function(models, aliasing_note, prod, fingerprint) {
  f_n <- function(x) formatC(x, big.mark = ",", format = "d")
  lines <- c(
    "# Production model diagnostics — nursing_incidents (`fit_models.R`)",
    "",
    sprintf("Run mode: **%s**. Generated %s.",
            if (prod) "production r19 (`data/safemaster_r19_text.rds`)"
            else "synthetic 100-row (development smoke test; values not meaningful)",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "Written before any hard assertions run (see bottom of `fit_models.R`), so a failed",
    "assertion is still diagnosable from this file's content.",
    ""
  )
  empty_or_null <- function(x) is.null(x) || nrow(x) == 0

  for (nm in names(models)) {
    mm <- models[[nm]]; dg <- mm$diagnostics

    if (!is.null(dg$fit_error)) {
      # Synthetic data may be too sparse to fit. This is unexpected in production:
      # nobs=NA makes the subsequent production nobs==27017 assertion fail explicitly.
      lines <- c(lines,
        sprintf("## %s", dg$label), "",
        sprintf("- Formula: `%s`", dg$formula),
        "- **FIT FAILED** — glm() raised an error for this model/data combination:",
        sprintf("  > %s", dg$fit_error),
        "  (Expected only in degenerate synthetic/dev-dummy smoke tests, where some covariate",
        "  collapses to a single observed level; production levels are all populated per",
        "  `output/prod_checkpoints.md`'s sparse-level check. If this occurs in a production run,",
        "  it is a real regression — nobs is NA and the stopifnot(nobs == 27017) assertion below",
        "  will fail loud.)",
        "", "---", "")
      next
    }

    lines <- c(lines,
      sprintf("## %s", dg$label),
      "",
      sprintf("- Formula: `%s`", dg$formula),
      sprintf("- nobs: %s (expected 27,017 in production)", f_n(dg$nobs)),
      sprintf("- Events (`%s`): %s", dg$outcome_name, f_n(dg$n_events)),
      sprintf("- Converged: %s (IRLS iterations: %s)", dg$converged, dg$iterations),
      sprintf("- Design matrix rank: %d / %d columns", dg$rank, dg$ncol_design),
      sprintf("- Aliased coefficient(s) (column exists, coefficient = NA; see age/sex note below): %s",
              if (length(dg$aliased_names)) paste(dg$aliased_names, collapse = ", ") else "none"),
      sprintf("- Fitted probability range: [%.6f, %.6f]", dg$min_fitted, dg$max_fitted),
      ""
    )

    if (empty_or_null(dg$dropped_levels)) {
      lines <- c(lines,
        "### Levels dropped entirely (zero observations; glm() removes the column before fitting)",
        "", "- none", "")
    } else {
      lines <- c(lines,
        "### Levels dropped entirely (zero observations; glm() removes the column before fitting)",
        "",
        "This is distinct from \"aliased\": an aliased coefficient's column exists but is NA;",
        "a dropped level never gets a column at all because no report has that combination.",
        "",
        "| covariate | level |", "|---|---|")
      dl <- dg$dropped_levels
      for (i in seq_len(nrow(dl))) {
        lines <- c(lines, sprintf("| %s | %s |", dl$covariate[i], dl$level[i]))
      }
      lines <- c(lines, "")
    }

    lines <- c(lines,
      "### Standardized-probability self-check (predictions at observed exposure values)",
      "",
      sprintf("- Observed event rate: %.8f", dg$self_check$observed_rate),
      sprintf("- Mean fitted probability at observed covariates: %.8f", dg$self_check$predicted_rate_at_observed),
      sprintf("- Difference: %.2e (expected ~1e-6 or smaller; property of the logistic MLE with an intercept)",
              dg$self_check$diff),
      ""
    )
    if (nrow(dg$flagged_coefs) == 0) {
      lines <- c(lines, "### Coefficients with |estimate| > 10 or SE > 10", "", "- none", "")
    } else {
      lines <- c(lines,
        "### Coefficients with |estimate| > 10 or SE > 10 (possible separation / sparse level)", "",
        "| coefficient | estimate | SE |", "|---|---:|---:|")
      for (i in seq_len(nrow(dg$flagged_coefs))) {
        r <- dg$flagged_coefs[i, ]
        lines <- c(lines, sprintf("| %s | %.3f | %.3f |", r$coef_name, r$estimate, r$se))
      }
      lines <- c(lines, "")
    }
    lines <- c(lines, "### Per-level event counts (model terms)", "",
               "| covariate | level | n | events | event % |", "|---|---|---:|---:|---:|")
    lc <- dg$level_counts
    if (!empty_or_null(lc)) {
      for (i in seq_len(nrow(lc))) {
        r <- lc[i, ]
        pct <- if (r$n == 0) 0 else 100 * r$events / r$n
        lines <- c(lines, sprintf("| %s | %s | %s | %s | %.1f |",
                                  r$covariate, r$level, f_n(r$n), f_n(r$events), pct))
      }
    }
    lines <- c(lines, "",
               sprintf("### Standardized probabilities (empirical G-computation, focal exposure `gaiyo_f`, outcome `%s`)",
                       dg$outcome_name),
               "",
               "| level | n | crude events | crude rate % | standardized prob % | 95% CI (delta method) |",
               "|---|---:|---:|---:|---:|---|")
    sp <- mm$std_probs
    if (!empty_or_null(sp)) {
      for (i in seq_len(nrow(sp))) {
        r <- sp[i, ]
        lines <- c(lines, sprintf("| %s | %s | %s | %.1f | %.1f | [%.1f, %.1f] |",
                                  r$level, f_n(r$n), f_n(r$events),
                                  100 * r$crude_rate, 100 * r$std_prob,
                                  100 * r$ci_lower, 100 * r$ci_upper))
      }
    }
    lines <- c(lines, "", "---", "")
  }

  lines <- c(lines,
    "## Age/sex aliasing note (applies to Model 2, Model 3, and the Table 4 model)", "",
    aliasing_note, "", "---", "")

  lines <- c(lines, "## Fingerprint", "",
    sprintf("- `derive_cohort.R` md5: %s", fingerprint$derive_cohort_md5),
    sprintf("- `fit_models.R` md5: %s", fingerprint$fit_models_md5),
    sprintf("- N = %s, n_severe = %s, n_severe_a = %s",
            f_n(fingerprint$N), f_n(fingerprint$n_severe), f_n(fingerprint$n_severe_a)),
    sprintf("- R version: %s", fingerprint$r_version),
    sprintf("- Package versions: %s",
            paste(names(fingerprint$package_versions), fingerprint$package_versions,
                  sep = " ", collapse = "; ")),
    sprintf("- Fitted at: %s", fingerprint$fitted_at))
  lines
}

# main(): derive data, recode for models, fit four models, write diagnostics, assert, save RDS.
main <- function(synth = ("--synth" %in% commandArgs(trailingOnly = TRUE))) {
  root  <- find_root()
  paths <- project_paths(root)
  prod  <- !synth
  source(paths$derive, local = TRUE)   # Obtain co, d2, N, n_severe, n_severe_a, PROJ, OUTDIR, PREFIX

  # Model-specific recoding.
  model_data <- co %>%
    mutate(
      work_shift_m = factor(case_when(
        work_shift %in% c("Three-shift", "Four-shift") ~ "Three-/four-shift",
        TRUE ~ as.character(work_shift)
      ), levels = c("Two-shift", "Three-/four-shift", "No shift system",
                    "Unknown (code contamination)", "Unknown")),
      # Treat reporting year as a factor because severe-outcome rates are non-monotonic.
      # Define all 2013-2024 levels so relevel(ref="2013") works even in sparse synthetic data.
      year_f = factor(as.character(year), levels = as.character(2013:2024))
    )

  vuln_vars <- sort(grep("^vuln_", names(model_data), value = TRUE))
  stopifnot("expected exactly 14 vuln_* covariate columns from derive_cohort.R" = length(vuln_vars) == 14)
  fac_vars <- c("fac_behavior", "fac_human", "fac_env", "fac_other")

  # Set model reference levels here, retaining the derivation-level order.
  model_data <- model_data %>%
    mutate(
      gaiyo_f      = relevel(gaiyo_f, ref = "Care/ADL support"),
      age_grp2     = relevel(age_grp2, ref = "Adult (20-69)"),
      sex2         = relevel(sex2, ref = "Male"),
      exp_grp      = relevel(exp_grp, ref = ">=11 years"),
      tenure_grp   = relevel(tenure_grp, ref = ">=6 years"),
      work_shift_m = relevel(work_shift_m, ref = "Two-shift"),
      night_grp    = relevel(night_grp, ref = "0"),
      wkhours_grp  = relevel(wkhours_grp, ref = "<=40"),
      setting      = relevel(setting, ref = "Ward"),
      time_shift   = relevel(time_shift, ref = "Day (08:00-15:59)"),
      daytype      = relevel(daytype, ref = "Weekday"),
      year_f       = relevel(year_f, ref = "2013")
    )
  for (v in c(vuln_vars, fac_vars)) model_data[[v]] <- relevel(model_data[[v]], ref = "No")

  # Prespecified model formulas; gaiyo_f is always the focal exposure.
  base_covariates <- c("age_grp2", "sex2", vuln_vars, "exp_grp", "tenure_grp",
                        "work_shift_m", "night_grp", "wkhours_grp", "setting",
                        "time_shift", "daytype", "year_f")

  f1 <- as.formula("severe ~ gaiyo_f")
  f2 <- reformulate(c("gaiyo_f", base_covariates), response = "severe")
  f3 <- reformulate(c("gaiyo_f", base_covariates, fac_vars), response = "severe")
  f4 <- reformulate(c("gaiyo_f", base_covariates), response = "severe_a")

  message("[fit_models] fitting Model 1 ...")
  m1 <- build_model_result("Model 1: severe ~ incident category (gaiyo_f)", f1, "severe", model_data)
  message("[fit_models] fitting Model 2 ...")
  m2 <- build_model_result(
    "Model 2: Model 1 + demographics, patient state (14 vuln_ flags), experience, shift, timing",
    f2, "severe", model_data)
  message("[fit_models] fitting Model 3 (exploratory) ...")
  m3 <- build_model_result(
    "Model 3 (exploratory): Model 2 + contributing-factor groups (fac_behavior/human/env/other)",
    f3, "severe", model_data)
  message("[fit_models] fitting Table 4 model ...")
  m4 <- build_model_result(
    "Table 4 model: Model 2 right-hand side, outcome = severe_a (secondary)",
    f4, "severe_a", model_data)

  models <- list(model1 = m1, model2 = m2, model3 = m3, table4 = m4)
  aliasing_note <- build_aliasing_note(model_data)

  # Fingerprint for detecting stale caches.
  current_hashes <- compute_source_hashes(root)
  all_vars <- unique(unlist(lapply(list(f1, f2, f3, f4), function(f) attr(terms(f), "term.labels"))))
  reference_levels <- setNames(lapply(all_vars, function(v) levels(model_data[[v]])[1]), all_vars)
  fingerprint <- list(
    fitted_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    derive_cohort_md5 = current_hashes$derive_cohort_md5,
    fit_models_md5    = current_hashes$fit_models_md5,
    N = N, n_severe = n_severe, n_severe_a = n_severe_a,
    formulas = list(
      model1 = paste(deparse(f1), collapse = " "),
      model2 = paste(deparse(f2), collapse = " "),
      model3 = paste(deparse(f3), collapse = " "),
      table4 = paste(deparse(f4), collapse = " ")
    ),
    reference_levels = reference_levels,
    r_version = R.version.string,
    package_versions = c(
      stats = as.character(utils::packageVersion("stats")),
      dplyr = as.character(utils::packageVersion("dplyr"))
    ),
    prod = prod
  )

  # Write diagnostic Markdown before assertions so failures can be investigated.
  dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
  diag_path <- file.path(OUTDIR, paste0(PREFIX, "_model_diagnostics.md"))
  diag_lines <- render_diagnostics_md(models, aliasing_note, prod, fingerprint)
  con <- file(diag_path, open = "w", encoding = "UTF-8")
  writeLines(diag_lines, con)
  close(con)
  message(sprintf("[fit_models] wrote %s", diag_path))

  # Production assertions: synthetic cohorts are too small to have 27,017 observations.
  if (prod) {
    stopifnot("Model 1: nobs must equal 27017 in production" = m1$diagnostics$nobs == 27017L)
    stopifnot("Model 2: nobs must equal 27017 in production" = m2$diagnostics$nobs == 27017L)
    stopifnot("Model 3: nobs must equal 27017 in production" = m3$diagnostics$nobs == 27017L)
    stopifnot("Table 4 model: nobs must equal 27017 in production" = m4$diagnostics$nobs == 27017L)
  }

  # Save the RDS cache only after assertions pass.
  # Drop the glm fit object before serialization. coef_table/std_probs/diagnostics
  # already contain the needed results. After removing fit$data and the calling
  # environment, predict(fit, newdata) may resolve variables differently through
  # terms/environment and cannot be assumed to match the original model matrix.
  # Retain fit only in memory during this main() call through diagnostic rendering;
  # do not leave an apparently usable but unsafe prediction object in the cache.
  models_for_cache <- lapply(models, function(m) { m$fit <- NULL; m })
  cache <- list(models = models_for_cache, model_data = model_data,
                aliasing_note = aliasing_note, fingerprint = fingerprint, prod = prod)
  rds_path <- file.path(OUTDIR, paste0(PREFIX, "_models.rds"))
  saveRDS(cache, rds_path)
  message(sprintf("[fit_models] wrote %s", rds_path))

  invisible(cache)
}

# load_models(): load the cache after verifying source fingerprints.
# Stop with STALE if derive_cohort.R or fit_models.R has changed (md5 mismatch).
# Use this loader for downstream results rather than fitting another model.
load_models <- function(prod = TRUE, root = find_root()) {
  paths  <- project_paths(root)
  prefix <- if (isTRUE(prod)) "prod" else "synth"
  rds_path <- file.path(paths$outdir, paste0(prefix, "_models.rds"))

  if (!file.exists(rds_path)) {
    stop(sprintf(paste0(
      "[fit_models] %s not found.\n",
      "Run: Rscript projects/nursing_incidents/analysis/fit_models.R%s\n",
      "before knitting report.Rmd."),
      rds_path, if (isTRUE(prod)) "" else " --synth"), call. = FALSE)
  }

  cached  <- readRDS(rds_path)
  current <- compute_source_hashes(root)
  stale <- !identical(cached$fingerprint$derive_cohort_md5, current$derive_cohort_md5) ||
           !identical(cached$fingerprint$fit_models_md5, current$fit_models_md5)
  if (stale) {
    stop(sprintf(paste0(
      "[fit_models] Cached models at %s are STALE: derive_cohort.R and/or fit_models.R have ",
      "changed since this cache was written (fitted_at=%s). Re-run:\n",
      "  Rscript projects/nursing_incidents/analysis/fit_models.R%s\n",
      "before knitting report.Rmd."),
      rds_path, cached$fingerprint$fitted_at, if (isTRUE(prod)) "" else " --synth"), call. = FALSE)
  }
  cached
}

# Direct script execution has sys.nframe()==0L and runs main(). source() adds a
# stack frame, so it loads definitions without fitting. This avoids caller-managed
# global flags that could accidentally trigger production fits if omitted.
if (sys.nframe() == 0L) {
  invisible(main())
}
