# fit_sensitivity.R — fit and cache nursing incident sensitivity analyses
#
# Run nine prespecified analyses: first-staff-slot restriction, single-staff restriction,
# broad professions, age 60+ threshold, severity lower/upper/exclusion bounds,
# complete-case analysis, and multiple imputation. Also describe the 909 reports
# excluded for unknown accident severity. Cache source fingerprints, standardized
# probabilities, and explicit diagnostics, and write a compact Markdown report.
#
# main(synth=...) wraps execution; only the default argument reads "--synth" from
# commandArgs(). The sys.nframe() guard lets source() load helpers and
# load_sensitivity() without rerunning all analyses or accidentally selecting
# production mode from the command line.
#
# Run from the repository root:
#   Rscript projects/nursing_incidents/analysis/fit_sensitivity.R
#   Rscript projects/nursing_incidents/analysis/fit_sensitivity.R --synth
# Outputs in projects/nursing_incidents/output/ (prod_ or synth_ prefix):
#   sensitivity.rds, sensitivity.md, mice_cache.rds (intermediate mids cache).
# Synthetic data are for pipeline checks only.
#
# For readability, report each analysis change, N/events, gaiyo_f odds ratios with
# 95% CIs and standardized probabilities, one comparison with primary Model 2,
# and diagnostics (nobs/events/convergence/aliasing/dropped levels). Avoid full
# 64-row coefficient tables for every analysis, which obscure comparisons and
# encourage selective reporting.
#
# Load definitions and cached results without fitting:
#   source("fit_sensitivity.R")
#   sens_cache <- load_sensitivity(prod = params$prod)
# Results: s12_1/s12_2/s12_3/s12_4/outcome_lower/outcome_upper/outcome_exclusion/
# complete_case/mi/descriptive_909; fingerprint records provenance. The loader
# stops if derive_cohort.R, fit_models.R, or fit_sensitivity.R has changed.
#
# Multiple imputation (mice, m=20/maxit=10) is expensive; cache mids separately
# with a fingerprint and reuse it when the fingerprint matches. Standardized
# probabilities reuse the delta-method std_probs() helper. Synthetic subsets
# may be empty; run_step() catches each error so other analyses and reporting
# can continue. Such errors are unexpected in production.

suppressPackageStartupMessages({
  library(dplyr)
  library(mice)
})

# Resolve the root using .safemaster-root. Define path and fingerprint helpers at
# top level so they are available after source(), without calling main().
find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}

sensitivity_paths <- function(root) {
  proj <- file.path(root, "projects", "nursing_incidents")
  list(
    proj   = proj,
    outdir = file.path(proj, "output"),
    derive = file.path(proj, "analysis", "derive_cohort.R"),
    fit    = file.path(proj, "analysis", "fit_models.R"),
    sens   = file.path(proj, "analysis", "fit_sensitivity.R")
  )
}

# Normalize CRLF to LF before hashing so line-ending changes alone do not mark
# caches stale. This helper is also needed outside main(), while fit_models.R is
# sourced locally inside main(), so keep the same implementation here.
script_md5 <- function(path) {
  raw <- readBin(path, what = "raw", n = file.info(path)$size)
  raw <- raw[raw != as.raw(13L)]
  tf <- tempfile(fileext = ".R")
  on.exit(unlink(tf), add = TRUE)
  writeBin(raw, tf)
  unname(tools::md5sum(tf))
}

compute_sensitivity_hashes <- function(root = find_root()) {
  p <- sensitivity_paths(root)
  list(
    derive_cohort_md5   = script_md5(p$derive),
    fit_models_md5      = script_md5(p$fit),
    fit_sensitivity_md5 = script_md5(p$sens)
  )
}

f_n <- function(x) formatC(x, big.mark = ",", format = "d")

# Top-level helpers must receive main() state (such as vuln_vars and m2_primary)
# explicitly: their enclosing environment is the source environment, not main()'s
# execution frame, so they cannot see its locals. In contrast, fit_sens() depends
# on build_model_result(), sourced locally inside main(). Define that wrapper
# inside main() as well so lexical scoping can resolve the model helper.

# Use the Model 2 covariate structure. staff_suffix="_w" selects broad-cohort staff
# variables; age_var="age_grp60" selects the 60+ threshold. Keep other terms and
# ordering identical to fit_models.R. Receive measured vuln_vars explicitly.
base_covariates <- function(vuln_vars, age_var = "age_grp2", staff_suffix = "") {
  c(age_var, "sex2", vuln_vars,
    paste0("exp_grp", staff_suffix), paste0("tenure_grp", staff_suffix),
    paste0("work_shift_m", staff_suffix),
    paste0("night_grp", staff_suffix), paste0("wkhours_grp", staff_suffix),
    "setting", "time_shift", "daytype", "year_f")
}

# Reproduce model-only shift/year recoding and reference levels for any cohort
# subset and staff suffix (""=nurse attribution; "_w"=broad professions). Keep fixed
# cutpoints and level names identical to fit_models.R. Pass vuln_vars explicitly
# because the top-level helper cannot resolve main()'s locals.
prep_sensitivity_data <- function(df, vuln_vars, age_var = "age_grp2", staff_suffix = "") {
  ws_col   <- paste0("work_shift", staff_suffix)
  ws_m_col <- paste0("work_shift_m", staff_suffix)
  if (!ws_m_col %in% names(df)) {
    df[[ws_m_col]] <- factor(case_when(
      df[[ws_col]] %in% c("Three-shift", "Four-shift") ~ "Three-/four-shift",
      TRUE ~ as.character(df[[ws_col]])
    ), levels = c("Two-shift", "Three-/four-shift", "No shift system",
                  "Unknown (code contamination)", "Unknown"))
  }
  if (!"year_f" %in% names(df) || !is.factor(df$year_f)) {
    df$year_f <- factor(as.character(df$year), levels = as.character(2013:2024))
  }

  refs <- list(gaiyo_f = "Care/ADL support", sex2 = "Male", setting = "Ward",
               time_shift = "Day (08:00-15:59)", daytype = "Weekday", year_f = "2013")
  refs[[age_var]] <- if (age_var == "age_grp60") "Adult (20-59)" else "Adult (20-69)"
  refs[[paste0("exp_grp", staff_suffix)]]     <- ">=11 years"
  refs[[paste0("tenure_grp", staff_suffix)]]  <- ">=6 years"
  refs[[ws_m_col]]                             <- "Two-shift"
  refs[[paste0("night_grp", staff_suffix)]]   <- "0"
  refs[[paste0("wkhours_grp", staff_suffix)]] <- "<=40"
  for (nm in names(refs)) {
    if (nm %in% names(df) && is.factor(df[[nm]]) && refs[[nm]] %in% levels(df[[nm]])) {
      if (levels(df[[nm]])[1] != refs[[nm]]) df[[nm]] <- relevel(df[[nm]], ref = refs[[nm]])
    }
  }
  for (v in vuln_vars) if (levels(df[[v]])[1] != "No") df[[v]] <- relevel(df[[v]], ref = "No")
  df
}

# Catch each step separately: synthetic sensitivity subsets may be empty, and
# one failure should not prevent other analyses or reporting. A production failure
# is unexpected.
run_step <- function(label, fn) {
  tryCatch(list(ok = TRUE, value = fn()), error = function(e) {
    message(sprintf("[fit_sensitivity] step '%s' failed (expected only in degenerate synthetic mode): %s",
                     label, conditionMessage(e)))
    list(ok = FALSE, error = conditionMessage(e))
  })
}

# Compact table of focal-exposure ORs, 95% CIs, and standardized probabilities,
# including reference levels. Use the input gaiyo_f factor order, since fit objects
# are deliberately removed from the results.
render_focal_table <- function(mm, data) {
  lv <- levels(data$gaiyo_f)
  ct <- mm$coef_table[mm$coef_table$term == "gaiyo_f", ]
  sp <- mm$std_probs
  lines <- c("| level | n | events | OR (95% CI) | standardized probability % (95% CI) |",
             "|---|---:|---:|---|---|")
  for (L in lv) {
    row_sp <- sp[sp$level == L, ]
    n_L  <- if (nrow(row_sp) == 1) row_sp$n else NA_integer_
    ev_L <- if (nrow(row_sp) == 1) row_sp$events else NA_integer_
    sp_str <- if (nrow(row_sp) == 1 && !is.na(row_sp$std_prob))
      sprintf("%.1f (%.1f, %.1f)", 100 * row_sp$std_prob, 100 * row_sp$ci_lower, 100 * row_sp$ci_upper)
    else "not estimable (level dropped or zero obs)"
    row_ct <- ct[ct$level == L, ]
    or_str <- if (nrow(row_ct) == 0) {
      if (identical(L, lv[1])) "1.00 (Ref)" else "not in model (level absent from this fit)"
    } else if (nrow(row_ct) == 1 && isTRUE(row_ct$aliased)) "NA (aliased -- see diagnostics)"
    else sprintf("%.2f (%.2f, %.2f)", row_ct$or, row_ct$ci_lower, row_ct$ci_upper)
    lines <- c(lines, sprintf("| %s | %s | %s | %s | %s |",
               L, if (is.na(n_L)) "-" else f_n(n_L), if (is.na(ev_L)) "-" else f_n(ev_L),
               or_str, sp_str))
  }
  lines
}

# One-line diagnostics: nobs/events/convergence/aliased coefficients/dropped levels.
render_diag_line <- function(mm) {
  dg <- mm$diagnostics
  if (!is.null(dg$fit_error)) return(sprintf("**FIT FAILED**: %s", dg$fit_error))
  dl <- dg$dropped_levels
  dl_str <- if (is.null(dl) || nrow(dl) == 0) "none" else
    paste(sprintf("%s=%s", dl$covariate, dl$level), collapse = "; ")
  al_str <- if (length(dg$aliased_names) == 0) "none" else paste(dg$aliased_names, collapse = ", ")
  sprintf("nobs=%s; events=%s; converged=%s (IRLS iter=%s); aliased coef=%s; dropped levels=%s",
          f_n(dg$nobs), f_n(dg$n_events), dg$converged, dg$iterations, al_str, dl_str)
}

# Compare gaiyo_f log-ORs with primary Model 2 and report the largest numerical
# shift for a reproducible comparison. Pass primary_ct explicitly: m2_primary is
# local to main(), so this top-level function cannot resolve it by lexical scope.
compare_to_primary_line <- function(mm, primary_ct) {
  if (!is.null(mm$diagnostics$fit_error) || !("term" %in% names(mm$coef_table)))
    return("Not comparable to primary Model 2: this sensitivity's fit failed (see diagnostics above).")
  g  <- mm$coef_table[mm$coef_table$term == "gaiyo_f", c("level", "estimate", "or")]
  pg <- primary_ct[primary_ct$term == "gaiyo_f", c("level", "estimate", "or")]
  merged <- merge(g, pg, by = "level", suffixes = c("_sens", "_primary"))
  if (nrow(merged) == 0) return("No overlapping non-reference gaiyo_f levels to compare against primary Model 2.")
  d_logor <- abs(merged$estimate_sens - merged$estimate_primary)
  i <- which.max(d_logor)
  sprintf(paste("Vs. primary Model 2: largest gaiyo_f log-OR shift = %.3f at level \"%s\"",
                "(sensitivity OR %.2f vs primary OR %.2f); %d/%d non-reference levels comparable."),
          d_logor[i], merged$level[i], merged$or_sens[i], merged$or_primary[i], nrow(merged), nrow(pg))
}

# Table 2-style summary: severe-outcome proportions by an arbitrary categorical variable.
severity_by <- function(df, var, outcome = "severe") {
  x <- df[[var]]; y <- as.integer(df[[outcome]])
  lv <- levels(x)
  lines <- c(sprintf("| %s | n | severe events | severe %% |", var), "|---|---:|---:|---:|")
  for (L in lv) {
    sel <- !is.na(x) & x == L
    n_L <- sum(sel); ev_L <- sum(y[sel])
    lines <- c(lines, sprintf("| %s | %s | %s | %.1f |", L, f_n(n_L), f_n(ev_L),
                               if (n_L == 0) 0 else 100 * ev_L / n_L))
  }
  lines
}

# Two-group comparison (included/excluded): counts and percentages per level.
# Use factor-level order, or sorted values for numeric variables such as report year.
compare_levels_table <- function(included, excluded, var, label = var) {
  xi <- included[[var]]; xe <- excluded[[var]]
  lv <- if (is.factor(xi)) levels(xi) else as.character(sort(unique(c(xi, xe))))
  li <- table(factor(as.character(xi), levels = lv))
  le <- table(factor(as.character(xe), levels = lv))
  ni <- length(xi); ne <- length(xe)
  lines <- c(sprintf("**%s**", label), "",
             "| level | included n (%) | excluded n (%) |", "|---|---:|---:|")
  for (L in lv) {
    ci <- unname(li[L]); ce <- unname(le[L])
    lines <- c(lines, sprintf("| %s | %s (%.1f) | %s (%.1f) |",
               L, f_n(ci), 100 * ci / ni, f_n(ce), 100 * ce / ne))
  }
  c(lines, "")
}

# Assemble one sensitivity-analysis Markdown section. Pass primary_ct explicitly
# because this helper cannot resolve m2_primary in main()'s local frame.
render_section <- function(header, note, step, primary_ct, table2_label = NULL,
                            extra_before = NULL, extra_after = NULL) {
  out <- c(sprintf("## %s", header), "", note, "")
  if (!is.null(extra_before)) out <- c(out, extra_before, "")
  if (!isTRUE(step$ok)) {
    return(c(out, sprintf("**SKIPPED** (error, expected only in degenerate synthetic mode): %s", step$error), "", "---", ""))
  }
  v <- step$value
  out <- c(out,
    sprintf("- N = %s, events = %s", f_n(v$n), f_n(sum(as.integer(v$data[[v$mm$diagnostics$outcome_name]])))),
    sprintf("- Diagnostics: %s", render_diag_line(v$mm)),
    sprintf("- %s", compare_to_primary_line(v$mm, primary_ct)),
    "")
  out <- c(out, render_focal_table(v$mm, v$data), "")
  if (!is.null(table2_label) && !is.null(v[[table2_label]])) {
    out <- c(out, sprintf("### Table 2 recompute: severity by `%s`", if (table2_label == "table_age") "age_grp60" else "gaiyo_f"),
             "", v[[table2_label]], "")
  }
  if (!is.null(extra_after)) out <- c(out, extra_after, "")
  c(out, "---", "")
}

# main(): load derivations/model helpers, check primary cache, run nine analyses,
# and write Markdown/RDS. Only the default synth argument reads commandArgs();
# the execution guard prevents source() from running main().
main <- function(synth = ("--synth" %in% commandArgs(trailingOnly = TRUE))) {
  root  <- find_root()
  paths <- sensitivity_paths(root)
  prod  <- !synth

  # Source model helpers and derivations locally in main() to contain their state.
  # source() adds stack frames, so the model script's execution guard does not run
  # its main(). build_model_result() is then visible only in this local frame;
  # nest fit_sens() here so lexical scope can resolve it. Define prod before
  # sourcing derivations because they require that logical value.
  source(paths$fit, local = TRUE)
  source(paths$derive, local = TRUE)

  # Drop fit immediately after computing results. A glm stripped of fit$data and
  # its calling environment is unsafe for predict(fit, newdata), so do not cache it.
  # coef_table/std_probs/diagnostics are already computed and remain available.
  fit_sens <- function(label, formula, outcome_name, data, exposure_var = "gaiyo_f") {
    mm <- build_model_result(label, formula, outcome_name, data, exposure_var)
    mm$fit <- NULL
    mm
  }

  message(sprintf("[fit_sensitivity] loaded derive_cohort.R (N=%s, n_severe=%s) and fit_models.R helpers",
                  format(N, big.mark = ","), format(n_severe, big.mark = ",")))

  # Primary Model 2 cache supplies comparisons and data for severity bounds,
  # exclusion, and complete-case analysis. load_models() stops on stale source
  # fingerprints; rerun fit_models.R after changes before running sensitivity analyses.
  models_cache       <- load_models(prod = prod, root = root)
  m2_primary         <- models_cache$models$model2
  primary_model_data <- models_cache$model_data

  vuln_vars <- sort(grep("^vuln_", names(co), value = TRUE))
  stopifnot("expected exactly 14 vuln_* covariate columns from derive_cohort.R" = length(vuln_vars) == 14)

  # First staff slot restriction: staff member in slot 1 is a nurse.
  step_s1 <- run_step("SS12-1 (nurse_slot1)", function() {
    data_s1 <- co %>% filter(nurse_slot1) %>% prep_sensitivity_data(vuln_vars = vuln_vars)
    f_s1  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars)), response = "severe")
    mm_s1 <- fit_sens("SS12-1: party-slot-1 restriction (nurse_slot1)", f_s1, "severe", data_s1)
    list(data = data_s1, mm = mm_s1, n = nrow(data_s1), table2 = severity_by(data_s1, "gaiyo_f"))
  })
  if (prod && isTRUE(step_s1$ok))
    stopifnot("First-slot nurse restriction (nurse_slot1): N must equal 25095 in production" = step_s1$value$n == 25095L)

  # Single recorded staff member (a nurse), with a supplementary comparison table.
  step_s2 <- run_step("SS12-2 (single_staff_nurse)", function() {
    data_s2_incl <- co %>% filter(single_staff_nurse) %>% prep_sensitivity_data(vuln_vars = vuln_vars)
    data_s2_excl <- co %>% filter(!single_staff_nurse)
    f_s2  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars)), response = "severe")
    mm_s2 <- fit_sens("SS12-2: single recorded staff member (single_staff_nurse)", f_s2, "severe", data_s2_incl)
    supp <- unlist(lapply(
      list(c("gaiyo_f", "incident category (gaiyo_f)"),
           c("basho_f", "occurrence scene (basho_f)"),
           c("jiko_f", "accident-degree category (jiko_f)")),
      function(p) compare_levels_table(data_s2_incl, data_s2_excl, p[1], p[2])))
    list(data = data_s2_incl, mm = mm_s2, n = nrow(data_s2_incl),
         n_excluded = nrow(data_s2_excl), supplementary = supp)
  })
  if (prod && isTRUE(step_s2$ok))
    stopifnot("Single-staff nurse restriction (single_staff_nurse): N must equal 22673 in production" = step_s2$value$n == 22673L)

  # Broad professions: nurses, associate nurses, and midwives with broad-cohort staff attribution.
  step_s3 <- run_step("SS12-3 (cohort_wide)", function() {
    co_wide <- d2 %>% filter(cohort_wide, outcome_ok)
    data_s3 <- co_wide %>% prep_sensitivity_data(vuln_vars = vuln_vars, staff_suffix = "_w")
    f_s3  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars, staff_suffix = "_w")), response = "severe")
    mm_s3 <- fit_sens("SS12-3: widened professions (cohort_wide = nurse + associate nurse + midwife)",
                       f_s3, "severe", data_s3)

    # Verify attribution for wide_only reports using occ/first_wide_idx: the selected
    # staff member must be an associate nurse (3) or midwife (13), since no nurse is present.
    idx_wo <- which(d2$wide_only)
    picked_code <- vapply(idx_wo, function(r) occ[[first_wide_idx[r]]][r], character(1))
    n_wide_only_full <- length(idx_wo)
    n_nonnurse_pick  <- sum(picked_code %in% c("3", "13"))

    list(data = data_s3, mm = mm_s3, n = nrow(data_s3),
         n_wide_only_in_analysis_set = sum(co_wide$wide_only),
         n_wide_only_full_cohort = n_wide_only_full,
         n_nonnurse_pick = n_nonnurse_pick,
         table2 = severity_by(data_s3, "gaiyo_f"))
  })

  # Older-adult threshold at 60+: replace age_grp2 with age_grp60.
  step_s4 <- run_step("SS12-4 (age_grp60)", function() {
    data_s4 <- co %>% prep_sensitivity_data(vuln_vars = vuln_vars, age_var = "age_grp60")
    f_s4  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars, age_var = "age_grp60")), response = "severe")
    mm_s4 <- fit_sens("SS12-4: older-adult boundary at 60+ (age_grp60 replaces age_grp2)",
                       f_s4, "severe", data_s4)
    list(data = data_s4, mm = mm_s4, n = nrow(data_s4), table_age = severity_by(data_s4, "age_grp60"))
  })

  # Severity bounds: lower (=primary Model 2), upper (severe_upper), and exclusion of sev_ambiguous.
  step_lower <- list(ok = TRUE, value = list(data = primary_model_data, mm = m2_primary, n = N))

  step_upper <- run_step("outcome upper bound", function() {
    f_up  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars)), response = "severe_upper")
    mm_up <- fit_sens("Outcome-ascertainment upper bound (severe_upper: sev_ambiguous counted as severe)",
                       f_up, "severe_upper", primary_model_data)
    list(data = primary_model_data, mm = mm_up, n = nrow(primary_model_data))
  })

  step_excl <- run_step("outcome exclusion (drop sev_ambiguous)", function() {
    data_ex <- primary_model_data %>% filter(!sev_ambiguous)
    f_ex  <- reformulate(c("gaiyo_f", base_covariates(vuln_vars)), response = "severe")
    mm_ex <- fit_sens("Outcome-ascertainment exclusion (drop sev_ambiguous reports entirely)",
                       f_ex, "severe", data_ex)
    list(data = data_ex, mm = mm_ex, n = nrow(data_ex))
  })
  if (prod && isTRUE(step_excl$ok))
    stopifnot("Outcome-ascertainment exclusion: N must equal 25487 in production" = step_excl$value$n == 25487L)

  # Complete-case analysis: exclude reports with an Unknown level on any Model 2 covariate.
  step_cc <- run_step("complete-case", function() {
    model2_covars <- base_covariates(vuln_vars)
    unknown_mask <- Reduce(`|`, lapply(model2_covars, function(v) {
      x <- primary_model_data[[v]]
      if (is.factor(x)) ifelse(is.na(x), FALSE, x == "Unknown") else rep(FALSE, nrow(primary_model_data))
    }))
    contributing <- vapply(model2_covars, function(v) {
      x <- primary_model_data[[v]]
      if (is.factor(x)) sum(!is.na(x) & x == "Unknown") else 0L
    }, integer(1))
    data_cc <- primary_model_data[!unknown_mask, ]
    f_cc  <- reformulate(c("gaiyo_f", model2_covars), response = "severe")
    mm_cc <- fit_sens("Complete-case (drop any row with an \"Unknown\" level on a Model 2 covariate)",
                       f_cc, "severe", data_cc)
    list(data = data_cc, mm = mm_cc, n = nrow(data_cc),
         contributing = contributing[contributing > 0])
  })
  cc_matches_expected <- isTRUE(step_cc$ok) && identical(step_cc$value$n, 22652L)

  # Multiple imputation (mice): impute age/sex_n/night/wkhours/time_code, rederive
  # categories using identical fixed cutpoints in each completed dataset, fit Model 2,
  # and pool estimates.
  step_mi <- run_step("multiple imputation", function() {
    MI_M <- 20L; MI_MAXIT <- 10L; MI_SEED <- 20260725L

    # Compact imputation frame: Model 2 covariates and outcome, not all 309 raw columns.
    # Keep the five incomplete variables in their source form; include complete Model 2
    # covariates as auxiliaries to support the MAR assumption. severe_i predicts missing
    # values but is not itself imputed (complete, method=""). Use raw time_code (1-12,
    # unknown=NA) directly: reverse-mapping time_bin labels could silently produce NA
    # if display labels change.
    mi_frame <- co %>%
      transmute(
        severe_i,
        gaiyo_f,
        across(all_of(vuln_vars)),
        exp_grp, tenure_grp,
        work_shift_m = factor(case_when(
          work_shift %in% c("Three-shift", "Four-shift") ~ "Three-/four-shift",
          TRUE ~ as.character(work_shift)
        ), levels = c("Two-shift", "Three-/four-shift", "No shift system",
                      "Unknown (code contamination)", "Unknown")),
        setting, daytype,
        year_f = factor(as.character(year), levels = as.character(2013:2024)),
        age,
        sex_n = factor(sex_n, levels = c(1, 2), labels = c("Male", "Female")),
        night, wkhours, time_code
      )

    mi_impute_vars <- c("age", "sex_n", "night", "wkhours", "time_code")
    for (nm in setdiff(names(mi_frame), mi_impute_vars)) {
      n_na <- sum(is.na(mi_frame[[nm]]))
      if (n_na > 0) stop(sprintf(
        "MI frame column '%s' was expected complete (not one of the 5 source vars to impute) but has %d NA",
        nm, n_na))
    }
    for (nm in mi_impute_vars) {
      if (sum(is.na(mi_frame[[nm]])) == 0) message(sprintf(
        "[fit_sensitivity] note: MI variable '%s' has zero missingness in this run (mice will pass it through unchanged)", nm))
    }

    refs <- list(gaiyo_f = "Care/ADL support", sex_n = "Male", setting = "Ward",
                 daytype = "Weekday", year_f = "2013",
                 exp_grp = ">=11 years", tenure_grp = ">=6 years", work_shift_m = "Two-shift")
    for (nm in names(refs)) if (refs[[nm]] %in% levels(mi_frame[[nm]]) && levels(mi_frame[[nm]])[1] != refs[[nm]])
      mi_frame[[nm]] <- relevel(mi_frame[[nm]], ref = refs[[nm]])
    for (v in vuln_vars) if (levels(mi_frame[[v]])[1] != "No") mi_frame[[v]] <- relevel(mi_frame[[v]], ref = "No")

    # Cache expensive mids computation and reuse it when the fingerprint matches.
    mi_cache_path <- file.path(OUTDIR, paste0(PREFIX, "_mice_cache.rds"))
    mi_method <- list(age = "pmm", sex_n = "logreg", night = "pmm", wkhours = "pmm", time_code = "pmm")
    mi_fp <- list(
      derive_cohort_md5 = script_md5(paths$derive),
      N = nrow(mi_frame), m = MI_M, maxit = MI_MAXIT, seed = MI_SEED,
      method = mi_method, mice_version = as.character(utils::packageVersion("mice")),
      frame_vars = names(mi_frame)
    )
    mids_obj <- NULL
    if (file.exists(mi_cache_path)) {
      cached_mi <- tryCatch(readRDS(mi_cache_path), error = function(e) NULL)
      if (!is.null(cached_mi) && isTRUE(all.equal(cached_mi$fingerprint, mi_fp))) {
        mids_obj <- cached_mi$mids
        message("[fit_sensitivity] reusing cached mids (fingerprint match) -- skipping mice()")
      }
    }
    if (is.null(mids_obj)) {
      message(sprintf("[fit_sensitivity] running mice() m=%d maxit=%d on N=%s (slow step, no cache hit) ...",
                       MI_M, MI_MAXIT, f_n(nrow(mi_frame))))
      meth <- mice::make.method(mi_frame)
      for (nm in names(mi_method)) meth[nm] <- mi_method[[nm]]
      t0 <- Sys.time()
      mids_obj <- mice::mice(mi_frame, m = MI_M, maxit = MI_MAXIT, method = meth,
                             seed = MI_SEED, printFlag = FALSE)
      message(sprintf("[fit_sensitivity] mice() finished in %.1f sec",
                       as.numeric(difftime(Sys.time(), t0, units = "secs"))))
      saveRDS(list(mids = mids_obj, fingerprint = mi_fp), mi_cache_path)
    }

    # Summarize chainMean across m chains for each variable and iteration. Stable
    # means/SDs across iterations support convergence. For factors, chainMean averages
    # the internal numeric codes.
    conv_rows <- lapply(mi_impute_vars, function(v) {
      cm <- mids_obj$chainMean[v, , ]   # matrix: maxit x m
      data.frame(variable = v, iteration = seq_len(MI_MAXIT),
                 mean_across_chains = apply(cm, 1, mean, na.rm = TRUE),
                 sd_across_chains   = apply(cm, 1, sd, na.rm = TRUE))
    })
    convergence_tab <- do.call(rbind, conv_rows)

    # Rederive categories with identical fixed cutpoints in each completed dataset, then fit Model 2.
    fits_mi <- vector("list", MI_M)
    for (i in seq_len(MI_M)) {
      di <- mice::complete(mids_obj, i)
      di <- di %>% mutate(
        age_grp2_mi = factor(case_when(
          age %in% 1:2  ~ "Pediatric (0-19)",
          age %in% 3:7  ~ "Adult (20-69)",
          age %in% 8:11 ~ "Older adult (70+)"
        ), levels = c("Pediatric (0-19)", "Adult (20-69)", "Older adult (70+)")),
        sex2_mi = factor(as.character(sex_n), levels = c("Male", "Female")),
        night_grp_mi = factor(case_when(
          night == 0         ~ "0",
          night %in% c(1, 2)  ~ "1-2",
          night %in% c(3, 4)  ~ "3-4",
          night %in% 5:7      ~ "5-7"
        ), levels = c("0", "1-2", "3-4", "5-7")),
        wkhours_grp_mi = factor(case_when(
          wkhours <= 40 ~ "<=40",
          wkhours <= 50 ~ "41-50",
          wkhours <= 60 ~ "51-60",
          TRUE          ~ ">60"
        ), levels = c("<=40", "41-50", "51-60", ">60")),
        time_shift_mi = factor(case_when(
          time_code %in% 5:8  ~ "Day (08:00-15:59)",
          time_code %in% 9:12 ~ "Evening (16:00-23:59)",
          time_code %in% 1:4  ~ "Night (00:00-07:59)"
        ), levels = c("Day (08:00-15:59)", "Evening (16:00-23:59)", "Night (00:00-07:59)"))
      )
      if (any(is.na(di$age_grp2_mi), is.na(di$sex2_mi), is.na(di$night_grp_mi),
              is.na(di$wkhours_grp_mi), is.na(di$time_shift_mi)))
        stop(sprintf("Imputed dataset %d: rederived MI categories produced unexpected NA (fixed cutpoints did not cover an imputed value)", i))
      di$age_grp2_mi <- relevel(di$age_grp2_mi, ref = "Adult (20-69)")

      f_mi <- reformulate(c("gaiyo_f", "age_grp2_mi", "sex2_mi", vuln_vars,
                            "exp_grp", "tenure_grp", "work_shift_m",
                            "night_grp_mi", "wkhours_grp_mi", "setting", "time_shift_mi",
                            "daytype", "year_f"), response = "severe_i")
      fits_mi[[i]] <- glm(f_mi, data = di, family = binomial())
    }
    mira_obj <- mice::as.mira(fits_mi)
    pooled   <- mice::pool(mira_obj)
    psum <- summary(pooled, conf.int = TRUE)
    psum$or        <- exp(psum$estimate)
    psum$or_lower  <- exp(psum$conf.low)
    psum$or_upper  <- exp(psum$conf.high)
    # Both pooled$pooled and summary(pooled) contain the same df column. Merging
    # both renames it to df.x/df.y, making r$df NULL; sprintf with a length-zero argument
    # silently drops the row. Merge only term/fmi and retain df from summary(pooled).
    psum <- merge(psum, pooled$pooled[, c("term", "fmi")], by = "term")
    gaiyo_rows <- psum[grepl("^gaiyo_f", psum$term), ]
    gaiyo_rows$level <- sub("^gaiyo_f", "", gaiyo_rows$term)

    list(mids = mids_obj, pooled = pooled, psum = psum, gaiyo_rows = gaiyo_rows,
         convergence = convergence_tab, n_used = nrow(mi_frame),
         n_params = length(coef(fits_mi[[1]])))
  })

  # Describe the 909 reports excluded for unknown severity and bound the severe-outcome proportion.
  step_909 <- run_step("909 excluded (severity-unknown) description", function() {
    excluded_909 <- d2 %>% filter(cohort_nurse, !outcome_ok)
    n_excl <- nrow(excluded_909)
    co_cmp <- co
    co_cmp$year_f <- factor(as.character(co_cmp$year), levels = as.character(2013:2024))
    excluded_909$year_f <- factor(as.character(excluded_909$year), levels = as.character(2013:2024))

    cmp_lines <- unlist(lapply(
      list(c("gaiyo_f", "incident category (gaiyo_f)"),
           c("basho_f", "occurrence scene (basho_f)"),
           c("setting", "setting (ward/ICU-CCU-NICU/outpatient/other)"),
           c("age_grp2", "age group (age_grp2)"),
           c("year_f", "report year")),
      function(p) compare_levels_table(co_cmp, excluded_909, p[1], p[2])))

    n_total   <- N + n_excl
    prop_lower <- n_severe / n_total                    # treat all 909 as non-severe
    prop_upper <- (n_severe + n_excl) / n_total          # treat all 909 as severe
    list(n_excluded = n_excl, n_total = n_total, comparison = cmp_lines,
         prop_lower = prop_lower, prop_upper = prop_upper)
  })

  # Assemble the Markdown report.
  lines <- c(
    "# Sensitivity analyses -- nursing_incidents (`fit_sensitivity.R`)",
    "",
    sprintf("Run mode: **%s**. Generated %s.",
            if (prod) "production r19 (`data/safemaster_r19_text.rds`)"
            else "synthetic 100-row (development smoke test; values not meaningful)",
            format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "Compact by design: for every model-based sensitivity below, only the focal exposure",
    "(`gaiyo_f`) odds ratios/95% CI, standardized probabilities, N/events, standard diagnostics",
    "(nobs/events/convergence/aliasing/dropped levels), and a one-line comparison against the",
    "primary Model 2 are reported -- never a full covariate coefficient table.",
    "",
    "## Primary Model 2 (reference row for all comparisons below)",
    "",
    sprintf("- N = %s, events = %s", f_n(N), f_n(n_severe)),
    sprintf("- Diagnostics: %s", render_diag_line(m2_primary)),
    ""
  )
  lines <- c(lines, render_focal_table(m2_primary, primary_model_data), "", "---", "")

  primary_ct <- m2_primary$coef_table

  lines <- c(lines, render_section(
    "SS12-1 -- party-slot-1 restriction (`nurse_slot1`)",
    "Restricts the primary cohort to reports where the incident-report party in slot 1 is the nurse (expected N=25,095).",
    step_s1, primary_ct, table2_label = "table2"))

  lines <- c(lines, render_section(
    "SS12-2 -- single recorded staff member (`single_staff_nurse`)",
    "Restricts to reports where exactly one party is recorded and that party is a nurse (expected N=22,673).",
    step_s2, primary_ct,
    extra_after = if (isTRUE(step_s2$ok)) c(
      sprintf("### Supplementary comparison: included (n=%s) vs excluded (n=%s)",
              f_n(step_s2$value$n), f_n(step_s2$value$n_excluded)), "",
      step_s2$value$supplementary) else NULL))

  lines <- c(lines, render_section(
    "SS12-3 -- widened professions (`cohort_wide` = nurse + associate nurse + midwife)",
    "Re-attributes staff variables using the lowest-numbered party coded nurse/associate nurse/midwife (`pick_wide()` in `derive_cohort.R`), so `wide_only` reports (no nurse party at all) keep real staff values instead of falling to \"Unknown\".",
    step_s3, primary_ct, table2_label = "table2",
    extra_after = if (isTRUE(step_s3$ok)) c(
      sprintf("### `wide_only` attribution check"), "",
      sprintf("- `wide_only` reports in this analysis set (post severity-exclusion): %s",
              f_n(step_s3$value$n_wide_only_in_analysis_set)),
      sprintf("- `wide_only` reports in the full cohort (before severity exclusion): %s",
              f_n(step_s3$value$n_wide_only_full_cohort)),
      sprintf("- Of those, drew staff attribution from a non-nurse professional (associate nurse/midwife): %s (%s%%) -- expected 100%% by construction, since `wide_only` means no nurse party exists in that report",
              f_n(step_s3$value$n_nonnurse_pick),
              sprintf("%.1f", 100 * step_s3$value$n_nonnurse_pick / step_s3$value$n_wide_only_full_cohort))
    ) else NULL))

  lines <- c(lines, render_section(
    "SS12-4 -- older-adult boundary at 60+ (`age_grp60` replaces `age_grp2`)",
    "Same Model 2 specification and cohort (N=27,017), with the 60+ age boundary substituted for the primary 70+ boundary.",
    step_s4, primary_ct, table2_label = "table_age"))

  lines <- c(lines, "## Outcome-ascertainment bounds (read together as a set)", "",
             "The `severe` outcome is ambiguous for reports with unknown treatment intensity",
             "(`sev_ambiguous`, n=1,530): these are counted as non-severe in the primary/lower-bound",
             "definition. The three rows below bound how much that choice could matter.", "")

  lines <- c(lines, render_section(
    "Lower bound (= primary Model 2, `severe`)",
    "This is the primary analysis itself, repeated here as the reference row for the bounds set.",
    step_lower, primary_ct))

  lines <- c(lines, render_section(
    "Upper bound (`severe_upper`: `sev_ambiguous` counted as severe)",
    "Same cohort and covariates as the primary analysis (N=27,017); only the outcome definition changes.",
    step_upper, primary_ct))

  lines <- c(lines, render_section(
    "Exclusion (drop `sev_ambiguous` reports entirely, outcome=`severe`)",
    "Drops the 1,530 ambiguous reports rather than counting them either way (expected N=25,487).",
    step_excl, primary_ct))

  cc_note <- if (isTRUE(step_cc$ok)) {
    if (cc_matches_expected)
      sprintf("Complete-case N = %s, matching the expected value of 22,652.", f_n(step_cc$value$n))
    else
      sprintf(paste("**DISCREPANCY**: complete-case N = %s, which differs from the expected",
                     "value of 22,652 (difference = %d). Contributing \"Unknown\"-level covariates and their",
                     "counts: %s. Reported as-is rather than silently reconciled -- check before use."),
              f_n(step_cc$value$n), step_cc$value$n - 22652L,
              paste(sprintf("%s=%s", names(step_cc$value$contributing), f_n(step_cc$value$contributing)), collapse = "; "))
  } else NULL
  lines <- c(lines, render_section(
    "Complete-case (drop any row with an \"Unknown\" level on a Model 2 covariate)",
    "Restricts to reports with no missingness (no explicit \"Unknown\" factor level) on any Model 2 covariate: age, sex, night-count, work hours, and time-of-day are the covariates with missingness; experience, tenure, and weekday class have none in this cohort.",
    step_cc, primary_ct, extra_after = cc_note))

  # Multiple imputation.
  lines <- c(lines, sprintf("## Multiple imputation (protocol §10, m=%s, maxit=%s)",
                            if (isTRUE(step_mi$ok)) "20" else "20 (attempted)",
                            if (isTRUE(step_mi$ok)) "10" else "10 (attempted)"), "",
             "Imputes the *source* variables with missingness (age decade-code, sex, night-shift",
             "count, weekly work hours, time-of-day code) rather than their pre-categorized",
             "versions, using a compact imputation frame (Model 2 covariates + outcome only --",
             "never the full 309-column raw data). The outcome `severe` is included as a predictor",
             "but is never itself imputed (it has no missingness in this cohort). Methods: `pmm` for",
             "age/night/wkhours/time_code (ordinal/count/continuous), `logreg` for the binary",
             "sex variable.", "",
             "**Important caveat**: under imputation, `age`/`sex`/`night`/`wkhours`/`time_code` are",
             "always observed, so the rederived `age_grp2_mi`/`sex2_mi`/`night_grp_mi`/",
             "`wkhours_grp_mi`/`time_shift_mi` categories have no \"Unknown\" level at all -- the",
             "imputed model therefore has *fewer parameters* than the primary Model 2 (which carries",
             "an explicit \"Unknown\" dummy for each of those terms). This is expected, not an error,",
             "and the two models are **not nested** -- do not compare their log-likelihoods or",
             "coefficient counts directly.", "")

  if (!isTRUE(step_mi$ok)) {
    lines <- c(lines, sprintf("**SKIPPED** (error, expected only in degenerate synthetic mode): %s", step_mi$error), "", "---", "")
  } else {
    mi <- step_mi$value
    lines <- c(lines,
      sprintf("- N used for imputation = %s", f_n(mi$n_used)),
      sprintf("- Parameters in pooled (imputed) model: %d (vs. primary Model 2's %d columns; see non-nested caveat above)",
              mi$n_params, m2_primary$diagnostics$ncol_design),
      "",
      "### Pooled focal-exposure (`gaiyo_f`) odds ratios and fraction of missing information (FMI)",
      "", "| level | OR (95% CI) | FMI | pooled df |", "|---|---|---:|---:|")
    for (i in seq_len(nrow(mi$gaiyo_rows))) {
      r <- mi$gaiyo_rows[i, ]
      lines <- c(lines, sprintf("| %s | %.2f (%.2f, %.2f) | %.3f | %.1f |",
                                r$level, r$or, r$or_lower, r$or_upper, r$fmi, r$df))
    }
    lines <- c(lines, "",
      "(Reference level `Care/ADL support` has no pooled row by construction -- OR = 1.00 (Ref), same as every other analysis in this report.)",
      "",
      "### Convergence check (chain mean/SD across iterations, per imputed source variable)",
      "",
      "Numeric summary in place of a trace plot: for each imputed variable, the across-imputation",
      "mean and SD of `mice`'s per-iteration chain mean. Stable (non-trending) values across",
      "iterations 1..10 support convergence; a persistent trend would not.",
      "", "| variable | iteration | mean across chains | SD across chains |", "|---|---:|---:|---:|")
    ct <- mi$convergence
    for (i in seq_len(nrow(ct))) {
      r <- ct[i, ]
      lines <- c(lines, sprintf("| %s | %d | %.3f | %.3f |", r$variable, r$iteration, r$mean_across_chains, r$sd_across_chains))
    }
    lines <- c(lines, "", "---", "")
  }

  # Describe the 909 excluded reports.
  lines <- c(lines, "## Descriptive: the 909 excluded unknown-severity reports (`事故の程度`=6)", "",
             "These reports were excluded from the main analysis set (N=27,017) because accident",
             "severity itself is unknown -- not part of any regression model. Comparison below is",
             "purely descriptive.", "")
  if (!isTRUE(step_909$ok)) {
    lines <- c(lines, sprintf("**SKIPPED** (error, expected only in degenerate synthetic mode): %s", step_909$error), "", "---", "")
  } else {
    v9 <- step_909$value
    lines <- c(lines,
      sprintf("- Excluded reports: %s (of %s total cohort_nurse reports; included analysis set N=%s)",
              f_n(v9$n_excluded), f_n(v9$n_excluded + N), f_n(N)),
      "",
      "### Comparison: included (N=27,017) vs excluded (n=909)", "",
      v9$comparison,
      "### Severity-proportion bounds if the 909 were classifiable",
      "",
      sprintf("- If all 909 were non-severe: %s / %s = %.1f%%", f_n(n_severe), f_n(v9$n_total), 100 * v9$prop_lower),
      sprintf("- If all 909 were severe: %s / %s = %.1f%%", f_n(n_severe + v9$n_excluded), f_n(v9$n_total), 100 * v9$prop_upper),
      sprintf("- Range: %.1f -- %.1f percentage points depending on how these 3.3%% of the nurse cohort would have classified",
              100 * v9$prop_lower, 100 * v9$prop_upper),
      "", "---", "")
  }

  # Source fingerprint for detecting stale caches. Use the same
  # compute_sensitivity_hashes() function here and in load_sensitivity() so their
  # fingerprint calculations cannot diverge.
  hashes <- compute_sensitivity_hashes(root)
  fingerprint <- list(
    derive_cohort_md5    = hashes$derive_cohort_md5,
    fit_models_md5       = hashes$fit_models_md5,
    fit_sensitivity_md5  = hashes$fit_sensitivity_md5,
    N = N, n_severe = n_severe,
    fitted_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    r_version = R.version.string,
    package_versions = c(
      stats = as.character(utils::packageVersion("stats")),
      dplyr = as.character(utils::packageVersion("dplyr")),
      mice  = as.character(utils::packageVersion("mice"))
    ),
    prod = prod
  )
  lines <- c(lines, "## Fingerprint", "",
    sprintf("- `derive_cohort.R` md5: %s", fingerprint$derive_cohort_md5),
    sprintf("- `fit_models.R` md5: %s", fingerprint$fit_models_md5),
    sprintf("- `fit_sensitivity.R` md5: %s", fingerprint$fit_sensitivity_md5),
    sprintf("- N = %s, n_severe = %s", f_n(N), f_n(n_severe)),
    sprintf("- R version: %s", fingerprint$r_version),
    sprintf("- Package versions: %s",
            paste(names(fingerprint$package_versions), fingerprint$package_versions, sep = " ", collapse = "; ")),
    sprintf("- Fitted at: %s", fingerprint$fitted_at))

  md_path <- file.path(OUTDIR, paste0(PREFIX, "_sensitivity.md"))
  con <- file(md_path, open = "w", encoding = "UTF-8")
  writeLines(lines, con)
  close(con)
  message(sprintf("[fit_sensitivity] wrote %s", md_path))

  # Save the RDS cache without glm fits, which are unsafe for prediction after
  # stripping their data/environment. mids is cached separately in *_mice_cache.rds;
  # retain only pooled MI coefficients, FMI, and convergence summaries here.
  strip_fit <- function(step) {
    if (isTRUE(step$ok) && !is.null(step$value$mm)) step$value$mm$fit <- NULL
    step
  }
  cache <- list(
    primary_reference = list(n = N, mm = m2_primary),
    s12_1 = strip_fit(step_s1), s12_2 = strip_fit(step_s2), s12_3 = strip_fit(step_s3),
    s12_4 = strip_fit(step_s4),
    outcome_lower = strip_fit(step_lower), outcome_upper = strip_fit(step_upper),
    outcome_exclusion = strip_fit(step_excl), complete_case = strip_fit(step_cc),
    mi = if (isTRUE(step_mi$ok)) list(ok = TRUE, psum = step_mi$value$psum,
                                       gaiyo_rows = step_mi$value$gaiyo_rows,
                                       convergence = step_mi$value$convergence,
                                       n_used = step_mi$value$n_used)
         else step_mi,
    descriptive_909 = step_909,
    fingerprint = fingerprint,
    prod = prod
  )
  rds_path <- file.path(OUTDIR, paste0(PREFIX, "_sensitivity.rds"))
  saveRDS(cache, rds_path)
  message(sprintf("[fit_sensitivity] wrote %s", rds_path))

  invisible(cache)
}

# load_sensitivity(): verify source fingerprints before loading cached results.
# Stop with STALE if derive_cohort.R, fit_models.R, or fit_sensitivity.R has changed
# (md5 mismatch). Use this loader downstream instead of rerunning analyses.
load_sensitivity <- function(prod = TRUE, root = find_root()) {
  paths  <- sensitivity_paths(root)
  prefix <- if (isTRUE(prod)) "prod" else "synth"
  rds_path <- file.path(paths$outdir, paste0(prefix, "_sensitivity.rds"))

  if (!file.exists(rds_path)) {
    stop(sprintf(paste0(
      "[fit_sensitivity] %s not found.\n",
      "Run: Rscript projects/nursing_incidents/analysis/fit_sensitivity.R%s\n",
      "before knitting report.Rmd."),
      rds_path, if (isTRUE(prod)) "" else " --synth"), call. = FALSE)
  }

  cached  <- readRDS(rds_path)
  current <- compute_sensitivity_hashes(root)
  stale <- !identical(cached$fingerprint$derive_cohort_md5, current$derive_cohort_md5) ||
           !identical(cached$fingerprint$fit_models_md5, current$fit_models_md5) ||
           !identical(cached$fingerprint$fit_sensitivity_md5, current$fit_sensitivity_md5)
  if (stale) {
    stop(sprintf(paste0(
      "[fit_sensitivity] Cached sensitivity results at %s are STALE: derive_cohort.R, ",
      "fit_models.R and/or fit_sensitivity.R have changed since this cache was written ",
      "(fitted_at=%s). Re-run:\n",
      "  Rscript projects/nursing_incidents/analysis/fit_sensitivity.R%s\n",
      "before knitting report.Rmd."),
      rds_path, cached$fingerprint$fitted_at, if (isTRUE(prod)) "" else " --synth"), call. = FALSE)
  }
  cached
}

# Direct script execution has sys.nframe()==0L and runs main(). source() adds
# stack frames, so it loads helpers and load_sensitivity() without running analyses.
if (sys.nframe() == 0L) {
  invisible(main())
}
