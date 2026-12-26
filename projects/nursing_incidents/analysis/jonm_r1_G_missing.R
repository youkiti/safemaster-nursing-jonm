find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

jonm_script_md5 <- function(path) {
  raw <- readBin(path, what = "raw", n = file.info(path)$size)
  raw <- raw[raw != as.raw(13L)]
  tf <- tempfile(fileext = ".R")
  on.exit(unlink(tf), add = TRUE)
  writeBin(raw, tf)
  unname(tools::md5sum(tf))
}

jonm_G_same_data <- function(cached, current) {
  if (!is.data.frame(cached) || !is.data.frame(current) ||
      !identical(names(cached), names(current))) return(FALSE)
  normalize <- function(x) {
    x <- as.data.frame(x)
    x[] <- lapply(x, function(v) if (is.factor(v)) as.character(v) else v)
    x
  }
  isTRUE(all.equal(normalize(cached), normalize(current), check.attributes = FALSE))
}

jonm_G_logged_events <- function(events, m, maxit) {
  empty <- data.frame(dep = character(), term = character(), fits_dropped = integer(),
    fits_total = integer(), stringsAsFactors = FALSE)
  if (is.null(events) || !nrow(events)) return(empty)
  rows <- lapply(seq_len(nrow(events)), function(i) {
    terms <- unique(trimws(strsplit(as.character(events$out[i]), ",", fixed = TRUE)[[1]]))
    terms <- terms[!is.na(terms) & nzchar(terms)]
    data.frame(dep = rep(as.character(events$dep[i]), length(terms)), term = terms,
      it = rep(events$it[i], length(terms)), im = rep(events$im[i], length(terms)),
      stringsAsFactors = FALSE)
  })
  rows <- unique(do.call(rbind, rows))
  if (!nrow(rows)) return(empty)
  keys <- unique(rows[c("dep", "term")])
  keys$fits_dropped <- vapply(seq_len(nrow(keys)), function(i) {
    selected <- rows[rows$dep == keys$dep[i] & rows$term == keys$term[i], c("it", "im")]
    # Exclude initialization events (it=0/im=0) from imputation fit counts.
    nrow(unique(selected[selected$it > 0 & selected$im > 0, , drop = FALSE]))
  }, integer(1))
  keys$fits_total <- rep(as.integer(m * maxit), nrow(keys))
  keys
}

jonm_G_cached_mids <- function(path, fingerprint, prod, mi_frame) {
  reason <- NULL
  cached <- NULL
  if (!file.exists(path)) {
    reason <- "missing"
  } else {
    cached <- tryCatch(readRDS(path), error = function(e) {
      reason <<- paste0("unreadable: ", conditionMessage(e))
      NULL
    })
    if (is.null(reason)) {
      if (!is.list(cached) || !is.list(cached$fingerprint)) {
        reason <- "fingerprint mismatch: fingerprint"
      } else if (!isTRUE(all.equal(cached$fingerprint, fingerprint))) {
        fields <- union(names(fingerprint), names(cached$fingerprint))
        different <- fields[!vapply(fields, function(nm) {
          nm %in% names(fingerprint) && nm %in% names(cached$fingerprint) &&
            isTRUE(all.equal(cached$fingerprint[[nm]], fingerprint[[nm]]))
        }, logical(1))]
        if (!length(different)) different <- "fingerprint (field order or attributes)"
        reason <- paste0("fingerprint mismatch: ", paste(different, collapse = ", "))
      } else if (!inherits(cached$mids, "mids")) {
        reason <- "unreadable: mids missing or invalid"
      } else if (!jonm_G_same_data(cached$mids$data, mi_frame)) {
        reason <- "data mismatch: mids$data versus current mi_frame"
      }
    }
  }
  if (!is.null(reason)) {
    if (prod) stop(paste0("[G] Production MI cache ", path, ": ", reason,
      ". Original imputations are required; imputation will not be rerun."), call. = FALSE)
    message("[G] MI cache ", path, ": ", reason)
    return(NULL)
  }
  cached$mids
}

jonm_G_unknown_map <- function(map) {
  map[grepl("当直・夜勤回数|勤務時間|発生時間帯|治療の程度", map$変数名),
    c("変数名", "ルール", "不明コード", "NA化件数")]
}

jonm_G_raw_columns <- function() {
  c("事例ID", "治療の程度", "発生時間帯",
    paste0("直前１週間の当直・夜勤回数_", 1:10), paste0("直前１週間の勤務時間_", 1:10))
}

jonm_G_raw_unknown <- function(x, variable) {
  n <- suppressWarnings(as.numeric(x))
  unknown <- switch(variable, night = n == 8, wkhours = n > 168,
    time_code = n == 13, chiryo = n == 4)
  !is.na(n) & unknown
}

jonm_G_check_unknown_totals <- function(raw, map) {
  for (nm in jonm_G_raw_columns()[-1]) {
    if (sum(names(raw) == nm) != 1L) stop("[G] Missing or duplicate extracted columns: ", nm)
    variable <- if (startsWith(nm, "直前１週間の当直・夜勤回数_")) "night" else if (
      startsWith(nm, "直前１週間の勤務時間_")) "wkhours" else if (
      nm == "発生時間帯") "time_code" else "chiryo"
    actual <- sum(jonm_G_raw_unknown(raw[[nm]], variable))
    rows <- which(map$変数名 == nm)
    expected <- map$NA化件数[rows]
    if (length(rows) != 1L || !isTRUE(actual == expected)) {
      stop("[G] Unknown-code total mismatch: ", nm, " (extracted=", actual,
        ", converted to NA=", if (!length(rows)) "NA (no matching row)" else paste(expected, collapse = ","), ")")
    }
  }
  invisible(TRUE)
}

jonm_G_validate_raw <- function(raw, d, col_first, prod = TRUE) {
  columns <- jonm_G_raw_columns()
  bad <- columns[vapply(columns, function(nm) sum(names(raw) == nm) != 1L, logical(1))]
  if (length(bad)) stop("[G] Missing or duplicate extracted columns: ", paste(bad, collapse = ", "))
  if (nrow(raw) != nrow(d)) stop("[G] Extracted row count mismatch: ", nrow(raw), "/", nrow(d))
  ids <- col_first(d, "事例ID", .strict = TRUE)
  if (anyNA(ids) || anyNA(raw$事例ID) || any(ids == "") || any(raw$事例ID == "") ||
      anyDuplicated(ids) || anyDuplicated(raw$事例ID) || !setequal(ids, raw$事例ID)) {
    stop("[G] 事例ID: missing, duplicate, or ID set mismatch")
  }
  order <- match(ids, raw$事例ID)
  raw <- raw[order, , drop = FALSE]
  failures <- character(0)
  for (nm in columns[-1]) {
    variable <- if (startsWith(nm, "直前１週間の当直・夜勤回数_")) "night" else if (
      startsWith(nm, "直前１週間の勤務時間_")) "wkhours" else if (
      nm == "発生時間帯") "time_code" else "chiryo"
    x <- raw[[nm]]
    cached <- col_first(d, nm, .strict = TRUE)
    expected_na <- !is.na(x) & (x == "" | jonm_G_raw_unknown(x, variable))
    numeric_raw <- suppressWarnings(as.numeric(x))
    numeric_cached <- suppressWarnings(as.numeric(cached))
    agrees <- ifelse(expected_na, is.na(cached),
      !is.na(numeric_raw) & !is.na(numeric_cached) & numeric_raw == numeric_cached)
    if (!prod) {
      unknown <- jonm_G_raw_unknown(x, variable)
      agrees[unknown] <- is.na(cached[unknown]) | (
        !is.na(numeric_cached[unknown]) & numeric_raw[unknown] == numeric_cached[unknown])
    }
    mismatch <- sum(is.na(agrees) | !agrees)
    if (mismatch) failures <- c(failures, paste0(nm, ": ", mismatch, " row(s)"))
  }
  if (length(failures)) stop("[G] Extracted values differ from d: ", paste(failures, collapse = "; "))
  raw
}

jonm_G_raw_slot <- function(raw, stem, idx) {
  if (length(idx) != nrow(raw) || any(!is.na(idx) & !(idx %in% 1:10))) {
    stop("[G] Invalid first_nurse_idx")
  }
  out <- rep(NA_character_, nrow(raw))
  for (i in 1:10) {
    selected <- !is.na(idx) & idx == i
    out[selected] <- raw[[paste0(stem, "_", i)]][selected]
  }
  out
}

jonm_G_raw_count <- function(raw, value, variable, no_slot = rep(FALSE, length(raw)), prod = TRUE) {
  if (length(raw) != length(value) || length(no_slot) != length(raw) ||
      anyNA(no_slot) || any(is.na(raw) & !no_slot)) stop("[G] Invalid raw classification input: ", variable)
  blank <- !no_slot & !is.na(raw) & raw == ""
  unknown <- !no_slot & jonm_G_raw_unknown(raw, variable)
  valid <- !no_slot & !blank & !unknown
  expected_na <- blank | unknown | no_slot
  cohort_missing <- is.na(value)
  if (!prod) cohort_missing <- cohort_missing | jonm_G_raw_unknown(value, variable)
  if (any(expected_na != cohort_missing)) stop("[G] cohort_na mismatch: ", variable,
    " (", sum(expected_na), "/", sum(cohort_missing), ")")
  data.frame(variable = variable, blank = sum(blank), unknown_code = sum(unknown),
    valid = sum(valid), no_nurse_slot = sum(no_slot), cohort_na = sum(expected_na))
}

jonm_G_raw_split <- function(ctx, raw) {
  col_first <- if (is.environment(ctx)) get("col_first", envir = ctx, inherits = TRUE) else ctx$col_first
  prod <- !identical(ctx$prod, FALSE)
  raw <- jonm_G_validate_raw(raw, ctx$d, col_first, prod = prod)
  selected <- match(ctx$co$id, raw$事例ID)
  if (anyNA(selected)) stop("[G] Analysis cohort IDs missing from extraction")
  values <- list(
    night = jonm_G_raw_slot(raw, "直前１週間の当直・夜勤回数", ctx$first_nurse_idx),
    wkhours = jonm_G_raw_slot(raw, "直前１週間の勤務時間", ctx$first_nurse_idx),
    time_code = raw$発生時間帯, chiryo = raw$治療の程度)
  do.call(rbind, lapply(names(values), function(v) {
    no_slot <- if (v %in% c("night", "wkhours")) is.na(ctx$first_nurse_idx) else rep(FALSE, nrow(raw))
    jonm_G_raw_count(values[[v]][selected], ctx$co[[v]], v, no_slot[selected], prod = prod)
  }))
}

jonm_G_mids <- function(ctx) {
  co <- ctx$co
  paths <- ctx$paths
  OUTDIR <- ctx$OUTDIR
  PREFIX <- ctx$PREFIX
  vuln_vars <- sort(grep("^vuln_", names(co), value = TRUE))
  MI_M <- if (ctx$prod) 20L else 2L
  MI_MAXIT <- if (ctx$prod) 10L else 2L
  MI_SEED <- 20260725L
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

  # Reuse cached imputations when the fingerprint and source data match.
  mi_cache_path <- file.path(OUTDIR, paste0(PREFIX, "_mice_cache.rds"))
  mi_method <- list(age = "pmm", sex_n = "logreg", night = "pmm", wkhours = "pmm", time_code = "pmm")
  mi_fp <- list(
    derive_cohort_md5 = jonm_script_md5(paths$derive),
    N = nrow(mi_frame), m = MI_M, maxit = MI_MAXIT, seed = MI_SEED,
    method = mi_method, mice_version = as.character(utils::packageVersion("mice")),
    frame_vars = names(mi_frame)
  )
  mids_obj <- jonm_G_cached_mids(mi_cache_path, mi_fp, ctx$prod, mi_frame)
  reused <- !is.null(mids_obj)
  saved <- character(0)
  if (is.null(mids_obj)) {
    message("[G] mids fingerprint mismatch or missing: starting mice m=", MI_M, " maxit=", MI_MAXIT)
    meth <- mice::make.method(mi_frame)
    for (nm in names(mi_method)) meth[nm] <- mi_method[[nm]]
    mids_obj <- mice::mice(mi_frame, m = MI_M, maxit = MI_MAXIT, method = meth,
                           seed = MI_SEED, printFlag = FALSE)
    saved <- file.path(OUTDIR, paste0(PREFIX, "_jonm_r1_G_mids.rds"))
    message("[G] mice finished")
  }
  list(mids = mids_obj, frame = mi_frame, reused = reused, saved = saved, fingerprint = mi_fp)
}

jonm_G_variables <- function(ctx) {
  co <- ctx$co
  co <- co %>% mutate(
    work_shift_m = factor(case_when(
      work_shift %in% c("Three-shift", "Four-shift") ~ "Three-/four-shift",
      TRUE ~ as.character(work_shift)
    ), levels = c("Two-shift", "Three-/four-shift", "No shift system",
                  "Unknown (code contamination)", "Unknown")),
    year_f = factor(as.character(year), levels = as.character(2013:2024))
  )
  table1 <- c("year", "age_grp", "sex", "gaiyo_f", "setting", "vulnerable_f", "exp_yr", "night",
              "wkhours", "work_shift", "n_party", "fac_behavior", "fac_human", "fac_env", "fac_other")
  vuln_vars <- sort(grep("^vuln_", names(co), value = TRUE))
  stopifnot(length(vuln_vars) == 14L)
  covars <- c("age_grp2", "sex2", vuln_vars, "exp_grp", "tenure_grp", "work_shift_m",
              "night_grp", "wkhours_grp", "setting", "time_shift", "daytype", "year_f")
  sources <- c(age_grp2 = "age", sex2 = "sex_n", exp_grp = "exp_months", tenure_grp = "tenure_months",
               night_grp = "night", wkhours_grp = "wkhours", time_shift = "time_code", work_shift_m = "work_shift")
  table1_vars <- c(setdiff(table1, "n_party"), "tenure_grp", "time_shift", "daytype")
  buckets <- function(v) {
    x <- co[[v]]
    source <- if (v == "daytype") "weekday_code" else if (v %in% names(sources)) sources[[v]] else v
    raw <- if (v == "daytype") ifelse(as.character(x) == "Unknown", NA_character_, as.character(x)) else co[[source]]
    b <- rep("valid", nrow(co))
    b[is.na(x) | is.na(raw)] <- "missing_na"
    b[!is.na(raw) & as.character(raw) == "Unknown"] <- "explicit_unknown"
    b[!is.na(raw) & as.character(raw) == "Unknown (code contamination)"] <- "invalid_code"
    b[!is.na(raw) & as.character(raw) == "Other/unknown"] <- "residual_category"
    counts <- table(factor(b, levels = c("missing_na", "invalid_code", "explicit_unknown", "residual_category", "valid")))
    stopifnot(sum(counts) == ctx$N)
    analysis_na <- sum(is.na(x) | (v %in% c("time_shift", "daytype") & x %in% "Unknown"))
    data.frame(variable = v, source = source, missing_na = as.integer(counts[1]), invalid_code = as.integer(counts[2]),
      explicit_unknown = as.integer(counts[3]), residual_category = as.integer(counts[4]), valid = as.integer(counts[5]),
      analysis_na = analysis_na, table1 = v %in% table1_vars,
      table1_denominator = if (v %in% table1_vars) ctx$N - analysis_na else NA_integer_)
  }
  out <- do.call(rbind, lapply(unique(c(table1, covars)), buckets))
  if (ctx$prod) {
    check <- out[match(c("tenure_grp", "time_shift", "daytype", "n_party"), out$variable), ]
    stopifnot(identical(check$table1, c(TRUE, TRUE, TRUE, FALSE)),
      check$analysis_na[2] == 589L, all(check$table1_denominator[1:3] == c(27017, 26428, 27017)),
      is.na(check$table1_denominator[4]))
  }
  list(out = out, co = co, covars = covars)
}

run_G <- function(ctx) {
  raw_path <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_G_raw_codes.csv"))
  raw_split <- NULL
  if (file.exists(raw_path)) {
    raw <- read.csv(raw_path, colClasses = "character", na.strings = character(0),
      check.names = FALSE, fileEncoding = "UTF-8", strip.white = FALSE)
    if (ctx$prod) {
      unknown_map <- read.csv(file.path(find_root(), "shared", "unknown_code_map.csv"),
        fileEncoding = "UTF-8-BOM", check.names = FALSE)
      jonm_G_check_unknown_totals(raw, unknown_map)
    }
    raw_split <- jonm_G_raw_split(ctx, raw)
    raw_lines <- c("", "## Blank and unknown-code breakdown (analysis cohort)", "",
      paste0("Extracted file: ", basename(raw_path), " (", nrow(raw), " rows). IDs and 22 columns for all reports were checked against d before restricting to the analysis cohort."),
      "Unknown codes: night == 8, wkhours > 168, time_code == 13, chiryo == 4. Empty strings are blank (xlsx . values are also converted to empty strings). night/wkhours use the party selected by first_nurse_idx; no match is no_nurse_slot.",
      "cohort_na = blank + unknown_code + no_nurse_slot. Agreement with each variable's NA count in the analysis cohort is checked.", "",
      md_table(raw_split), "")
  } else {
    command <- paste0("python3 -I projects/nursing_incidents/analysis/jonm_r1_G_raw_extract.py --xlsx <xlsx-path> --sheet ",
      if (ctx$prod) "全データまとめ" else "架空データ100行_r19", " --out ", shQuote(raw_path))
    raw_lines <- paste0("Blank/unknown-code breakdown for the analysis cohort is not calculated (extracted CSV missing). Command: `", command, "`.")
  }
  if (!ctx$prod) raw_lines <- c(raw_lines,
    "Synthetic data retain unknown codes, so extracted unknown codes may match NA or the same numeric value in d. cohort_na is checked against rows where the cohort value is NA or an unknown code under the same definition. Comparison of unknown-code totals with production NA-conversion counts is skipped.")
  variables <- jonm_G_variables(ctx)
  co <- variables$co
  covars <- variables$covars
  out <- variables$out
  masks <- lapply(covars, function(v) {
    x <- co[[v]]
    if (is.factor(x)) !is.na(x) & x == "Unknown" else rep(FALSE, nrow(co))
  })
  dropped <- Reduce(`|`, masks)
  cc_n <- sum(!dropped)
  if (ctx$prod) stopifnot(cc_n == 22652L)
  mi_sources <- c(age_grp2 = "age", sex2 = "sex_n", night_grp = "night", wkhours_grp = "wkhours", time_shift = "time_code")
  cc <- do.call(rbind, lapply(seq_along(covars), function(i) {
    v <- covars[i]
    source <- if (v %in% names(mi_sources)) mi_sources[[v]] else ""
    x <- co[[v]]
    data.frame(variable = v, dropped_complete_case = sum(masks[[i]]), imputed_source = source,
      imputed_in_mi = if (nzchar(source)) sum(is.na(co[[source]])) else 0L,
      kept_unknown_in_mi = if (!nzchar(source)) sum(!is.na(x) & as.character(x) %in% c("Unknown", "Unknown (code contamination)")) else 0L)
  }))
  map <- read.csv(file.path(find_root(), "shared", "unknown_code_map.csv"), fileEncoding = "UTF-8-BOM", check.names = FALSE)
  map <- jonm_G_unknown_map(map)
  lines <- function() c(md_table(jonm_md_round(out)), "",
    "missing_na counts NA in the source variable (including values grouped as Unknown). analysis_na counts missing values after grouping, including Unknown for time band and day type.",
    sprintf("Table 1 reports years in the current department as a continuous variable and counts %d unknown time bands as missing. The model groups years and retains Unknown for time band.", sum(co$time_shift %in% "Unknown")),
    "Table 1: category percentages in tbl_summary(missing = 'ifany') use each variable's nonmissing count as the denominator, with missing values in a separate row. table1_denominator = N − analysis_na. The same applies within each stratum.",
    "Dictionary unknown codes in data/safemaster_r19_text.rds have already been converted to NA by shared/clean_unknown_codes.R. Blanks and unknown codes for night (8), wkhours (>168 h), time_code (13), and chiryo (4) cannot be separated from the cache.",
    "The following NA-conversion counts from shared/unknown_code_map.csv cover all 54,310 reports and all parties, rather than the analysis cohort (counts summed across parties).", "", md_table(jonm_md_round(map)), "",
    "## Complete cases and MI", "", md_table(jonm_md_round(cc)), "",
    paste0("Exclusions for Unknown after deduplication: ", sum(dropped), "; complete-case N: ", cc_n),
    "Complete-case analysis excludes only rows with a factor level exactly equal to Unknown. Unknown (code contamination) and Other/unknown are retained.",
    "work_shift_m distinguishes source NA, Unknown (code 12), and Unknown (code contamination) (codes 0–7). Unknown in night_grp and similar variables comes from source NA. Unknown in daytype represents missing source day-of-week data and is counted in missing_na.",
    "MI imputes only age/sex_n/night/wkhours/time_code using pmm/logreg/pmm/pmm/pmm. Unknown in exp_grp, tenure_grp, and work_shift_m is retained as a category. Other/unknown in setting is also retained.",
    "Production m=20, maxit=10, seed=20260725. Synthetic data m=2, maxit=2. Regression models are not refitted.", "")
  trace_tmp <- tempfile(fileext = ".png")
  on.exit(unlink(trace_tmp), add = TRUE)
  mi <- tryCatch(jonm_G_mids(ctx), error = function(e) {
    if (ctx$prod) stop(e)
    structure(list(message = conditionMessage(e)), class = "jonm_mi_error")
  })
  unavailable <- inherits(mi, "jonm_mi_error")
  diagnostics <- if (unavailable) mi else {
    mids <- mi$mids
    pred <- mids$predictorMatrix
    pred_table <- data.frame(variable = rownames(pred), pred, check.names = FALSE)
    vars <- c("age", "sex_n", "night", "wkhours", "time_code")
    missing <- data.frame(variable = vars, n_missing = vapply(vars, function(v) sum(is.na(mi$frame[[v]])), integer(1)),
      predictors_configured = vapply(vars, function(v) paste(colnames(pred)[pred[v, ] != 0], collapse = "; "), character(1)))
    logged <- jonm_G_logged_events(mids$loggedEvents, mids$m, mi$fingerprint$maxit)
    cm <- mids$chainMean
    cv <- mids$chainVar
    chains <- expand.grid(variable = dimnames(cm)[[1]], iteration = seq_len(dim(cm)[2]), chain = seq_len(dim(cm)[3]), stringsAsFactors = FALSE)
    chains$mean <- as.vector(cm)
    chains$variance <- as.vector(cv)
    chains$sd <- sqrt(chains$variance)
    conv <- do.call(rbind, lapply(vars, function(v) {
      last <- chains[chains$variable == v & chains$iteration == dim(cm)[2], "mean"]
      last <- last[is.finite(last)]
      m_at <- function(it) {
        x <- chains$mean[chains$variable == v & chains$iteration == it]
        if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
      }
      data.frame(variable = v, last_mean_spread = if (length(last)) diff(range(last)) else NA_real_,
        drift_5_to_10 = if (dim(cm)[2] >= 10) m_at(10) - m_at(5) else NA_real_)
    }))
    plotdata <- rbind(data.frame(chains[c("variable", "iteration", "chain")], statistic = "Mean", value = chains$mean),
                      data.frame(chains[c("variable", "iteration", "chain")], statistic = "SD", value = chains$sd))
    plotdata <- plotdata[plotdata$variable %in% vars & is.finite(plotdata$value), ]
    trace <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_G_trace.png"))
    plot <- ggplot2::ggplot(plotdata, ggplot2::aes(x = iteration, y = value, colour = factor(chain), group = chain)) +
      ggplot2::geom_line() + ggplot2::facet_wrap(~ variable + statistic, scales = "free_y", nrow = 2) +
      ggplot2::theme_bw() + ggplot2::labs(colour = "Chain")
    if (!nrow(plotdata)) plot <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No estimable chains") + ggplot2::theme_void()
    ggplot2::ggsave(trace_tmp, plot, width = 12, height = 6, device = ragg::agg_png, dpi = 300, bg = "white")
    list(mi = mi, pred = pred_table, chains = chains, logged = logged,
      lines = c(lines(), paste0("Existing mids reused: ", mi$reused), "", md_table(jonm_md_round(missing)), "",
        "The predictor matrix shows the configured predictor set. Terms listed as dropped are absent from those fits.",
        "", "## Terms dropped during MI", "",
        if (nrow(logged)) md_table(logged) else "No terms were dropped.",
        "fits_dropped counts distinct iteration it × imputation im pairs; fits_total is m×maxit. Initialization (it=0/im=0) is excluded from fit counts.", "",
        md_table(jonm_md_round(conv)), "", "spread is the maximum minus minimum chain mean at the final iteration. drift is the difference in mean across chains between iterations 10 and 5. Synthetic data have too few iterations, yielding NA. Variables with no missing values or no recorded chains also yield NA.",
        paste0("![MI trace](", basename(trace), ")")))
  }
  if (unavailable) cc$imputed_in_mi <- NA_integer_
  dir.create(ctx$OUTDIR, recursive = TRUE, showWarnings = FALSE)
  stage <- tempfile(".jonm_G_", tmpdir = ctx$OUTDIR)
  if (!dir.create(stage)) stop("[G] Cannot create temporary output directory: ", stage)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  staged_ctx <- list(OUTDIR = stage, PREFIX = ctx$PREFIX, prod = ctx$prod,
    N = ctx$N, min_n = ctx$min_n)
  report_lines <- if (unavailable) c(lines(), "MI not available on synth", diagnostics$message,
    "MI did not run, so no values were imputed.") else diagnostics$lines
  report_lines <- c(report_lines, raw_lines)
  paths <- jonm_write(staged_ctx, "G", report_lines, out)
  paths <- c(paths, jonm_csv(staged_ctx, "G", cc, "_complete_case"))
  if (!is.null(raw_split)) paths <- c(paths, jonm_csv(staged_ctx, "G", raw_split, "_blank_vs_unknown"))
  if (!unavailable) {
    paths <- c(paths, jonm_csv(staged_ctx, "G", diagnostics$pred, "_predmatrix"),
      jonm_csv(staged_ctx, "G", diagnostics$chains, "_chains"),
      jonm_csv(staged_ctx, "G", diagnostics$logged, "_logged_events"))
    staged_trace <- file.path(stage, paste0(ctx$PREFIX, "_jonm_r1_G_trace.png"))
    if (!file.copy(trace_tmp, staged_trace)) stop("[G] Failed to save temporary trace plot: ", staged_trace)
    paths <- c(paths, staged_trace)
    if (length(diagnostics$mi$saved)) {
      staged_mids <- file.path(stage, basename(diagnostics$mi$saved))
      saveRDS(list(mids = diagnostics$mi$mids, fingerprint = diagnostics$mi$fingerprint), staged_mids)
      paths <- c(paths, staged_mids)
    }
  }
  destinations <- file.path(ctx$OUTDIR, basename(paths))
  if (is.null(raw_split)) {
    stale <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_G_blank_vs_unknown.csv"))
    unlink(stale)
    if (file.exists(stale)) stop("[G] Cannot remove stale blank/unknown-code breakdown file: ", stale)
  }
  if (unavailable) {
    stale <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_G", c("_predmatrix.csv", "_chains.csv", "_trace.png", "_logged_events.csv")))
    unlink(stale)
    if (any(file.exists(stale))) stop("[G] Cannot remove stale synthetic-data MI diagnostic files")
  }
  for (i in seq_along(paths)) {
    if (!file.rename(paths[i], destinations[i])) stop("[G] Failed to publish output: ", destinations[i])
  }
  invisible(destinations)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_G(ctx)
}
if (sys.nframe() == 0L) main()
