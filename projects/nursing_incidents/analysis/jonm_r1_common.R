# Shared helpers for supplementary analyses; retain the existing cohort derivation and model caches.
find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}

jonm_paths <- function(prod = FALSE, root = find_root()) {
  proj <- file.path(root, "projects", "nursing_incidents")
  analysis <- file.path(proj, "analysis")
  outdir <- file.path(proj, "output")
  prefix <- if (prod) "prod" else "synth"
  list(proj = proj, analysis = analysis, derive = file.path(analysis, "derive_cohort.R"),
       outdir = outdir, bunruihyo = file.path(outdir, "bunruihyo_種類_発生場面_事例の内容.csv"),
       sensitivity = file.path(outdir, paste0(prefix, "_sensitivity.rds")),
       mice_cache = file.path(outdir, paste0(prefix, "_mice_cache.rds")))
}
source(file.path(jonm_paths()$analysis, "naiyo_top6.R"), local = TRUE)
JONM_RESIDUAL_CODES <- c(123L, 124L, 125L, 126L, 131L, 132L, 137L)
JONM_TIE_NOTE <- "Ranks use average ties. Top k means rank <= k; ties across the cutoff may yield fewer than k types."

jonm_load <- function(prod = FALSE) {
  e <- new.env(parent = environment(jonm_load))
  assign("prod", prod, envir = e)
  sys.source(jonm_paths(prod)$derive, envir = e)
  e$min_n <- if (prod) 50L else 1L
  e$paths <- jonm_paths(prod)
  e$label_en <- e$shurui_en
  e$label_en["66"] <- "Limb surgery"
  e$label_en["123"] <- "Other medication"
  if (prod) {
    z <- e$co[e$co$shurui %in% 123L, ]
    stopifnot("code 123 must have non-missing Medication category" =
                all(!is.na(z$gaiyo) & z$gaiyo == 5))
  }
  e$label_ja <- character(0)
  if (file.exists(e$paths$bunruihyo)) {
    z <- read.csv(e$paths$bunruihyo, fileEncoding = "UTF-8-BOM", check.names = FALSE)
    z <- z[z$変数 == "種類", ]
    e$label_ja <- setNames(as.character(z$ラベル), as.character(z$コード))
  } else warning("Classification CSV missing: Japanese labels are NA")
  e
}

jonm_label_en <- function(code, ctx) unname(ctx$label_en[as.character(code)])
jonm_type_set <- function(ctx, min_n = ctx$min_n) {
  z <- as.data.frame(ctx$build_fig1_data(min_n))
  z$code <- as.integer(names(ctx$shurui_en)[match(as.character(z$shurui_f), ctx$shurui_en)])
  attr(z, "min_n") <- min_n
  z
}
jonm_labels <- function(ctx, codes) {
  data.frame(code = as.integer(codes), label_ja = unname(ctx$label_ja[as.character(codes)]),
             label_en = jonm_label_en(codes, ctx), stringsAsFactors = FALSE)
}
jonm_csv <- function(ctx, letter, df, suffix = "") {
  dir.create(ctx$OUTDIR, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_", letter, suffix, ".csv"))
  write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
  path
}
jonm_md_round <- function(df) {
  for (nm in names(df)) {
    x <- df[[nm]]
    if (!is.double(x)) next
    digits <- if (grepl("(^|_)pct($|_)", nm)) 1L else if (
      grepl("(^|_)rank($|_)", nm)) 1L else if (
      nm %in% c("delta_or", "ratio_or") || grepl("log_or$", nm)) 3L else if (
      grepl("(^|_)or($|_)", nm) || nm %in% c("primary_lower", "primary_upper", "scenario_lower", "scenario_upper")) 2L else if (
      nm %in% c("rho", "ci_lower", "ci_upper", "mean", "sd", "rate", "p_top6", "p_top10") ||
      grepl("^bootstrap_", nm)) 3L else NA_integer_
    whole <- is.finite(x) & x == trunc(x)
    if (is.na(digits)) {
      if (all(is.na(x) | whole)) next
      digits <- 3L
    }
    value <- rep(NA_character_, length(x))
    keep <- !is.na(x)
    value[keep] <- formatC(x[keep], format = "f", digits = digits)
    if (grepl("(^|_)rank($|_)", nm)) value[whole] <- formatC(x[whole], format = "f", digits = 0L)
    df[[nm]] <- value
  }
  df
}
jonm_write <- function(ctx, letter, md_lines, csv_df = NULL, csv_suffix = "") {
  dir.create(ctx$OUTDIR, recursive = TRUE, showWarnings = FALSE)
  csv <- if (!is.null(csv_df)) jonm_csv(ctx, letter, csv_df, csv_suffix) else character(0)
  path <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_", letter, ".md"))
  scripts <- c(A = "A_fulltable", B = "B_bootstrap", C = "C_threshold", D = "D_outcome_bounds",
               E = "E_crosstab", F = "F_period", G = "G_missing", H = "H_sens_scale",
               J = "J_figure2", K = "K_submission_tables")
  header <- c(paste0("# Supplementary analysis ", letter), "",
              paste0("Data: ", if (ctx$prod) "Production r19" else "Synthetic 100-row data; smoke check only"),
              paste0("Analysis N: ", ctx$N), paste0("Type selection min_n: ", ctx$min_n),
              paste0("Script: jonm_r1_", scripts[[letter]], ".R"),
              paste0("Generated at: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "")
  writeLines(enc2utf8(c(header, md_lines)), path, useBytes = TRUE)
  invisible(c(path, csv))
}
jonm_topk <- function(rate, k) which(rank(-rate, ties.method = "average", na.last = "keep") <= k)
jonm_parent <- function(x) {
  counts <- sort(table(as.character(x), useNA = "no"), decreasing = TRUE)
  list(parent_category = if (length(counts) == 1L) names(counts) else
         paste(sprintf("%s (%d)", names(counts), as.integer(counts)), collapse = "; "),
       n_parent_categories = length(counts), missing_gaiyo = sum(is.na(x)))
}
jonm_replicate <- function(code, severe, codes, indices = seq_along(code)) {
  ix <- match(code[indices], codes)
  n <- tabulate(ix, nbins = length(codes))
  s <- tabulate(ix[which(severe[indices] %in% TRUE)], nbins = length(codes))
  rate <- s / n
  rate[n == 0] <- NA_real_
  keep <- is.finite(rate)
  rho <- if (sum(keep) >= 3L) suppressWarnings(cor(n[keep], rate[keep], method = "spearman")) else NA_real_
  list(n = n, severe_n = s, rate = rate, rank = rank(-rate, ties.method = "average", na.last = "keep"),
       rho = rho, zero = any(n == 0))
}
jonm_stats <- function(ctx, data = ctx$co, codes = jonm_type_set(ctx)$code, outcome = "severe") {
  r <- jonm_replicate(data$shurui, data[[outcome]], codes)
  cbind(jonm_labels(ctx, codes), n = r$n, severe_n = r$severe_n, rate = r$rate, severity_rank = r$rank)
}
jonm_rho <- function(ctx, z) {
  keep <- is.finite(z$n) & is.finite(z$rate)
  r <- if (sum(keep) >= 3L) ctx$spearman_ci(z$n[keep], z$rate[keep]) else
    list(rho = NA_real_, lo = NA_real_, hi = NA_real_)
  data.frame(rho = r$rho, ci_lower = r$lo, ci_upper = r$hi)
}
jonm_top_text <- function(z, k, small = FALSE) {
  i <- jonm_topk(z$rate, k)
  if (!length(i)) return("(none)")
  paste(paste0(z$code[i], ": ", z$label_en[i], if (small) ifelse(z$n[i] < 50, "†", "") else ""), collapse = "; ")
}
jonm_summary <- function(ctx, z, reference = z, name = "primary", scenario_N = ctx$N) {
  a <- z$code[jonm_topk(z$rate, 6)]
  b <- reference$code[jonm_topk(reference$rate, 6)]
  cbind(data.frame(scenario = name, scenario_N = scenario_N, types = sum(z$n > 0), covered = sum(z$n),
                   covered_pct = if (scenario_N > 0) 100 * sum(z$n) / scenario_N else NA_real_), jonm_rho(ctx, z),
        data.frame(top6 = jonm_top_text(z, 6), overlap6 = length(intersect(a, b)), identical6 = setequal(a, b),
                   top10 = jonm_top_text(z, 10), overlap10 = length(intersect(z$code[jonm_topk(z$rate, 10)],
                     reference$code[jonm_topk(reference$rate, 10)]))))
}
jonm_period <- function(year) {
  as.character(cut(year, breaks = c(2012, 2016, 2020, 2024),
                   labels = c("2013–2016", "2017–2020", "2021–2024")))
}
jonm_severe_cell <- function(jiko, chiryo) (jiko == 1) | (jiko %in% c(2, 3) & !is.na(chiryo) & chiryo == 3)
jonm_delta <- function(primary_or, scenario_or, primary_log = log(primary_or), scenario_log = log(scenario_or)) {
  data.frame(delta_or = scenario_or - primary_or, ratio_or = scenario_or / primary_or,
             delta_log_or = scenario_log - primary_log, abs_delta_log_or = abs(scenario_log - primary_log))
}
jonm_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(rep(NA_real_, length(p)))
  unname(quantile(x, p, type = 7))
}
jonm_estimability <- "NA correlations and intervals are not estimable (fewer than 3 types, zero variance, or too few types for CI calculation). CIs use the Bonett–Wright method."

JONM_CATEGORIES <- c("Care/ADL support" = "Care and daily-living support",
  "Drain/tube" = "Drains and tubes", "Medication" = "Medication",
  "Treatment/procedure" = "Treatment and procedure", "Medical devices" = "Medical devices",
  "Examination" = "Examination", "Blood transfusion" = "Blood transfusion", "Other" = "Other")

jonm_main_parent <- function(x) {
  x <- as.character(x[!is.na(x)])
  if (!length(x)) return(NA_character_)
  counts <- table(factor(x, levels = union(names(JONM_CATEGORIES), x)))
  names(counts)[which.max(counts)]
}
