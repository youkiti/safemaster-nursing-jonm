find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

n_pass <- 0L
ok <- function(label, expr) {
  if (!isTRUE(expr)) stop(paste("FAIL:", label))
  n_pass <<- n_pass + 1L
  cat("PASS:", label, "\n")
}
ok("source does not load data", !exists("co", inherits = FALSE))
ok("Wilson 81/263", max(abs(wilson_ci(81, 263) - c(.2553, .3662))) < 1e-4)
ok("average ranks handle the cutoff tie", identical(jonm_topk(c(.9, .8, .8, .1), 2), 1L))
ok("NA is excluded from the top set", identical(jonm_topk(c(NA, .8, .2), 1), 2L))
ok("empty input gives an empty top set", length(jonm_topk(numeric(), 6)) == 0L)
p <- jonm_parent(c(rep("Drain/tube", 3), "Treatment/procedure", NA))
ok("parent category string includes counts", p$parent_category == "Drain/tube (3); Treatment/procedure (1)" &&
     p$n_parent_categories == 2L && p$missing_gaiyo == 1L)
ok("single parent category", jonm_parent(c("Medication", "Medication"))$parent_category == "Medication")
ok("empty input has no parent categories", jonm_parent(character())$n_parent_categories == 0L)
md_digits <- c(rho = 3L, ci_lower = 3L, ci_upper = 3L,
  bootstrap_median = 3L, bootstrap_lower = 3L, bootstrap_upper = 3L, mean = 3L, sd = 3L,
  p_top6 = 3L, p_top10 = 3L, rate = 3L,
  severe_rate_pct = 1L, ci_lower_pct = 1L, ci_upper_pct = 1L, covered_pct = 1L,
  ambiguous_pct_primary = 1L, or = 2L, or_lower = 2L, or_upper = 2L,
  primary_or = 2L, primary_lower = 2L, primary_upper = 2L,
  scenario_or = 2L, scenario_lower = 2L, scenario_upper = 2L,
  delta_or = 3L, ratio_or = 3L, delta_log_or = 3L, abs_delta_log_or = 3L,
  max_abs_delta_log_or = 3L, other_double = 3L)
md_input <- as.data.frame(setNames(rep(list(c(.05, NA_real_, 1)), length(md_digits)), names(md_digits)))
md_output <- jonm_md_round(md_input)
for (nm in names(md_digits)) {
  expected <- c(sprintf(paste0("%.", md_digits[[nm]], "f"), .05), NA_character_,
    sprintf(paste0("%.", md_digits[[nm]], "f"), 1))
  ok(paste("Markdown decimal places", nm), identical(md_output[[nm]], expected))
}
rank_input <- data.frame(median_rank = c(1, 2.34, NA), rank_lower = c(1, 2.34, NA),
  rank_upper = c(1, 2.34, NA), severity_rank = c(1, 2.34, NA), freq_rank = c(1, 2.34, NA))
ok("integer and fractional ranks", all(vapply(jonm_md_round(rank_input),
  function(x) identical(x, c("1", "2.3", NA_character_)), logical(1))))
unchanged <- data.frame(n = c(1L, NA_integer_), double_count = c(2, NA_real_),
  label = c("0.050", NA_character_), flag = c(TRUE, NA))
ok("preserves integers, whole-number counts, text, and logical values", identical(jonm_md_round(unchanged), unchanged))
ok("NA is blank in Markdown", identical(md_table(md_output)[4],
  paste0("| ", paste(rep("", ncol(md_output)), collapse = " | "), " |")))
ok("handles an empty table", nrow(jonm_md_round(md_input[FALSE, ])) == 0L)
local({
  outdir <- tempfile("jonm_md_round_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE))
  ctx <- list(OUTDIR = outdir, PREFIX = "synth")
  original <- data.frame(rho = c(-.0393621243536484, NA), covered_pct = c(86.5973276085428, NA))
  before <- jonm_csv(ctx, "test", original, "_before")
  display <- jonm_md_round(original)
  after <- jonm_csv(ctx, "test", original, "_after")
  ok("Markdown formatting preserves CSV precision and input",
    identical(readBin(before, "raw", n = file.info(before)$size),
      readBin(after, "raw", n = file.info(after)$size)) &&
      identical(original$rho, c(-.0393621243536484, NA_real_)) &&
      identical(original$covered_pct, c(86.5973276085428, NA_real_)) &&
      identical(display$rho, c("-0.039", NA_character_)))
})
# Outcomes are constant within each type, so seeded resampling preserves the hand-calculated rates.
set.seed(20261128L)
code <- rep(1:3, each = 20)
severe <- code == 1
indices <- sample.int(length(code), length(code), replace = TRUE)
r <- jonm_replicate(code, severe, 1:3, indices)
ok("bootstrap denominators", identical(r$n, as.integer(c(sum(indices <= 20), sum(indices > 20 & indices <= 40), sum(indices > 40)))))
ok("bootstrap rates and ranks", identical(r$rate, c(1, 0, 0)) && identical(r$rank, c(1, 2.5, 2.5)))
r <- jonm_replicate(c(1, 1, 2, 2, 3, 3), c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE), 1:3,
                     c(1, 1, 2, 3, 4, 5))
ok("nonconstant rates match hand calculations", identical(r$n, c(3L, 2L, 1L)) &&
     max(abs(r$rate - c(2/3, 1, 0))) < 1e-12 && identical(r$rank, c(2, 1, 3)))
r <- jonm_replicate(c(1, 2), c(TRUE, FALSE), 1:3)
ok("absent type gives NA rate, rank, and correlation", r$zero && is.na(r$rate[3]) && is.na(r$rank[3]) && is.na(r$rho))
ok("period boundaries", identical(jonm_period(c(2016, 2017, 2020, 2021)),
  c("2013–2016", "2017–2020", "2017–2020", "2021–2024")))
delta <- jonm_delta(.78, .55)
ok("OR difference", abs(delta$delta_or + .23) < 1e-12)
ok("log OR difference", abs(delta$delta_log_or + .3494) < 1e-3)
ok("severe outcome cells", identical(jonm_severe_cell(c(1, 1, 2, 3, 2, 4, 5), c(NA, 1, 3, 3, NA, 3, 3)),
  c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)))
ok("death is severe even with an unknown treatment code", identical(jonm_severe_cell(1:5, rep(4, 5)),
  c(TRUE, FALSE, FALSE, FALSE, FALSE)))
ok("severe cells with Other code treatment values", identical(jonm_severe_cell(1:5, rep("Other code", 5)),
  c(TRUE, FALSE, FALSE, FALSE, FALSE)))
local({
  env <- new.env()
  sys.source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_G_missing.R"), envir = env)
  map <- read.csv(file.path(find_root(), "shared", "unknown_code_map.csv"),
    fileEncoding = "UTF-8-BOM", check.names = FALSE)
  display <- env$jonm_G_unknown_map(map)
  hours <- grepl("勤務時間", display$変数名)
  ok("unknown-code table preserves the greater-than-168 operator",
    any(hours) && all(display$ルール[hours] == ">") && all(display$不明コード[hours] == 168) &&
      any(grepl("ルール", md_table(display), fixed = TRUE)))
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  fp <- list(derive_cohort_md5 = "current", N = 10L, m = 20L)
  frame <- data.frame(x = c(1, NA), group = factor(c("a", "b")))
  equivalent <- data.frame(x = c(1, NA), group = c("a", "b"))
  changed <- equivalent
  changed$x[1] <- 2
  ok("mids data compares factors as text", env$jonm_G_same_data(frame, equivalent))
  ok("mids data detects value, column order, and row order mismatches",
    !env$jonm_G_same_data(frame, changed) &&
      !env$jonm_G_same_data(frame, equivalent[c("group", "x")]) &&
      !env$jonm_G_same_data(frame, equivalent[2:1, ]))
  events <- data.frame(it = c(1L, 1L, 1L, 2L, 1L, 0L), im = c(1L, 1L, 2L, 1L, 1L, 0L),
    dep = c("night", "night", "night", "night", "age", ""),
    meth = "pmm", out = c("a, b", "a", "a", "b", "a", "constant"))
  logged <- env$jonm_G_logged_events(events, 2L, 2L)
  ok("loggedEvents splits terms and counts distinct it-by-im pairs per dep",
    identical(logged$dep, c("night", "night", "age", "")) &&
      identical(logged$term, c("a", "b", "a", "constant")) &&
      identical(logged$fits_dropped, c(2L, 2L, 1L, 0L)) && all(logged$fits_total == 4L))
  ok("NULL or empty loggedEvents gives a header-only table",
    identical(env$jonm_G_logged_events(NULL, 2L, 2L),
      env$jonm_G_logged_events(events[FALSE, ], 2L, 2L)) &&
      identical(names(env$jonm_G_logged_events(NULL, 2L, 2L)),
        c("dep", "term", "fits_dropped", "fits_total")) &&
      nrow(env$jonm_G_logged_events(NULL, 2L, 2L)) == 0L)
  read_error <- function() tryCatch({
    env$jonm_G_cached_mids(path, fp, TRUE, frame)
    "did not stop"
  }, error = conditionMessage)
  message <- read_error()
  ok("missing production mids stops with the path", grepl(path, message, fixed = TRUE) && grepl("missing", message, fixed = TRUE))
  writeLines("not an RDS", path)
  message <- suppressWarnings(read_error())
  ok("unreadable production mids stops with the path", grepl(path, message, fixed = TRUE) && grepl("unreadable", message, fixed = TRUE))
  mids <- structure(list(marker = "original", data = frame), class = "mids")
  saveRDS(list(mids = mids, fingerprint = modifyList(fp, list(derive_cohort_md5 = "old", m = 2L))), path)
  message <- read_error()
  ok("production mids fingerprint mismatch stops with path and changed fields",
    grepl(path, message, fixed = TRUE) && grepl("fingerprint mismatch: derive_cohort_md5, m", message, fixed = TRUE))
  ok("synthetic mids fingerprint mismatch falls back to recomputation",
    is.null(suppressMessages(env$jonm_G_cached_mids(path, fp, FALSE, frame))))
  saveRDS(list(mids = mids, fingerprint = fp), path)
  ok("matching production mids returns the original result", identical(env$jonm_G_cached_mids(path, fp, TRUE, frame), mids))
  saveRDS(list(mids = structure(list(data = changed), class = "mids"), fingerprint = fp), path)
  message <- read_error()
  ok("production mids data mismatch stops with path and reason",
    grepl(path, message, fixed = TRUE) && grepl("data mismatch", message, fixed = TRUE))
  ok("synthetic mids data mismatch falls back to recomputation",
    is.null(suppressMessages(env$jonm_G_cached_mids(path, fp, FALSE, frame))))
  saveRDS(list(fingerprint = fp), path)
  message <- read_error()
  ok("missing mids entry in production cache stops execution", grepl("unreadable", message, fixed = TRUE))
})
local({
  env <- new.env()
  sys.source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_G_missing.R"), envir = env)
  sys.source(file.path(find_root(), "shared", "safe_cols.R"), envir = env)
  columns <- env$jonm_G_raw_columns()
  raw <- as.data.frame(setNames(rep(list(rep("1", 5)), length(columns)), columns),
    check.names = FALSE, stringsAsFactors = FALSE)
  raw$事例ID <- paste0("id", 1:5)
  raw$治療の程度 <- c("", "4", "2", "3", "01.00")
  raw$発生時間帯 <- c("", "13", "2", "3", "1")
  raw[["直前１週間の当直・夜勤回数_1"]] <- c("7", "8", "2", "3", "1")
  raw[["直前１週間の当直・夜勤回数_2"]][1] <- ""
  raw[["直前１週間の勤務時間_1"]] <- c("168", "169", "2", "3", "1")
  raw[["直前１週間の勤務時間_2"]][1] <- ""
  d <- raw
  for (nm in columns[-1]) {
    unknown <- if (grepl("当直・夜勤回数", nm)) d[[nm]] == "8" else if (
      grepl("勤務時間", nm)) as.numeric(d[[nm]]) > 168 else if (
      nm == "発生時間帯") d[[nm]] == "13" else d[[nm]] == "4"
    d[[nm]][d[[nm]] == "" | (!is.na(unknown) & unknown)] <- NA_character_
  }
  d$治療の程度[5] <- "1"
  names(d)[names(d) == "治療の程度"] <- "治療の程度...99"
  co <- data.frame(id = raw$事例ID, night = c(NA, NA, 2, NA, 1),
    wkhours = c(NA, NA, 2, NA, 1), time_code = c(NA, NA, 2, 3, 1),
    chiryo = c(NA, NA, 2, 3, 1))
  ctx <- list(d = d, col_first = env$col_first, first_nurse_idx = c(2L, 1L, 1L, NA, 1L),
    co = co[c(5, 4, 3, 1, 2), ])
  shuffled <- raw[c(3, 1, 5, 2, 4), ]
  split <- env$jonm_G_raw_split(ctx, shuffled)
  ctx_env <- list2env(ctx[setdiff(names(ctx), "col_first")], parent = env)
  ok("environment ctx finds the derivation col_first in its parent",
    identical(env$jonm_G_raw_split(ctx_env, shuffled), split))
  ok("counts blank, unknown, valid, and no-nurse-slot values by ID and selected nurse",
    identical(split$variable, c("night", "wkhours", "time_code", "chiryo")) &&
      all(split$blank == 1) && all(split$unknown_code == 1) &&
      identical(split$valid, c(2L, 2L, 3L, 3L)) &&
      identical(split$no_nurse_slot, c(1L, 1L, 0L, 0L)) &&
      identical(split$cohort_na, c(3L, 3L, 2L, 2L)))
  hours <- env$jonm_G_raw_count(c("", "169", "168", "999", "0"),
    c(NA, NA, 168, NA, 0), "wkhours")
  ok("168 work hours is valid and values above 168 are unknown", hours$blank == 1L &&
    hours$unknown_code == 2L && hours$valid == 2L && hours$cohort_na == 3L)
  ctx_subset <- ctx
  ctx_subset$co <- co[c(5, 3), ]
  subset <- env$jonm_G_raw_split(ctx_subset, shuffled)
  ok("validates all reports before counting only the analysis cohort", all(subset$valid == 2L) && all(subset$cohort_na == 0L))
  error_text <- function(expr) tryCatch({ force(expr); "did not stop" }, error = conditionMessage)
  small_map <- data.frame(変数名 = rev(columns[-1]), NA化件数 = 0L, check.names = FALSE)
  small_map$NA化件数[small_map$変数名 %in% c("治療の程度", "発生時間帯",
    "直前１週間の当直・夜勤回数_1", "直前１週間の勤務時間_1")] <- 1L
  ok("unknown-code totals match all extracted rows by column name",
    env$jonm_G_check_unknown_totals(shuffled, small_map))
  wrong_map <- small_map
  wrong_map$NA化件数[wrong_map$変数名 == "治療の程度"] <- 2L
  message <- error_text(env$jonm_G_check_unknown_totals(shuffled, wrong_map))
  ok("unknown-code count mismatch stops with column name and both counts",
    grepl("治療の程度 (extracted=1, converted to NA=2)", message, fixed = TRUE))
  missing_map <- small_map[small_map$変数名 != "直前１週間の勤務時間_10", ]
  message <- error_text(env$jonm_G_check_unknown_totals(shuffled, missing_map))
  ok("missing map row stops with column name and both counts even for zero counts",
    grepl("直前１週間の勤務時間_10 (extracted=0, converted to NA=NA (no matching row))", message, fixed = TRUE))
  synth <- ctx
  synth$prod <- FALSE
  for (nm in columns[-1]) {
    target <- if (nm == "治療の程度") "治療の程度...99" else nm
    synth$d[[target]][2] <- raw[[nm]][2]
  }
  synth$d[["治療の程度...99"]][2] <- "04.00"
  ok("synthetic d allows numerically equal retained unknown codes",
    identical(env$jonm_G_raw_split(synth, shuffled), split))
  production <- synth
  production$prod <- TRUE
  ok("production rejects the same frame with retained unknown codes",
    grepl("Extracted values differ from d", error_text(env$jonm_G_raw_split(production, shuffled)), fixed = TRUE))
  synth$co$chiryo[synth$co$id == "id2"] <- 4
  synth$co$time_code[synth$co$id == "id2"] <- 13
  ok("synthetic cohort validation includes NA and retained unknown codes",
    identical(env$jonm_G_raw_split(synth, shuffled), split))
  for (v in c("night", "wkhours", "time_code", "chiryo")) {
    code <- switch(v, night = 8, wkhours = 169, time_code = 13, chiryo = 4)
    count <- env$jonm_G_raw_count(c("", as.character(code), "1"), c(NA, code, 1), v, prod = FALSE)
    ok(paste0("synthetic cohort_na includes unknown codes: ", v), count$cohort_na == 2L)
    ok(paste0("production rejects retained cohort unknown codes: ", v), grepl("cohort_na mismatch",
      error_text(env$jonm_G_raw_count(c("", as.character(code), "1"), c(NA, code, 1), v, prod = TRUE)),
      fixed = TRUE))
  }
  bad_synth <- synth
  bad_synth$d[["直前１週間の勤務時間_1"]][2] <- "999"
  ok("synthetic data rejects different unknown-code values", grepl("直前１週間の勤務時間_1: 1 row(s)",
    error_text(env$jonm_G_raw_split(bad_synth, shuffled)), fixed = TRUE))
  bad_synth <- synth
  bad_synth$d[["治療の程度...99"]][1] <- "4"
  ok("synthetic blanks still require NA in d", grepl("治療の程度: 1 row(s)",
    error_text(env$jonm_G_raw_split(bad_synth, shuffled)), fixed = TRUE))
  bad <- raw
  bad$治療の程度[3] <- "3"
  message <- error_text(env$jonm_G_raw_split(ctx, bad))
  ok("nonmissing value mismatch stops with column and count", grepl("治療の程度: 1 row(s)", message, fixed = TRUE))
  for (i in 1:2) {
    bad_d <- d
    bad_d[["治療の程度...99"]][i] <- "4"
    message <- error_text(env$jonm_G_validate_raw(raw, bad_d, env$col_first))
    ok(paste0("blank or unknown-code NA mismatch stops execution ", i), grepl("治療の程度: 1 row(s)", message, fixed = TRUE))
  }
  bad <- raw
  bad$事例ID[2] <- bad$事例ID[1]
  ok("duplicate extracted IDs stop execution", grepl("事例ID", error_text(env$jonm_G_raw_split(ctx, bad)), fixed = TRUE))
  bad_d <- d
  bad_d$事例ID[2] <- bad_d$事例ID[1]
  ok("duplicate IDs in d stop execution", grepl("事例ID", error_text(env$jonm_G_validate_raw(raw, bad_d, env$col_first)), fixed = TRUE))
  bad <- raw
  bad$事例ID[1] <- "other"
  ok("ID set mismatch stops execution", grepl("ID set mismatch", error_text(env$jonm_G_raw_split(ctx, bad)), fixed = TRUE))
  ok("extracted row count mismatch stops execution", grepl("row count mismatch", error_text(env$jonm_G_raw_split(ctx, raw[-1, ])), fixed = TRUE))
  bad <- ctx
  bad$co$id[1] <- "absent"
  ok("missing cohort IDs stop execution", grepl("cohort IDs", error_text(env$jonm_G_raw_split(bad, raw)), fixed = TRUE))
  bad <- ctx
  bad$co$night[1] <- NA_real_
  ok("cohort_na mismatch stops execution", grepl("cohort_na mismatch: night", error_text(env$jonm_G_raw_split(bad, raw)), fixed = TRUE))
  ok("different NA rows stop execution even when counts match", grepl("cohort_na mismatch", error_text(
    env$jonm_G_raw_count(c("", "1"), c(1, NA), "night")), fixed = TRUE))
})
local({
  env <- new.env()
  sys.source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_A_fulltable.R"), envir = env)
  ctx <- list(co = data.frame(shurui = c(99L, 15L, 99L, 15L, 15L, 1L),
    gaiyo_f = c("Drain/tube", "Medication", "Treatment/procedure", "Medication", "Care/ADL support", "Medication")),
    label_en = c("1" = "Single", "15" = "Frequent", "99" = "Rare"))
  multi <- env$jonm_A_multi(ctx, 15L)
  ok("multiple-parent table includes types below the threshold in code order",
    identical(multi$code, c(15L, 99L)) && identical(multi$n, c(3L, 2L)) &&
      identical(multi$in_type_set, c(TRUE, FALSE)) &&
      multi$parent_category[2] == "Drain/tube (1); Treatment/procedure (1)" &&
      identical(names(multi), c("code", "label_en", "n", "parent_category", "in_type_set")))
})
local({
  env <- new.env()
  sys.source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_run_all.R"), envir = env)
  outdir <- tempfile("jonm_status_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE))
  ctx <- list(OUTDIR = outdir, PREFIX = "synth", prod = FALSE)
  script <- file.path(outdir, "failure.R")
  common <- file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R")
  writeLines(c(sprintf("source(%s, local = TRUE)", encodeString(common, quote = '"')), "run_Z <- function(ctx) {",
    "  jonm_csv(ctx, 'Z', data.frame(n = 1L))", "  stop('cached failure')", "}"), script)
  started <- Sys.time()
  status <- env$jonm_run_analysis(ctx, "Z", script)
  ok("failed analysis records ERROR, reason, and existing outputs",
    status$status == "ERROR" && status$message == "cached failure" &&
      status$outputs == "synth_jonm_r1_Z.csv" && nzchar(status$finished_at))
  paths <- env$jonm_write_run_status(ctx, status, started, Sys.time())
  saved <- read.csv(paths[2], check.names = FALSE)
  md <- readLines(paths[1], encoding = "UTF-8")
  ok("run status files save the ERROR row and run details",
    identical(names(saved), c("analysis", "status", "message", "outputs", "finished_at")) &&
      saved$status == "ERROR" && saved$message == "cached failure" &&
      any(grepl("synthetic", md, fixed = TRUE)) &&
      any(grepl("Started at:", md, fixed = TRUE)) && any(grepl("Finished at:", md, fixed = TRUE)) &&
      any(grepl("Files not listed here", md, fixed = TRUE)))
  env$commandArgs <- function(trailingOnly) character()
  env$jonm_paths <- function(prod) list(outdir = outdir)
  env$jonm_load <- function(prod) stop("init failure")
  message <- tryCatch({ env$main(); "did not stop" }, error = conditionMessage)
  saved <- read.csv(paths[2], check.names = FALSE, colClasses = "character", na.strings = NULL)
  md <- readLines(paths[1], encoding = "UTF-8")
  ok("initialization failure replaces old status with one load ERROR row and rethrows",
    message == "init failure" && nrow(saved) == 1L && saved$analysis == "load" &&
      saved$status == "ERROR" && saved$message == "init failure" && saved$outputs == "" &&
      nzchar(saved$finished_at) && any(grepl("init failure", md, fixed = TRUE)) &&
      !any(grepl("cached failure", md, fixed = TRUE)))
})
local({
  env <- new.env()
  sys.source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_H_sens_scale.R"), envir = env)
  outdir <- tempfile("jonm_sensitivity_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE))
  path <- file.path(outdir, "synth_sensitivity.rds")
  saveRDS(list(), path)
  ctx <- list(OUTDIR = outdir, PREFIX = "synth", prod = FALSE, N = 1L, min_n = 1L,
    co = data.frame(severe = TRUE),
    paths = list(sensitivity = path, analysis = outdir))
  loaded_prod <- NULL
  env$sys.source <- function(file, envir) {
    envir$load_sensitivity <- function(prod) {
      loaded_prod <<- prod
      stop("stale cache")
    }
  }
  paths <- env$run_H(ctx)
  ok("synthetic cache validation failure gives a placeholder with the reason",
    identical(loaded_prod, FALSE) && length(paths) == 1L &&
      any(grepl("stale cache", readLines(paths[1], encoding = "UTF-8"), fixed = TRUE)))
  env$sys.source <- function(file, envir) {
    envir$load_sensitivity <- function(prod) list(
      fingerprint = list(N = 1L, n_severe = 1L),
      primary_reference = list(mm = list(coef_table = data.frame(term = "gaiyo_f", level = "Medication"))),
      s12_1 = list(ok = FALSE, error = "cached scenario error"))
  }
  ctx$prod <- TRUE
  message <- tryCatch({ env$run_H(ctx); "did not stop" }, error = conditionMessage)
  ok("failed production scenario stops with its name and saved error",
    grepl("s12_1", message, fixed = TRUE) && grepl("cached scenario error", message, fixed = TRUE))
  env$sys.source <- function(file, envir) {
    envir$load_sensitivity <- function(prod) list(fingerprint = list(N = 2L, n_severe = 0L))
  }
  message <- tryCatch({ env$run_H(ctx); "did not stop" }, error = conditionMessage)
  ok("production cohort mismatch stops with cached and current N and severe counts",
    grepl("N (cache/current) = 2/1", message, fixed = TRUE) &&
      grepl("severe (cache/current) = 0/1", message, fixed = TRUE))
  ctx$prod <- FALSE
  paths <- env$run_H(ctx)
  ok("synthetic cohort mismatch gives a placeholder with the reason",
    length(paths) == 1L && any(grepl("cohort mismatch",
      readLines(paths[1], encoding = "UTF-8"), fixed = TRUE)))
})
local({
  ok("most frequent parent category", jonm_main_parent(c("Medication", NA, "Drain/tube", "Medication")) == "Medication")
  ok("display order breaks ties", jonm_main_parent(c("Medication", "Drain/tube")) == "Drain/tube")
  ok("all parent categories missing", identical(jonm_main_parent(c(NA, NA)), NA_character_))
})
if (!all(file.exists(c(file.path(find_root(), "data", "safemaster_r19_text.rds"), jonm_paths(TRUE)$bunruihyo)))) {
  cat("SKIP: production J and K checks require the r19 cache and classification CSV\n")
} else local({
  env <- new.env()
  sys.source(file.path(jonm_paths()$analysis, "jonm_r1_K_submission_tables.R"), envir = env)
  ctx <- jonm_load(TRUE)
  z <- env$jonm_J_data(ctx)
  ok("Figure 2 has 55 points", nrow(z) == 55)
  palette <- c("Care/ADL support" = "#0072B2", "Drain/tube" = "#E69F00", Medication = "#009E73",
    "Treatment/procedure" = "#D55E00", "Medical devices" = "#CC79A7", Examination = "#56B4E9")
  first <- vapply(z$code, function(k) {
    parent <- jonm_parent(ctx$co$gaiyo_f[ctx$co$shurui %in% k])$parent_category
    sub(" [(].*$", "", parent)
  }, character(1))
  ok("point colours match the first category in A", all(z$colour == palette[first]))
  ok("all points have a legend entry", all(z$category %in% names(env$JONM_COLOURS)))
  i <- match(122, z$code)
  ok("colour for code 122", z$category[i] == "Care and daily-living support" && z$colour[i] == "#0072B2")
  ok("four multi-category types use the drains and tubes colour", all(z$category[match(c(15, 95, 104, 120), z$code)] == "Drains and tubes"))
  ok("display name for code 66", jonm_labels(ctx, 66)$label_en == "Limb surgery")
  g <- env$jonm_G_variables(ctx)$out
  g <- g[match(c("tenure_grp", "time_shift", "daytype", "n_party"), g$variable), ]
  ok("S15 Table 1 flags and denominators", identical(g$table1, c(TRUE, TRUE, TRUE, FALSE)) &&
    all(g$table1_denominator[1:3] == c(27017, 26428, 27017)) && is.na(g$table1_denominator[4]) &&
    g$analysis_na[2] == 589)
  pooled <- env$jonm_K_combined(ctx)
  ok("pooled meal and transfer counts", all(pooled$n == c(670, 6850)) && all(pooled$severe_n == c(341, 1726)))
  paths <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_B", c(".csv", "_rho.csv")))
  if (!all(file.exists(paths))) {
    cat("SKIP: K table checks require the B CSV files\n")
  } else if (!identical(read.csv(paths[1], fileEncoding = "UTF-8")$label_en, z$label_en)) {
    cat("SKIP: B labels are stale. Run jonm_r1_run_all.R --prod first\n")
  } else {
    tables <- env$jonm_K_tables(ctx)
    ok("tables omit the old label for code 66", !any(grepl("Extremities", unlist(tables), fixed = TRUE)))
  }
})
synthetic_csv <- Sys.getenv("SAFEMASTER_SYNTH_CSV", file.path(find_root(), "data", "架空データ100行_r19.csv"))
if (!file.exists(synthetic_csv)) {
  cat("SKIP: J checks require the synthetic CSV\n")
} else local({
  env <- new.env()
  sys.source(file.path(jonm_paths()$analysis, "jonm_r1_J_figure2.R"), envir = env)
  ctx <- jonm_load(FALSE)
  ctx$OUTDIR <- tempfile("jonm_figure2_")
  on.exit(unlink(ctx$OUTDIR, recursive = TRUE))
  paths <- env$run_J(ctx)
  stem <- file.path(ctx$OUTDIR, "synth_jonm_r1_J")
  ok("J writes both images and summary files", setequal(paths, paste0(stem, c("_figure2.png", "_figure2.svg", ".csv", ".md"))) &&
    all(file.exists(paths)))
  svg <- paste0(stem, "_figure2.svg")
  ok("SVG font family", file.size(svg) > 0 &&
    any(grepl("Times New Roman", readLines(svg, encoding = "UTF-8"), fixed = TRUE)))
})
cat(sprintf("%d checks passed\nALL TESTS PASSED\n", n_pass))
