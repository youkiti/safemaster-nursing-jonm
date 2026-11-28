# =============================================================================
# 91_naiyo_top6_tests.R — Data-free base R tests for naiyo_top6.R.
#
# Mock data exercise statistics, formatting, column selection, and label validation
# without production r19 data.
#
#   Rscript 91_naiyo_top6_tests.R  # Prints "ALL TESTS PASSED" after all checks pass.
#
# Guard against scalar-denominator recycling: ifelse() returns the test length,
# so a scalar test truncates the result to one value, recycled on assignment.
# =============================================================================

find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "naiyo_top6.R"))
stopifnot("source() must not run main()" = !exists("d", inherits = FALSE))

n_pass <- 0L
ok <- function(label, expr) {
  v <- tryCatch(isTRUE(expr), error = function(e) {
    cat("ERROR:", label, "-", conditionMessage(e), "\n"); FALSE })
  cat(if (v) "PASS  " else "FAIL  ", label, "\n")
  if (!v) stop("failed: ", label, call. = FALSE)
  n_pass <<- n_pass + 1L
}

# -----------------------------------------------------------------------------
# 1. Wilson / Newcombe: check published reference values.
# -----------------------------------------------------------------------------
ok("wilson(81/263) = (0.2553, 0.3662)",
   all(abs(wilson_ci(81, 263) - c(0.2553, 0.3662)) < 0.001))
# Newcombe method 10 example: 56/70 vs 48/80 -> difference 0.20, CI (0.0524, 0.3339).
d1 <- newcombe_diff_ci(56, 70, 48, 80)
ok("newcombe(56/70 - 48/80) = (0.052, 0.334)", all(abs(d1 - c(0.0524, 0.3339)) < 0.002))
ok("newcombe is symmetric under sign reversal", all(abs(newcombe_diff_ci(48, 80, 56, 70) + rev(d1)) < 1e-9))
ok("newcombe: zero cells give finite bounds", all(is.finite(newcombe_diff_ci(0, 30, 5, 100))))
ok("newcombe: n=0 gives NA", all(is.na(newcombe_diff_ci(0, 0, 5, 100))))
ok("wilson stays within [0,1]",
   all(vapply(0:20, function(x) all(wilson_ci(x, 20) >= 0 & wilson_ci(x, 20) <= 1), logical(1))))

# -----------------------------------------------------------------------------
# 2. Formatting helpers, including scalar-denominator recycling checks.
# -----------------------------------------------------------------------------
ok(".pc: scalar denominator preserves vector length", identical(.pc(c(1, 2, 7), 10), c(10, 20, 70)))
ok(".pc: zero denominator gives NA", all(is.na(.pc(c(1, 2), 0))))
ok(".np: scalar denominator preserves vector length", length(.np(c(1, 2, 3), 10)) == 3)
mt <- md_table(data.frame(A = c("x|y", "z"), B = c(1, 2), check.names = FALSE), align = c("l", "r"))
ok("md_table: header, separator, and body", length(mt) == 4)
ok("md_table: escapes pipes", grepl("x\\\\|y", mt[3]))
ok("md_table: alignment row", mt[2] == "| :--- | ---: |")
ok("md_table: handles zero rows", length(md_table(data.frame(A = character(0), B = integer(0)))) == 2)

# -----------------------------------------------------------------------------
# 3. Read classification CSVs and verify the frozen map.
# -----------------------------------------------------------------------------
tmpdir <- tempfile(); dir.create(tmpdir)
csv <- file.path(tmpdir, "bunruihyo.csv")
mk <- function(has_code_col) {
  rows <- rbind(
    data.frame(変数 = "種類", コード = 1:137, ラベル = paste0("種類", 1:137)),
    data.frame(変数 = "発生場面", コード = 1:54, ラベル = paste0("場面", 1:54)),
    data.frame(変数 = "事例の内容", コード = 1:156, ラベル = paste0("内容", 1:156)))
  if (!has_code_col) rows$コード <- NULL
  utils::write.csv(rows, csv, row.names = FALSE, fileEncoding = "UTF-8")
}
mk(TRUE)
lab_csv <- read_naiyo_labels(csv)
ok("CSV: reads only the 156 rows of the 事例の内容 block", length(lab_csv) == 156)
ok("CSV: maps labels by code column", unname(lab_csv["78"]) == "内容78")
mk(FALSE)
ok("CSV: uses row order when code column is absent", unname(read_naiyo_labels(csv)["78"]) == "内容78")
ok("CSV: missing file warns and returns empty labels",
   { suppressWarnings(x <- read_naiyo_labels(file.path(tmpdir, "nope.csv"))); length(x) == 0 })

ok("frozen map covers 1..156", length(NAIYO_JA) == 156 && length(NAIYO_EN) == 156)
ok("frozen map works without a CSV", {
  L <- naiyo_labels(file.path(tmpdir, "absent.csv"))
  grepl("not present", attr(L, "source")) && L[["47"]] == "Aspiration (誤嚥)" })

real <- file.path(tmpdir, "real.csv")   # Classification-sheet format: variable, code, label.
writeLines(c("﻿変数,コード,ラベル", sprintf("事例の内容,%s,%s", names(NAIYO_JA), unname(NAIYO_JA))),
           real, useBytes = TRUE)
ok("frozen map matches the classification CSV",
   grepl("verified against", attr(naiyo_labels(real), "source")))
ok("any label change stops execution", {
  x <- readLines(real, warn = FALSE); x[2] <- "事例の内容,1,別ラベル"
  writeLines(x, real, useBytes = TRUE)
  inherits(try(naiyo_labels(real), silent = TRUE), "try-error") })
ok("changed code set stops execution", {
  writeLines(c("﻿変数,コード,ラベル", sprintf("事例の内容,%d,x", 1:10)), real, useBytes = TRUE)
  inherits(try(naiyo_labels(real), silent = TRUE), "try-error") })
labels <- naiyo_labels(file.path(tmpdir, "absent.csv"))
ok("naiyo_label: fallback for unknown and missing codes",
   naiyo_label(999L, labels) == "Code 999" && naiyo_label(NA_integer_, labels) == "(missing)")

# -----------------------------------------------------------------------------
# 4. Distinguish coded content (column 260) from free text (column 273).
# -----------------------------------------------------------------------------
set.seed(1)
n <- 400
d <- data.frame(
  `事例ID`       = sprintf("ID%04d", 1:n),
  `事例の内容`   = as.character(sample(c(1:20, NA), n, TRUE)),           # Coded column.
  `事例の内容.1` = sample(c("転倒した", "誤嚥した", NA), n, TRUE),        # Free-text column.
  check.names = FALSE, stringsAsFactors = FALSE)
ok("selects the coded column", resolve_naiyo_code(d)$column == "事例の内容")
ok("codes stay within 1..156",
   { r <- resolve_naiyo_code(d); all(is.na(r$code) | (r$code >= 1 & r$code <= 156)) })
d_sw <- d[, c(1, 3, 2)]; names(d_sw) <- c("事例ID", "事例の内容", "事例の内容.1")
ok("selects the coded column after reordering", resolve_naiyo_code(d_sw)$column == "事例の内容.1")
d_bad <- d; d_bad$`事例の内容`[1] <- "999"
ok("out-of-range value stops execution", inherits(try(resolve_naiyo_code(d_bad), silent = TRUE), "try-error"))
ok("out-of-range value warns in lenient mode",
   inherits(tryCatch(resolve_naiyo_code(d_bad, .strict = FALSE), warning = function(w) w), "warning"))
ok("missing target column stops execution",
   inherits(try(resolve_naiyo_code(d[, 1, drop = FALSE]), silent = TRUE), "try-error"))

d2 <- data.frame(id = d$`事例ID`, shurui = sample(c(80, 33, 77, 78, 40, 39, 1), n, TRUE),
                 stringsAsFactors = FALSE)
d2$severe <- runif(n) < ifelse(d2$shurui %in% c(80, 33), 0.45, 0.25)
co_n <- attach_naiyo_code(d2, d, d2)
ok("attaches codes to the cohort by 事例ID", sum(!is.na(co_n$naiyo_code)) > 0)
ok("duplicate 事例ID stops execution", {
  dup <- d2; dup$id[2] <- dup$id[1]
  inherits(try(attach_naiyo_code(dup, d, dup), silent = TRUE), "try-error") })

# -----------------------------------------------------------------------------
# 5. Breakdown tables with the Table 1 column structure.
# -----------------------------------------------------------------------------
sub <- co_n[co_n$shurui == 78, ]
tb  <- naiyo_breakdown_table(sub, labels)
nn  <- attr(tb, "n"); num <- attr(tb, "numbers")
ok("columns follow Table 1 order",
   identical(names(tb), c("Sub-classification (事例の内容)", "Code", "Overall, n (%)",
                          "Non-severe, n (%)", "Severe, n (%)", "Severe rate within row, %",
                          "Difference, %pt", "95% CI")))
ok("includes a Total row", tb[nrow(tb), 1] == "**Total**")
ok("Non-severe + Severe = Overall", nn[["non_severe"]] + nn[["severe"]] == nrow(sub))
ok("counts sum to the type total", sum(num$n) == nrow(sub))
ok("Overall column percentages sum to 100", abs(sum(num$pct_all) - 100) < 1e-6)
ok("Severe column percentages sum to 100", abs(sum(num$pct_sev, na.rm = TRUE) - 100) < 1e-6)
ok("Non-severe column percentages sum to 100", abs(sum(num$pct_non, na.rm = TRUE) - 100) < 1e-6)
ok("Difference = Severe% - Non-severe%", all(abs(num$diff_pp - (num$pct_sev - num$pct_non)) < 1e-9))
ok("95% CI contains the point estimate",
   all(is.na(num$ci_low) | (num$ci_low <= num$diff_pp + 1e-9 & num$diff_pp - 1e-9 <= num$ci_high)))
ok("row percentage = Severe / n", all(abs(num$row_rate - 100 * num$n_sev / num$n) < 1e-9))
ok("with_row_rate=FALSE omits the extra column",
   !("Severe rate within row, %" %in% names(naiyo_breakdown_table(sub, labels, with_row_rate = FALSE))))
sub_m <- sub; sub_m$naiyo_code[1:3] <- NA
ok("missing values get a separate row and stay in the denominator", {
  t2 <- naiyo_breakdown_table(sub_m, labels)
  any(is.na(attr(t2, "numbers")$code)) && sum(attr(t2, "numbers")$n) == nrow(sub_m) })
ok("SMD is NA for a single level", is.na(naiyo_smd(rep("a", 6), rep("x", 6))$estimate))
ok("SMD returns a list",
   all(c("estimate", "conf.low", "conf.high") %in%
         names(naiyo_smd(c("a", "a", "b", "b", "a", "b"), c("x", "x", "x", "y", "y", "y")))))

# -----------------------------------------------------------------------------
# 6. Validation and output using a mock cohort with the reference counts.
# -----------------------------------------------------------------------------
ok("count mismatch stops execution in strict mode",
   inherits(try(verify_top6(co_n, .strict = TRUE), silent = TRUE), "try-error"))
ok("count mismatch warns in lenient mode",
   inherits(tryCatch(verify_top6(co_n, .strict = FALSE), warning = function(w) w), "warning"))

set.seed(42)
mk_shurui <- function(code, cnt, rate, codes) data.frame(
  id = sprintf("S%d_%04d", code, seq_len(cnt)), shurui = code,
  severe = seq_len(cnt) <= round(cnt * rate),
  naiyo_code = sample(codes, cnt, TRUE), stringsAsFactors = FALSE)
mock <- rbind(
  mk_shurui(80, 86, 0.45, c(32, 87, 102)), mk_shurui(33, 65, 0.44, c(47, 120)),
  mk_shurui(77, 137, 0.43, c(47, 44, 97)), mk_shurui(78, 382, 0.42, c(47, 97, 44, 46)),
  mk_shurui(40, 151, 0.41, c(47, 25)),     mk_shurui(39, 54, 0.40, c(66, 84)),
  mk_shurui(12, 6063, 0.24, c(97, 98)),    mk_shurui(111, 900, 0.20, c(97, 80)))
mock$naiyo_code[c(1, 2, 500)] <- NA

ver <- verify_top6(mock, .strict = TRUE)
ok("matching the six expected counts passes", all(ver$n_observed == TOP6_SHURUI$n_expected))
ok("top six rankings match", isTRUE(ver$top6_matches))
ok("ranking has at most 10 rows", nrow(ver$rank10) <= 10)

tabs <- build_naiyo_top6(mock, labels)
ok("builds tables for six types",
   length(tabs) == 6 && all(vapply(tabs, function(x) !is.null(x$table), logical(1))))
ok("type with zero cases has table=NULL",
   is.null(build_naiyo_top6(mock[mock$shurui == 80, ], labels)[[2]]$table))

md <- render_naiyo_md(tabs, ver,
                      list(column = "事例の内容", column_index = 260L, numeric_share = 1,
                           n_levels = 147L, n_missing = 3L),
                      labels, nrow(mock), sum(mock$severe), prod = TRUE,
                      stamp = "2026-08-09 00:00:00")
ok("md has sections for all six types",
   all(vapply(TOP6_SHURUI$label_ja, function(s) any(grepl(s, md, fixed = TRUE)), logical(1))))
ok("md has a validation section", any(grepl("^## Validation$", md)))
ok("md has no stray NA values", !any(grepl("\\bNA\\b", md)))
ok("md table rows are formatted", {
  rows <- grep("^\\|", md, value = TRUE)
  all(vapply(strsplit(rows, "|", fixed = TRUE), length, integer(1)) >= 6) })

csv_rows <- naiyo_csv_rows(tabs)
ok("csv has rows for all six types", length(unique(csv_rows$shurui_code)) == 6)
ok("csv counts match each type total", {
  agg <- stats::aggregate(n ~ shurui_code, csv_rows, sum)
  all(agg$n == TOP6_SHURUI$n_expected[match(agg$shurui_code, TOP6_SHURUI$code)]) })
ok("csv: Severe + Non-severe = n", all(csv_rows$n_severe + csv_rows$n_non_severe == csv_rows$n))
ok("csv includes English and Japanese labels",
   all(c("naiyo_label_en", "naiyo_label_ja") %in% names(csv_rows)))
ok("csv keeps missing-value rows", any(is.na(csv_rows$naiyo_code)))
ok("csv can be written and read back", {
  f <- file.path(tmpdir, "out.csv")
  utils::write.csv(csv_rows, f, row.names = FALSE, fileEncoding = "UTF-8")
  nrow(utils::read.csv(f, fileEncoding = "UTF-8")) == nrow(csv_rows) })

cat(sprintf("\n%d/%d checks passed\nALL TESTS PASSED\n", n_pass, n_pass))
