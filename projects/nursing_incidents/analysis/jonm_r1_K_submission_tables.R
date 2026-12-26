find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

for (script in c("D_outcome_bounds", "F_period", "G_missing", "J_figure2"))
  source(file.path(jonm_paths()$analysis, paste0("jonm_r1_", script, ".R")), local = TRUE)

jonm_K_combined <- function(ctx) {
  pooled <- function(group, codes) {
    x <- ctx$co$severe[ctx$co$shurui %in% codes]
    data.frame(group = group, codes = paste(codes, collapse = "+"), n = length(x),
      severe_n = sum(x), severe_pct = if (length(x)) 100 * mean(x) else NA_real_)
  }
  out <- rbind(pooled("Meals", c(77, 40, 78)), pooled("Transfers", c(12, 13)))
  if (ctx$prod) stopifnot(all(out$n == c(670, 6850)), all(out$severe_n == c(341, 1726)))
  out
}

jonm_K_bootstrap <- function(ctx, z) {
  paths <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_B", c(".csv", "_rho.csv")))
  if (!all(file.exists(paths))) stop("[K] Missing CSV from B: ", paste(paths[!file.exists(paths)], collapse = ", "))
  b <- read.csv(paths[1], fileEncoding = "UTF-8")
  r <- read.csv(paths[2], fileEncoding = "UTF-8")
  if (!identical(b$code, z$code) || !identical(b$label_en, z$label_en) ||
      !identical(as.numeric(b$severity_rank), as.numeric(z$severity_rank)) ||
      !all(c("rho", "any_zero_type") %in% names(r)) || !nrow(r))
    stop("[K] CSV files from B do not match the data. Run B again.")
  list(b = b, r = r)
}

jonm_K_description <- function(v) {
  labels <- c(
    year = "Report year",
    age_grp = "Patient age group",
    sex = "Patient sex",
    gaiyo_f = "Incident category",
    setting = "Place of occurrence",
    vulnerable_f = "Patient condition immediately before the incident (any flag)",
    exp_yr = "Nurse's years of professional experience",
    night = "Night or on-call shifts in the previous week",
    wkhours = "Hours worked in the previous week",
    work_shift = "Shift pattern",
    n_party = "Number of staff involved",
    fac_behavior = "Contributing factors: behaviour",
    fac_human = "Contributing factors: human factors",
    fac_env = "Contributing factors: environment",
    fac_other = "Contributing factors: other",
    age_grp2 = "Patient age group (model)",
    sex2 = "Patient sex (model)",
    exp_grp = "Nurse's years of experience (model)",
    tenure_grp = "Years in the current department",
    work_shift_m = "Shift pattern (model)",
    night_grp = "Night or on-call shifts (model)",
    wkhours_grp = "Hours worked (model)",
    time_shift = "Time band of occurrence",
    daytype = "Day type",
    year_f = "Report year (model)")
  ifelse(startsWith(v, "vuln_"),
    paste0("Patient condition: ", gsub("_", " ", sub("^vuln_", "", v)), " (model)"), labels[v])
}

jonm_K_headers <- function(types, periods) {
  headers <- list(
    T2B = c("Rank", "Most frequently reported: type", "Reports, n", "Severe, % (95% CI)", "Highest conditional severity: type", "Reports, n", "Severe, % (95% CI)"),
    S9 = c("Code", "Activity type", "Japanese label", "Incident category", "Reports, n", "Severe, n", "Conditional severity, % (95% CI)", "Rank by reports", "Rank by conditional severity"),
    S10A = c("Observed rho", "Bonett–Wright 95% CI", "Bootstrap median rho", "Bootstrap 95% percentile interval", "Bootstrap mean", "Bootstrap SD"),
    S10B = c("Code", "Activity type", "Observed rank by conditional severity", "Median bootstrap rank", "95% rank interval", "Proportion of replicates in the six highest", "Proportion of replicates in the ten highest"),
    S12A = c("Classification", "Reports analysed, N", "Types", sprintf("Reports in the %d types, n (%%)", types), "rho (95% CI)", "Six highest types by conditional severity (code: type)", "Overlap with primary six highest", "Overlap with primary ten highest"),
    S12B = c("Code", "Activity type", "Reports, n", "Primary: severe, n (%)", "Primary: rank", "Upper bound: severe, n (%)", "Upper bound: rank", "Exclusion: reports, n", "Exclusion: severe, n (%)", "Exclusion: rank"),
    S12C = c("Code", "Activity type", "Reports, n", "Ambiguous reports, n (%)", "Among the six highest in the primary analysis"),
    S14A = c("Period", "Reports analysed, N", "Types", sprintf("Reports in the %d types, n (%%)", types), "rho (95% CI)", "Six highest types by conditional severity (code: type)", "Overlap with overall six highest", "Overlap with overall ten highest"),
    S14B = c("Code", "Activity type", unlist(lapply(periods, function(p)
      paste0(p, c(": reports, n", ": severe, n (%)", ": rank"))))),
    S14C = c("Code", "Activity type", "Analysed cohort: first year", "Analysed cohort: last year", "Analysed cohort: years present", "Analysed cohort: gap", "All reports: first year", "All reports: last year", "All reports: years present", "All reports: gap"),
    S15A = c("Variable", "Description", "Source field", "Missing in source", "Invalid code", "Explicit unknown code", "Residual category", "Valid", "Missing after grouping", "In Table 1", "Table 1 denominator"))
  headers
}

jonm_K_tables <- function(ctx) {
  d <- jonm_D_data(ctx)
  f <- jonm_F_data(ctx)
  g <- jonm_G_variables(ctx)$out
  z <- d$tabs$primary
  boot <- jonm_K_bootstrap(ctx, z)
  b <- boot$b
  r <- boot$r
  ord <- order(z$severity_rank, -z$n)
  periods <- strsplit(f$periods, "–", fixed = TRUE)
  short <- vapply(periods, function(p) paste0(p[1], "–", substring(p[2], 3)), character(1))
  headers <- jonm_K_headers(nrow(z), short)
  display <- function(key, ...) {
    x <- data.frame(..., check.names = FALSE, row.names = NULL)
    stopifnot(ncol(x) == length(headers[[key]]))
    for (i in seq_along(x)) x[[i]] <- ifelse(is.na(x[[i]]), "–", as.character(x[[i]]))
    names(x) <- headers[[key]]
    x
  }
  yes <- function(x) ifelse(x, "Yes", "No")
  rank_text <- function(x) ifelse(x == trunc(x), sprintf("%.0f", x), sprintf("%.1f", x))
  decimal <- function(x) ifelse(is.finite(x), sub("-", "−", sprintf("%.3f", x)), "not estimable")
  interval <- function(l, h) ifelse(is.finite(l) & is.finite(h),
    paste(decimal(l), "to", decimal(h)), "not estimable")
  count <- function(n, pct) ifelse(is.finite(pct), sprintf("%d (%.1f)", n, pct), "–")
  severe <- function(x) count(x$severe_n, 100 * x$rate)
  ci <- t(vapply(seq_len(nrow(z)), function(i) wilson_ci(z$severe_n[i], z$n[i]), numeric(2)))
  severity <- sprintf("%.1f (%.1f to %.1f)", 100 * z$rate, 100 * ci[, 1], 100 * ci[, 2])
  labels <- ctx$label_en
  labels[c("13", "137", "80", "33", "124")] <- c("During transfer or movement",
    "Other care and daily-living support", "Electrocardiogram and blood pressure monitoring",
    "Tracheal and oral suctioning", "Other drain or tube")
  spelled <- unname(labels[as.character(z$code)])
  i <- head(seq_len(nrow(z)), 10)
  j <- ord[i]
  t <- list()
  t$T2B <- display("T2B", i, spelled[i], jonm_J_comma(z$n[i]), severity[i],
    spelled[j], jonm_J_comma(z$n[j]), severity[j])
  parents <- lapply(z$code, function(k) jonm_parent(ctx$co$gaiyo_f[ctx$co$shurui %in% k]))
  categories <- vapply(parents, `[[`, character(1), "parent_category")
  for (key in names(JONM_CATEGORIES))
    categories <- gsub(key, JONM_CATEGORIES[[key]], categories, fixed = TRUE)
  multi <- vapply(parents, `[[`, integer(1), "n_parent_categories") > 1
  t$S9 <- display("S9", paste0(z$code, ifelse(multi, "*", "")), z$label_en, z$label_ja,
    categories, z$n, z$severe_n, severity, rank_text(rank(-z$n)), rank_text(z$severity_rank))
  q <- jonm_quantile(r$rho, c(.5, .025, .975))
  observed <- jonm_rho(ctx, z)
  t$S10A <- display("S10A", decimal(observed$rho), interval(observed$ci_lower, observed$ci_upper),
    decimal(q[1]), interval(q[2], q[3]), decimal(mean(r$rho, na.rm = TRUE)), decimal(sd(r$rho, na.rm = TRUE)))
  t$S10B <- display("S10B", b$code, b$label_en, rank_text(b$severity_rank), rank_text(b$median_rank),
    paste(rank_text(b$rank_lower), "to", rank_text(b$rank_upper)), decimal(b$p_top6), decimal(b$p_top10))[ord, ]
  summary_panel <- function(key, names, s) {
    rho <- ifelse(is.finite(s$rho), paste0(decimal(s$rho), " (", interval(s$ci_lower, s$ci_upper), ")"),
                  "not estimable")
    display(key, names, s$scenario_N, s$types, count(s$covered, s$covered_pct), rho, s$top6, s$overlap6, s$overlap10)
  }
  t$S12A <- summary_panel("S12A", c("Primary (classified as non-severe)",
    "Upper bound (classified as severe)", "Exclusion (removed)"), d$summary)
  u <- d$tabs$upper
  e <- d$tabs$exclusion
  t$S12B <- display("S12B", z$code, z$label_en, z$n, severe(z), rank_text(z$severity_rank),
    severe(u), rank_text(u$severity_rank), e$n, severe(e), rank_text(e$severity_rank))[ord, ]
  a <- d$ambiguous
  a <- a[a$primary_top6 | a$figure2_label, ]
  t$S12C <- display("S12C", a$code, a$label_en, a$n, count(a$ambiguous_n, a$ambiguous_pct), yes(a$primary_top6))
  t$S14A <- summary_panel("S14A", gsub("–", " to ", f$periods), f$summary)
  by_period <- lapply(f$tabs, function(x)
    data.frame(n = paste0(x$n, ifelse(x$n < 50, "†", "")), severe = severe(x), rank = rank_text(x$severity_rank)))
  t$S14B <- display("S14B", z$code, z$label_en, do.call(cbind, by_period))[ord, ]
  y <- f$selected
  t$S14C <- display("S14C", y$code, y$label_en, y$first_year, y$last_year, y$years_present,
    yes(y$has_gap), y$all_first_year, y$all_last_year, y$all_years_present, yes(y$all_has_gap))
  t$S15A <- display("S15A", g$variable, jonm_K_description(g$variable), g$source, g$missing_na,
    g$invalid_code, g$explicit_unknown, g$residual_category, g$valid, g$analysis_na, yes(g$table1),
    ifelse(g$table1, g$table1_denominator, "–"))
  t
}

jonm_K_flextable <- function(x, key) {
  widths <- switch(key,
    T2B = c(.48, 2.35, .72, 1.65, 2.65, .72, 1.65),
    S9 = c(.52, 2, 1.48, 1.95, .6, .6, 1.62, .65, .82),
    S10A = c(1.2, 2, 1.6, 2.4, 1.5, 1.5),
    S10B = c(.6, 2.8, 1.3, 1.2, 1.2, 1.55, 1.55),
    S12A = , S14A = c(1.25, .8, .5, 1, 1.48, 3.5, .84, .84),
    S12B = c(.55, 2.3, .65, 1.05, .7, 1.05, .8, .95, 1.1, .85),
    S12C = c(.65, 3.3, 1.2, 2, 3.05),
    S14B = c(.55, 2.15, rep(c(.78, 1.04, .68), 3)),
    S14C = c(.55, 2.45, rep(.9, 8)),
    S15A = c(1.62, 1.92, 1.62, .7, .6, .72, .72, .5, .75, .5, .75))
  left <- switch(key, T2B = c(2, 5), S9 = 2:4, S10A = integer(),
                 S12A = , S14A = c(1, 6), S15A = 1:3, 2)
  # Use unique internal names for columns with identical headers.
  labels <- names(x)
  names(x) <- paste0("v", seq_along(x))
  ft <- flextable::flextable(x)
  ft <- flextable::set_header_labels(ft, values = setNames(as.list(labels), names(x)))
  ft <- flextable::font(ft, fontname = "Times New Roman", eastasia.family = "MS Mincho", part = "all")
  ft <- flextable::fontsize(ft, size = if (ncol(x) >= 9) 8 else 9, part = "all")
  ft <- flextable::padding(ft, padding = 2, part = "all")
  ft <- flextable::bold(ft, part = "header")
  ft <- flextable::align(ft, align = "center", part = "all")
  if (length(left)) ft <- flextable::align(ft, j = left, align = "left", part = "all")
  ft <- flextable::width(ft, width = 10.2 * widths / sum(widths))
  rule <- officer::fp_border(color = "black", width = .75)
  ft <- flextable::border_remove(ft)
  ft <- flextable::hline_top(ft, border = rule, part = "header")
  ft <- flextable::hline_bottom(ft, border = rule, part = "header")
  ft <- flextable::hline_bottom(ft, border = rule, part = "body")
  flextable::set_table_properties(ft, layout = "fixed", opts_word = list(split = FALSE, repeat_headers = TRUE))
}

run_K <- function(ctx) {
  stem <- file.path(ctx$OUTDIR, paste0(ctx$PREFIX, "_jonm_r1_"))
  png <- paste0(stem, "J_figure2.png")
  if (!file.exists(png)) stop("[K] Missing PNG from J: ", png)
  tables <- jonm_K_tables(ctx)
  combined <- jonm_K_combined(ctx)
  section <- officer::prop_section(page_size = officer::page_size(orient = "landscape", width = 8.27, height = 11.69),
    page_margins = officer::page_mar(top = .7, bottom = .7, left = .7, right = .7))
  doc <- officer::body_set_default_section(officer::read_docx(), value = section)
  paragraph <- function(doc, text, bold = FALSE) {
    font <- officer::fp_text(font.family = "Times New Roman", font.size = 10, bold = bold)
    officer::body_add_fpar(doc, officer::fpar(officer::ftext(text, font),
      fp_p = officer::fp_par(padding.bottom = 4, keep_with_next = bold)))
  }
  if (!ctx$prod) doc <- paragraph(doc, "SYNTHETIC DATA: layout check only", TRUE)
  doc <- paragraph(doc, "Figure 2", TRUE)
  doc <- officer::body_add_img(doc, src = png, width = 5.7, height = 4.44)
  headings <- c(T2B = "Table 2, Panel B", S9 = "Table S9",
    S10A = "Table S10, Panel A", S10B = "Table S10, Panel B",
    S12A = "Table S12, Panel A", S12B = "Table S12, Panel B", S12C = "Table S12, Panel C",
    S14A = "Table S14, Panel A", S14B = "Table S14, Panel B", S14C = "Table S14, Panel C",
    S15A = "Table S15, Panel A")
  for (key in names(tables)) {
    if (key %in% c("T2B", "S9", "S10A", "S12A", "S14A", "S15A")) doc <- officer::body_add_break(doc)
    doc <- paragraph(doc, headings[[key]], TRUE)
    ft <- jonm_K_flextable(tables[[key]], key)
    doc <- flextable::body_add_flextable(doc, value = ft, split = FALSE)
    if (key == "S9" && any(grepl("*", tables[[key]][[1]], fixed = TRUE)))
      doc <- paragraph(doc, "* code used in more than one incident category.")
    if (key %in% c("S14A", "S14B") && any(grepl("†", unlist(tables[[key]]), fixed = TRUE)))
      doc <- paragraph(doc, "† fewer than 50 reports in the period.")
  }
  path <- paste0(stem, "K_submission_tables.docx")
  print(doc, target = path)
  md <- c(paste("-", headings), "", "## Pooled counts", "", md_table(jonm_md_round(combined)))
  invisible(c(path, jonm_write(ctx, "K", md, combined, "_combined")))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_K(ctx)
}
if (sys.nframe() == 0L) main()
