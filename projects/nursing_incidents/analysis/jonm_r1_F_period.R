find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

jonm_F_data <- function(ctx) {
  full <- jonm_stats(ctx)
  periods <- c("2013–2016", "2017–2020", "2021–2024")
  tabs <- lapply(periods, function(period) {
    data <- ctx$co[which(jonm_period(ctx$co$year) == period), ]
    jonm_stats(ctx, data, full$code)
  })
  summary <- do.call(rbind, lapply(seq_along(periods), function(i) {
    z <- tabs[[i]]
    r <- jonm_summary(ctx, z, full, periods[i], sum(jonm_period(ctx$co$year) == periods[i], na.rm = TRUE))
    r$top6 <- jonm_top_text(z, 6, TRUE)
    r$top10 <- jonm_top_text(z, 10, TRUE)
    r
  }))
  out <- do.call(rbind, lapply(seq_along(tabs), function(i) {
    z <- tabs[[i]]
    z$period <- rep(periods[i], nrow(z))
    z$small_n <- z$n < 50
    z
  }))
  codes <- sort(unique(ctx$d2$shurui[!is.na(ctx$d2$shurui)]))
  years <- jonm_labels(ctx, codes)
  for (yr in 2013:2024) {
    years[[paste0("n_", yr)]] <- vapply(codes, function(k) sum(ctx$co$shurui %in% k & ctx$co$year %in% yr), integer(1))
    years[[paste0("all_n_", yr)]] <- vapply(codes, function(k) sum(ctx$d2$shurui %in% k & ctx$d2$year %in% yr), integer(1))
  }
  for (prefix in c("", "all_")) {
    mat <- as.matrix(years[paste0(prefix, "n_", 2013:2024)])
    present <- lapply(seq_len(nrow(mat)), function(i) (2013:2024)[mat[i, ] > 0])
    years[[paste0(prefix, "first_year")]] <- vapply(present, function(x) if (length(x)) min(x) else NA_integer_, integer(1))
    years[[paste0(prefix, "last_year")]] <- vapply(present, function(x) if (length(x)) max(x) else NA_integer_, integer(1))
    years[[paste0(prefix, "years_present")]] <- lengths(present)
    years[[paste0(prefix, "has_gap")]] <- vapply(present, function(x) length(x) > 0 && length(x) < max(x) - min(x) + 1L, logical(1))
  }
  selected <- years[which(years$first_year > 2013 | years$last_year < 2024), ]
  list(tabs = tabs, summary = summary, periods = periods, years = years, selected = selected, out = out)
}

run_F <- function(ctx) {
  data <- jonm_F_data(ctx)
  tabs <- data$tabs
  summary <- data$summary
  periods <- data$periods
  years <- data$years
  selected <- data$selected
  out <- data$out
  yp <- jonm_csv(ctx, "F", years, "_years")
  lines <- c(md_table(jonm_md_round(summary)), "", "†: Within-period n<50. Proportions are unstable; these types are included in top lists. Within-period n=0 is excluded from ranks and correlations.", "")
  for (i in seq_along(tabs)) {
    z <- tabs[[i]]
    z$label_en <- paste0(z$label_en, ifelse(z$n < 50, "†", ""))
    lines <- c(lines, paste0("## ", periods[i]), "", md_table(jonm_md_round(z)), "")
  }
  paths <- jonm_write(ctx, "F", c(lines, "## Types first observed after 2013 or last observed before 2024 (co)", "",
    md_table(jonm_md_round(selected)), "", "all_ columns cover all data in d2. First and last appearances are observations in reports and do not establish code revision dates.",
    JONM_TIE_NOTE, jonm_estimability), out)
  invisible(c(paths, yp))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_F(ctx)
}
if (sys.nframe() == 0L) main()
