find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

jonm_D_data <- function(ctx) {
  if (ctx$prod) stopifnot(sum(ctx$co$sev_ambiguous) == 1530L, sum(ctx$co$severe_upper) == 8706L)
  full <- jonm_stats(ctx)
  excluded <- ctx$co[!ctx$co$sev_ambiguous, ]
  tabs <- list(primary = full, upper = jonm_stats(ctx, outcome = "severe_upper"),
               exclusion = jonm_stats(ctx, excluded, full$code))
  ns <- c(ctx$N, ctx$N, nrow(excluded))
  summary <- do.call(rbind, lapply(seq_along(tabs), function(i)
    jonm_summary(ctx, tabs[[i]], full, names(tabs)[i], ns[i])))
  ambiguous <- jonm_labels(ctx, full$code)
  ambiguous$n <- full$n
  ambiguous$ambiguous_n <- vapply(full$code, function(k) sum(ctx$co$sev_ambiguous[ctx$co$shurui %in% k]), integer(1))
  ambiguous$ambiguous_pct <- 100 * ambiguous$ambiguous_n / ambiguous$n
  fig1_data <- jonm_type_set(ctx)
  label_set <- fig1_data %>%
    slice_max(n, n = 4) %>%
    bind_rows(fig1_data %>% slice_max(severe_rate, n = 4)) %>%
    distinct(shurui_f, .keep_all = TRUE)
  ambiguous$primary_top6 <- ambiguous$code %in% full$code[jonm_topk(full$rate, 6)]
  ambiguous$figure2_label <- ambiguous$code %in% label_set$code
  out <- do.call(rbind, lapply(names(tabs), function(nm) {
    z <- tabs[[nm]]
    z$scenario <- rep(nm, nrow(z))
    z$ambiguous_n <- ambiguous$ambiguous_n
    z$ambiguous_pct_primary <- ambiguous$ambiguous_pct
    z
  }))
  list(tabs = tabs, summary = summary, ambiguous = ambiguous, out = out)
}

run_D <- function(ctx) {
  data <- jonm_D_data(ctx)
  tabs <- data$tabs
  summary <- data$summary
  ambiguous <- data$ambiguous
  out <- data$out
  ap <- jonm_csv(ctx, "D", ambiguous, "_ambiguous")
  lines <- c(md_table(jonm_md_round(summary)), "", "Ambiguous cases (primary top 6 or labeled in Figure 2):", "",
             md_table(jonm_md_round(ambiguous[ambiguous$primary_top6 | ambiguous$figure2_label, ])), "")
  for (nm in names(tabs)) lines <- c(lines, paste0("## ", nm), "", md_table(jonm_md_round(tabs[[nm]])), "")
  paths <- jonm_write(ctx, "D", c(lines, "The type set remains fixed in the exclusion scenario. Rates are proportions (0–1).", JONM_TIE_NOTE, jonm_estimability), out)
  invisible(c(paths, ap))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_D(ctx)
}
if (sys.nframe() == 0L) main()
