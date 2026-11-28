find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

run_C <- function(ctx) {
  full <- jonm_stats(ctx)
  thresholds <- if (ctx$prod) c(20, 30, 50, 100, 200) else c(1, 2, 3)
  rows <- lapply(thresholds, function(k) {
    z <- jonm_stats(ctx, codes = jonm_type_set(ctx, k)$code)
    jonm_summary(ctx, z, full, paste0("min_n=", k))
  })
  rows <- c(rows, lapply(list(drop_123 = 123L, drop_residual = JONM_RESIDUAL_CODES), function(drop) {
    z <- full[!full$code %in% drop, ]
    jonm_summary(ctx, z, full, if (length(drop) == 1) "drop_123" else "drop_residual")
  }))
  out <- do.call(rbind, rows)
  jonm_write(ctx, "C", c(paste0("Thresholds: ", paste(thresholds, collapse = ", "),
    "; reference min_n=", ctx$min_n, ". Synthetic data use 1,2,3."), "", md_table(jonm_md_round(out)), "",
    "Residual categories are excluded from the fixed type set.", JONM_TIE_NOTE, jonm_estimability), out)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_C(ctx)
}
if (sys.nframe() == 0L) main()
