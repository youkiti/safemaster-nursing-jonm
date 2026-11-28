find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

jonm_A_multi <- function(ctx, type_codes) {
  codes <- sort(unique(ctx$co$shurui[!is.na(ctx$co$shurui)]))
  parents <- lapply(codes, function(code) jonm_parent(ctx$co$gaiyo_f[ctx$co$shurui %in% code]))
  out <- data.frame(code = codes, label_en = jonm_label_en(codes, ctx),
    n = vapply(codes, function(code) sum(ctx$co$shurui %in% code), integer(1)),
    parent_category = vapply(parents, `[[`, character(1), "parent_category"),
    in_type_set = codes %in% type_codes)
  out[vapply(parents, `[[`, integer(1), "n_parent_categories") > 1L, ]
}

run_A <- function(ctx) {
  z <- jonm_type_set(ctx)
  out <- jonm_labels(ctx, z$code)
  parents <- lapply(z$code, function(code) jonm_parent(ctx$co$gaiyo_f[ctx$co$shurui %in% code]))
  out$parent_category <- vapply(parents, `[[`, character(1), "parent_category")
  out$n_parent_categories <- vapply(parents, `[[`, integer(1), "n_parent_categories")
  out$missing_gaiyo <- vapply(parents, `[[`, integer(1), "missing_gaiyo")
  out$n <- z$n
  out$severe_n <- z$severe_n
  out$severe_rate_pct <- 100 * z$severe_rate
  ci <- t(vapply(seq_len(nrow(z)), function(i) wilson_ci(z$severe_n[i], z$n[i]), numeric(2)))
  out$ci_lower_pct <- 100 * ci[, 1]
  out$ci_upper_pct <- 100 * ci[, 2]
  out$freq_rank <- z$freq_rank
  out$severity_rank <- z$severity_rank
  multi <- jonm_A_multi(ctx, z$code)
  paths <- jonm_write(ctx, "A", c(md_table(jonm_md_round(out)), "", "Types belonging to multiple parent categories:", "", md_table(jonm_md_round(multi)), "",
                        "Codes outside the type set (n below min_n) are shown for reference only and excluded from rankings.",
                        "Severe-outcome proportions and Wilson 95% CIs are percentages. Code 123 is displayed as Other medication.", JONM_TIE_NOTE), out)
  invisible(c(paths, jonm_csv(ctx, "A", multi, "_multi")))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_A(ctx)
}
if (sys.nframe() == 0L) main()
