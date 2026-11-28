find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

run_B <- function(ctx) {
  original <- jonm_stats(ctx)
  codes <- original$code
  B <- if (ctx$prod) 2000L else 50L
  ranks <- matrix(NA_real_, B, length(codes))
  top6 <- top10 <- matrix(FALSE, B, length(codes))
  rho <- rep(NA_real_, B)
  zero <- logical(B)
  set.seed(20261128L)
  for (b in seq_len(B)) {
    r <- jonm_replicate(ctx$co$shurui, ctx$co$severe, codes,
                        sample.int(nrow(ctx$co), nrow(ctx$co), replace = TRUE))
    ranks[b, ] <- r$rank
    top6[b, jonm_topk(r$rate, 6)] <- TRUE
    top10[b, jonm_topk(r$rate, 10)] <- TRUE
    rho[b] <- r$rho
    zero[b] <- r$zero
    if (b %% 100L == 0L) message("[B] replicate ", b, "/", B)
  }
  out <- original[, c("code", "label_ja", "label_en", "severity_rank")]
  q <- t(vapply(seq_along(codes), function(i) jonm_quantile(ranks[, i], c(.5, .025, .975)), numeric(3)))
  out$median_rank <- q[, 1]
  out$rank_lower <- q[, 2]
  out$rank_upper <- q[, 3]
  out$p_top6 <- colMeans(top6)
  out$p_top10 <- colMeans(top10)
  rq <- jonm_quantile(rho, c(.5, .025, .975))
  summary <- cbind(jonm_rho(ctx, original), data.frame(bootstrap_median = rq[1],
    bootstrap_lower = rq[2], bootstrap_upper = rq[3], mean = mean(rho, na.rm = TRUE), sd = sd(rho, na.rm = TRUE)))
  rp <- jonm_csv(ctx, "B", data.frame(replicate = seq_len(B), rho = rho, any_zero_type = zero), "_rho")
  paths <- jonm_write(ctx, "B", c(paste0("B = ", B, "; seed = 20261128; fixed number of types = ", length(codes)), "",
    md_table(jonm_md_round(summary)), "", paste0("Replicates with any type n=0: ", sum(zero), "; replicates with non-estimable rho: ", sum(!is.finite(rho))), "",
    md_table(jonm_md_round(out)), "", JONM_TIE_NOTE, jonm_estimability,
    "Reports are assumed independent. Hospital clustering and duplicate reports cannot be represented without hospital/patient IDs, so intervals are likely too narrow.",
    "P(top k) uses all replicates as the denominator; types with n=0 are excluded from top k in that replicate. Rank quantiles use only estimable replicates (type=7)."), out)
  invisible(c(paths, rp))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_B(ctx)
}
if (sys.nframe() == 0L) main()
