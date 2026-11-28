find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

run_E <- function(ctx) {
  if (ctx$prod) {
    for (nm in c("chiryo", "jiko")) {
      x <- ctx$co[[nm]]
      allowed <- if (nm == "chiryo") 1:3 else 1:5
      unexpected <- table(x[!is.na(x) & !x %in% allowed])
      if (length(unexpected)) stop(paste0("Unexpected values in production data for ", nm, ": ",
        paste(sprintf("%s (%d records)", names(unexpected), as.integer(unexpected)), collapse = ", ")))
    }
  }
  other <- !is.na(ctx$co$chiryo) & !ctx$co$chiryo %in% 1:3
  has_other <- any(other)
  columns <- c(1L, 2L, 3L, NA_integer_)
  if (has_other) columns <- c(columns, "Other code")
  out <- expand.grid(jiko = 1:5, chiryo = columns, stringsAsFactors = FALSE)
  out$n <- vapply(seq_len(nrow(out)), function(i) {
    tx <- if (is.na(out$chiryo[i])) is.na(ctx$co$chiryo) else if (
      out$chiryo[i] == "Other code") other else ctx$co$chiryo %in% out$chiryo[i]
    sum(ctx$co$jiko %in% out$jiko[i] & tx)
  }, integer(1))
  out$is_severe_cell <- jonm_severe_cell(out$jiko, out$chiryo)
  out$is_ambiguous_cell <- out$jiko %in% c(2, 3) & is.na(out$chiryo)
  severe <- sum(out$n[out$is_severe_cell])
  ambiguous <- sum(out$n[out$is_ambiguous_cell])
  stopifnot(severe == sum(ctx$co$severe), ambiguous == sum(ctx$co$sev_ambiguous), sum(out$n) == ctx$N)
  counts <- matrix(out$n, nrow = 5)
  display <- matrix(as.character(out$n), nrow = 5)
  display[matrix(out$is_severe_cell, 5)] <- paste0("**", display[matrix(out$is_severe_cell, 5)], "**")
  display[matrix(out$is_ambiguous_cell, 5)] <- paste0(display[matrix(out$is_ambiguous_cell, 5)], "†")
  tab <- data.frame(jiko = paste(1:5, levels(ctx$co$jiko_f)), display, total = rowSums(counts), check.names = FALSE)
  names(tab)[seq_len(ncol(counts)) + 1L] <- c("1 None", "2 Minor", "3 Intensive", "Missing",
    if (has_other) "Other code")
  tab <- rbind(tab, c("Total", colSums(counts), sum(counts)))
  jonm_write(ctx, "E", c(md_table(jonm_md_round(tab)), "",
    "**Bold**: Severe = 事故の程度=1 OR (事故の程度∈{2,3} AND 治療の程度=3)",
    "†: Ambiguous = 事故の程度∈{2,3} AND 治療の程度 is missing.",
    if (has_other) "Other code: 治療の程度 is nonmissing and outside 1・2・3. Only 事故の程度=1 is severe; these cases are not ambiguous.",
    paste0("Severe = ", severe, "; ambiguous = ", ambiguous, "; N = ", ctx$N),
    paste0("事故の程度=6 (unknown) is excluded before tabulation: 909 production reports; excluded in this derivation: ", ctx$n_excl_unk, ".")), out)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_E(ctx)
}
if (sys.nframe() == 0L) main()
