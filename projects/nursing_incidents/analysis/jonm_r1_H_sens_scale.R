find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

run_H <- function(ctx) {
  path <- ctx$paths$sensitivity
  if (!ctx$prod && !file.exists(path)) return(jonm_write(ctx, "H", paste0("Sensitivity analysis cache missing: ", path)))
  cache <- tryCatch({
    env <- new.env()
    sys.source(file.path(ctx$paths$analysis, "fit_sensitivity.R"), envir = env)
    cache <- env$load_sensitivity(prod = ctx$prod)
    cached_n <- cache$fingerprint$N
    cached_events <- cache$fingerprint$n_severe
    current_events <- sum(ctx$co$severe)
    if (length(cached_n) != 1L || length(cached_events) != 1L ||
        !isTRUE(cached_n == ctx$N) || !isTRUE(cached_events == current_events)) {
      stop("[H] Sensitivity cache cohort mismatch: N (cache/current) = ",
        paste(cached_n, collapse = ","), "/", ctx$N,
        "; severe (cache/current) = ", paste(cached_events, collapse = ","), "/", current_events,
        call. = FALSE)
    }
    cache
  }, error = function(e) {
    if (ctx$prod) stop(e)
    structure(list(message = conditionMessage(e)), class = "jonm_sensitivity_error")
  })
  if (inherits(cache, "jonm_sensitivity_error"))
    return(jonm_write(ctx, "H", paste0("Sensitivity analysis cache unavailable: ", cache$message)))
  primary <- cache$primary_reference$mm$coef_table
  primary <- primary[primary$term == "gaiyo_f" & primary$level != "Care/ADL support", ]
  scenarios <- c("s12_1", "s12_2", "s12_3", "s12_4", "outcome_lower", "outcome_upper", "outcome_exclusion", "complete_case", "mi")
  rows <- list()
  lines <- c("Reference category: Care/ADL support. Existing caches are used without refitting regressions.",
    "OR 0.78 → 0.55: ΔOR = −0.23, Δlog-OR = log(0.55/0.78) = −0.349.", "")
  for (nm in scenarios) {
    sc <- cache[[nm]]
    if (!isTRUE(sc$ok)) {
      if (ctx$prod) stop("[H] ", nm, ": ",
        if (is.null(sc$error)) "Failed or missing in cache." else sc$error, call. = FALSE)
      lines <- c(lines, paste0("## ", nm), "", "Failed or missing in cache.", "")
      next
    }
    z <- if (nm == "mi") sc$gaiyo_rows else sc$value$mm$coef_table
    if (nm != "mi") z <- z[z$term == "gaiyo_f", ]
    z <- z[match(primary$level, z$level), ]
    lo <- if (nm == "mi") z$or_lower else z$ci_lower
    hi <- if (nm == "mi") z$or_upper else z$ci_upper
    tab <- cbind(data.frame(scenario = rep(nm, nrow(primary)), level = primary$level,
      primary_or = primary$or, primary_lower = primary$ci_lower, primary_upper = primary$ci_upper,
      scenario_or = z$or, scenario_lower = lo, scenario_upper = hi),
      jonm_delta(primary$or, z$or, primary$estimate, z$estimate))
    rows[[nm]] <- tab
    lines <- c(lines, paste0("## ", nm), "", md_table(jonm_md_round(tab)), "")
  }
  out <- if (length(rows)) do.call(rbind, rows) else data.frame(scenario = character(), level = character())
  summary <- data.frame(scenario = scenarios,
    available = scenarios %in% names(rows),
    max_abs_delta_log_or = vapply(scenarios, function(nm) {
      x <- rows[[nm]]$abs_delta_log_or
      x <- x[is.finite(x)]
      if (length(x)) max(x) else NA_real_
    }, numeric(1)))
  jonm_write(ctx, "H", c("Maximum |Δlog-OR|:", "", md_table(jonm_md_round(summary)), "", lines), out)
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_H(ctx)
}
if (sys.nframe() == 0L) main()
