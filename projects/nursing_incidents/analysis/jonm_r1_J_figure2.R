find_root <- function() {
  root <- normalizePath(".")
  while (!file.exists(file.path(root, ".safemaster-root")) && dirname(root) != root) root <- dirname(root)
  root
}
source(file.path(find_root(), "projects", "nursing_incidents", "analysis", "jonm_r1_common.R"), local = TRUE)

JONM_COLOURS <- setNames(c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9"),
                         unname(JONM_CATEGORIES[1:6]))

jonm_J_data <- function(ctx) {
  z <- jonm_type_set(ctx)
  z$label_en <- jonm_label_en(z$code, ctx)
  parents <- lapply(z$code, function(k) ctx$co$gaiyo_f[ctx$co$shurui %in% k])
  z$parent_category <- vapply(parents, jonm_main_parent, character(1))
  z$category <- unname(JONM_CATEGORIES[z$parent_category])
  z$n_parent_categories <- vapply(parents, function(x) length(unique(x[!is.na(x)])), integer(1))
  z$colour <- unname(JONM_COLOURS[z$category])
  if (ctx$prod && anyNA(z$colour)) stop("[J] Unexpected parent category: ",
    paste(unique(z$parent_category[is.na(z$colour)]), collapse = ", "))
  z$colour[is.na(z$colour)] <- "grey60"
  z$labelled <- seq_len(nrow(z)) %in% c(jonm_topk(z$severe_rate, 6), which.max(z$n))
  if (ctx$prod) stopifnot(setequal(z$code[z$labelled], c(80, 77, 33, 40, 78, 39, 13)))
  z
}

jonm_J_comma <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)

jonm_J_rho <- function(ctx, z, sep = " ") {
  r <- jonm_rho(ctx, transform(z, rate = severe_rate))
  if (!is.finite(r$rho)) return("not estimable")
  ci <- if (is.finite(r$ci_lower)) sprintf("%.2f to %.2f", r$ci_lower, r$ci_upper) else "not estimable"
  sub_minus <- sprintf("%.2f%s(95%% CI %s)", r$rho, sep, ci)
  gsub("-", "−", sub_minus, fixed = TRUE)
}

jonm_J_plot <- function(z, ctx) {
  fonts <- c("Times New Roman", "Liberation Serif")
  family <- c(fonts[fonts %in% systemfonts::system_fonts()$family], "serif")[1]
  med <- median(z$n)
  pct <- 100 * mean(ctx$co$severe)
  top <- max(66, 100 * max(z$severe_rate) + 9, pct + 7)
  left <- min(z$n) / 1.25
  right <- max(z$n) * 1.55
  # Offsets use log10 units horizontally and percentage points vertically.
  offsets <- data.frame(code = c(80, 33, 77, 40, 78, 39, 13),
    dx = c(.32, -.16, .11, .09, .06, -.075, .15),
    dy = c(3.2, -6, 2.2, -2, 2.4, 3.6, -7))
  lab <- z[z$labelled, ]
  d <- offsets[match(lab$code, offsets$code), ]
  lab$tx <- lab$n * 10^ifelse(is.na(d$dx), .04, d$dx)
  lab$ty <- 100 * lab$severe_rate + ifelse(is.na(d$dy), 3, d$dy)
  lab$side <- as.numeric(lab$code == 13)
  if (!ctx$prod) {
    lab$side <- as.numeric(lab$n > sqrt(left * right))
    lab$tx <- lab$n * 10^ifelse(lab$side == 1, -.04, .04)
    lab$ty <- 100 * lab$severe_rate + ifelse(lab$severe_rate > .5, -5, 5)
  }
  lab$end <- lab$tx * 10^ifelse(lab$side == 1, -.15, ifelse(lab$code == 33, .18, .04))
  note <- function(x, y, label, hjust, colour = "grey35", size = 3.45, face = "plain")
    annotate("text", x = x, y = y, label = label, hjust = hjust, colour = colour,
      size = size, family = family, fontface = face, lineheight = .95)
  corners <- paste0(rep(c("Less", "More"), 2), " frequently reported,\n",
                    rep(c("higher", "lower"), each = 2), " severity percentage")
  ggplot(z[order(-z$n), ], aes(n, 100 * severe_rate)) +
    geom_vline(xintercept = med, colour = "grey50", linetype = "dashed") +
    geom_hline(yintercept = pct, colour = "grey50", linetype = "dashed") +
    geom_segment(data = lab, aes(xend = end, yend = ty - sign(ty - 100 * severe_rate) * 1.1),
                 colour = "grey35", linewidth = .3) +
    geom_point(aes(size = n, colour = category), alpha = .85, stroke = 0) +
    geom_text(data = lab, aes(tx, ty, label = label_en, hjust = side), family = family, size = 3.65) +
    note(rep(c(left * 1.06, right / 1.06), 2), rep(c(top - 2, 3), each = 2),
         corners, rep(0:1, 2), "grey50", 3.15, "italic") +
    note(med * 1.06, top - 1.8, paste("Median report count,", med), 0) +
    note(right / 1.06, pct + 2.6, sprintf("Cohort severe harm, %.1f%%", pct), 1) +
    note(left^.39 * right^.61, top * .63, paste("Spearman ρ =", jonm_J_rho(ctx, z, "\n")), 0, "black", 4) +
    scale_x_log10("Reports per activity type, n (log scale)", labels = jonm_J_comma,
      breaks = c(50, 100, 200, 500, 1000, 2000, 5000)) +
    scale_y_continuous("Reported incidents recording severe harm, %", breaks = seq(0, top, 10)) +
    coord_cartesian(xlim = c(left, right), ylim = c(if (ctx$prod) 0 else -4, top), expand = FALSE) +
    scale_colour_manual("Incident category", values = JONM_COLOURS, limits = names(JONM_COLOURS),
      na.value = "grey60", guide = guide_legend(order = 1, override.aes = list(size = 4, alpha = 1))) +
    scale_size_area("Reports (n)", max_size = 12, breaks = 1000 * (1:6), labels = jonm_J_comma,
      guide = guide_legend(order = 2, override.aes = list(colour = "grey45", alpha = 1))) +
    theme_classic(base_size = 12, base_family = family) +
    theme(axis.text = element_text(colour = "black"), legend.position = "right",
          legend.box = "vertical", legend.box.just = "left", legend.spacing.y = grid::unit(1, "cm"))
}

run_J <- function(ctx) {
  z <- jonm_J_data(ctx)
  paths <- ctx$save_fig(jonm_J_plot(z, ctx), "jonm_r1_J_figure2", w = 9.5, h = 7.4)
  svg <- readLines(paths["svg"], encoding = "UTF-8")
  stack <- '"Times New Roman", "Liberation Serif", serif'
  svg <- gsub("font-family:[^;]+;", paste0("font-family: ", gsub('"', "&quot;", stack), ";"), svg)
  svg <- gsub("font-family=(['\"])[^'\"]*['\"]", paste0("font-family='", stack, "'"), svg)
  writeLines(enc2utf8(svg), paths["svg"], useBytes = TRUE)
  multi <- vapply(sort(z$code[z$n_parent_categories > 1]), function(k)
    paste("-", k, jonm_label_en(k, ctx), jonm_parent(ctx$co$gaiyo_f[ctx$co$shurui %in% k])$parent_category),
    character(1))
  md <- c(sprintf("- Types: %d", nrow(z)),
          paste("- Median report count:", median(z$n)),
          sprintf("- Cohort severe harm: %.1f%%", 100 * mean(ctx$co$severe)),
          paste("- Spearman rho:", jonm_J_rho(ctx, z)),
          sprintf("- Smallest report count: %d", min(z$n)),
          "- Colour: category with the most reports, in legend order for ties.",
          "", "Multi-category codes and report counts by category", "",
          if (length(multi)) multi else "None")
  invisible(c(paths, jonm_write(ctx, "J", md, z)))
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  prod <- ("--prod" %in% args)
  ctx <- jonm_load(prod)
  run_J(ctx)
}
if (sys.nframe() == 0L) main()
