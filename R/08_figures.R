# Figures and display tables. Every function reads cached results; none runs the optimizer.

se_navy  <- "#1B2A47"
se_amber <- "#E09F1F"
se_grey  <- "#9AA3AE"
se_light <- "#D5DAE1"
# Lever palette, validated for color-vision deficiency (dataviz validator, light mode).
lever_colors <- c(HARD = "#3A6FB0", PAM = "#E09F1F", EDR = "#2E9E83", LOG = "#C4513F",
                  PATCH = "#8A63B8", RES = "#2A9FD6", ID = "#6B7280")
method_colors <- c(`Bayesian optimization` = "#3A6FB0", `Random search` = "#E09F1F",
                   `Space filling` = "#2E9E83", `Equal split` = "#C4513F",
                   `Insurer checklist` = "#8A63B8", `V1 recommendation` = se_navy)
se_palette <- unname(lever_colors)

#' House ggplot2 theme: white background, navy text, recessive grid, 11-point base.
#' @param base_size base font size
#' @return a ggplot2 theme
theme_seeking_eureka <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#ECEFF3", linewidth = 0.4),
      axis.line = ggplot2::element_line(colour = "#B8C0CC", linewidth = 0.4),
      text = ggplot2::element_text(colour = "#1F2933"),
      axis.text = ggplot2::element_text(colour = "#4B5563"),
      plot.title = ggplot2::element_text(colour = se_navy, face = "bold"),
      strip.text = ggplot2::element_text(colour = se_navy, face = "bold", hjust = 0),
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_text(size = base_size - 1))
}

#' Dollar labels in millions.
#' @param x numeric ($M)
#' @param digits decimals
#' @return character
lab_m <- function(x, digits = 1) {
  d <- rep_len(digits, length(x))
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x)
  out[ok] <- sprintf("$%sM", mapply(function(v, k) formatC(v, format = "f", digits = k, big.mark = ","), x[ok], d[ok]))
  out
}

#' Format a USD amount in $M for text.
#' @param x USD
#' @param digits decimals
#' @return character
fmt_m <- function(x, digits = 2) sprintf("$%.*fM", digits, x / 1e6)

#' Format a share as a percentage for text.
#' @param x share
#' @param digits decimals
#' @return character
fmt_pct <- function(x, digits = 0) {
  d <- rep_len(digits, length(x))
  out <- rep(NA_character_, length(x))
  ok <- !is.na(x) & !is.na(d)
  out[ok] <- sprintf("%.*f%%", as.integer(d[ok]), 100 * x[ok])
  out
}

#' Lever labels from the configuration.
#' @param cfg study configuration
#' @param levers lever codes
#' @return named character vector
lever_labels <- function(cfg, levers = names(cfg$levers)) vapply(levers, function(l) cfg$levers[[l]]$label, "")

#' Callout shown when a cached result is missing.
#' @param name result name
#' @return character (markdown), printed with results: asis
missing_result <- function(name) {
  cat(sprintf("\n::: {.callout-note}\n## Result not yet generated\nRun `Rscript scripts/run_all.R` to build `%s`.\n:::\n\n", name))
}

#' House gt style: light borders, subtle striping, compact type.
#' @param data data frame
#' @param ... passed to gt::gt()
#' @return gt table
gt_house <- function(data, ...) {
  gt::gt(data, ...) |>
    gt::tab_options(table.font.size = gt::px(13), data_row.padding = gt::px(4),
                    column_labels.font.weight = "bold", table.border.top.color = "#D5DAE1",
                    table.border.bottom.color = "#D5DAE1", column_labels.border.bottom.color = "#B8C0CC",
                    row.striping.include_table_body = TRUE, row.striping.background_color = "#F7F8FA",
                    table.width = gt::pct(100)) |>
    gt::opt_row_striping()
}

#' Response curves for each lever's main effect (ggplot version).
#' @param reg assumptions register
#' @param cfg study configuration
#' @param spend_max largest spend shown (USD)
#' @return ggplot
plot_response_curves <- function(reg, cfg, spend_max = 2e6) {
  levers <- active_levers(cfg, include = candidate_levers(cfg))
  x <- seq(0, spend_max, length.out = 200)
  d <- do.call(rbind, lapply(levers, function(lv) {
    eff_id <- reg$param_id[reg$lever == lv & reg$block == "control_effect"][1]
    data.frame(lever = lv, spend = x / 1e6,
               r = response_effect(x, param(reg, eff_id), param(reg, paste0(lv, "_K50")),
                                   param(reg, paste0(lv, "_BASELINE"))),
               effect = sub("Maximum ", "", reg$parameter[reg$param_id == eff_id]))
  }))
  d$label <- factor(lever_labels(cfg)[d$lever], levels = lever_labels(cfg, levers))
  d$status <- ifelse(d$lever %in% candidate_levers(cfg), "Candidate (sensitivity case only)", "Active")
  ggplot2::ggplot(d, ggplot2::aes(spend, r, colour = label, linetype = status)) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_colour_manual(values = stats::setNames(lever_colors[levers], lever_labels(cfg, levers)), name = NULL) +
    ggplot2::scale_linetype_manual(values = c(Active = "solid", `Candidate (sensitivity case only)` = "22"), name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 1), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::scale_y_continuous(labels = function(v) fmt_pct(v), limits = c(0, NA), expand = ggplot2::expansion(c(0, 0.05))) +
    ggplot2::labs(x = "Incremental annual spend on the lever", y = "Added reduction in its main effect") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 3), linetype = ggplot2::guide_legend(nrow = 2)) +
    theme_seeking_eureka()
}

#' Response curves (base graphics version kept from the skeleton).
#' @inheritParams plot_response_curves
#' @return NULL (draws a plot)
plot_response_curves_base <- function(reg, cfg, spend_max = 2e6) {
  levers <- names(cfg$levers)[vapply(cfg$levers, function(l) l$status != "excluded", logical(1))]
  x <- seq(0, spend_max, length.out = 200)
  op <- graphics::par(mar = c(4.2, 4.2, 1, 1), family = "sans"); on.exit(graphics::par(op))
  graphics::plot(NA, xlim = c(0, spend_max / 1e6), ylim = c(0, 0.6),
                 xlab = "Incremental spend ($M)", ylab = "Added reduction (share)",
                 bty = "l", las = 1, col.axis = "#1F2933")
  for (i in seq_along(levers)) {
    lv <- levers[i]
    eff_id <- reg$param_id[reg$lever == lv & reg$block == "control_effect"][1]
    y <- response_effect(x, param(reg, eff_id), param(reg, paste0(lv, "_K50")),
                         param(reg, paste0(lv, "_BASELINE")))
    graphics::lines(x / 1e6, y, lwd = 2.2, col = se_palette[i],
                    lty = if (cfg$levers[[lv]]$status == "candidate") 2 else 1)
  }
  graphics::legend("topleft", legend = vapply(levers, function(l) cfg$levers[[l]]$label, ""),
                   col = se_palette[seq_along(levers)], lwd = 2.2, bty = "n", cex = 0.8,
                   lty = ifelse(vapply(levers, function(l) cfg$levers[[l]]$status, "") == "candidate", 2, 1))
}

#' Board frontier: lowest TVaR95 found at each spend level, with the appetite line,
#' the knee, the budget points and (optionally) the band across parameter draws.
#' @param frontier frontier_points() result
#' @param appetite appetite (USD)
#' @param band optional data frame: spend, lo, mid, hi ($M)
#' @param zero_tvar zero-spend TVaR95 (USD), drawn as the starting point
#' @return ggplot
plot_board_frontier <- function(frontier, appetite, band = NULL, zero_tvar = NULL) {
  fr <- as.data.frame(frontier$front)
  if (!is.null(zero_tvar)) fr <- rbind(fr[0, c("spend", "tvar")], data.frame(spend = 0, tvar = zero_tvar / 1e6), fr[, c("spend", "tvar")])
  tg <- frontier$targets; kn <- frontier$knee
  p <- ggplot2::ggplot(fr, ggplot2::aes(spend, tvar))
  if (!is.null(band))
    p <- p + ggplot2::geom_ribbon(data = band, ggplot2::aes(x = spend, ymin = lo, ymax = hi), inherit.aes = FALSE,
                                  fill = se_light, alpha = 0.7)
  p + ggplot2::geom_hline(yintercept = appetite / 1e6, colour = se_amber, linewidth = 0.9, linetype = "22") +
    ggplot2::annotate("text", x = max(fr$spend), y = appetite / 1e6, label = paste("Board appetite", lab_m(appetite / 1e6, 0)),
                      vjust = -0.6, hjust = 1, colour = "#8A5A00", size = 3.6) +
    ggplot2::geom_step(direction = "hv", colour = se_navy, linewidth = 0.8) +
    ggplot2::geom_point(colour = se_navy, size = 1.6) +
    ggplot2::geom_point(data = tg, ggplot2::aes(spend, tvar), shape = 21, size = 3.4, stroke = 1.1,
                        colour = se_navy, fill = "white") +
    ggplot2::geom_label(data = tg, ggplot2::aes(spend, tvar, label = paste0(lab_m(spend, 1), " buys ", lab_m(tvar, 1)),
                                                hjust = ifelse(spend > 0.85 * max(fr$spend), 1, 0.5)),
                        vjust = 1.6, size = 3.3, colour = "#1F2933", fill = "white", linewidth = 0,
                        label.padding = ggplot2::unit(0.12, "lines")) +
    ggplot2::geom_point(data = kn, ggplot2::aes(spend, tvar), shape = 23, size = 4, fill = se_amber, colour = se_navy) +
    ggplot2::annotate("text", x = kn$spend, y = kn$tvar, label = "Knee", hjust = -0.4, vjust = 1.6, size = 3.5,
                      fontface = "bold", colour = se_navy) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 1), expand = ggplot2::expansion(c(0.01, 0.03))) +
    ggplot2::scale_y_continuous(labels = function(v) lab_m(v, 0), limits = c(0, NA), expand = ggplot2::expansion(c(0, 0.06))) +
    ggplot2::labs(x = "Incremental annual control spend",
                  y = "Average loss in the worst 1-in-20 years (TVaR95)") +
    theme_seeking_eureka()
}

#' Allocation mix along the V3 frontier: one stacked bar per selected front point.
#' @param frontier frontier_points() result
#' @param cfg study configuration
#' @param n number of front points to show
#' @return ggplot
plot_allocation_mix <- function(frontier, cfg, n = 10) {
  fr <- as.data.frame(frontier$front)
  fr <- fr[fr$spend > 0.05, ]
  pick <- unique(vapply(seq(min(fr$spend), max(fr$spend), length.out = n), function(t) which.min(abs(fr$spend - t)), 1L))
  fr <- fr[pick, ]
  lv <- sub("alloc_", "", grep("^alloc_", names(fr), value = TRUE))
  d <- do.call(rbind, lapply(seq_len(nrow(fr)), function(i)
    data.frame(row = sprintf("%s spend, TVaR95 %s", lab_m(fr$spend[i], 2), lab_m(fr$tvar[i], 1)),
               spend_total = fr$spend[i], lever = lv, amount = unlist(fr[i, paste0("alloc_", lv)]))))
  d$row <- stats::reorder(d$row, d$spend_total)
  d$label <- factor(lever_labels(cfg)[d$lever], levels = lever_labels(cfg, lv))
  ggplot2::ggplot(d, ggplot2::aes(amount, row, fill = label)) +
    ggplot2::geom_col(width = 0.72, colour = "white", linewidth = 0.5) +
    ggplot2::scale_fill_manual(values = stats::setNames(lever_colors[lv], lever_labels(cfg, lv)), name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 1), expand = ggplot2::expansion(c(0, 0.02))) +
    ggplot2::labs(x = "Spend by lever", y = NULL) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2)) +
    theme_seeking_eureka() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' V2 trade-off at the fixed budget: every evaluation, the Pareto front and the
#' comparison methods.
#' @param v2 cached V2 result
#' @param points data frame of comparison points: method, ale, tvar ($M)
#' @return ggplot
plot_pareto <- function(v2, points) {
  pool <- data.table::rbindlist(lapply(v2$runs, `[[`, "archive"), fill = TRUE)
  fr <- as.data.frame(v2$front)
  points$method <- factor(points$method, levels = intersect(names(method_colors), points$method))
  ggplot2::ggplot(pool, ggplot2::aes(ale, tvar)) +
    ggplot2::geom_point(colour = se_light, size = 1.4) +
    ggplot2::geom_step(data = fr, direction = "hv", colour = se_navy, linewidth = 0.8) +
    ggplot2::geom_point(data = fr, colour = se_navy, size = 2) +
    ggplot2::geom_point(data = points, ggplot2::aes(colour = method, shape = method), size = 3.6, stroke = 1.2) +
    ggplot2::scale_colour_manual(values = method_colors, name = NULL) +
    ggplot2::scale_shape_manual(values = c(`Equal split` = 15, `Insurer checklist` = 17, `Random search` = 16,
                                           `Space filling` = 18, `V1 recommendation` = 8), name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 3)) +
    ggplot2::scale_y_continuous(labels = function(v) lab_m(v, 1)) +
    ggplot2::labs(x = "Expected annual loss (ALE)", y = "Average loss in the worst 1-in-20 years (TVaR95)") +
    theme_seeking_eureka()
}

#' Recommended allocation as a table.
#' @param alloc USD allocation by lever
#' @param cfg study configuration
#' @return gt table
allocation_table <- function(alloc, cfg) {
  d <- data.frame(Lever = lever_labels(cfg, names(alloc)), Spend = alloc / 1e6, Share = alloc / sum(alloc))
  d <- rbind(d, data.frame(Lever = "Total", Spend = sum(alloc) / 1e6, Share = 1))
  gt_house(d) |>
    gt::fmt_currency(Spend, decimals = 2, pattern = "{x}M") |>
    gt::fmt_percent(Share, decimals = 0) |>
    gt::tab_style(gt::cell_text(weight = "bold"), gt::cells_body(rows = Lever == "Total")) |>
    gt::cols_label(Spend = "Annual spend", Share = "Share of budget")
}

#' Teaching example: how the surrogate and expected improvement pick the next point.
#' @param demo cached surrogate_demo result
#' @param steps which stages to show
#' @return ggplot
plot_surrogate_steps <- function(demo, steps = c(0, 2, 5)) {
  st <- Filter(function(s) s$step %in% steps, demo$stages)
  lab <- function(s) sprintf("After %d points", nrow(s$points))
  pred <- do.call(rbind, lapply(st, function(s) cbind(s$pred, stage = lab(s))))
  pts <- do.call(rbind, lapply(st, function(s) cbind(s$points, stage = lab(s))))
  nxt <- do.call(rbind, lapply(st, function(s) data.frame(share = s$next_x, stage = lab(s))))
  lv <- factor(unique(pred$stage), levels = unique(pred$stage))
  pred$stage <- factor(pred$stage, levels(lv)); pts$stage <- factor(pts$stage, levels(lv)); nxt$stage <- factor(nxt$stage, levels(lv))
  sc <- max(pred$mean + 2 * pred$sd) - min(pred$mean - 2 * pred$sd)
  pred$ei_scaled <- min(pred$mean - 2 * pred$sd) - 0.05 * sc - pred$ei / max(pred$ei) * 0.25 * sc
  base_y <- min(pred$mean - 2 * pred$sd) - 0.05 * sc
  ggplot2::ggplot(pred, ggplot2::aes(share)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = mean - 2 * sd, ymax = mean + 2 * sd), fill = se_light, alpha = 0.8) +
    ggplot2::geom_line(data = demo$truth, ggplot2::aes(share, tvar), colour = se_grey, linetype = "22", linewidth = 0.6) +
    ggplot2::geom_line(ggplot2::aes(y = mean), colour = se_navy, linewidth = 0.9) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = ei_scaled, ymax = base_y), fill = se_amber, alpha = 0.55) +
    ggplot2::geom_vline(data = nxt, ggplot2::aes(xintercept = share), colour = se_amber, linewidth = 0.8) +
    ggplot2::geom_point(data = pts, ggplot2::aes(share, tvar), colour = se_navy, fill = "white", shape = 21, size = 2.6, stroke = 1) +
    ggplot2::facet_wrap(~stage, nrow = 1) +
    ggplot2::scale_x_continuous(labels = function(v) fmt_pct(v), breaks = c(0, 0.5, 1)) +
    ggplot2::scale_y_continuous(labels = function(v) lab_m(v, 0)) +
    ggplot2::labs(x = sprintf("Share of the %s budget on resilience (rest on privileged access)", lab_m(demo$budget / 1e6, 0)),
                  y = "TVaR95") +
    theme_seeking_eureka()
}

method_label <- function(m) {
  c(bo_ei = "Bayesian optimization", bo_cb = "Bayesian optimization (CB)", bo_ei_rf = "Bayesian optimization (forest)",
    random_search = "Random search", space_filling = "Space filling")[m]
}

#' Convergence: regret of the best allocation found so far, by evaluation.
#' @param eff cached efficiency result
#' @return ggplot
plot_convergence <- function(eff) {
  prep <- function(d, panel) {
    # Runs that stopped early (no improvement) keep their best value to the last evaluation.
    n <- max(d$eval)
    d <- do.call(rbind, lapply(split(d, list(d$method, d$run), drop = TRUE), function(r) {
      if (max(r$eval) == n) return(r)
      pad <- r[rep(nrow(r), n - max(r$eval)), ]
      pad$eval <- seq(max(r$eval) + 1, n)
      rbind(r, pad)
    }))
    d$method <- method_label(d$method)
    s <- stats::aggregate(regret_ale ~ method + eval, d, function(x) c(med = stats::median(x), lo = min(x), hi = max(x)))
    s <- cbind(s[, 1:2], as.data.frame(s$regret_ale))
    s$panel <- panel
    s
  }
  panels <- c("Three levers: regret against the exact grid optimum (values at or below zero shown at the floor)",
              "Six levers: regret against the best allocation found by any method")
  d <- rbind(prep(eff$reduced, panels[1]), prep(eff$full, panels[2]))
  d$panel <- factor(d$panel, levels = panels)
  floor <- 1e-5
  d[, c("med", "lo", "hi")] <- lapply(d[, c("med", "lo", "hi")], function(x) pmax(x, floor))
  ggplot2::ggplot(d, ggplot2::aes(eval, med, colour = method, fill = method)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_x") +
    ggplot2::scale_y_log10(labels = function(v) fmt_pct(v, 3)) +
    ggplot2::scale_colour_manual(values = method_colors, name = NULL) +
    ggplot2::scale_fill_manual(values = method_colors, name = NULL) +
    ggplot2::labs(x = "Simulator runs", y = "Excess expected loss over the optimum (log scale)") +
    theme_seeking_eureka()
}

#' Ground-truth comparison table for the three-lever problem.
#' @param eff cached efficiency result
#' @param gt cached ground_truth result
#' @return gt table
ground_truth_comparison <- function(eff, gt) {
  rc <- eff$reduced
  at <- function(m, e) stats::median(rc$regret_ale[rc$method == m & rc$eval == min(e, max(rc$eval))])
  w1 <- eff$within_1; w01 <- eff$within_01
  ms <- unique(rc$method)
  d <- data.frame(
    Method = method_label(ms),
    r10 = vapply(ms, at, 0, e = 10), r20 = vapply(ms, at, 0, e = 20), r40 = vapply(ms, at, 0, e = max(rc$eval)),
    e1 = vapply(ms, function(m) stats::median(w1$evals[w1$method == m], na.rm = TRUE), 0),
    e01 = vapply(ms, function(m) stats::median(w01$evals[w01$method == m], na.rm = TRUE), 0),
    hit01 = vapply(ms, function(m) mean(!is.na(w01$evals[w01$method == m])), 0))
  gt_house(d) |>
    gt::fmt_percent(c(r10, r20, r40), decimals = 3) |>
    gt::fmt_number(c(e1, e01), decimals = 0) |>
    gt::fmt_percent(hit01, decimals = 0) |>
    gt::sub_missing(missing_text = "never") |>
    gt::cols_label(r10 = "After 10 runs", r20 = "After 20 runs", r40 = sprintf("After %d runs", max(rc$eval)),
                   e1 = "Runs to within 1%", e01 = "Runs to within 0.1%", hit01 = "Runs reaching 0.1%") |>
    gt::tab_spanner("Median excess loss", c(r10, r20, r40)) |>
    gt::tab_spanner("Speed (median over seeds)", c(e1, e01, hit01))
}

#' TVaR95 across parameter draws at each spend level on the frontier.
#' @param rob cached robustness result
#' @param appetite appetite (USD)
#' @param frontier frontier_points() result (base-case line)
#' @return ggplot
plot_robustness_band <- function(rob, appetite, frontier) {
  b <- robustness_band_data(rob, appetite)
  fr <- as.data.frame(frontier$front)
  ggplot2::ggplot(b, ggplot2::aes(spend)) +
    ggplot2::geom_hline(yintercept = appetite / 1e6, colour = se_amber, linewidth = 0.9, linetype = "22") +
    ggplot2::geom_step(data = fr, ggplot2::aes(spend, tvar), direction = "hv", colour = se_grey, linewidth = 0.6) +
    ggplot2::geom_jitter(data = b$draws[[1]], ggplot2::aes(spend, tvar), width = 0.04, height = 0, colour = "#7A8CA8",
                         size = 1.2, alpha = 0.6, inherit.aes = FALSE) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), colour = se_navy, linewidth = 1.1) +
    ggplot2::geom_point(ggplot2::aes(y = mid), colour = se_navy, size = 3) +
    ggplot2::geom_text(ggplot2::aes(y = hi, label = sprintf("%s within appetite", fmt_pct(within))),
                       vjust = -0.8, size = 3.3) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 1), breaks = b$spend, expand = ggplot2::expansion(mult = 0.1)) +
    ggplot2::scale_y_continuous(labels = function(v) lab_m(v, 0), limits = c(0, NA), expand = ggplot2::expansion(c(0, 0.08))) +
    ggplot2::labs(x = "Incremental annual control spend (frontier allocations)", y = "TVaR95 across parameter draws") +
    theme_seeking_eureka()
}

#' Summary of TVaR95 across draws for the zero-spend and frontier candidates ($M).
#' @param rob cached robustness result
#' @param appetite appetite (USD)
#' @param probs lower and upper quantiles
#' @return data frame spend, lo, mid, hi, within, with a list column of draws
robustness_band_data <- function(rob, appetite, probs = c(0.1, 0.9)) {
  r <- rob$main$results
  r <- r[r$candidate == "Zero spend" | grepl("^Frontier", r$candidate), ]
  s <- do.call(rbind, lapply(split(r, r$candidate), function(d)
    data.frame(candidate = d$candidate[1], spend = stats::median(d$spend), lo = stats::quantile(d$tvar, probs[1]),
               mid = stats::median(d$tvar), hi = stats::quantile(d$tvar, probs[2]), within = mean(d$tvar <= appetite / 1e6))))
  s <- s[order(s$spend), ]
  rownames(s) <- NULL
  s$draws <- list(r[, c("candidate", "spend", "tvar")])
  s
}

#' Tornado chart of TVaR95 swings for the recommended allocation.
#' @param swings tornado_swings() result (USD)
#' @return ggplot
plot_tornado <- function(swings) {
  d <- swings
  d$label <- stats::reorder(sprintf("%s (%s)", d$parameter, d$param_id), d$swing)
  base <- d$base_tvar[1] / 1e6
  d2 <- rbind(data.frame(label = d$label, end = "Input at its low value", y = d$tvar_low / 1e6),
              data.frame(label = d$label, end = "Input at its high value", y = d$tvar_high / 1e6))
  ggplot2::ggplot(d2) +
    ggplot2::geom_segment(ggplot2::aes(x = base, xend = y, y = label, yend = label, colour = end), linewidth = 4.5) +
    ggplot2::geom_vline(xintercept = base, colour = se_navy, linewidth = 0.6) +
    ggplot2::scale_colour_manual(values = c(`Input at its low value` = "#3A6FB0", `Input at its high value` = se_amber), name = NULL) +
    ggplot2::scale_x_continuous(labels = function(v) lab_m(v, 0)) +
    ggplot2::labs(x = sprintf("TVaR95 of the recommended allocation (base case %s)", lab_m(base, 1)), y = NULL) +
    theme_seeking_eureka() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

#' Loss-exceedance curves: zero spend against the recommended allocation.
#' @param lec_zero,lec_rec data frames from lec_points()
#' @param appetite appetite (USD)
#' @return ggplot
plot_lec <- function(lec_zero, lec_rec = NULL, appetite = NULL) {
  d <- cbind(lec_zero, case = "No added spend")
  if (!is.null(lec_rec)) d <- rbind(d, cbind(lec_rec, case = "Recommended allocation"))
  d <- d[d$exceed > 0, ]
  d$case <- factor(d$case, levels = c("No added spend", "Recommended allocation"))
  p <- ggplot2::ggplot(d, ggplot2::aes(loss / 1e6, exceed, colour = case)) +
    ggplot2::geom_hline(yintercept = 0.05, colour = se_grey, linetype = "22") +
    ggplot2::annotate("text", x = 0.11, y = 0.05, label = "1-in-20 years", vjust = -0.5, hjust = 0, size = 3.3, colour = "#4B5563") +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::scale_x_log10(labels = function(v) lab_m(v, ifelse(v < 1, 1, 0)), breaks = c(0.1, 1, 10, 100, 1000)) +
    ggplot2::scale_y_log10(labels = function(v) fmt_pct(v, ifelse(v < 0.01, 2, 0)), breaks = c(0.0001, 0.001, 0.01, 0.05, 0.2)) +
    ggplot2::scale_colour_manual(values = c(`No added spend` = se_amber, `Recommended allocation` = se_navy), name = NULL) +
    ggplot2::labs(x = "Annual loss (log scale)", y = "Chance of exceeding the loss in a year (log scale)") +
    theme_seeking_eureka()
  p
}
