# Helpers for the pages: load cached results and build the summaries quoted in the text.

#' Load every cached result (NULL where missing).
#' @return named list
load_all <- function() {
  nm <- c("calibration", "verification", "surrogate_demo", "v1", "finalists", "v2", "v3", "baselines",
          "ground_truth", "ground_truth6", "frontier", "region", "efficiency", "robustness", "sensitivity",
          "identity", "identity_whatif", "transfer")
  stats::setNames(lapply(nm, load_result), nm)
}

#' Evaluate an expression for inline text; fall back to a marker if results are missing.
#' @param expr expression
#' @return value or "(result not yet generated)"
safe <- function(expr) tryCatch(expr, error = function(e) "(result not yet generated)")

#' Lever label for use mid-sentence: first letter lowercased unless it starts with an acronym.
#' @param x labels
#' @return character
lab_lower <- function(x) ifelse(grepl("^[A-Z]{2,}", x), x, paste0(tolower(substr(x, 1, 1)), substring(x, 2)))

#' Allocation shares sorted from largest to smallest, as text.
#' @param alloc USD allocation
#' @param cfg study configuration
#' @param n number of levers to name
#' @return character
top_levers_text <- function(alloc, cfg, n = 3) {
  s <- sort(alloc / sum(alloc), decreasing = TRUE)[seq_len(n)]
  items <- sprintf("%s (%s)", lab_lower(lever_labels(cfg, names(s))), fmt_pct(s))
  if (n == 1) items else paste(paste(items[-n], collapse = ", "), "and", items[n])
}

#' Fixed-budget comparison of methods on the base-case common random numbers ($M).
#' Seeded methods report the median over seeds of each seed's best allocation; excess
#' is measured against the best allocation known (grid, exact, greedy or any search).
#' @param res load_all() output
#' @return data frame
methods_table_data <- function(res) {
  bl <- res$baselines; v1 <- res$v1; g6 <- res$ground_truth6
  med <- function(runs, col) stats::median(vapply(runs, function(r) r$best[[col]], 0))
  ev <- function(runs) stats::median(vapply(runs, function(r) nrow(r$archive), 0))
  row <- function(method, runs, evals, tvar, ale) data.frame(method = method, runs = runs, evals = evals, tvar = tvar, ale = ale)
  d <- rbind(
    row("Bayesian optimization (EI)", length(v1$ei), ev(v1$ei), med(v1$ei, "tvar"), med(v1$ei, "ale")),
    row("Bayesian optimization (CB)", length(v1$cb), ev(v1$cb), med(v1$cb, "tvar"), med(v1$cb, "ale")),
    row("Bayesian optimization (forest surrogate)", length(v1$rf), ev(v1$rf), med(v1$rf, "tvar"), med(v1$rf, "ale")),
    row("Bayesian optimization on total cost of risk", length(v1$tcor), ev(v1$tcor), med(v1$tcor, "tvar"), med(v1$tcor, "ale")),
    row("Random search", length(bl$random_search), ev(bl$random_search), med(bl$random_search, "tvar"), med(bl$random_search, "ale")),
    row("Space filling", length(bl$space_filling), ev(bl$space_filling), med(bl$space_filling, "tvar"), med(bl$space_filling, "ale")),
    row("Greedy (steps on simulated TVaR95)", 1, bl$greedy$settings$n_evals, bl$greedy$best$tvar, bl$greedy$best$ale),
    row("Exact ALE optimum (analytic)", 1, NA, bl$exact_ale$best$tvar, bl$exact_ale$best$ale),
    row("Equal split", 1, 1, bl$equal_split$best$tvar, bl$equal_split$best$ale),
    row(sprintf("Full grid (%s points)", format(g6$n_points, big.mark = ",")), 1, g6$n_points, g6$optimum$tvar, g6$optimum$ale))
  d$excess_tvar <- (d$tvar - min(d$tvar)) / min(d$tvar)
  d$excess_ale <- (d$ale - min(d$ale)) / min(d$ale)
  d
}

#' Stress-test summary: the TVaR95 optimum under each case and the recommendation's TVaR95 there ($M).
#' @param res load_all() output
#' @param cfg study configuration
#' @return data frame
stress_table_data <- function(res, cfg) {
  sc <- res$robustness$scenarios; ru <- res$robustness$rec_under; fin <- res$finalists
  row <- function(case, p, rec_tvar) {
    b <- data.table::as.data.table(p$best)
    data.frame(case = case, budget = b$spend, ale = b$ale, tvar = b$tvar, rec_tvar = rec_tvar,
               top = top_levers_text(p$best_alloc, cfg, 2))
  }
  rbind(
    data.frame(case = "Base case", budget = fin$rec_metrics$spend / 1e6, ale = fin$rec_metrics$ale / 1e6,
               tvar = fin$rec_metrics$tvar / 1e6, rec_tvar = fin$rec_metrics$tvar / 1e6,
               top = top_levers_text(fin$recommended_alloc, cfg, 2)),
    row("Weak and missing evidence halved", sc$shrink, ru$shrink$tvar / 1e6),
    row(sprintf("Ransomware also triggers a breach (p = %s)", cfg$robustness$dep_stress), sc$dependence, ru$dependence$tvar / 1e6),
    row("Lognormal tail (no GPD splice)", sc$lognormal, ru$lognormal$tvar / 1e6),
    row("Lower budget", sc$budget_low, NA),
    row("Higher budget", sc$budget_high, NA))
}

#' Verdict sentence, generated from the verdict rule.
#' @param v robustness_verdict() result
#' @return character
verdict_sentence <- function(v) {
  base <- sprintf("its TVaR95 was within %s of the best allocation in %s of %d parameter draws (95%% interval %s to %s), against %s for an equal split (%s to %s)",
                  fmt_pct(v$tol), fmt_pct(v$share), v$n, fmt_pct(v$lower), fmt_pct(v$upper),
                  fmt_pct(v$baseline_share), fmt_pct(v$baseline_lower), fmt_pct(v$baseline_upper))
  switch(v$verdict,
         stable = sprintf("The recommendation is **stable**: %s.", base),
         `flat objective: the split matters little` = sprintf("Verdict: **flat objective, the split matters little**. The recommendation does well (%s), but the intervals overlap, so the analysis does not show that this particular split is better than a simple one.", base),
         conditional = sprintf("The recommendation is **conditional**: %s.", base),
         fragile = sprintf("The recommendation is **fragile**: %s.", base))
}

#' Risk-adjusted total cost of risk for zero spend, the recommendation and the frontier
#' budget points, with the break-even cost of capital against zero spend.
#' @param res load_all() output
#' @param reg assumptions register
#' @param cfg study configuration
#' @return data frame ($M except breakeven)
ratcor_table <- function(res, reg, cfg) {
  k <- param(reg, "COST_OF_CAPITAL")
  cal <- res$calibration; fr <- res$frontier; fin <- res$finalists
  zero <- list(ale = cal$ale / 1e6, tvar = cal$tvar / 1e6)
  pts <- lapply(unlist(cfg$variants$frontier_targets), function(t) {
    i <- which.min(abs(fr$budgets - t)); b <- fr$points[[i]]$best
    list(label = sprintf("Frontier at %s", lab_m(t / 1e6, 1)), ale = b$ale, spend = b$spend, tvar = b$tvar)
  })
  rows <- c(list(list(label = "No added spend", ale = zero$ale, spend = 0, tvar = zero$tvar),
                 list(label = "Recommendation", ale = fin$rec_metrics$ale / 1e6, spend = fin$rec_metrics$spend / 1e6,
                      tvar = fin$rec_metrics$tvar / 1e6)), pts)
  do.call(rbind, lapply(rows, function(r) data.frame(
    option = r$label, spend = r$spend, ale = r$ale, tvar = r$tvar, ratcor = ratcor(r$ale, r$spend, r$tvar, k),
    breakeven = if (r$spend > 0) breakeven_k(zero, r) else NA_real_)))
}

#' Approximate number of simulator runs used by the production pipeline. Runs inside
#' greedy searches and robustness draws are estimated from the configuration.
#' @param res load_all() output
#' @param reg assumptions register
#' @param cfg study configuration
#' @return numeric
count_evaluations <- function(res, reg, cfg) {
  n_arch <- function(runs) sum(vapply(runs, function(r) nrow(r$archive), 0))
  v1 <- res$v1; bl <- res$baselines; rob <- res$robustness; fr <- res$frontier
  B <- param(reg, "BUDGET_TOTAL")
  greedy_evals <- function(budget) 6 * ceiling(budget / cfg$optimization$greedy_step)
  per_draw <- length(rob$candidates) + 1 + greedy_evals(B) + cfg$optimization$polish_evals + 6
  n_draws <- nrow(rob$main$draws) + nrow(rob$widen$draws)
  n_unc <- sum(reg$status == "active" & reg$uncertainty_dist != "fixed")
  sum(n_arch(c(v1$ei, v1$cb, v1$rf, v1$tcor)), n_arch(res$v2$runs), n_arch(res$v3$runs),
      n_arch(c(bl$random_search, bl$space_filling)), bl$greedy$settings$n_evals,
      res$ground_truth$grid$n_points, n_arch(res$ground_truth$runs), res$ground_truth6$n_points,
      sum(vapply(fr$budgets, greedy_evals, 0)),
      sum(vapply(fr$points, function(p) if (is.null(p$polish)) 0 else nrow(p$polish$archive), 0)),
      n_draws * per_draw, nrow(res$sensitivity) * greedy_evals(B), n_arch(res$identity$runs), 2 * n_unc)
}
