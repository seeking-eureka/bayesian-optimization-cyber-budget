# Helpers for the pages: load cached results and build the summaries quoted in the text.

#' Load every cached result (NULL where missing).
#' @return named list
load_all <- function() {
  nm <- c("calibration", "verification", "surrogate_demo", "v1", "v2", "v3", "finalists",
          "baselines", "ground_truth", "efficiency", "robustness", "identity")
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
  paste(sprintf("%s (%s)", lab_lower(lever_labels(cfg, names(s))), fmt_pct(s)), collapse = ", ")
}

#' Best run (lowest TCOR) among several runs.
#' @param runs list of run results
#' @return one run result
best_run <- function(runs) runs[[which.min(vapply(runs, function(r) r$best$tcor, 0))]]

#' Fixed-budget comparison of methods on the base-case common random numbers ($M).
#' Seeded methods report the median over seeds of each seed's best allocation.
#' @param res load_all() output
#' @return data frame
methods_table_data <- function(res) {
  bl <- res$baselines; v1 <- res$v1; fin <- res$finalists
  med_best <- function(runs, col) stats::median(vapply(runs, function(r) r$best[[col]], 0))
  rows <- list(
    data.frame(method = "Bayesian optimization (EI)", runs = length(v1$ei), ale = med_best(v1$ei, "ale"), tvar = med_best(v1$ei, "tvar")),
    data.frame(method = "Bayesian optimization (CB)", runs = length(v1$cb), ale = med_best(v1$cb, "ale"), tvar = med_best(v1$cb, "tvar")),
    data.frame(method = "Bayesian optimization (forest surrogate)", runs = length(v1$rf), ale = med_best(v1$rf, "ale"), tvar = med_best(v1$rf, "tvar")),
    data.frame(method = "Random search", runs = length(bl$random_search), ale = med_best(bl$random_search, "ale"), tvar = med_best(bl$random_search, "tvar")),
    data.frame(method = "Space filling", runs = length(bl$space_filling), ale = med_best(bl$space_filling, "ale"), tvar = med_best(bl$space_filling, "tvar")),
    data.frame(method = "Equal split", runs = 1, ale = bl$equal_split$best$ale, tvar = bl$equal_split$best$tvar),
    data.frame(method = "Insurer checklist", runs = 1, ale = bl$insurer_checklist$best$ale, tvar = bl$insurer_checklist$best$tvar))
  d <- do.call(rbind, rows)
  best <- min(d$ale)
  d$excess <- (d$ale - best) / best
  d
}

#' Regret summary by candidate across parameter draws.
#' @param regrets regret_table() output
#' @param tol tolerance
#' @return data frame
regret_summary <- function(regrets, tol = 0.05) {
  do.call(rbind, lapply(split(regrets, regrets$candidate), function(d)
    data.frame(candidate = d$candidate[1], median_ale = stats::median(d$regret_ale), p90_ale = stats::quantile(d$regret_ale, 0.9, names = FALSE),
               within_ale = mean(d$regret_ale <= tol), median_tcor = stats::median(d$regret_tcor),
               within_tcor = mean(d$regret_tcor <= tol))))
}

#' Stress-test summary: what V1 recommends under each case ($M).
#' @param res load_all() output
#' @param cfg study configuration
#' @return data frame
stress_table_data <- function(res, cfg) {
  sc <- res$robustness$scenarios; fin <- res$finalists
  lv <- active_levers(cfg)
  row <- function(case, r, budget) {
    a <- r$best_alloc
    data.frame(case = case, budget = budget, ale = r$best$ale, tvar = r$best$tvar,
               top = top_levers_text(a, cfg, 2))
  }
  base <- data.frame(case = "Base case (recommendation)", budget = fin$rec_metrics$spend / 1e6,
                     ale = fin$rec_metrics$ale / 1e6, tvar = fin$rec_metrics$tvar / 1e6,
                     top = top_levers_text(fin$recommended_alloc, cfg, 2))
  rbind(base,
        row("Weak and missing evidence halved", sc$shrink, sc$shrink$settings$budget / 1e6),
        row("Lower budget", sc$budget_low, sc$budget_low$settings$budget / 1e6),
        row("Higher budget", sc$budget_high, sc$budget_high$settings$budget / 1e6),
        row("Lognormal tail (no GPD splice)", sc$lognormal, sc$lognormal$settings$budget / 1e6))
}

#' Verdict sentence for the summary.
#' @param rob cached robustness result
#' @param cfg study configuration
#' @return character
verdict_sentence <- function(rob, cfg) {
  v <- rob$verdict
  sprintf("The recommendation is **%s**: its avoidable loss was within %s of the best allocation in %s of %d parameter draws (%s).",
          v$verdict, fmt_pct(v$tol), fmt_pct(v$share), v$n,
          switch(v$verdict, stable = sprintf("stable needs at least %s", fmt_pct(cfg$robustness$stable_share)),
                 conditional = sprintf("stable needs %s; conditional needs %s", fmt_pct(cfg$robustness$stable_share), fmt_pct(cfg$robustness$conditional_share)),
                 fragile = sprintf("conditional needs at least %s", fmt_pct(cfg$robustness$conditional_share))))
}
