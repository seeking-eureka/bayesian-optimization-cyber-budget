# Comparison methods, ground truth and efficiency measures.

#' Evaluate a list of allocations and return archive rows in the optimizer's format ($M).
#' @param allocs list of named USD vectors
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers lever codes
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return data.table, one row per allocation
evaluate_allocations <- function(allocs, reg, cfg, crn, levers = active_levers(cfg),
                                 tail_model = "lognormal_gpd") {
  rows <- lapply(allocs, function(a) {
    full <- stats::setNames(numeric(length(levers)), levers)
    full[intersect(names(a), levers)] <- a[intersect(names(a), levers)]
    r <- simulate_allocation(full, reg, cfg, crn, tail_model, levers)
    data.table::data.table(tcor = r$tcor / 1e6, ale = r$ale / 1e6, tvar = r$tvar / 1e6,
                           spend = r$spend / 1e6, p99 = r$p99 / 1e6, se_tvar = r$se_tvar / 1e6,
                           sim_sec = r$runtime_sec, t(full / 1e6))
  })
  a <- data.table::rbindlist(rows)
  data.table::setnames(a, levers, paste0("alloc_", levers))
  a[, eval := seq_len(.N)]
  a[]
}

#' Budget split evenly across the levers.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers lever codes
#' @param budget total budget (USD)
#' @return run result (see run_result_single())
baseline_equal_split <- function(reg, cfg, crn, levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL")) {
  t0 <- proc.time()[["elapsed"]]
  a <- stats::setNames(rep(budget / length(levers), length(levers)), levers)
  run_result_single(evaluate_allocations(list(a), reg, cfg, crn, levers), levers, "tcor",
                    list(method = "equal_split", budget = budget, levers = levers), proc.time()[["elapsed"]] - t0)
}

#' Insurer-checklist allocation (fixed shares from the configuration; a design assumption).
#' @inheritParams baseline_equal_split
#' @return run result
baseline_insurer_checklist <- function(reg, cfg, crn, levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL")) {
  t0 <- proc.time()[["elapsed"]]
  sh <- unlist(cfg$baselines_spec$insurer_checklist)
  a <- stats::setNames(numeric(length(levers)), levers)
  a[names(sh)] <- sh / sum(sh) * budget
  run_result_single(evaluate_allocations(list(a), reg, cfg, crn, levers), levers, "tcor",
                    list(method = "insurer_checklist", budget = budget, levers = levers), proc.time()[["elapsed"]] - t0)
}

#' Random search: Dirichlet(1) shares, repaired to the cap.
#' @inheritParams baseline_equal_split
#' @param seed RNG seed
#' @param n_evals number of evaluations
#' @return run result
baseline_random_search <- function(reg, cfg, crn, seed, n_evals = cfg$optimization$n_evals,
                                   levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL")) {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  allocs <- withr::with_seed(seed, lapply(seq_len(n_evals), function(i) {
    g <- stats::rexp(length(levers))
    weights_to_allocation(stats::setNames(g / sum(g), levers), budget, cap)
  }))
  run_result_single(evaluate_allocations(allocs, reg, cfg, crn, levers), levers, "tcor",
                    list(method = "random_search", seed = seed, n_evals = n_evals, budget = budget, levers = levers),
                    proc.time()[["elapsed"]] - t0)
}

#' Space filling: Latin hypercube on raw weights in [0.01, 1], repaired to the cap.
#' @inheritParams baseline_random_search
#' @return run result
baseline_space_filling <- function(reg, cfg, crn, seed, n_evals = cfg$optimization$n_evals,
                                   levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL")) {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  u <- withr::with_seed(seed, lhs::randomLHS(n_evals, length(levers)))
  w <- 0.01 + 0.99 * u
  allocs <- lapply(seq_len(n_evals), function(i) weights_to_allocation(stats::setNames(w[i, ], levers), budget, cap))
  run_result_single(evaluate_allocations(allocs, reg, cfg, crn, levers), levers, "tcor",
                    list(method = "space_filling", seed = seed, n_evals = n_evals, budget = budget, levers = levers),
                    proc.time()[["elapsed"]] - t0)
}

#' Exhaustive grid on the reduced problem (default HARD, EDR, RES).
#' Every share combination on the grid step that sums to 1 with no share above the cap.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers reduced lever set
#' @param step grid step in budget share
#' @param budget total budget (USD)
#' @return list(grid, optimum, optimum_alloc, n_points, levers)
ground_truth_frontier <- function(reg, cfg, crn, levers = unlist(cfg$ground_truth$levers),
                                  step = cfg$ground_truth$grid_step_share, budget = param(reg, "BUDGET_TOTAL")) {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  k <- round(1 / step)
  g <- expand.grid(a = 0:k, b = 0:k)
  g$c <- k - g$a - g$b
  g <- g[g$c >= 0, ] / k
  g <- g[apply(g, 1, max) <= cap + 1e-9, ]
  allocs <- lapply(seq_len(nrow(g)), function(i) stats::setNames(unlist(g[i, ]) * budget, levers))
  a <- evaluate_allocations(allocs, reg, cfg, crn, levers)
  ib <- which.min(a$tcor)
  list(grid = a, optimum = a[ib], optimum_alloc = allocs[[ib]], n_points = nrow(a), levers = levers,
       front = pareto_front(a, c("ale", "tvar")), runtime_sec = proc.time()[["elapsed"]] - t0)
}

#' Simple regret by evaluation for a set of runs.
#' Regret is measured on the avoidable loss: (best ALE so far - optimal ALE) / optimal ALE.
#' At a fixed budget this orders allocations exactly as total cost of risk does;
#' the regret on total cost of risk is returned as well.
#' @param runs list of run results (each with archive and settings$method)
#' @param opt_ale optimal ALE ($M) from the grid
#' @param spend fixed spend ($M)
#' @return data frame: method, seed, eval, regret_ale, regret_tcor
regret_curve <- function(runs, opt_ale, spend) {
  do.call(rbind, lapply(seq_along(runs), function(i) {
    r <- runs[[i]]
    best <- cummin(r$archive$ale)
    data.frame(method = r$settings$method, run = i, seed = r$settings$seed %||% NA,
               eval = seq_along(best), regret_ale = (best - opt_ale) / opt_ale,
               regret_tcor = (best - opt_ale) / (opt_ale + spend))
  }))
}

#' Evaluations needed to get within a tolerance of the optimum.
#' @param curve output of regret_curve()
#' @param tol relative tolerance
#' @param col regret column
#' @return data frame: method, run, evals (NA if never reached)
runs_to_within <- function(curve, tol = 0.01, col = "regret_ale") {
  sp <- split(curve, list(curve$method, curve$run), drop = TRUE)
  do.call(rbind, lapply(sp, function(d) {
    hit <- which(d[[col]] <= tol)
    data.frame(method = d$method[1], run = d$run[1], evals = if (length(hit)) min(d$eval[hit]) else NA_integer_)
  }))
}

#' Hypervolume of the points found so far, by evaluation (two minimized objectives).
#' @param runs list of run_bo_multi() results
#' @param objectives two objective columns
#' @param ref reference point (default: 1.1 times the worst value seen across all runs)
#' @return list(curve = data frame method/run/eval/hv, ref)
hypervolume_curve <- function(runs, objectives, ref = NULL) {
  if (is.null(ref)) {
    all <- data.table::rbindlist(lapply(runs, function(r) r$archive[, objectives, with = FALSE]))
    ref <- 1.1 * vapply(objectives, function(o) max(all[[o]]), 0)
  }
  curve <- do.call(rbind, lapply(seq_along(runs), function(i) {
    a <- as.matrix(runs[[i]]$archive[, objectives, with = FALSE])
    hv <- vapply(seq_len(nrow(a)), function(k) {
      pts <- a[seq_len(k), , drop = FALSE]
      pts <- pts[pts[, 1] < ref[1] & pts[, 2] < ref[2], , drop = FALSE]
      if (!nrow(pts)) 0 else emoa::dominated_hypervolume(t(pts), ref)
    }, 0)
    data.frame(method = runs[[i]]$settings$method, run = i, eval = seq_along(hv), hv = hv)
  }))
  list(curve = curve, ref = ref)
}
