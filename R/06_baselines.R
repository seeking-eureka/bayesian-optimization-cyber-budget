# Comparison methods, exact and greedy benchmarks, ground-truth grids and efficiency measures.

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
  cap <- param(reg, "BUDGET_MAX_SHARE")
  rows <- lapply(allocs, function(a) {
    full <- stats::setNames(numeric(length(levers)), levers)
    full[intersect(names(a), levers)] <- a[intersect(names(a), levers)]
    data.table::as.data.table(allocation_metrics(full, reg, cfg, crn, tail_model, levers, cap))
  })
  a <- data.table::rbindlist(rows)
  a[, eval := seq_len(.N)]
  a[]
}

#' Budget split evenly across the levers.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers lever codes
#' @param budget total budget (USD)
#' @param objective primary objective
#' @return run result (see run_result_single())
baseline_equal_split <- function(reg, cfg, crn, levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                                 objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  a <- stats::setNames(rep(budget / length(levers), length(levers)), levers)
  run_result_single(evaluate_allocations(list(a), reg, cfg, crn, levers), levers, objective,
                    list(method = "equal_split", budget = budget, levers = levers), proc.time()[["elapsed"]] - t0)
}

#' Random search: Dirichlet(1) shares, repaired to the cap.
#' @inheritParams baseline_equal_split
#' @param seed RNG seed
#' @param n_evals number of evaluations
#' @return run result
baseline_random_search <- function(reg, cfg, crn, seed, n_evals = cfg$optimization$n_evals,
                                   levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                                   objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  allocs <- withr::with_seed(seed, lapply(seq_len(n_evals), function(i) {
    g <- stats::rexp(length(levers))
    weights_to_allocation(stats::setNames(g / sum(g), levers), budget, cap)
  }))
  run_result_single(evaluate_allocations(allocs, reg, cfg, crn, levers), levers, objective,
                    list(method = "random_search", seed = seed, n_evals = n_evals, budget = budget, levers = levers),
                    proc.time()[["elapsed"]] - t0)
}

#' Space filling: Latin hypercube on raw weights in [0.01, 1], repaired to the cap.
#' @inheritParams baseline_random_search
#' @return run result
baseline_space_filling <- function(reg, cfg, crn, seed, n_evals = cfg$optimization$n_evals,
                                   levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                                   objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  u <- withr::with_seed(seed, lhs::randomLHS(n_evals, length(levers)))
  w <- 0.01 + 0.99 * u
  allocs <- lapply(seq_len(n_evals), function(i) weights_to_allocation(stats::setNames(w[i, ], levers), budget, cap))
  run_result_single(evaluate_allocations(allocs, reg, cfg, crn, levers), levers, objective,
                    list(method = "space_filling", seed = seed, n_evals = n_evals, budget = budget, levers = levers),
                    proc.time()[["elapsed"]] - t0)
}

#' Greedy marginal allocation: spend the budget in steps, each step going to the lever
#' that most reduces the objective, without exceeding the cap at the final budget.
#' With objective "ale_analytic" each step uses the analytic ALE; otherwise the simulator.
#' @inheritParams baseline_equal_split
#' @param step step size (USD)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return run result; the archive holds every evaluated step and best_alloc is the full-budget allocation
baseline_greedy <- function(reg, cfg, crn, budget = param(reg, "BUDGET_TOTAL"), levers = active_levers(cfg),
                            objective = cfg$optimization$v1_objective %||% "tvar", step = NULL,
                            tail_model = "lognormal_gpd") {
  t0 <- proc.time()[["elapsed"]]
  analytic <- objective == "ale_analytic"
  if (is.null(step)) step <- if (analytic) cfg$optimization$greedy_step_analytic else cfg$optimization$greedy_step
  cap <- param(reg, "BUDGET_MAX_SHARE") * budget
  emap <- effect_map(reg, cfg, levers)
  score <- function(a) if (analytic) ale_analytic(a, reg, cfg, levers, emap = emap) / 1e6 else
    objective_value(allocation_metrics(a, reg, cfg, crn, tail_model, levers, 1), objective)
  a <- stats::setNames(numeric(length(levers)), levers)
  rows <- list()
  while (sum(a) < budget - 1e-6) {
    inc <- min(step, budget - sum(a))
    cand <- levers[a + inc <= cap + 1e-6]
    if (!length(cand)) break
    sc <- vapply(cand, function(l) { b <- a; b[l] <- b[l] + inc; score(b) }, numeric(1))
    a[cand[which.min(sc)]] <- a[cand[which.min(sc)]] + inc
    rows[[length(rows) + 1]] <- data.frame(spend = sum(a) / 1e6, value = min(sc), t(a / 1e6))
  }
  final <- evaluate_allocations(list(a), reg, cfg, crn, levers, tail_model)
  path <- do.call(rbind, rows)
  names(path)[-(1:2)] <- paste0("alloc_", levers)
  res <- run_result_single(final, levers, if (analytic) "ale" else objective,
                           list(method = if (analytic) "greedy_ale" else "greedy", step = step, budget = budget,
                                levers = levers, n_evals = length(rows) * length(levers)),
                           proc.time()[["elapsed"]] - t0)
  res$path <- path
  res
}

#' Exact optimum of the analytic ALE over the capped simplex (nloptr SLSQP, random starts).
#' @inheritParams baseline_equal_split
#' @param starts number of random starts
#' @param seed RNG seed for the starts
#' @return run result with the optimum (scored on the simulator) and the analytic optimum value
baseline_exact_ale <- function(reg, cfg, crn, levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                               starts = cfg$baselines_spec$exact_starts, seed = cfg$study$seed,
                               objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  cap <- param(reg, "BUDGET_MAX_SHARE")
  emap <- effect_map(reg, cfg, levers)
  fn <- function(s) ale_analytic(stats::setNames(s * budget, levers), reg, cfg, levers, emap = emap) / 1e6
  x0s <- withr::with_seed(seed, lapply(seq_len(starts), function(i) {
    g <- stats::rexp(length(levers)); weights_to_allocation(g / sum(g), 1, cap)
  }))
  sols <- lapply(x0s, function(x0) {
    r <- tryCatch(nloptr::slsqp(x0, fn, lower = rep(0, length(levers)), upper = rep(cap, length(levers)),
                                heq = function(s) sum(s) - 1, control = list(xtol_rel = 1e-8, maxeval = 2000)),
                  error = function(e) NULL)
    if (is.null(r)) return(NULL)
    s <- pmin(pmax(r$par, 0), cap); s <- s / sum(s)
    list(s = s, value = fn(s))
  })
  sols <- Filter(Negate(is.null), sols)
  best <- sols[[which.min(vapply(sols, `[[`, 0, "value"))]]
  alloc <- stats::setNames(best$s * budget, levers)
  res <- run_result_single(evaluate_allocations(list(alloc), reg, cfg, crn, levers), levers, objective,
                           list(method = "exact_ale", budget = budget, levers = levers, starts = starts),
                           proc.time()[["elapsed"]] - t0)
  res$analytic_ale <- best$value
  res$start_values <- vapply(sols, `[[`, 0, "value")
  res
}

#' Share grid: every combination of K shares on the step that sums to 1 with none above the cap.
#' @param K number of levers
#' @param step share step
#' @param cap maximum share
#' @return matrix of shares, one row per point
share_grid <- function(K, step, cap) {
  k <- round(1 / step); m <- floor(cap * k + 1e-9)
  g <- as.matrix(expand.grid(rep(list(0:m), K - 1)))
  last <- k - rowSums(g)
  keep <- last >= 0 & last <= m
  cbind(g[keep, , drop = FALSE], last[keep]) / k
}

#' Exhaustive grid on the reduced problem (default HARD, EDR, RES).
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers reduced lever set
#' @param step grid step in budget share
#' @param budget total budget (USD)
#' @param objective primary objective
#' @return list(grid, optimum, optimum_alloc, n_points, levers)
ground_truth_frontier <- function(reg, cfg, crn, levers = unlist(cfg$ground_truth$levers),
                                  step = cfg$ground_truth$grid_step_share, budget = param(reg, "BUDGET_TOTAL"),
                                  objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  g <- share_grid(length(levers), step, param(reg, "BUDGET_MAX_SHARE"))
  allocs <- lapply(seq_len(nrow(g)), function(i) stats::setNames(g[i, ] * budget, levers))
  a <- evaluate_allocations(allocs, reg, cfg, crn, levers)
  ib <- which.min(a[[objective]])
  list(grid = a, optimum = a[ib], optimum_alloc = allocs[[ib]], n_points = nrow(a), levers = levers,
       objective = objective, on_cap = max(g[ib, ]) >= param(reg, "BUDGET_MAX_SHARE") - 1e-9,
       runtime_sec = proc.time()[["elapsed"]] - t0)
}

#' Full grid over all active levers at the fixed budget, scored in parallel chunks.
#' @param reg,cfg,crn inputs
#' @param step grid step in budget share
#' @param levers levers
#' @param budget budget (USD)
#' @param objective primary objective
#' @return list(grid, optimum, optimum_alloc, n_points)
ground_truth_grid6 <- function(reg, cfg, crn, step = cfg$ground_truth6$grid_step_share, levers = active_levers(cfg),
                               budget = param(reg, "BUDGET_TOTAL"), objective = cfg$optimization$v1_objective %||% "tvar") {
  t0 <- proc.time()[["elapsed"]]
  g <- share_grid(length(levers), step, param(reg, "BUDGET_MAX_SHARE"))
  chunks <- split(seq_len(nrow(g)), ceiling(seq_len(nrow(g)) / 500))
  parts <- par_map(chunks, function(ix) {
    allocs <- lapply(ix, function(i) stats::setNames(g[i, ] * budget, levers))
    evaluate_allocations(allocs, reg, cfg, crn, levers)
  })
  a <- data.table::rbindlist(parts)
  a[, eval := seq_len(.N)]
  ib <- which.min(a[[objective]])
  list(grid = a, optimum = a[ib], optimum_alloc = stats::setNames(g[ib, ] * budget, levers),
       n_points = nrow(a), step = step, objective = objective, runtime_sec = proc.time()[["elapsed"]] - t0)
}

#' Simple regret by evaluation for a set of runs, relative to a reference optimum.
#' @param runs list of run results (each with archive and settings$method)
#' @param opt optimal value of the objective
#' @param col objective column
#' @return data frame: method, run, seed, eval, regret
regret_curve <- function(runs, opt, col = "tvar") {
  do.call(rbind, lapply(seq_along(runs), function(i) {
    r <- runs[[i]]
    v <- ifelse(if ("feasible" %in% names(r$archive)) r$archive$feasible else TRUE, r$archive[[col]], Inf)
    best <- cummin(v)
    data.frame(method = r$settings$method, run = i, seed = r$settings$seed %||% NA,
               eval = seq_along(best), regret = (best - opt) / opt)
  }))
}

#' Evaluations needed to get within a tolerance of the optimum.
#' @param curve output of regret_curve()
#' @param tol relative tolerance
#' @return data frame: method, run, evals (NA if never reached)
runs_to_within <- function(curve, tol = 0.01) {
  sp <- split(curve, list(curve$method, curve$run), drop = TRUE)
  do.call(rbind, lapply(sp, function(d) {
    hit <- which(d$regret <= tol)
    data.frame(method = d$method[1], run = d$run[1], evals = if (length(hit)) min(d$eval[hit]) else NA_integer_)
  }))
}

#' Normalized hypervolume of the feasible points found so far, by evaluation.
#' Objectives are rescaled with fixed ideal and nadir points shared by all methods,
#' and the reference point is (1.1, 1.1) in rescaled units.
#' @param runs list of run_bo_multi() results
#' @param objectives two objective columns
#' @param ideal,nadir named numeric vectors ($M)
#' @return list(curve = data frame method/run/eval/hv, final = summary by method)
hypervolume_curve <- function(runs, objectives, ideal, nadir) {
  ref <- c(1.1, 1.1)
  curve <- do.call(rbind, lapply(seq_along(runs), function(i) {
    a <- as.data.frame(runs[[i]]$archive)
    ok <- if ("feasible" %in% names(a)) a$feasible else rep(TRUE, nrow(a))
    m <- sapply(objectives, function(o) (a[[o]] - ideal[[o]]) / (nadir[[o]] - ideal[[o]]))
    hv <- vapply(seq_len(nrow(m)), function(k) {
      pts <- m[seq_len(k), , drop = FALSE][ok[seq_len(k)], , drop = FALSE]
      pts <- pts[pts[, 1] < ref[1] & pts[, 2] < ref[2], , drop = FALSE]
      if (!nrow(pts)) 0 else emoa::dominated_hypervolume(t(pts), ref)
    }, 0)
    data.frame(method = runs[[i]]$settings$method, run = i, eval = seq_along(hv), hv = hv)
  }))
  last <- do.call(rbind, lapply(split(curve, curve$run), function(d) d[nrow(d), ]))
  final <- do.call(rbind, lapply(split(last, last$method), function(d)
    data.frame(method = d$method[1], n = nrow(d), mean = mean(d$hv), se = stats::sd(d$hv) / sqrt(nrow(d)))))
  list(curve = curve, final = final, ideal = ideal, nadir = nadir)
}
