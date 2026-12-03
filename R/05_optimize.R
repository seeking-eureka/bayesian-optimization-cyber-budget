# Bayesian optimization with mlr3mbo: search spaces, objectives, V1/V2/V3 runs,
# finalist confirmation, the board frontier and the near-optimal region.
# Money inside the optimizer is in $M.

#' Turn raw weights into a feasible allocation under the per-lever cap (used by the
#' random-search and space-filling comparison methods).
#' Shares above the cap are clipped and the excess is spread across the
#' uncapped levers in proportion to their shares, until no share exceeds the cap.
#' @param w named numeric vector of raw weights (> 0)
#' @param budget total budget (USD)
#' @param cap maximum share per lever (BUDGET_MAX_SHARE)
#' @return named numeric vector of USD by lever, summing to budget
weights_to_allocation <- function(w, budget, cap) {
  if (length(w) * cap < 1 - 1e-12) stop("Cap too low for the number of levers.")
  s <- w / sum(w)
  fixed <- rep(FALSE, length(s))
  for (iter in seq_along(s)) {
    over <- s > cap + 1e-12
    if (!any(over)) break
    excess <- sum(s[over] - cap)
    s[over] <- cap
    fixed <- fixed | over
    free <- !fixed
    s[free] <- s[free] + excess * s[free] / sum(s[free])
  }
  s * budget
}

#' Scale a variable-budget allocation down proportionally if it exceeds the maximum.
#' @param x named numeric vector of USD by lever
#' @param budget_max maximum total spend (USD)
#' @return named numeric vector of USD
scale_to_budget <- function(x, budget_max) {
  tot <- sum(x)
  if (tot > budget_max) x * budget_max / tot else x
}

#' Stick-breaking map from the unit cube [0, 1]^(K-1) to the K-lever simplex.
#' Each break uses the inverse CDF of Beta(1, K - k), so a uniform point in the
#' cube maps to a uniform point on the simplex.
#' @param z numeric vector of length K - 1 in [0, 1]
#' @return shares summing to 1 (length K)
stick_break <- function(z) {
  K <- length(z) + 1
  s <- numeric(K); rem <- 1
  for (k in seq_len(K - 1)) {
    b <- 1 - (1 - z[k])^(1 / (K - k))
    s[k] <- rem * b
    rem <- rem - s[k]
  }
  s[K] <- max(rem, 0)
  s
}

#' Inverse of stick_break(): shares to unit-cube coordinates.
#' @param s shares (rescaled to sum to 1)
#' @return numeric vector of length K - 1
stick_unbreak <- function(s) {
  K <- length(s); s <- s / sum(s)
  z <- numeric(K - 1); rem <- 1
  for (k in seq_len(K - 1)) {
    b <- if (rem > 1e-12) min(s[k] / rem, 1) else 0
    z[k] <- 1 - (1 - b)^(K - k)
    rem <- rem - s[k]
  }
  pmin(pmax(z, 0), 1)
}

#' Share of the budget by which the largest lever exceeds the cap (0 if within).
#' @param alloc USD allocation
#' @param cap maximum share per lever
#' @return numeric scalar
cap_excess <- function(alloc, cap) {
  tot <- sum(alloc)
  if (tot <= 0) return(0)
  max(0, max(alloc / tot) - cap)
}

#' Search space for the optimizer.
#' Fixed budget: stick-breaking coordinates z_1 ... z_(K-1) in [0, 1].
#' Variable budget: spend x_<lever> in [0, cap * budget_max] in $M.
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @param cap maximum share per lever
#' @param budget_max maximum total spend for the variable budget (USD)
#' @return a paradox ParamSet
build_search_space <- function(levers, type = c("fixed", "variable"), cap = 0.4, budget_max = 5e6) {
  type <- match.arg(type)
  params <- if (type == "fixed") {
    stats::setNames(lapply(seq_len(length(levers) - 1), function(i) paradox::p_dbl(0, 1)), paste0("z_", seq_len(length(levers) - 1)))
  } else {
    stats::setNames(lapply(levers, function(l) paradox::p_dbl(0, cap * budget_max / 1e6)), paste0("x_", levers))
  }
  do.call(paradox::ps, params)
}

#' Map one point of the search space to an allocation in USD.
#' @param xs named list or vector of search-space values
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @param budget fixed budget (USD) or maximum spend for the variable budget
#' @return named numeric vector of USD by lever
point_to_allocation <- function(xs, levers, type, budget) {
  if (type == "fixed") {
    stats::setNames(stick_break(unlist(xs[paste0("z_", seq_len(length(levers) - 1))])) * budget, levers)
  } else {
    scale_to_budget(stats::setNames(unlist(xs[paste0("x_", levers)]) * 1e6, levers), budget)
  }
}

#' Allocation to search-space coordinates (for warm starts).
#' @param alloc USD allocation
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @return one-row data.table
allocation_to_point <- function(alloc, levers, type) {
  a <- stats::setNames(numeric(length(levers)), levers)
  a[intersect(names(alloc), levers)] <- alloc[intersect(names(alloc), levers)]
  if (type == "fixed") {
    data.table::as.data.table(as.list(stats::setNames(stick_unbreak(a), paste0("z_", seq_len(length(levers) - 1)))))
  } else {
    data.table::as.data.table(as.list(stats::setNames(a / 1e6, paste0("x_", levers))))
  }
}

#' Value of a primary objective from a metrics list ($M).
#' @param m metrics list (tcor, ale, tvar, spend in $M)
#' @param objective "tvar", "tcor", "ale", "spend" or "ale_st_tvar"
#' @param appetite appetite (USD), used by "ale_st_tvar"
#' @return numeric scalar
objective_value <- function(m, objective, appetite = NULL) {
  switch(objective,
         tvar = m$tvar, tcor = m$tcor, ale = m$ale, spend = m$spend,
         ale_st_tvar = m$ale + max(0, m$tvar - appetite / 1e6),
         stop("Unknown objective: ", objective))
}

#' Metrics for one allocation in the optimizer's units ($M), with cap feasibility.
#' @param alloc USD allocation
#' @param reg,cfg,crn,tail_model,levers see simulate_allocation()
#' @param cap maximum share per lever
#' @return named list
allocation_metrics <- function(alloc, reg, cfg, crn, tail_model, levers, cap) {
  r <- simulate_allocation(alloc, reg, cfg, crn, tail_model, levers)
  ex <- cap_excess(alloc, cap)
  c(list(tcor = r$tcor / 1e6, ale = r$ale / 1e6, tvar = r$tvar / 1e6, spend = r$spend / 1e6,
         p99 = r$p99 / 1e6, se_tvar = r$se_tvar / 1e6, cap_excess = ex, feasible = ex <= 1e-9,
         sim_sec = r$runtime_sec),
    as.list(stats::setNames(alloc / 1e6, paste0("alloc_", levers))))
}

#' Objective for bbotk: evaluates the simulator and stores the allocation and
#' metrics in the archive ($M). Codomain values are obj_<objective>, equal to the
#' metric plus a penalty for exceeding the per-lever cap.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @param objectives metrics to minimize, e.g. "tvar" or c("spend", "tvar")
#' @param budget fixed budget, or maximum spend for the variable budget (USD)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @param appetite appetite (USD), used by "ale_st_tvar"
#' @return a bbotk ObjectiveRFun
make_objective <- function(reg, cfg, crn, levers, type, objectives, budget,
                           tail_model = "lognormal_gpd", appetite = param(reg, "ORG_APPETITE_TVAR95")) {
  cap <- param(reg, "BUDGET_MAX_SHARE")
  pen <- cfg$optimization$cap_penalty %||% 50
  domain <- build_search_space(levers, type, cap, budget)
  codomain <- do.call(paradox::ps, stats::setNames(
    lapply(objectives, function(o) paradox::p_dbl(tags = "minimize")), paste0("obj_", objectives)))
  fun <- function(xs) {
    alloc <- point_to_allocation(xs, levers, type, budget)
    m <- allocation_metrics(alloc, reg, cfg, crn, tail_model, levers, cap)
    for (o in setdiff(objectives, names(m))) m[[o]] <- objective_value(m, o, appetite)
    obj <- lapply(objectives, function(o) m[[o]] + pen * m$cap_excess)
    c(stats::setNames(obj, paste0("obj_", objectives)), m)
  }
  bbotk::ObjectiveRFun$new(fun = fun, domain = domain, codomain = codomain,
                           properties = "deterministic", id = paste(objectives, collapse = "_"))
}

#' Surrogate learner: Gaussian process (Matern 5/2) or random forest.
#' With common random numbers the objective is deterministic in the allocation, so
#' the GP uses a small fixed nugget (1e-8 x output variance) unless "estimate" is chosen.
#' @param type "gp" or "rf"
#' @param nugget "fixed" or "estimate"
#' @return an mlr3 learner
surrogate_learner <- function(type = c("gp", "rf"), nugget = "fixed") {
  type <- match.arg(type)
  if (type == "gp") {
    l <- mlr3::lrn("regr.km", predict_type = "se", covtype = "matern5_2", control = list(trace = FALSE))
    if (nugget == "estimate") l$param_set$set_values(nugget.estim = TRUE, jitter = 1e-12)
    else l$param_set$set_values(nugget.stability = 1e-8)
    l
  } else {
    if (!requireNamespace("ranger", quietly = TRUE)) stop("The random-forest surrogate needs the ranger package.")
    mlr3mbo::default_rf()
  }
}

#' Acquisition function optimizer: random search over candidates, so expected
#' improvement is maximized approximately, over acq_n_evals candidates.
#' @param cfg study configuration
#' @return an mlr3mbo AcqOptimizer
acq_optimizer <- function(cfg) {
  mlr3mbo::acqo(bbotk::opt("random_search", batch_size = cfg$optimization$acq_batch_size),
                terminator = bbotk::trm("evals", n_evals = cfg$optimization$acq_n_evals))
}

#' Quiet the mlr3/bbotk loggers during long runs.
#' @return NULL, invisibly
quiet_loggers <- function() {
  for (l in c("mlr3", "bbotk", "mlr3mbo")) {
    lg <- lgr::get_logger(l)
    if (!is.null(lg)) lg$set_threshold("warn")
  }
  invisible(NULL)
}

#' Evaluate the initial design: warm-start allocations first, then a Latin hypercube.
#' @param instance bbotk optimization instance
#' @param n total design size
#' @param init_allocs optional list of USD allocations to include
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @return NULL, invisibly
eval_initial_design <- function(instance, n, init_allocs = NULL, levers = NULL, type = "fixed") {
  warm <- if (length(init_allocs))
    data.table::rbindlist(lapply(init_allocs, allocation_to_point, levers = levers, type = type)) else NULL
  n_lhs <- max(n - if (is.null(warm)) 0 else nrow(warm), 2)
  d <- paradox::generate_design_lhs(instance$search_space, n_lhs)$data
  instance$eval_batch(if (is.null(warm)) d else rbind(warm, d))
  invisible(NULL)
}

#' Archive as a plain data.table with evaluation order.
#' @param instance bbotk optimization instance
#' @return data.table
archive_table <- function(instance) {
  a <- data.table::as.data.table(instance$archive$data)
  a[, x_domain := NULL]
  a[, eval := seq_len(.N)]
  a[]
}

#' Single-objective run at a fixed budget (V1 and its variants).
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param seed optimizer seed (replicate)
#' @param acq "ei" or "cb"
#' @param surrogate "gp" or "rf"
#' @param levers lever codes (default: active levers)
#' @param budget fixed budget (USD)
#' @param n_init initial design size
#' @param n_evals total evaluations
#' @param stop_no_improve stop after this many evaluations without improvement (NULL = off)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @param objective primary objective (default cfg$optimization$v1_objective)
#' @param init_allocs optional warm-start allocations
#' @param appetite appetite (USD), used by "ale_st_tvar"
#' @return list(archive, best, best_alloc, history, settings, runtime_sec)
run_bo_single <- function(reg, cfg, crn, seed, acq = cfg$optimization$acq_single, surrogate = "gp",
                          levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                          n_init = cfg$optimization$n_init, n_evals = cfg$optimization$n_evals,
                          stop_no_improve = cfg$optimization$stop_no_improve,
                          tail_model = "lognormal_gpd", objective = cfg$optimization$v1_objective %||% "tvar",
                          init_allocs = NULL, appetite = param(reg, "ORG_APPETITE_TVAR95")) {
  quiet_loggers()
  t0 <- proc.time()[["elapsed"]]
  obj <- make_objective(reg, cfg, crn, levers, "fixed", objective, budget, tail_model, appetite)
  term <- bbotk::trm("evals", n_evals = n_evals)
  # Stop early only after the initial design plus stop_no_improve runs: stagnation over the
  # last stop_no_improve runs must hold AND at least that many runs must follow the design.
  if (!is.null(stop_no_improve))
    term <- bbotk::trm("combo", list(term, bbotk::trm("combo", list(
      bbotk::trm("stagnation", iters = stop_no_improve, threshold = 0),
      bbotk::trm("evals", n_evals = n_init + stop_no_improve)), any = FALSE)), any = TRUE)
  inst <- bbotk::oi(obj, terminator = term)
  acqf <- if (acq == "cb") mlr3mbo::acqf("cb", lambda = cfg$optimization$cb_lambda) else mlr3mbo::acqf("ei")
  withr::with_seed(seed, {
    eval_initial_design(inst, n_init, init_allocs, levers, "fixed")
    optimizer <- bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_ego,
                            surrogate = mlr3mbo::srlrn(surrogate_learner(surrogate, cfg$optimization$gp_nugget %||% "fixed")),
                            acq_function = acqf, acq_optimizer = acq_optimizer(cfg))
    if (inst$archive$n_evals < n_evals) optimizer$optimize(inst)
  })
  run_result_single(archive_table(inst), levers, objective,
                    list(method = paste0("bo_", acq, if (surrogate == "rf") "_rf" else ""), acq = acq,
                         surrogate = surrogate, seed = seed, n_init = n_init, n_evals = n_evals,
                         budget = budget, tail_model = tail_model, levers = levers, objective = objective),
                    proc.time()[["elapsed"]] - t0)
}

#' Standard result structure shared by BO and the comparison methods.
#' The best allocation is the feasible one with the lowest primary objective.
#' @param a archive data.table (one row per evaluation, with alloc_<lever> columns)
#' @param levers lever codes
#' @param objective metric minimized (column name, e.g. "tvar")
#' @param settings list of run settings
#' @param runtime_sec wall-clock runtime
#' @return list(archive, best, best_alloc, history, settings, runtime_sec)
run_result_single <- function(a, levers, objective, settings, runtime_sec) {
  a <- data.table::as.data.table(a)
  if (!"eval" %in% names(a)) a[, eval := seq_len(.N)]
  if (!"feasible" %in% names(a)) a[, feasible := TRUE]
  if (!objective %in% names(a)) stop("Archive has no column for objective ", objective)
  val <- ifelse(a$feasible, a[[objective]], Inf)
  ib <- which.min(val)
  list(archive = a, best = a[ib], best_alloc = stats::setNames(unlist(a[ib, paste0("alloc_", levers), with = FALSE]) * 1e6, levers),
       history = data.frame(eval = a$eval, value = a[[objective]], best_so_far = cummin(val)),
       settings = settings, runtime_sec = runtime_sec)
}

#' Variants 2 and 3: two-objective frontier with ParEGO or SMS-EGO.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param variant "v2" (ale, tvar at fixed budget) or "v3" (spend, tvar, budget up to the maximum)
#' @param seed optimizer seed
#' @param method "parego" or "smsego"
#' @param levers lever codes
#' @param n_init,n_evals design size and total evaluations
#' @param init_allocs optional warm-start allocations
#' @return list(archive, front, settings, runtime_sec)
run_bo_multi <- function(reg, cfg, crn, variant = c("v2", "v3"), seed, method = cfg$optimization$acq_multi,
                         levers = active_levers(cfg), n_init = cfg$optimization$n_init,
                         n_evals = cfg$optimization$n_evals, init_allocs = NULL) {
  variant <- match.arg(variant)
  quiet_loggers()
  t0 <- proc.time()[["elapsed"]]
  if (variant == "v2") {
    objectives <- c("ale", "tvar"); type <- "fixed"; budget <- param(reg, "BUDGET_TOTAL")
  } else {
    objectives <- c("spend", "tvar"); type <- "variable"; budget <- cfg$variants$v3_frontier$budget_max
  }
  obj <- make_objective(reg, cfg, crn, levers, type, objectives, budget)
  inst <- bbotk::oi(obj, terminator = bbotk::trm("evals", n_evals = n_evals))
  nug <- cfg$optimization$gp_nugget %||% "fixed"
  withr::with_seed(seed, {
    eval_initial_design(inst, n_init, init_allocs, levers, type)
    optimizer <- if (method == "parego") {
      bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_parego,
                 surrogate = mlr3mbo::srlrn(surrogate_learner("gp", nug)),
                 acq_function = mlr3mbo::acqf("ei"), acq_optimizer = acq_optimizer(cfg))
    } else {
      bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_smsego,
                 surrogate = mlr3mbo::srlrn(list(surrogate_learner("gp", nug), surrogate_learner("gp", nug))),
                 acq_function = mlr3mbo::acqf("smsego"), acq_optimizer = acq_optimizer(cfg))
    }
    optimizer$optimize(inst)
  })
  a <- archive_table(inst)
  list(archive = a, front = pareto_front(a, objectives),
       settings = list(method = method, variant = variant, objectives = objectives, seed = seed,
                       n_init = n_init, n_evals = n_evals, budget = budget, levers = levers),
       runtime_sec = proc.time()[["elapsed"]] - t0)
}

#' Non-dominated feasible rows of a table for two minimized objectives.
#' @param a data frame
#' @param objectives two column names
#' @return the non-dominated rows, sorted by the first objective
pareto_front <- function(a, objectives) {
  a <- as.data.frame(a)
  if ("feasible" %in% names(a)) a <- a[is.na(a$feasible) | a$feasible, ]
  # Round the first objective (spend in $M) to the dollar so floating-point ties collapse.
  o1 <- round(a[[objectives[1]]], 6)
  a <- a[order(o1, a[[objectives[2]]]), ]
  o1 <- round(a[[objectives[1]]], 6)
  keep <- a[[objectives[2]]] < c(Inf, cummin(a[[objectives[2]]])[-nrow(a)]) & !duplicated(o1)
  a[keep, ]
}

#' Re-evaluate the best allocations on fresh common random numbers.
#' The recommendation has the lowest mean primary objective; within one standard
#' error of it, the allocation with the lower mean secondary measure is preferred.
#' @param runs list of run_bo_single() results
#' @param reg assumptions register
#' @param cfg study configuration
#' @param objective primary objective column
#' @param top number of finalists
#' @param n number of fresh CRN seeds
#' @return list(table, allocations, recommended, recommended_alloc, objective, secondary)
confirm_finalists <- function(runs, reg, cfg, objective = cfg$optimization$v1_objective %||% "tvar",
                              top = cfg$optimization$finalist_top, n = cfg$optimization$finalist_repeats) {
  levers <- runs[[1]]$settings$levers
  secondary <- if (objective == "tvar") "ale" else "tvar"
  pool <- data.table::rbindlist(lapply(runs, function(r) r$archive), fill = TRUE)
  pool <- pool[feasible == TRUE][order(get(objective))]
  key <- apply(round(as.matrix(pool[, paste0("alloc_", levers), with = FALSE]), 4), 1, paste, collapse = "|")
  pool <- pool[!duplicated(key)][seq_len(min(top, .N))]
  allocs <- lapply(seq_len(nrow(pool)), function(i)
    stats::setNames(unlist(pool[i, paste0("alloc_", levers), with = FALSE]) * 1e6, levers))
  seeds <- cfg$study$seed + 1000 + seq_len(n)
  res <- lapply(seeds, function(s) {
    crn <- make_crn(reg, cfg, seed = s)
    t(vapply(allocs, function(a) { r <- simulate_allocation(a, reg, cfg, crn); c(r$tvar, r$ale, r$tcor) }, numeric(3)))
  })
  get_col <- function(j) matrix(sapply(res, function(m) m[, j]), nrow = length(allocs))
  tv <- get_col(1); al <- get_col(2); tc <- get_col(3)
  prim <- switch(objective, tvar = tv, ale = al, tcor = tc, tv)
  sec <- if (secondary == "ale") al else tv
  tab <- data.frame(finalist = seq_along(allocs), search_value = pool[[objective]] * 1e6,
                    mean_primary = rowMeans(prim), se_primary = apply(prim, 1, stats::sd) / sqrt(n),
                    mean_secondary = rowMeans(sec), mean_tvar = rowMeans(tv), mean_ale = rowMeans(al),
                    mean_tcor = rowMeans(tc))
  ib <- which.min(tab$mean_primary)
  near <- which(tab$mean_primary <= tab$mean_primary[ib] + tab$se_primary[ib])
  rec <- near[which.min(tab$mean_secondary[near])]
  tab$recommended <- seq_along(allocs) == rec
  list(table = tab, allocations = allocs, recommended = rec, recommended_alloc = allocs[[rec]],
       seeds = seeds, objective = objective, secondary = secondary)
}

#' Fixed-budget minimization at one budget: greedy allocation in steps on the
#' common random numbers, then a short warm-started BO polish.
#' @param reg,cfg,crn inputs
#' @param budget budget (USD)
#' @param seed optimizer seed
#' @param levers lever codes
#' @param warm extra warm-start allocations (e.g. a neighboring budget's optimum)
#' @param polish_evals BO evaluations after the greedy start (0 = greedy only)
#' @param objective primary objective
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return list(best_alloc, best, greedy, polish)
optimize_budget <- function(reg, cfg, crn, budget, seed, levers = active_levers(cfg), warm = NULL,
                            polish_evals = cfg$optimization$polish_evals, objective = "tvar",
                            tail_model = "lognormal_gpd") {
  if (budget <= 0) {
    z <- zero_allocation(cfg, levers)
    m <- allocation_metrics(z, reg, cfg, crn, tail_model, levers, param(reg, "BUDGET_MAX_SHARE"))
    return(list(best_alloc = z, best = data.table::as.data.table(m), greedy = NULL, polish = NULL))
  }
  g <- baseline_greedy(reg, cfg, crn, budget = budget, levers = levers, objective = objective, tail_model = tail_model)
  if (polish_evals <= 0) return(list(best_alloc = g$best_alloc, best = g$best, greedy = g, polish = NULL))
  starts <- c(list(g$best_alloc), warm)
  p <- run_bo_single(reg, cfg, crn, seed = seed, levers = levers, budget = budget, objective = objective,
                     n_init = length(starts) + 4, n_evals = length(starts) + 4 + polish_evals,
                     stop_no_improve = NULL, init_allocs = starts, tail_model = tail_model)
  if (p$best[[objective]] <= g$best[[objective]])
    list(best_alloc = p$best_alloc, best = p$best, greedy = g, polish = p)
  else list(best_alloc = g$best_alloc, best = g$best, greedy = g, polish = p)
}

#' Knee of the frontier by a marginal-rate rule: the smallest budget at which
#' TVaR95 falls by less than `rate` dollars per extra dollar of spend.
#' @param fb data frame of fixed-budget frontier points (budget, tvar in $M)
#' @param rate marginal rate threshold
#' @return list(budget, tvar, rate); budget is NA if the rate is never reached
knee_by_rate <- function(fb, rate) {
  fb <- fb[order(fb$budget), ]
  tv <- cummin(fb$tvar)
  slope <- -diff(tv) / diff(fb$budget)
  i <- which(slope < rate)[1]
  if (is.na(i)) return(list(budget = NA_real_, tvar = NA_real_, rate = rate))
  list(budget = fb$budget[i], tvar = tv[i], rate = rate)
}

#' Board frontier: fixed-budget TVaR95 minima unioned with the ParEGO/SMS-EGO points
#' (and any extra points), reduced to the non-dominated set, with budget targets and
#' the marginal-rate knee.
#' @param fixed_points list of optimize_budget() results, one per budget
#' @param budgets budgets (USD)
#' @param multi_runs list of run_bo_multi() results for V3
#' @param targets budget targets (USD)
#' @param knee_rate,knee_rates knee rule and its sensitivity rates
#' @param extra optional data frame of extra points (spend, tvar, alloc_*), e.g. V1 archives
#' @return list(front, fixed, targets, knee, knee_sensitivity)
build_frontier <- function(fixed_points, budgets, multi_runs, targets, knee_rate, knee_rates, extra = NULL) {
  fixed <- data.table::rbindlist(lapply(seq_along(fixed_points), function(i)
    cbind(data.table::as.data.table(fixed_points[[i]]$best), budget = budgets[i] / 1e6)), fill = TRUE)
  pool <- data.table::rbindlist(c(list(fixed), lapply(multi_runs, `[[`, "archive"), list(extra)), fill = TRUE)
  front <- pareto_front(pool, c("spend", "tvar"))
  fb <- data.frame(budget = fixed$budget, tvar = fixed$tvar)
  pick <- do.call(rbind, lapply(targets, function(t) {
    i <- which.min(abs(front$spend - t / 1e6))
    cbind(target = t, front[i, ])
  }))
  kn <- knee_by_rate(fb, knee_rate)
  ks <- do.call(rbind, lapply(knee_rates, function(r) as.data.frame(knee_by_rate(fb, r))))
  list(front = front, fixed = as.data.frame(fixed), targets = pick, knee = kn, knee_sensitivity = ks)
}

#' Near-optimal region: every feasible evaluated allocation at the budget within
#' epsilon of the best primary objective, summarized by lever.
#' @param tables list of archive tables (with alloc_<lever> columns and the objective)
#' @param levers lever codes
#' @param objective primary objective column
#' @param epsilon relative tolerance
#' @param budget budget (USD), to restrict to allocations of that size
#' @return list(set, summary, best_value, n)
near_optimal_region <- function(tables, levers, objective, epsilon, budget) {
  pool <- data.table::rbindlist(lapply(tables, function(a) {
    a <- data.table::as.data.table(a)
    cols <- intersect(c(objective, "spend", "feasible", paste0("alloc_", levers)), names(a))
    a[, cols, with = FALSE]
  }), fill = TRUE)
  if (!"feasible" %in% names(pool)) pool[, feasible := TRUE]
  pool <- pool[(is.na(feasible) | feasible == TRUE) & abs(spend - budget / 1e6) < 1e-6]
  best <- min(pool[[objective]])
  set <- pool[pool[[objective]] <= best * (1 + epsilon)]
  summ <- do.call(rbind, lapply(levers, function(l) {
    x <- set[[paste0("alloc_", l)]] * 1e6
    data.frame(lever = l, min = min(x), median = stats::median(x), max = max(x))
  }))
  list(set = set, summary = summ, best_value = best, n = nrow(set))
}
