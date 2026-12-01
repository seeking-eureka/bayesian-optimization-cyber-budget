# Bayesian optimization with mlr3mbo: search spaces, objectives, V1/V2/V3 runs,
# finalist confirmation and frontier summaries. Money inside the optimizer is in $M.

#' Turn raw weights into a feasible allocation under the per-lever cap.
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

#' Search space for the optimizer.
#' Fixed budget: raw weights w_<lever> in [0.01, 1]. Variable budget: spend
#' x_<lever> in [0, cap * budget_max] in $M.
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @param cap maximum share per lever
#' @param budget_max maximum total spend for the variable budget (USD)
#' @return a paradox ParamSet
build_search_space <- function(levers, type = c("fixed", "variable"), cap = 0.4, budget_max = 5e6) {
  type <- match.arg(type)
  params <- if (type == "fixed") {
    stats::setNames(lapply(levers, function(l) paradox::p_dbl(0.01, 1)), paste0("w_", levers))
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
#' @param cap maximum share per lever
#' @return named numeric vector of USD by lever
point_to_allocation <- function(xs, levers, type, budget, cap) {
  if (type == "fixed") {
    weights_to_allocation(stats::setNames(unlist(xs[paste0("w_", levers)]), levers), budget, cap)
  } else {
    scale_to_budget(stats::setNames(unlist(xs[paste0("x_", levers)]) * 1e6, levers), budget)
  }
}

#' Objective for bbotk: evaluates the simulator and stores the allocation and
#' metrics in the archive (money in $M).
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param levers lever codes
#' @param type "fixed" or "variable"
#' @param objectives names of metrics to minimize, e.g. "tcor" or c("ale", "tvar")
#' @param budget fixed budget, or maximum spend for the variable budget (USD)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return a bbotk ObjectiveRFun
make_objective <- function(reg, cfg, crn, levers, type, objectives, budget,
                           tail_model = "lognormal_gpd") {
  cap <- param(reg, "BUDGET_MAX_SHARE")
  domain <- build_search_space(levers, type, cap, budget)
  codomain <- do.call(paradox::ps, stats::setNames(
    lapply(objectives, function(o) paradox::p_dbl(tags = "minimize")), objectives))
  fun <- function(xs) {
    alloc <- point_to_allocation(xs, levers, type, budget, cap)
    r <- simulate_allocation(alloc, reg, cfg, crn, tail_model, levers)
    m <- list(tcor = r$tcor / 1e6, ale = r$ale / 1e6, tvar = r$tvar / 1e6, spend = r$spend / 1e6,
              p99 = r$p99 / 1e6, se_tvar = r$se_tvar / 1e6, sim_sec = r$runtime_sec)
    c(m[objectives], m[setdiff(names(m), objectives)],
      as.list(stats::setNames(alloc / 1e6, paste0("alloc_", levers))))
  }
  bbotk::ObjectiveRFun$new(fun = fun, domain = domain, codomain = codomain,
                           properties = "deterministic", id = paste(objectives, collapse = "_"))
}

#' Surrogate learner: noisy GP (Matern 5/2, nugget estimated) or random forest.
#' @param type "gp" or "rf"
#' @return an mlr3 learner
surrogate_learner <- function(type = c("gp", "rf")) {
  type <- match.arg(type)
  if (type == "gp") {
    mlr3::lrn("regr.km", predict_type = "se", covtype = "matern5_2", nugget.estim = TRUE,
              jitter = 1e-12, control = list(trace = FALSE))
  } else {
    if (!requireNamespace("ranger", quietly = TRUE)) stop("The random-forest surrogate needs the ranger package.")
    mlr3mbo::default_rf()
  }
}

#' Acquisition function optimizer from the configuration.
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

#' Evaluate a Latin hypercube initial design on an instance.
#' @param instance bbotk optimization instance
#' @param n design size
#' @return NULL, invisibly
eval_lhs_design <- function(instance, n) {
  instance$eval_batch(paradox::generate_design_lhs(instance$search_space, n)$data)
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

#' Variant 1 (or any single-objective run): minimize total cost of risk at a fixed budget.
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
#' @param objective metric to minimize (default "tcor")
#' @return list(archive, best, best_alloc, history, settings, runtime_sec)
run_bo_single <- function(reg, cfg, crn, seed, acq = cfg$optimization$acq_single, surrogate = "gp",
                          levers = active_levers(cfg), budget = param(reg, "BUDGET_TOTAL"),
                          n_init = cfg$optimization$n_init, n_evals = cfg$optimization$n_evals,
                          stop_no_improve = cfg$optimization$stop_no_improve,
                          tail_model = "lognormal_gpd", objective = "tcor") {
  quiet_loggers()
  t0 <- proc.time()[["elapsed"]]
  obj <- make_objective(reg, cfg, crn, levers, "fixed", objective, budget, tail_model)
  term <- bbotk::trm("evals", n_evals = n_evals)
  if (!is.null(stop_no_improve))
    term <- bbotk::trm("combo", list(term, bbotk::trm("stagnation", iters = stop_no_improve, threshold = 0)), any = TRUE)
  inst <- bbotk::oi(obj, terminator = term)
  acqf <- if (acq == "cb") mlr3mbo::acqf("cb", lambda = cfg$optimization$cb_lambda) else mlr3mbo::acqf("ei")
  withr::with_seed(seed, {
    eval_lhs_design(inst, n_init)
    optimizer <- bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_ego,
                            surrogate = mlr3mbo::srlrn(surrogate_learner(surrogate)),
                            acq_function = acqf, acq_optimizer = acq_optimizer(cfg))
    optimizer$optimize(inst)
  })
  run_result_single(archive_table(inst), levers, objective,
                    list(method = paste0("bo_", acq, if (surrogate == "rf") "_rf" else ""), acq = acq,
                         surrogate = surrogate, seed = seed, n_init = n_init, n_evals = n_evals,
                         budget = budget, tail_model = tail_model, levers = levers),
                    proc.time()[["elapsed"]] - t0)
}

#' Standard result structure shared by BO and the comparison methods.
#' @param a archive data.table (one row per evaluation, with alloc_<lever> columns)
#' @param levers lever codes
#' @param objective metric minimized
#' @param settings list of run settings
#' @param runtime_sec wall-clock runtime
#' @return list(archive, best, best_alloc, history, settings, runtime_sec)
run_result_single <- function(a, levers, objective, settings, runtime_sec) {
  a <- data.table::as.data.table(a)
  if (!"eval" %in% names(a)) a[, eval := seq_len(.N)]
  ib <- which.min(a[[objective]])
  list(archive = a, best = a[ib], best_alloc = stats::setNames(unlist(a[ib, paste0("alloc_", levers), with = FALSE]) * 1e6, levers),
       history = data.frame(eval = a$eval, value = a[[objective]], best_so_far = cummin(a[[objective]])),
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
#' @return list(archive, front, settings, runtime_sec)
run_bo_multi <- function(reg, cfg, crn, variant = c("v2", "v3"), seed, method = cfg$optimization$acq_multi,
                         levers = active_levers(cfg), n_init = cfg$optimization$n_init,
                         n_evals = cfg$optimization$n_evals) {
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
  withr::with_seed(seed, {
    eval_lhs_design(inst, n_init)
    optimizer <- if (method == "parego") {
      bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_parego,
                 surrogate = mlr3mbo::srlrn(surrogate_learner("gp")),
                 acq_function = mlr3mbo::acqf("ei"), acq_optimizer = acq_optimizer(cfg))
    } else {
      bbotk::opt("mbo", loop_function = mlr3mbo::bayesopt_smsego,
                 surrogate = mlr3mbo::srlrn(list(surrogate_learner("gp"), surrogate_learner("gp"))),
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

#' Non-dominated rows of a table for two minimized objectives.
#' @param a data frame
#' @param objectives two column names
#' @return the non-dominated rows, sorted by the first objective
pareto_front <- function(a, objectives) {
  a <- as.data.frame(a)
  a <- a[order(a[[objectives[1]]], a[[objectives[2]]]), ]
  keep <- a[[objectives[2]]] < c(Inf, cummin(a[[objectives[2]]])[-nrow(a)])
  a[keep, ]
}

#' Re-evaluate the best allocations on fresh common random numbers.
#' The recommendation has the lowest mean total cost of risk; within one standard
#' error of it, the allocation with the lower mean TVaR95 is preferred.
#' @param runs list of run_bo_single() results
#' @param reg assumptions register
#' @param cfg study configuration
#' @param top number of finalists
#' @param n number of fresh CRN seeds
#' @return list(table, allocations, recommended, recommended_alloc)
confirm_finalists <- function(runs, reg, cfg, top = cfg$optimization$finalist_top,
                              n = cfg$optimization$finalist_repeats) {
  levers <- runs[[1]]$settings$levers
  pool <- data.table::rbindlist(lapply(runs, function(r) r$archive), fill = TRUE)
  pool <- pool[order(tcor)]
  key <- apply(round(as.matrix(pool[, paste0("alloc_", levers), with = FALSE]), 4), 1, paste, collapse = "|")
  pool <- pool[!duplicated(key)][seq_len(min(top, .N))]
  allocs <- lapply(seq_len(nrow(pool)), function(i)
    stats::setNames(unlist(pool[i, paste0("alloc_", levers), with = FALSE]) * 1e6, levers))
  seeds <- cfg$study$seed + 1000 + seq_len(n)
  res <- lapply(seeds, function(s) {
    crn <- make_crn(reg, cfg, seed = s)
    t(vapply(allocs, function(a) { r <- simulate_allocation(a, reg, cfg, crn); c(r$tcor, r$tvar) }, numeric(2)))
  })
  tc <- sapply(res, function(m) m[, 1]); tv <- sapply(res, function(m) m[, 2])
  tc <- matrix(tc, nrow = length(allocs)); tv <- matrix(tv, nrow = length(allocs))
  tab <- data.frame(finalist = seq_along(allocs), search_tcor = pool$tcor * 1e6,
                    mean_tcor = rowMeans(tc), se_tcor = apply(tc, 1, stats::sd) / sqrt(n),
                    mean_tvar = rowMeans(tv), se_tvar = apply(tv, 1, stats::sd) / sqrt(n))
  ib <- which.min(tab$mean_tcor)
  near <- which(tab$mean_tcor <= tab$mean_tcor[ib] + tab$se_tcor[ib])
  rec <- near[which.min(tab$mean_tvar[near])]
  tab$recommended <- seq_along(allocs) == rec
  list(table = tab, allocations = allocs, recommended = rec, recommended_alloc = allocs[[rec]],
       seeds = seeds)
}

#' Board frontier summary from V3 runs: the pooled Pareto front, the point
#' closest to each budget target and the knee.
#' The knee is the front point furthest from the straight line joining the two
#' ends of the front, with both objectives rescaled to [0, 1].
#' @param runs list of run_bo_multi() results for V3
#' @param targets budget targets (USD)
#' @return list(front, targets, knee)
frontier_points <- function(runs, targets) {
  pool <- data.table::rbindlist(lapply(runs, function(r) r$archive), fill = TRUE)
  front <- pareto_front(pool, c("spend", "tvar"))
  pick <- do.call(rbind, lapply(targets, function(t) {
    i <- which.min(abs(front$spend - t / 1e6))
    cbind(target = t, front[i, ])
  }))
  sx <- (front$spend - min(front$spend)) / diff(range(front$spend))
  sy <- (front$tvar - min(front$tvar)) / diff(range(front$tvar))
  n <- nrow(front)
  dist <- abs((sx[n] - sx[1]) * (sy[1] - sy) - (sx[1] - sx) * (sy[n] - sy[1])) /
    sqrt((sx[n] - sx[1])^2 + (sy[n] - sy[1])^2)
  list(front = front, targets = pick, knee = front[which.max(dist), ])
}
