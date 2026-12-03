# Pipeline steps shared by scripts/run_all.R and scripts/run_phase.R.
# Each step computes one cached result. Run from the project root.

source("R/_setup.R")
check_packages(full_packages)
data.table::setDTthreads(1)

#' Settings for a pipeline run: quick mode shrinks every run and writes to cache/quick/.
#' @param cfg study configuration
#' @param quick quick mode flag
#' @return list(cfg, cores, quick)
pipeline_settings <- function(cfg, quick = FALSE) {
  if (quick) {
    q <- cfg$quick
    cfg$simulation$n_years <- q$n_years
    cfg$optimization$n_init <- q$n_init
    cfg$optimization$n_evals <- q$n_evals
    cfg$optimization$finalist_repeats <- 3
    cfg$optimization$polish_evals <- 6
    cfg$production$v1 <- list(ei_seeds = q$n_seeds, cb_seeds = 1, rf_seeds = 1)
    cfg$production$multi <- list(parego_seeds = q$n_seeds, smsego_seeds = q$n_seeds)
    cfg$baselines_spec$n_seeds <- q$n_seeds
    cfg$baselines_spec$exact_starts <- 4
    cfg$ground_truth$n_evals <- q$gt_n_evals
    cfg$ground_truth$n_seeds <- q$n_seeds
    cfg$ground_truth$grid_step_share <- 0.05
    cfg$ground_truth6$grid_step_share <- q$grid6_step
    cfg$robustness$n_effect_draws <- q$n_effect_draws
    cfg$robustness$n_widen_draws <- q$n_widen_draws
    cfg$robustness$decision_top <- q$decision_top
    cfg$identity$seeds <- q$n_seeds
    options(sf.cache_dir = file.path("cache", "quick"))
  } else {
    options(sf.cache_dir = "cache")
  }
  list(cfg = cfg, quick = quick, cores = max(1L, min(8L, parallel::detectCores() - 2L)))
}

#' Run a function over seeds on the socket cluster; every run seeds itself.
#' @param seeds integer vector
#' @param f function of one seed
#' @return list of results
par_seeds <- function(seeds, f) par_map(seeds, f)

#' Exceedance curve of annual losses on a log grid.
#' @param losses annual losses (USD)
#' @return data frame: loss, exceed
lec_points <- function(losses) {
  x <- 10^seq(5, 9, length.out = 161)
  s <- sort(losses)
  data.frame(loss = x, exceed = 1 - findInterval(x, s) / length(s))
}

seeds_for <- function(cfg, n, offset = 0) cfg$study$seed + offset + seq_len(n)

frontier_label <- function(b) sprintf("Frontier %s", vapply(b, fmt_value, "", unit = "USD"))

# ---- steps -------------------------------------------------------------------

step_calibration <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  z <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn, keep_losses = TRUE)
  app <- appetite_value(reg, cfg, z$tvar)
  sp <- severity_params(reg, cfg)
  tails <- do.call(rbind, lapply(rownames(sp), function(s) {
    tp <- tail_params(sp[s, "median"], sp[s, "sigma"], param(reg, "TAIL_SPLICE_Q"), param(reg, "TAIL_XI"),
                      cfg$simulation$tail_xi_rule)
    data.frame(scenario = s, xi = tp$xi, xi_local = tp$xi_local, beta = tp$beta, beta_me = tp$beta_me,
               beta_dom = tp$beta_dom, capped = tp$capped)
  }))
  list(ale = z$ale, tvar = z$tvar, p95 = z$p95, p99 = z$p99, se_ale = z$se_ale, se_tvar = z$se_tvar,
       by_scenario = z$by_scenario, freq = base_frequencies(reg, cfg), n_years = crn$n_years,
       appetite = app, appetite_rule = cfg$appetite$rule, gate = z$tvar > app,
       lec = lec_points(z$losses), share_loss_years = mean(z$losses > 0), tails = tails,
       ale_analytic = ale_analytic(zero_allocation(cfg), reg, cfg))
}

step_verification <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  tab <- verify_simulator(reg, cfg, crn)
  lv <- active_levers(cfg)
  times <- withr::with_seed(cfg$study$seed, vapply(seq_len(50), function(i) {
    a <- weights_to_allocation(stats::setNames(stats::runif(length(lv), 0.01, 1), lv), param(reg, "BUDGET_TOTAL"),
                               param(reg, "BUDGET_MAX_SHARE"))
    simulate_allocation(a, reg, cfg, crn)$runtime_sec
  }, 0))
  list(table = tab, timing = times, n_years = crn$n_years)
}

step_surrogate_demo <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  budget <- param(reg, "BUDGET_TOTAL")
  f <- function(s) simulate_allocation(c(RES = s * budget, PAM = (1 - s) * budget), reg, cfg, crn)$tvar / 1e6
  grid <- seq(0, 1, length.out = 51)
  truth <- data.frame(share = grid, tvar = vapply(grid, f, 0))
  x <- c(0.05, 0.35, 0.65, 0.95); y <- vapply(x, f, 0)
  stages <- list()
  for (step in 0:5) {
    fit <- withr::with_seed(cfg$study$seed, DiceKriging::km(~1, design = data.frame(s = x), response = y,
                                                             covtype = "matern5_2", nugget = 1e-8 * stats::var(y),
                                                             control = list(trace = FALSE)))
    p <- DiceKriging::predict.km(fit, newdata = data.frame(s = grid), type = "UK")
    best <- min(y); sd <- pmax(p$sd, 1e-9); z <- (best - p$mean) / sd
    ei <- (best - p$mean) * stats::pnorm(z) + sd * stats::dnorm(z)
    stages[[step + 1]] <- list(step = step, points = data.frame(share = x, tvar = y),
                               pred = data.frame(share = grid, mean = p$mean, sd = p$sd, ei = ei),
                               next_x = grid[which.max(ei)])
    x <- c(x, grid[which.max(ei)]); y <- c(y, f(grid[which.max(ei)]))
  }
  list(truth = truth, stages = stages, levers = c("RES", "PAM"), budget = budget)
}

step_v1 <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  p <- cfg$production$v1
  ei <- par_seeds(seeds_for(cfg, p$ei_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "ei"))
  cb <- par_seeds(seeds_for(cfg, p$cb_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "cb"))
  rf <- par_seeds(seeds_for(cfg, p$rf_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "ei", surrogate = "rf"))
  tcor <- par_seeds(seeds_for(cfg, 1), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "ei", objective = "tcor"))
  list(ei = ei, cb = cb, rf = rf, tcor = tcor, objective = cfg$optimization$v1_objective)
}

step_finalists <- function(reg, cfg, ps) {
  # Finalists pool the best allocations from every fixed-budget method, so the
  # recommendation does not depend on which search happened to do best.
  v1 <- load_result("v1"); bl <- load_result("baselines"); g6 <- load_result("ground_truth6")
  lv <- active_levers(cfg)
  g6_top <- list(archive = g6$grid[order(get(cfg$optimization$v1_objective))][seq_len(50)], settings = list(levers = lv))
  pool <- c(v1$ei, v1$cb, v1$rf, bl$random_search, bl$space_filling, list(bl$greedy, bl$exact_ale, g6_top))
  fin <- confirm_finalists(pool, reg, cfg)
  src <- c(rep("Bayesian optimization", length(c(v1$ei, v1$cb, v1$rf))), rep("Random search", length(bl$random_search)),
           rep("Space filling", length(bl$space_filling)), "Greedy", "Exact ALE optimum", "Full grid")
  key <- function(a) paste(round(a / 1e6, 4), collapse = "|")
  fin$source <- vapply(fin$allocations, function(a) {
    hits <- which(vapply(seq_along(pool), function(j) {
      ar <- pool[[j]]$archive; any(apply(round(as.matrix(ar[, paste0("alloc_", lv), with = FALSE]), 4), 1, paste, collapse = "|") == key(a))
    }, logical(1)))
    if (length(hits)) paste(unique(src[hits]), collapse = ", ") else "unknown"
  }, "")
  crn <- make_crn(reg, cfg)
  r <- simulate_allocation(fin$recommended_alloc, reg, cfg, crn, keep_losses = TRUE)
  fin$rec_metrics <- r[c("ale", "tvar", "p95", "p99", "spend", "tcor", "by_scenario", "se_tvar", "freq_mult", "sev_mult")]
  fin$lec <- lec_points(r$losses)
  fin
}

step_multi <- function(reg, cfg, ps, variant) {
  crn <- make_crn(reg, cfg)
  p <- cfg$production$multi
  pa <- par_seeds(seeds_for(cfg, p$parego_seeds), function(s) run_bo_multi(reg, cfg, crn, variant, seed = s, method = "parego"))
  sm <- par_seeds(seeds_for(cfg, p$smsego_seeds), function(s) run_bo_multi(reg, cfg, crn, variant, seed = s, method = "smsego"))
  runs <- c(pa, sm)
  obj <- runs[[1]]$settings$objectives
  pool <- data.table::rbindlist(lapply(runs, `[[`, "archive"), fill = TRUE)
  h <- cfg$hypervolume[[variant]]
  list(runs = runs, front = pareto_front(pool, obj), hv = hypervolume_curve(runs, obj, unlist(h$ideal), unlist(h$nadir)))
}

step_baselines <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  n <- cfg$baselines_spec$n_seeds
  out <- par_map(c("greedy", "greedy_ale", "exact"), function(m) switch(m,
    greedy = baseline_greedy(reg, cfg, crn, objective = "tvar"),
    greedy_ale = baseline_greedy(reg, cfg, crn, objective = "ale_analytic"),
    exact = baseline_exact_ale(reg, cfg, crn)))
  list(equal_split = baseline_equal_split(reg, cfg, crn),
       random_search = par_seeds(seeds_for(cfg, n), function(s) baseline_random_search(reg, cfg, crn, s)),
       space_filling = par_seeds(seeds_for(cfg, n), function(s) baseline_space_filling(reg, cfg, crn, s)),
       greedy = out[[1]], greedy_ale = out[[2]], exact_ale = out[[3]])
}

step_ground_truth <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  g <- cfg$ground_truth
  gl <- unlist(g$levers)
  grid <- ground_truth_frontier(reg, cfg, crn)
  seeds <- seeds_for(cfg, g$n_seeds)
  bo <- par_seeds(seeds, function(s) run_bo_single(reg, cfg, crn, seed = s, levers = gl, n_init = g$n_init,
                                                   n_evals = g$n_evals, stop_no_improve = NULL))
  rs <- par_seeds(seeds, function(s) baseline_random_search(reg, cfg, crn, s, g$n_evals, levers = gl))
  sf <- par_seeds(seeds, function(s) baseline_space_filling(reg, cfg, crn, s, g$n_evals, levers = gl))
  list(grid = grid, runs = c(bo, rs, sf))
}

step_ground_truth6 <- function(reg, cfg, ps) {
  ground_truth_grid6(reg, cfg, make_crn(reg, cfg))
}

step_frontier <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  budgets <- unlist(cfg$variants$v3_budgets)
  v1 <- load_result("v1"); v3 <- load_result("v3")
  pts <- par_map(seq_along(budgets), function(i)
    optimize_budget(reg, cfg, crn, budgets[i], seed = cfg$study$seed + 300 + i))
  # Warm start from neighbors: try each neighboring budget's optimum rescaled to this budget.
  cap <- param(reg, "BUDGET_MAX_SHARE")
  for (i in seq_along(budgets)[budgets > 0]) {
    nb <- intersect(c(i - 1, i + 1), which(budgets > 0))
    for (j in nb) {
      a <- pts[[j]]$best_alloc / sum(pts[[j]]$best_alloc) * budgets[i]
      m <- data.table::as.data.table(allocation_metrics(a, reg, cfg, crn, "lognormal_gpd", active_levers(cfg), cap))
      if (m$feasible && m$tvar < pts[[i]]$best$tvar) { pts[[i]]$best <- m; pts[[i]]$best_alloc <- a }
    }
  }
  extra <- data.table::rbindlist(lapply(c(v1$ei, v1$cb, v1$rf), `[[`, "archive"), fill = TRUE)
  fr <- build_frontier(pts, budgets, v3$runs, unlist(cfg$variants$frontier_targets),
                       cfg$optimization$knee_rate, unlist(cfg$optimization$knee_rates), extra)
  fr$points <- pts
  fr$budgets <- budgets
  fr$allocations <- stats::setNames(lapply(pts, `[[`, "best_alloc"), frontier_label(budgets))
  fr
}

step_region <- function(reg, cfg, ps) {
  v1 <- load_result("v1"); bl <- load_result("baselines"); g6 <- load_result("ground_truth6"); fr <- load_result("frontier")
  budget <- param(reg, "BUDGET_TOTAL")
  i3 <- which.min(abs(fr$budgets - budget))
  tabs <- c(lapply(c(v1$ei, v1$cb, v1$rf, v1$tcor), `[[`, "archive"),
            lapply(c(bl$random_search, bl$space_filling), `[[`, "archive"),
            list(bl$equal_split$archive, bl$greedy$archive, bl$exact_ale$archive, g6$grid,
                 data.table::as.data.table(fr$points[[i3]]$best)))
  near_optimal_region(tabs, active_levers(cfg), cfg$optimization$v1_objective, cfg$optimization$epsilon, budget)
}

step_efficiency <- function(reg, cfg, ps) {
  gt <- load_result("ground_truth"); v1 <- load_result("v1"); bl <- load_result("baselines"); g6 <- load_result("ground_truth6")
  obj <- cfg$optimization$v1_objective
  rc <- regret_curve(gt$runs, gt$grid$optimum[[obj]], obj)
  full_runs <- c(v1$ei, bl$random_search, bl$space_filling)
  opt6 <- min(g6$optimum[[obj]], vapply(c(full_runs, v1$cb, v1$rf), function(r) r$best[[obj]], 0),
              bl$greedy$best[[obj]], bl$exact_ale$best[[obj]])
  fc <- regret_curve(full_runs, opt6, obj)
  list(reduced = rc, within_1 = runs_to_within(rc, 0.01), within_01 = runs_to_within(rc, 0.001),
       full = fc, full_within_1 = runs_to_within(fc, 0.01), opt6 = opt6, objective = obj,
       evals_total = NA)
}

step_robustness <- function(reg, cfg, ps) {
  fin <- load_result("finalists"); fr <- load_result("frontier"); bl <- load_result("baselines")
  rb <- cfg$robustness
  budget <- param(reg, "BUDGET_TOTAL")
  best_of <- function(runs) runs[[which.min(vapply(runs, function(r) r$best[[cfg$optimization$v1_objective]], 0))]]$best_alloc
  fixed <- list(`V1 recommendation` = fin$recommended_alloc,
                `Equal split` = bl$equal_split$best_alloc,
                `Random search best` = best_of(bl$random_search),
                `Space filling best` = best_of(bl$space_filling),
                `Greedy` = bl$greedy$best_alloc,
                `Exact ALE optimum` = bl$exact_ale$best_alloc)
  candidates <- c(fixed, fr$allocations, list(`Zero spend` = zero_allocation(cfg)))

  draws <- withr::with_seed(cfg$study$seed + 500, draw_parameters(reg, rb$n_effect_draws))
  main <- robustness_draws(reg, cfg, draws, candidates, seed = cfg$study$seed + 500)
  reg_w <- widen_weak_evidence(reg, rb$widen_factor)
  draws_w <- withr::with_seed(cfg$study$seed + 700, draw_parameters(reg_w, rb$n_widen_draws))
  widen <- robustness_draws(reg_w, cfg, draws_w, candidates, seed = cfg$study$seed + 700)

  rt <- regret_table(main$results, names(fixed))
  rt_w <- regret_table(widen$results, names(fixed))
  verdict <- robustness_verdict(rt, "V1 recommendation", cfg, "regret_tvar")
  verdict_ale <- robustness_verdict(rt, "V1 recommendation", cfg, "regret_ale")
  verdict_w <- robustness_verdict(rt_w, "V1 recommendation", cfg, "regret_tvar")

  crn <- make_crn(reg, cfg)
  seed <- cfg$study$seed + 1
  reg_s <- shrink_associational(reg, rb$shrink_associational)
  reg_d <- reg; reg_d$base[reg_d$param_id == "DEP_RAN_DB"] <- rb$dep_stress
  scen <- par_map(1:3, function(k) switch(k,
    optimize_budget(reg_s, cfg, crn, budget, seed = seed),
    optimize_budget(reg, cfg, crn, budget, seed = seed, tail_model = "lognormal"),
    optimize_budget(reg_d, cfg, crn, budget, seed = seed)))
  names(scen) <- c("shrink", "lognormal", "dependence")
  ib <- function(b) which.min(abs(fr$budgets - b))
  scen$budget_low <- fr$points[[ib(rb$budgets[[1]])]]
  scen$budget_high <- fr$points[[ib(rb$budgets[[3]])]]
  rec_under <- list(
    shrink = simulate_allocation(fin$recommended_alloc, reg_s, cfg, crn)[c("ale", "tvar")],
    lognormal = simulate_allocation(fin$recommended_alloc, reg, cfg, crn, tail_model = "lognormal")[c("ale", "tvar")],
    dependence = simulate_allocation(fin$recommended_alloc, reg_d, cfg, crn)[c("ale", "tvar")])
  top2 <- function(a) names(sort(a, decreasing = TRUE))[1:2]

  grp <- list(Frequency = reg$param_id[reg$block == "frequency"], Severity = reg$param_id[reg$block == "severity"],
              `Control effects` = reg$param_id[reg$block %in% c("control_effect", "control_cost", "control_baseline", "interaction")])
  list(candidates = candidates, fixed = names(fixed), main = main, widen = widen,
       regret = rt, regret_widen = rt_w, verdict = verdict, verdict_ale = verdict_ale, verdict_widen = verdict_w,
       scenarios = scen, rec_under = rec_under,
       top2_base = top2(fin$recommended_alloc), top2_shrink = top2(scen$shrink$best_alloc),
       evppi = evppi_by_group(main, names(fixed), grp),
       tornado = tornado_swings(reg, cfg, fin$recommended_alloc))
}

step_sensitivity <- function(reg, cfg, ps) {
  fin <- load_result("finalists"); rob <- load_result("robustness")
  ids <- utils::head(rob$tornado$param_id, cfg$robustness$decision_top)
  decision_sensitivity(reg, cfg, fin$recommended_alloc, ids)
}

step_identity <- function(reg, cfg, ps) {
  compare_without_identity(reg, cfg, load_result("finalists")$recommended_alloc)
}

step_identity_whatif <- function(reg, cfg, ps) {
  identity_whatif(reg, cfg, load_result("finalists")$recommended_alloc)
}

step_transfer <- function(reg, cfg, ps) {
  fr <- load_result("frontier")
  transfer_comparison(reg, cfg, make_crn(reg, cfg), fr$points, fr$budgets)
}

pipeline_steps <- list(
  calibration    = step_calibration,
  verification   = step_verification,
  surrogate_demo = step_surrogate_demo,
  v1             = step_v1,
  v2             = function(reg, cfg, ps) step_multi(reg, cfg, ps, "v2"),
  v3             = function(reg, cfg, ps) step_multi(reg, cfg, ps, "v3"),
  baselines      = step_baselines,
  ground_truth   = step_ground_truth,
  ground_truth6  = step_ground_truth6,
  frontier       = step_frontier,
  finalists      = step_finalists,
  region         = step_region,
  efficiency     = step_efficiency,
  robustness     = step_robustness,
  sensitivity    = step_sensitivity,
  identity       = step_identity,
  identity_whatif = step_identity_whatif,
  transfer       = step_transfer
)

#' Run pipeline steps in order, skipping fresh cached results.
#' Once a step is rebuilt, every later step is rebuilt too.
#' @param steps step names
#' @param quick quick mode
#' @param force rebuild everything
#' @return data frame of step runtimes, invisibly
run_pipeline <- function(steps = names(pipeline_steps), quick = FALSE, force = FALSE) {
  ps <- pipeline_settings(cfg, quick)
  if (is.null(getOption("sf.cluster"))) {
    start_cluster(ps$cores, cache_dir())
    on.exit(stop_cluster(), add = TRUE)
  }
  rebuilt <- force
  log <- data.frame(step = character(), status = character(), runtime_sec = numeric())
  for (s in steps) {
    if (!rebuilt && !result_is_stale(s, reg, ps$cfg)) {
      message(sprintf("[%s] cached, skipped", s))
      log <- rbind(log, data.frame(step = s, status = "cached", runtime_sec = NA))
      next
    }
    message(sprintf("[%s] running ...", s))
    t0 <- proc.time()[["elapsed"]]
    val <- pipeline_steps[[s]](reg, ps$cfg, ps)
    dt <- proc.time()[["elapsed"]] - t0
    save_result(val, s, reg, ps$cfg, runtime_sec = dt)
    message(sprintf("[%s] done in %.1f s", s, dt))
    log <- rbind(log, data.frame(step = s, status = "built", runtime_sec = dt))
    rebuilt <- TRUE
  }
  invisible(log)
}
