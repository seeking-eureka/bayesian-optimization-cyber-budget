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
    cfg$production$v1 <- list(ei_seeds = q$n_seeds, cb_seeds = 1, rf_seeds = 1)
    cfg$production$multi <- list(parego_seeds = q$n_seeds, smsego_seeds = 1)
    cfg$baselines_spec$n_seeds <- q$n_seeds
    cfg$ground_truth$n_evals <- q$gt_n_evals
    cfg$ground_truth$n_seeds <- q$n_seeds
    cfg$ground_truth$grid_step_share <- 0.05
    cfg$robustness$n_effect_draws <- q$n_effect_draws
    cfg$robustness$n_widen_draws <- q$n_widen_draws
    cfg$robustness$n_evals_per_draw <- q$n_evals
    options(sf.cache_dir = file.path("cache", "quick"))
  } else {
    options(sf.cache_dir = "cache")
  }
  list(cfg = cfg, quick = quick, cores = max(1L, min(8L, parallel::detectCores() - 2L)))
}

#' Run a function over seeds on the socket cluster; every run seeds itself.
#' @param seeds integer vector
#' @param f function of one seed
#' @param cores unused (kept for call compatibility)
#' @return list of results
par_seeds <- function(seeds, f, cores = NULL) par_map(seeds, f)

#' Exceedance curve of annual losses on a log grid.
#' @param losses annual losses (USD)
#' @return data frame: loss, exceed
lec_points <- function(losses) {
  x <- 10^seq(5, 9, length.out = 161)
  s <- sort(losses)
  data.frame(loss = x, exceed = 1 - findInterval(x, s) / length(s))
}

seeds_for <- function(cfg, n, offset = 0) cfg$study$seed + offset + seq_len(n)

# ---- steps -------------------------------------------------------------------

step_calibration <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  z <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn, keep_losses = TRUE)
  list(ale = z$ale, tvar = z$tvar, p95 = z$p95, p99 = z$p99, se_ale = z$se_ale, se_tvar = z$se_tvar,
       by_scenario = z$by_scenario, freq = base_frequencies(reg, cfg), n_years = crn$n_years,
       appetite = param(reg, "ORG_APPETITE_TVAR95"), lec = lec_points(z$losses),
       share_loss_years = mean(z$losses > 0))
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
                                                             covtype = "matern5_2", nugget.estim = TRUE,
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
  ei <- par_seeds(seeds_for(cfg, p$ei_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "ei"), ps$cores)
  cb <- par_seeds(seeds_for(cfg, p$cb_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "cb"), ps$cores)
  rf <- par_seeds(seeds_for(cfg, p$rf_seeds), function(s) run_bo_single(reg, cfg, crn, seed = s, acq = "ei", surrogate = "rf"), ps$cores)
  list(ei = ei, cb = cb, rf = rf)
}

step_multi <- function(reg, cfg, ps, variant) {
  crn <- make_crn(reg, cfg)
  p <- cfg$production$multi
  pa <- par_seeds(seeds_for(cfg, p$parego_seeds), function(s) run_bo_multi(reg, cfg, crn, variant, seed = s, method = "parego"), ps$cores)
  sm <- par_seeds(seeds_for(cfg, p$smsego_seeds), function(s) run_bo_multi(reg, cfg, crn, variant, seed = s, method = "smsego"), ps$cores)
  runs <- c(pa, sm)
  obj <- runs[[1]]$settings$objectives
  pool <- data.table::rbindlist(lapply(runs, `[[`, "archive"), fill = TRUE)
  out <- list(runs = runs, front = pareto_front(pool, obj), hv = hypervolume_curve(runs, obj))
  if (variant == "v3") out$frontier <- frontier_points(runs, unlist(cfg$variants$frontier_targets))
  out
}

step_finalists <- function(reg, cfg, ps) {
  v1 <- load_result("v1")
  fin <- confirm_finalists(v1$ei, reg, cfg)
  crn <- make_crn(reg, cfg)
  r <- simulate_allocation(fin$recommended_alloc, reg, cfg, crn, keep_losses = TRUE)
  fin$rec_metrics <- r[c("ale", "tvar", "p95", "p99", "spend", "tcor", "by_scenario", "se_tvar", "freq_mult", "sev_mult")]
  fin$lec <- lec_points(r$losses)
  fin
}

step_baselines <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  n <- cfg$baselines_spec$n_seeds
  list(equal_split = baseline_equal_split(reg, cfg, crn),
       insurer_checklist = baseline_insurer_checklist(reg, cfg, crn),
       random_search = par_seeds(seeds_for(cfg, n), function(s) baseline_random_search(reg, cfg, crn, s), ps$cores),
       space_filling = par_seeds(seeds_for(cfg, n), function(s) baseline_space_filling(reg, cfg, crn, s), ps$cores))
}

step_ground_truth <- function(reg, cfg, ps) {
  crn <- make_crn(reg, cfg)
  g <- cfg$ground_truth
  gl <- unlist(g$levers)
  grid <- ground_truth_frontier(reg, cfg, crn)
  seeds <- seeds_for(cfg, g$n_seeds)
  bo <- par_seeds(seeds, function(s) run_bo_single(reg, cfg, crn, seed = s, levers = gl, n_init = g$n_init,
                                                   n_evals = g$n_evals, stop_no_improve = NULL), ps$cores)
  rs <- par_seeds(seeds, function(s) baseline_random_search(reg, cfg, crn, s, g$n_evals, levers = gl), ps$cores)
  sf <- par_seeds(seeds, function(s) baseline_space_filling(reg, cfg, crn, s, g$n_evals, levers = gl), ps$cores)
  list(grid = grid, runs = c(bo, rs, sf))
}

step_efficiency <- function(reg, cfg, ps) {
  gt <- load_result("ground_truth"); v1 <- load_result("v1"); bl <- load_result("baselines")
  spend <- param(reg, "BUDGET_TOTAL") / 1e6
  rc <- regret_curve(gt$runs, gt$grid$optimum$ale, spend)
  full_runs <- c(v1$ei, bl$random_search, bl$space_filling)
  best_full <- min(vapply(c(full_runs, v1$cb, v1$rf), function(r) min(r$archive$ale), 0))
  list(reduced = rc,
       within_1 = runs_to_within(rc, 0.01), within_01 = runs_to_within(rc, 0.001),
       full = regret_curve(full_runs, best_full, spend), best_full_ale = best_full,
       v2_hv = load_result("v2")$hv, v3_hv = load_result("v3")$hv)
}

step_robustness <- function(reg, cfg, ps) {
  fin <- load_result("finalists"); v3 <- load_result("v3"); bl <- load_result("baselines")
  rb <- cfg$robustness
  lv <- active_levers(cfg)
  best_of <- function(runs) runs[[which.min(vapply(runs, function(r) r$best$tcor, 0))]]$best_alloc
  fixed <- list(`V1 recommendation` = fin$recommended_alloc,
                `Equal split` = bl$equal_split$best_alloc,
                `Insurer checklist` = bl$insurer_checklist$best_alloc,
                `Random search best` = best_of(bl$random_search),
                `Space filling best` = best_of(bl$space_filling))
  tg <- v3$frontier$targets
  frontier_c <- stats::setNames(lapply(seq_len(nrow(tg)), function(i)
    stats::setNames(unlist(tg[i, paste0("alloc_", lv)]) * 1e6, lv)),
    sprintf("Frontier %s", vapply(tg$target, fmt_value, "", unit = "USD")))
  candidates <- c(fixed, frontier_c, list(`Zero spend` = zero_allocation(cfg)))

  draws <- withr::with_seed(cfg$study$seed + 500, draw_parameters(reg, rb$n_effect_draws))
  main <- frontier_under_draws(reg, cfg, draws, candidates, seed = cfg$study$seed + 500, cores = ps$cores)
  reg_w <- widen_weak_evidence(reg, rb$widen_factor)
  draws_w <- withr::with_seed(cfg$study$seed + 700, draw_parameters(reg_w, rb$n_widen_draws))
  widen <- frontier_under_draws(reg_w, cfg, draws_w, candidates, seed = cfg$study$seed + 700, cores = ps$cores)

  rt <- regret_table(main$results, names(fixed))
  rt_w <- regret_table(widen$results, names(fixed))
  verdict <- robustness_verdict(rt, "V1 recommendation", rb$regret_tolerance, rb$stable_share, rb$conditional_share)
  verdict_tcor <- robustness_verdict(rt, "V1 recommendation", rb$regret_tolerance, rb$stable_share,
                                     rb$conditional_share, col = "regret_tcor")
  verdict_w <- robustness_verdict(rt_w, "V1 recommendation", rb$regret_tolerance, rb$stable_share, rb$conditional_share)

  crn <- make_crn(reg, cfg)
  seed <- cfg$study$seed + 1
  reg_s <- shrink_associational(reg, rb$shrink_associational)
  scen <- par_seeds(1:4, function(k) switch(k,
    run_bo_single(reg_s, cfg, crn, seed = seed),
    run_bo_single(reg, cfg, crn, seed = seed, budget = rb$budgets[[1]]),
    run_bo_single(reg, cfg, crn, seed = seed, budget = rb$budgets[[3]]),
    run_bo_single(reg, cfg, crn, seed = seed, tail_model = "lognormal")), ps$cores)
  names(scen) <- c("shrink", "budget_low", "budget_high", "lognormal")
  rec_lognormal <- simulate_allocation(fin$recommended_alloc, reg, cfg, crn, tail_model = "lognormal")
  rec_shrink <- simulate_allocation(fin$recommended_alloc, reg_s, cfg, crn)

  list(candidates = candidates, fixed = names(fixed), main = main, widen = widen,
       regret = rt, regret_widen = rt_w, verdict = verdict, verdict_tcor = verdict_tcor, verdict_widen = verdict_w,
       scenarios = scen, rec_lognormal = rec_lognormal[c("ale", "tvar", "p99")],
       rec_shrink = rec_shrink[c("ale", "tvar", "tcor")],
       tornado = tornado_swings(reg, cfg, fin$recommended_alloc))
}

step_identity <- function(reg, cfg, ps) {
  fin <- load_result("finalists"); v3 <- load_result("v3")
  run_identity_case(reg, cfg, fin$recommended_alloc, v3$frontier)
}

pipeline_steps <- list(
  calibration    = step_calibration,
  verification   = step_verification,
  surrogate_demo = step_surrogate_demo,
  v1             = step_v1,
  v2             = function(reg, cfg, ps) step_multi(reg, cfg, ps, "v2"),
  v3             = function(reg, cfg, ps) step_multi(reg, cfg, ps, "v3"),
  finalists      = step_finalists,
  baselines      = step_baselines,
  ground_truth   = step_ground_truth,
  efficiency     = step_efficiency,
  robustness     = step_robustness,
  identity       = step_identity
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
