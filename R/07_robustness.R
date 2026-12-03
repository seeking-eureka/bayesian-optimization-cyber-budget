# Robustness and sensitivity: parameter draws, regret with intervals, evidence stress
# tests, level and decision sensitivity, value of information and the identity case.

#' Shrink control effects whose evidence is weak or missing (associational stress test).
#' @param reg assumptions register
#' @param factor multiplier applied to base, low and high
#' @return modified register
shrink_associational <- function(reg, factor = 0.5) {
  i <- reg$block == "control_effect" & reg$evidence_grade %in% c("weak", "gap")
  reg[i, c("base", "low", "high")] <- reg[i, c("base", "low", "high")] * factor
  reg
}

#' Widen the ranges of weakly evidenced inputs around their base values.
#' Additive widening for uniform and triangular inputs, multiplicative (log scale)
#' for log-uniform inputs; shares are clipped to [0, 1], other quantities to >= 0,
#' and the GPD shape is kept below 0.95 so the mean stays finite.
#' @param reg assumptions register
#' @param factor widening factor
#' @return modified register
widen_weak_evidence <- function(reg, factor = 1.5) {
  i <- which(reg$evidence_grade %in% c("weak", "expert", "gap") & reg$uncertainty_dist != "fixed")
  for (k in i) {
    b <- reg$base[k]; lo <- reg$low[k]; hi <- reg$high[k]
    if (reg$uncertainty_dist[k] == "loguniform") {
      lo <- b * (lo / b)^factor; hi <- b * (hi / b)^factor
    } else {
      lo <- b - factor * (b - lo); hi <- b + factor * (hi - b)
    }
    lo <- max(lo, 0)
    if (reg$unit[k] %in% share_units) hi <- min(hi, 1)
    if (reg$param_id[k] == "TAIL_XI") hi <- min(hi, 0.95)
    reg$low[k] <- lo; reg$high[k] <- hi
  }
  reg
}

#' Wilson score interval for a binomial share.
#' @param x successes
#' @param n trials
#' @param z normal quantile (1.96 for 95%)
#' @return c(lower, upper)
wilson_interval <- function(x, n, z = 1.96) {
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lower = max(0, centre - half), upper = min(1, centre + half))
}

#' Score the candidates and find each draw's own optimum.
#' The draw's ALE optimum comes from the exact optimizer on the analytic ALE; its
#' TVaR95 optimum from greedy allocation plus a short warm-started BO polish.
#' @param reg assumptions register the draws were made from
#' @param cfg study configuration
#' @param draws matrix from draw_parameters()
#' @param candidates named list of USD allocations
#' @param seed base seed (draw i uses seed + i)
#' @return list(draws, results)
robustness_draws <- function(reg, cfg, draws, candidates, seed = cfg$study$seed) {
  budget <- param(reg, "BUDGET_TOTAL")
  one <- function(i) {
    reg_i <- apply_draw(reg, draws[i, ])
    crn_i <- make_crn(reg_i, cfg)
    ev <- evaluate_allocations(candidates, reg_i, cfg, crn_i)
    ex <- baseline_exact_ale(reg_i, cfg, crn_i, starts = 5, seed = seed + i)
    ot <- optimize_budget(reg_i, cfg, crn_i, budget, seed = seed + i, warm = list(ex$best_alloc), objective = "tvar")
    opt_rows <- data.frame(draw = i, candidate = c("Draw optimum (TVaR95)", "Draw optimum (ALE)"),
                           ale = c(ot$best$ale, ex$best$ale), tvar = c(ot$best$tvar, ex$best$tvar),
                           tcor = c(ot$best$tcor, ex$best$tcor), spend = budget / 1e6)
    rbind(opt_rows, data.frame(draw = i, candidate = names(candidates), ale = ev$ale, tvar = ev$tvar,
                               tcor = ev$tcor, spend = ev$spend))
  }
  res <- do.call(rbind, par_map(seq_len(nrow(draws)), one))
  list(draws = draws, results = res)
}

#' Regret of each fixed-budget candidate in each draw, on TVaR95 (primary) and ALE.
#' The best in a draw is the lower of the draw's own optimum and every fixed-budget
#' candidate, so regret is never negative. Normalized regret is the share of the
#' achievable reduction forgone: (candidate - best) / (zero spend - best).
#' @param results `results` from robustness_draws()
#' @param fixed names of the fixed-budget candidates
#' @return data frame: draw, candidate, regret_tvar, regret_ale, norm_tvar, norm_ale, optimizer_beaten
regret_table <- function(results, fixed) {
  out <- lapply(split(results, results$draw), function(d) {
    z <- d[d$candidate == "Zero spend", ]
    fx <- d[d$candidate %in% fixed, ]
    opt_t <- d$tvar[d$candidate == "Draw optimum (TVaR95)"]
    best_t <- min(opt_t, fx$tvar)
    best_a <- min(d$ale[d$candidate == "Draw optimum (ALE)"], fx$ale)
    data.frame(draw = fx$draw, candidate = fx$candidate,
               regret_tvar = (fx$tvar - best_t) / best_t, regret_ale = (fx$ale - best_a) / best_a,
               norm_tvar = (fx$tvar - best_t) / (z$tvar - best_t), norm_ale = (fx$ale - best_a) / (z$ale - best_a),
               optimizer_beaten = opt_t > min(fx$tvar) + 1e-12)
  })
  do.call(rbind, out)
}

#' Share of draws within tolerance, with a Wilson 95% interval, by candidate.
#' @param regrets regret_table() output
#' @param tol tolerance
#' @param col regret column
#' @return data frame: candidate, n, share, lower, upper, median, p90
regret_summary <- function(regrets, tol = 0.05, col = "regret_tvar") {
  do.call(rbind, lapply(split(regrets, regrets$candidate), function(d) {
    x <- d[[col]]; k <- sum(x <= tol); ci <- wilson_interval(k, length(x))
    data.frame(candidate = d$candidate[1], n = length(x), share = k / length(x), lower = ci[["lower"]],
               upper = ci[["upper"]], median = stats::median(x), p90 = stats::quantile(x, 0.9, names = FALSE))
  }))
}

#' Robustness verdict for one candidate.
#' Stable: share within tolerance at least `stable_share`, its Wilson lower bound at
#' least `stable_lower`, and an interval above the equal split's. If the share is high
#' but the equal split does as well: "flat objective: the split matters little".
#' Otherwise conditional (share >= `conditional_share`) or fragile.
#' @param regrets regret_table() output
#' @param candidate candidate name
#' @param cfg study configuration (robustness thresholds)
#' @param col regret column
#' @param baseline comparison candidate
#' @return list(verdict, share, lower, upper, n, baseline share and interval, separated)
robustness_verdict <- function(regrets, candidate, cfg, col = "regret_tvar", baseline = "Equal split") {
  rb <- cfg$robustness
  s <- regret_summary(regrets, rb$regret_tolerance, col)
  c1 <- s[s$candidate == candidate, ]; b <- s[s$candidate == baseline, ]
  separated <- nrow(b) == 1 && c1$lower > b$upper
  verdict <- if (c1$share >= rb$stable_share && c1$lower >= rb$stable_lower && separated) "stable"
    else if (c1$share >= rb$stable_share) "flat objective: the split matters little"
    else if (c1$share >= rb$conditional_share) "conditional" else "fragile"
  list(verdict = verdict, share = c1$share, lower = c1$lower, upper = c1$upper, n = c1$n, col = col,
       tol = rb$regret_tolerance, baseline = baseline, baseline_share = b$share, baseline_lower = b$lower,
       baseline_upper = b$upper, separated = separated)
}

#' Level sensitivity: one-at-a-time swings in TVaR95 for a fixed allocation.
#' Each active uncertain input is set to its low and then its high value.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param allocation USD allocation
#' @param top number of inputs to keep
#' @return data frame: param_id, parameter, tvar_low, tvar_high, swing, base_tvar (USD)
tornado_swings <- function(reg, cfg, allocation, top = cfg$robustness$tornado_top) {
  crn0 <- make_crn(reg, cfg)
  base <- simulate_allocation(allocation, reg, cfg, crn0)$tvar
  ids <- reg$param_id[reg$status == "active" & reg$uncertainty_dist != "fixed"]
  rows <- par_map(ids, function(id) {
    v <- vapply(c("low", "high"), function(w) {
      r2 <- reg; r2$base[r2$param_id == id] <- param(reg, id, w)
      crn <- if (reg$block[reg$param_id == id] == "frequency") make_crn(r2, cfg) else crn0
      simulate_allocation(allocation, r2, cfg, crn)$tvar
    }, 0)
    data.frame(param_id = id, parameter = reg$parameter[reg$param_id == id],
               tvar_low = v[1], tvar_high = v[2], swing = abs(v[2] - v[1]), base_tvar = base)
  })
  out <- do.call(rbind, rows)
  out <- out[order(-out$swing), ]
  utils::head(out, top)
}

#' Decision sensitivity: re-optimize (greedy on TVaR95) with each input at its low and
#' high value; report the regret of the base recommendation and whether the top lever changes.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param rec_alloc base recommendation (USD)
#' @param ids inputs to test
#' @return data frame: param_id, parameter, end, regret, top_base, top_new, top_changed
decision_sensitivity <- function(reg, cfg, rec_alloc, ids) {
  budget <- param(reg, "BUDGET_TOTAL")
  top_base <- names(which.max(rec_alloc))
  jobs <- expand.grid(id = ids, end = c("low", "high"), stringsAsFactors = FALSE)
  rows <- par_map(seq_len(nrow(jobs)), function(j) {
    id <- jobs$id[j]; w <- jobs$end[j]
    r2 <- reg; r2$base[r2$param_id == id] <- param(reg, id, w)
    crn <- make_crn(r2, cfg)
    g <- baseline_greedy(r2, cfg, crn, budget = budget, objective = "tvar")
    rec <- simulate_allocation(rec_alloc, r2, cfg, crn)$tvar / 1e6
    best <- min(g$best$tvar, rec)
    data.frame(param_id = id, parameter = reg$parameter[reg$param_id == id], end = w,
               regret = (rec - best) / best, top_base = top_base, top_new = names(which.max(g$best_alloc)))
  })
  out <- do.call(rbind, rows)
  out$top_changed <- out$top_new != out$top_base
  out
}

#' Expected value of partial perfect information on TVaR95, by input group, from the
#' robustness draws (regression-based: each candidate's TVaR95 is regressed linearly on
#' the group's inputs). EVPPI = min over candidates of mean TVaR95 minus the mean of the
#' per-draw minimum fitted TVaR95, in $M.
#' @param rob_draws robustness_draws() output
#' @param candidates candidate names (the decisions compared)
#' @param groups named list of input-ID vectors
#' @return data frame: group, n_inputs, evppi
evppi_by_group <- function(rob_draws, candidates, groups) {
  r <- rob_draws$results; X <- rob_draws$draws
  Y <- sapply(candidates, function(c) { d <- r[r$candidate == c, ]; d$tvar[order(d$draw)] })
  base <- min(colMeans(Y))
  do.call(rbind, lapply(names(groups), function(g) {
    cols <- intersect(groups[[g]], colnames(X))
    if (!length(cols) || length(cols) >= nrow(X) / 4) return(data.frame(group = g, n_inputs = length(cols), evppi = NA_real_))
    fit <- sapply(seq_len(ncol(Y)), function(k) stats::fitted(stats::lm(Y[, k] ~ X[, cols, drop = FALSE])))
    data.frame(group = g, n_inputs = length(cols), evppi = base - mean(apply(fit, 1, min)))
  }))
}

#' Register and configuration with the identity (MFA) lever made active.
#' @param reg assumptions register
#' @param cfg study configuration
#' @return list(reg, cfg)
identity_inputs <- function(reg, cfg) {
  cfg$levers$ID$status <- "active"
  reg$status[reg$lever == "ID"] <- "active"
  list(reg = reg, cfg = cfg)
}

#' Identity sensitivity case: V1 with ID in the search (as many seeds as the main V1,
#' each warm-started with the six-lever recommendation), a direct share scan and the
#' inclusion rule: promote ID if the optimum moves any lever's share by at least
#' promote_share or changes TVaR95 by at least promote_tvar.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param base_alloc recommended allocation without ID (USD)
#' @param scan_shares shares of the budget moved to ID in the direct scan
#' @return list(table, runs, best, metrics, seed_tvar, base_tvar, scan, tvar_change, max_share_change, promote)
run_identity_case <- function(reg, cfg, base_alloc, scan_shares = c(0, 0.05, 0.10, 0.15, 0.20)) {
  idc <- identity_inputs(reg, cfg)
  crn <- make_crn(idc$reg, idc$cfg)
  lv <- active_levers(idc$cfg)
  budget <- param(reg, "BUDGET_TOTAL")
  base <- stats::setNames(numeric(length(lv)), lv); base[names(base_alloc)] <- base_alloc
  seeds <- cfg$study$seed + seq_len(cfg$identity$seeds)
  runs <- par_map(seeds, function(s) run_bo_single(idc$reg, idc$cfg, crn, seed = s, levers = lv,
                                                   objective = "tvar", init_allocs = list(base)))
  best <- runs[[which.min(vapply(runs, function(r) r$best$tvar, 0))]]
  b <- simulate_allocation(base, idc$reg, idc$cfg, crn, levers = lv)
  tab <- data.frame(lever = lv, label = vapply(lv, function(l) cfg$levers[[l]]$label, ""),
                    share_base = base / budget, share_id = best$best_alloc[lv] / budget)
  tab$change <- tab$share_id - tab$share_base
  rownames(tab) <- NULL
  scan <- do.call(rbind, lapply(scan_shares, function(s) {
    a <- base * (1 - s); a["ID"] <- a["ID"] + s * budget
    r <- simulate_allocation(a, idc$reg, idc$cfg, crn, levers = lv)
    data.frame(share_id = s, ale = r$ale / 1e6, tvar = r$tvar / 1e6, bec = r$by_scenario[["BEC"]] / 1e6)
  }))
  tvar_change <- (best$best$tvar - b$tvar / 1e6) / (b$tvar / 1e6)
  promote <- max(abs(tab$change)) >= cfg$identity$promote_share || abs(tvar_change) >= cfg$identity$promote_tvar
  list(table = tab, runs = runs, best = best,
       metrics = data.frame(case = c("Without identity", "With identity"),
                            ale = c(b$ale / 1e6, best$best$ale), tvar = c(b$tvar / 1e6, best$best$tvar)),
       seed_tvar = vapply(runs, function(r) r$best$tvar, 0), base_tvar = b$tvar / 1e6,
       scan = scan, tvar_change = tvar_change, max_share_change = max(abs(tab$change)), promote = promote)
}

#' Re-score one candidate in every stored robustness draw, on the same seeded simulated
#' years, and replace its rows. Used when only that candidate changes: the draw optima
#' and the other candidates do not depend on it, so the result equals a full rerun.
#' @param rob_draws robustness_draws() output
#' @param reg register the draws were made from
#' @param cfg study configuration
#' @param name candidate name
#' @param alloc new allocation (USD)
#' @return updated robustness_draws() output
rescore_candidate <- function(rob_draws, reg, cfg, name, alloc) {
  force(reg); force(cfg); force(name); force(alloc)  # workers cannot see the caller's globals
  rows <- par_map(seq_len(nrow(rob_draws$draws)), function(i) {
    reg_i <- apply_draw(reg, rob_draws$draws[i, ])
    crn_i <- make_crn(reg_i, cfg)
    ev <- evaluate_allocations(list(alloc), reg_i, cfg, crn_i)
    data.frame(draw = i, candidate = name, ale = ev$ale, tvar = ev$tvar, tcor = ev$tcor, spend = ev$spend)
  })
  r <- rob_draws$results
  r <- rbind(r[r$candidate != name, ], do.call(rbind, rows))
  rob_draws$results <- r[order(r$draw), ]
  rob_draws
}

#' What-if cases for the identity (MFA) lever: how much TVaR95 the best identity share
#' buys under alternative MFA assumptions. Each case scans shares of the budget moved to
#' identity from the recommendation (proportionally) and keeps the best.
#' Cases: as modeled; no MFA in place today; ransomware effect at its register high;
#' a hypothetical data-breach effect; all three together.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param base_alloc recommended allocation without identity (USD)
#' @return list(cases = data frame, tail_shares = tail-year loss share by scenario)
identity_whatif <- function(reg, cfg, base_alloc) {
  w <- cfg$identity_whatif
  idc <- identity_inputs(reg, cfg)
  lv <- active_levers(idc$cfg)
  B <- param(reg, "BUDGET_TOTAL")
  base <- stats::setNames(numeric(length(lv)), lv); base[names(base_alloc)] <- base_alloc
  base["ID"] <- 0; base <- base / sum(base) * B   # scan identity's share against the recommendation's other levers
  set <- function(r, id, v) { r$base[r$param_id == id] <- v; r }
  add_db <- function(r, v) {
    x <- r[r$param_id == "ID_FREQ_MAX_RAN", ]
    x$param_id <- "ID_FREQ_MAX_DB"; x$applies_to <- "DB"; x$parameter <- "Hypothetical: identity effect on data breach"
    x$base <- v; x$low <- v; x$high <- v
    rbind(r, x)
  }
  r_none <- set(idc$reg, "ID_BASELINE", w$baseline_none)
  r_ran <- set(idc$reg, "ID_FREQ_MAX_RAN", param(reg, "ID_FREQ_MAX_RAN", "high"))
  cases <- list(`As modeled` = idc$reg, `No MFA in place today` = r_none,
                `Ransomware effect at its register high` = r_ran,
                `MFA also cuts data-breach frequency` = add_db(idc$reg, w$db_effect),
                `All three together` = add_db(set(r_none, "ID_FREQ_MAX_RAN", param(reg, "ID_FREQ_MAX_RAN", "high")), w$db_effect))
  shares <- unlist(w$shares)
  rows <- par_map(names(cases), function(nm) {
    r <- cases[[nm]]; crn <- make_crn(r, idc$cfg)
    tv <- vapply(shares, function(s) { a <- base * (1 - s); a["ID"] <- s * B
      simulate_allocation(a, r, idc$cfg, crn, levers = lv)$tvar }, 0)
    data.frame(case = nm, best_share = shares[which.min(tv)], tvar_none = tv[1], tvar_best = min(tv),
               change = min(tv) / tv[1] - 1)
  })
  crn0 <- make_crn(reg, cfg)
  m <- allocation_to_multipliers(base_alloc, reg, cfg)
  L <- vapply(scenario_codes(cfg), function(s) simulate_scenario(s, m$freq_mult[[s]], m$sev_mult[[s]], reg, cfg, crn0), numeric(crn0$n_years))
  tot <- rowSums(L); ty <- tot >= fast_quantile(tot, cfg$simulation$tail_quantile)
  list(cases = do.call(rbind, rows), tail_shares = colSums(L[ty, ]) / sum(L[ty, ]))
}

#' Identity comparison after promotion: the best split found without identity and MFA
#' (greedy plus a warm-started polish on TVaR95), against the recommendation that includes it.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param rec_alloc recommended allocation (USD), including identity
#' @return list(table, without, metrics)
compare_without_identity <- function(reg, cfg, rec_alloc) {
  lv <- active_levers(cfg); lv6 <- setdiff(lv, "ID")
  B <- param(reg, "BUDGET_TOTAL")
  crn <- make_crn(reg, cfg)
  w <- optimize_budget(reg, cfg, crn, B, seed = cfg$study$seed + 900, levers = lv6)
  wo <- stats::setNames(numeric(length(lv)), lv); wo[names(w$best_alloc)] <- w$best_alloc
  r_rec <- simulate_allocation(rec_alloc, reg, cfg, crn)
  r_wo <- simulate_allocation(wo, reg, cfg, crn)
  tab <- data.frame(lever = lv, label = vapply(lv, function(l) cfg$levers[[l]]$label, ""),
                    share_without = wo / B, share_with = rec_alloc[lv] / B)
  tab$change <- tab$share_with - tab$share_without
  rownames(tab) <- NULL
  list(table = tab, without = w,
       metrics = data.frame(case = c("Without identity", "With identity (recommendation)"),
                            ale = c(r_wo$ale, r_rec$ale) / 1e6, tvar = c(r_wo$tvar, r_rec$tvar) / 1e6),
       tvar_change = r_rec$tvar / r_wo$tvar - 1)
}

