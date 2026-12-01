# Robustness and sensitivity: parameter draws, regret, evidence stress tests,
# tornado swings and the identity (MFA) case.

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

#' Evaluate the candidates and re-run V1 under each parameter draw.
#' @param reg assumptions register the draws were made from
#' @param cfg study configuration
#' @param draws matrix from draw_parameters()
#' @param candidates named list of USD allocations
#' @param n_evals evaluations for each V1 re-run
#' @param seed base seed (draw i uses seed + i for the optimizer)
#' @param cores unused (parallelism comes from par_map())
#' @return list(draws, results = data frame draw/candidate/ale/tvar/tcor/spend, v1 = list of best allocations)
frontier_under_draws <- function(reg, cfg, draws, candidates, n_evals = cfg$robustness$n_evals_per_draw,
                                 seed = cfg$study$seed, cores = 1) {
  one <- function(i) {
    reg_i <- apply_draw(reg, draws[i, ])
    crn_i <- make_crn(reg_i, cfg)
    v1 <- run_bo_single(reg_i, cfg, crn_i, seed = seed + i, n_evals = n_evals, stop_no_improve = NULL)
    ev <- evaluate_allocations(candidates, reg_i, cfg, crn_i)
    ev[, candidate := names(candidates)]
    best <- v1$best
    rbind(data.frame(draw = i, candidate = "V1 re-optimized", ale = best$ale, tvar = best$tvar,
                     tcor = best$tcor, spend = best$spend),
          data.frame(draw = i, candidate = ev$candidate, ale = ev$ale, tvar = ev$tvar,
                     tcor = ev$tcor, spend = ev$spend))
  }
  res <- par_map(seq_len(nrow(draws)), one)
  list(draws = draws, results = do.call(rbind, res))
}

#' Regret of each fixed-budget candidate in each draw.
#' The best result in a draw is the lowest ALE among the V1 re-run and all
#' fixed-budget candidates. Regret on avoidable loss: (ALE - best) / best;
#' regret on total cost of risk: (TCOR - best TCOR) / best TCOR.
#' @param results `results` from frontier_under_draws()
#' @param fixed names of the fixed-budget candidates
#' @return data frame: draw, candidate, regret_ale, regret_tcor
regret_table <- function(results, fixed) {
  r <- results[results$candidate %in% c("V1 re-optimized", fixed), ]
  best <- stats::aggregate(cbind(ale, tcor) ~ draw, r, min)
  names(best)[2:3] <- c("best_ale", "best_tcor")
  r <- merge(r[r$candidate %in% fixed, ], best, by = "draw")
  data.frame(draw = r$draw, candidate = r$candidate,
             regret_ale = (r$ale - r$best_ale) / r$best_ale,
             regret_tcor = (r$tcor - r$best_tcor) / r$best_tcor)
}

#' Robustness verdict for one candidate.
#' Stable if regret is within tolerance in at least `stable` of draws,
#' conditional if at least `conditional`, otherwise fragile.
#' @param regrets output of regret_table()
#' @param candidate candidate name
#' @param tol regret tolerance
#' @param stable,conditional share thresholds
#' @param col regret column
#' @return list(verdict, share, n, tol, col)
robustness_verdict <- function(regrets, candidate, tol = 0.05, stable = 0.8, conditional = 0.5,
                               col = "regret_ale") {
  x <- regrets[[col]][regrets$candidate == candidate]
  share <- mean(x <= tol)
  verdict <- if (share >= stable) "stable" else if (share >= conditional) "conditional" else "fragile"
  list(verdict = verdict, share = share, n = length(x), tol = tol, col = col)
}

#' One-at-a-time swings in TVaR95 for an allocation.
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
  rows <- lapply(ids, function(id) {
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

#' Register and configuration with the identity (MFA) lever made active.
#' @param reg assumptions register
#' @param cfg study configuration
#' @return list(reg, cfg)
identity_inputs <- function(reg, cfg) {
  cfg$levers$ID$status <- "active"
  reg$status[reg$lever == "ID"] <- "active"
  list(reg = reg, cfg = cfg)
}

#' Identity sensitivity case: re-run V1 and V3 with ID active and compare.
#' V1 and V3 pool several optimizer seeds, because the seven-lever search is harder.
#' A direct scan moves a share of the budget from the recommendation to ID, which
#' measures ID's marginal value without relying on the search.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param base_v1_alloc recommended allocation without ID (USD)
#' @param base_frontier frontier_points() result without ID
#' @param seeds optimizer seeds
#' @param scan_shares shares of the budget moved to ID in the direct scan
#' @return list(table, v1, v3, frontier, base_frontier, metrics, scan)
run_identity_case <- function(reg, cfg, base_v1_alloc, base_frontier, seeds = cfg$study$seed + 1:3,
                              scan_shares = c(0, 0.05, 0.10, 0.15, 0.20)) {
  idc <- identity_inputs(reg, cfg)
  crn <- make_crn(idc$reg, idc$cfg)
  lv <- active_levers(idc$cfg)
  runs <- par_map(c(seeds, -seeds), function(s) {
    if (s > 0) run_bo_single(idc$reg, idc$cfg, crn, seed = s, levers = lv)
    else run_bo_multi(idc$reg, idc$cfg, crn, "v3", seed = -s, method = "parego", levers = lv)
  })
  v1_runs <- runs[seq_along(seeds)]; v3_runs <- runs[-seq_along(seeds)]
  v1 <- v1_runs[[which.min(vapply(v1_runs, function(r) r$best$tcor, 0))]]
  fr <- frontier_points(v3_runs, unlist(cfg$variants$frontier_targets))
  budget <- param(reg, "BUDGET_TOTAL")
  base <- stats::setNames(numeric(length(lv)), lv); base[names(base_v1_alloc)] <- base_v1_alloc
  tab <- data.frame(lever = lv, label = vapply(lv, function(l) cfg$levers[[l]]$label, ""),
                    share_base = base / budget, share_id = v1$best_alloc[lv] / budget)
  tab$change <- tab$share_id - tab$share_base
  rownames(tab) <- NULL
  b <- simulate_allocation(base, idc$reg, idc$cfg, crn, levers = lv)
  scan <- do.call(rbind, lapply(scan_shares, function(s) {
    a <- base * (1 - s); a["ID"] <- s * budget
    r <- simulate_allocation(a, idc$reg, idc$cfg, crn, levers = lv)
    data.frame(share_id = s, ale = r$ale / 1e6, tvar = r$tvar / 1e6, bec = r$by_scenario[["BEC"]] / 1e6)
  }))
  list(table = tab, v1 = v1, v1_runs = v1_runs, v3 = v3_runs, frontier = fr, base_frontier = base_frontier,
       metrics = data.frame(case = c("Without identity", "With identity"),
                            ale = c(b$ale / 1e6, v1$best$ale), tvar = c(b$tvar / 1e6, v1$best$tvar)),
       scan = scan)
}

