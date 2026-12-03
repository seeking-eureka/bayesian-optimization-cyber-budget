# Simulator: one evaluation of a candidate allocation.

#' Type-7 quantiles of a non-negative vector, computed from its non-zero values only.
#' Identical to stats::quantile(x, probs) but fast when most values are zero.
#' @param x non-negative numeric vector
#' @param probs probabilities
#' @return numeric vector
fast_quantile <- function(x, probs) {
  n <- length(x)
  nz <- sort(x[x > 0])
  n0 <- n - length(nz)
  at <- function(i) ifelse(i <= n0, 0, nz[pmax(i - n0, 1)])
  vapply(probs, function(q) {
    h <- (n - 1) * q + 1
    lo <- floor(h); hi <- min(lo + 1, n)
    at(lo) + (h - lo) * (at(hi) - at(lo))
  }, numeric(1))
}

#' Tail value at risk: mean of the years at or above the q quantile.
#' @param x annual losses (non-negative)
#' @param q tail quantile
#' @return numeric scalar
tvar_of <- function(x, q = 0.95) {
  thr <- fast_quantile(x, q)
  mean(x[x >= thr])
}

#' Monte Carlo standard error from contiguous batch means.
#' @param x annual losses
#' @param n_batches number of batches
#' @param fun statistic computed on each batch
#' @return numeric scalar
batch_se <- function(x, n_batches = 20, fun = mean) {
  b <- split(x, rep(seq_len(n_batches), each = ceiling(length(x) / n_batches), length.out = length(x)))
  stats::sd(vapply(b, fun, numeric(1))) / sqrt(n_batches)
}

#' Evaluate one allocation on the common random numbers.
#' @param alloc named numeric vector of USD by lever (missing levers = zero spend)
#' @param reg assumptions register (or a register with one robustness draw applied)
#' @param cfg study configuration
#' @param crn object from make_crn() built for this register's frequency inputs
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @param levers levers whose effects are modeled (default: active levers)
#' @param keep_losses also return the vector of annual losses
#' @return list(ale, tvar, p95, p99, spend, tcor, by_scenario, se_ale, se_tvar,
#'   runtime_sec), all money in USD
simulate_allocation <- function(alloc, reg, cfg, crn, tail_model = "lognormal_gpd",
                                levers = active_levers(cfg), keep_losses = FALSE) {
  t0 <- proc.time()[["elapsed"]]
  if (!identical(crn$reg_hash, digest::digest(reg[reg$block == "frequency", ], algo = "md5")))
    stop("CRN was built for different frequency inputs: rebuild it with make_crn().")
  m <- allocation_to_multipliers(alloc, reg, cfg, levers)
  sc <- scenario_codes(cfg)
  L <- vapply(sc, function(s) simulate_scenario(s, m$freq_mult[[s]], m$sev_mult[[s]], reg, cfg,
                                                crn, tail_model), numeric(crn$n_years))
  p_dep <- if ("DEP_RAN_DB" %in% reg$param_id) param(reg, "DEP_RAN_DB") else 0
  if (p_dep > 0)
    L[, "DB"] <- L[, "DB"] + simulate_common_shock(m$freq_mult[["RAN"]], m$sev_mult[["DB"]], p_dep, reg, cfg, crn, tail_model)
  total <- rowSums(L)
  q <- cfg$simulation$tail_quantile
  nb <- cfg$simulation$n_batches
  qs <- fast_quantile(total, c(q, 0.99))
  spend <- sum(alloc[intersect(names(alloc), levers)])
  ale <- mean(total)
  out <- list(
    ale = ale,
    tvar = mean(total[total >= qs[1]]),
    p95 = qs[1], p99 = qs[2],
    spend = spend,
    tcor = ale + spend,
    by_scenario = colMeans(L),
    se_ale = batch_se(total, nb),
    se_tvar = batch_se(total, nb, function(x) tvar_of(x, q)),
    freq_mult = m$freq_mult, sev_mult = m$sev_mult,
    runtime_sec = proc.time()[["elapsed"]] - t0)
  if (keep_losses) out$losses <- total
  out
}

#' Zero allocation over the active levers.
#' @param cfg study configuration
#' @param levers lever codes
#' @return named numeric vector of zeros
zero_allocation <- function(cfg, levers = active_levers(cfg)) stats::setNames(numeric(length(levers)), levers)

#' Verification tests for the simulator.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @return data frame with check, detail and status ("Pass" or "Fail")
verify_simulator <- function(reg, cfg, crn) {
  levers <- active_levers(cfg)
  sc <- scenario_codes(cfg)
  budget <- param(reg, "BUDGET_TOTAL")
  rows <- list()
  add <- function(check, ok, detail, finding = FALSE)
    rows[[length(rows) + 1]] <<- data.frame(check = check, detail = detail,
                                            status = if (finding) "Finding" else if (ok) "Pass" else "Fail")

  z <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn, keep_losses = TRUE)
  direct <- rowSums(vapply(sc, function(s) simulate_scenario(s, 1, 1, reg, cfg, crn), numeric(crn$n_years)))
  add("Zero spend reproduces the baseline", identical(z$losses, direct),
      sprintf("Annual losses identical in all %s years; ALE %s", format(crn$n_years, big.mark = ","),
              fmt_value(z$ale, "USD")))

  em <- effect_map(reg, cfg, levers)
  moved_ok <- vapply(levers, function(lv) {
    r <- simulate_allocation(c(stats::setNames(1e6, lv)), reg, cfg, crn)
    own <- unique(em$scenario[em$lever == lv])
    changed <- names(r$by_scenario)[abs(r$by_scenario - z$by_scenario) > 0]
    length(changed) > 0 && all(changed %in% own)
  }, logical(1))
  add("Each lever moves only its own scenarios", all(moved_ok),
      paste0("$1M on each lever changed only the scenarios in its effect map (", sum(moved_ok), " of ",
             length(levers), " levers)"))

  eq <- stats::setNames(rep(budget / length(levers), length(levers)), levers)
  path <- lapply(c(0, 0.25, 0.5, 1, 1.5), function(k) simulate_allocation(eq * k, reg, cfg, crn))
  ale_path <- vapply(path, `[[`, 0, "ale"); tvar_path <- vapply(path, `[[`, 0, "tvar")
  inc_ok <- vapply(levers, function(lv) {
    a <- eq; b <- eq; b[lv] <- b[lv] + 5e5
    ra <- simulate_allocation(a, reg, cfg, crn); rb <- simulate_allocation(b, reg, cfg, crn)
    rb$ale <= ra$ale && rb$tvar <= ra$tvar
  }, logical(1))
  add("ALE and TVaR95 never rise with spend",
      all(diff(ale_path) <= 0) && all(diff(tvar_path) <= 0) && all(inc_ok),
      sprintf("Equal split scaled from $0 to %s: ALE %s to %s, TVaR95 %s to %s; +$0.5M on each lever never raised either",
              fmt_value(1.5 * budget, "USD"), fmt_value(ale_path[1], "USD"), fmt_value(ale_path[5], "USD"),
              fmt_value(tvar_path[1], "USD"), fmt_value(tvar_path[5], "USD")))

  lim <- cfg$simulation$max_tail_se_share
  se_share <- c(z$se_tvar / z$tvar, path[[4]]$se_tvar / path[[4]]$tvar)
  add("Monte Carlo error under the threshold", all(se_share <= lim),
      sprintf("Standard error of TVaR95: %.1f%% of TVaR95 at zero spend, %.1f%% at the equal split (limit %.0f%%)",
              100 * se_share[1], 100 * se_share[2], 100 * lim))

  ln <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn, tail_model = "lognormal")
  add("Spliced tail at least as heavy as the lognormal", z$p99 >= ln$p99 && z$tvar >= ln$tvar,
      sprintf("99th percentile: spliced %s, lognormal-only %s. TVaR95: spliced %s, lognormal-only %s",
              fmt_value(z$p99, "USD"), fmt_value(ln$p99, "USD"), fmt_value(z$tvar, "USD"),
              fmt_value(ln$tvar, "USD")))

  do.call(rbind, rows)
}

#' Expected severity capped at c, E[min(X, c)], for the spliced or plain lognormal (closed form).
#' @param median,sigma,splice_q,xi severity parameters
#' @param c cap (USD)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @param xi_rule tail shape rule, see tail_params()
#' @return numeric scalar
expected_capped_severity <- function(median, sigma, splice_q, xi, c, tail_model = "lognormal_gpd", xi_rule = "max") {
  mu <- log(median)
  m1 <- exp(mu + sigma^2 / 2)
  pe <- function(x) m1 * stats::pnorm((log(x) - mu - sigma^2) / sigma)   # E[X; X <= x]
  Fx <- function(x) stats::plnorm(x, mu, sigma)
  if (tail_model == "lognormal") return(pe(c) + c * (1 - Fx(c)))
  tp <- tail_params(median, sigma, splice_q, xi, xi_rule)
  u <- tp$u
  if (c <= u) return(pe(c) + c * (splice_q - Fx(c)) + c * (1 - splice_q))
  d <- c - u
  lev_gpd <- tp$beta / (1 - tp$xi) * (1 - (1 + tp$xi * d / tp$beta)^(1 - 1 / tp$xi))
  pe(u) + (1 - splice_q) * (u + lev_gpd)
}

#' Expected annual loss without simulation:
#' sum over scenarios of frequency x frequency multiplier x E[min(severity multiplier x X, cap)],
#' plus breach losses triggered by ransomware under DEP_RAN_DB.
#' @param alloc named USD allocation
#' @param reg assumptions register
#' @param cfg study configuration
#' @param levers modeled levers
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return ALE (USD)
ale_analytic <- function(alloc, reg, cfg, levers = active_levers(cfg), tail_model = "lognormal_gpd",
                         emap = effect_map(reg, cfg, levers)) {
  m <- allocation_to_multipliers(alloc, reg, cfg, levers, emap)
  sp <- severity_params(reg, cfg)
  f <- base_frequencies(reg, cfg)
  cap <- param(reg, "EVENT_CAP"); q <- param(reg, "TAIL_SPLICE_Q"); xi <- param(reg, "TAIL_XI")
  rule <- cfg$simulation$tail_xi_rule %||% "max"
  es <- vapply(names(f), function(s) {
    sm <- m$sev_mult[[s]]
    sm * expected_capped_severity(sp[s, "median"], sp[s, "sigma"], q, xi, cap / sm, tail_model, rule)
  }, numeric(1))
  p_dep <- if ("DEP_RAN_DB" %in% reg$param_id) param(reg, "DEP_RAN_DB") else 0
  sum(f * m$freq_mult * es) + f[["RAN"]] * m$freq_mult[["RAN"]] * p_dep * es[["DB"]]
}
