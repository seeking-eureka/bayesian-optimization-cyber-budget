# Simulator: one evaluation of a candidate allocation.

#' Tail value at risk: mean of the years at or above the q quantile.
#' @param x annual losses
#' @param q tail quantile
#' @return numeric scalar
tvar_of <- function(x, q = 0.95) {
  thr <- stats::quantile(x, q, names = FALSE)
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
  total <- rowSums(L)
  q <- cfg$simulation$tail_quantile
  nb <- cfg$simulation$n_batches
  qs <- stats::quantile(total, c(q, 0.99), names = FALSE)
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
#' @return data frame with check, detail and status ("Pass", "Fail" or "Finding")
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
  add("Lognormal-only 99th percentile below the spliced one", ln$p99 < z$p99,
      sprintf("99th percentile: lognormal-only %s, spliced %s. TVaR95: %s and %s",
              fmt_value(ln$p99, "USD"), fmt_value(z$p99, "USD"), fmt_value(ln$tvar, "USD"),
              fmt_value(z$tvar, "USD")),
      finding = ln$p99 >= z$p99)

  do.call(rbind, rows)
}
