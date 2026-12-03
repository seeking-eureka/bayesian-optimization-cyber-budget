# Risk-priced cost of risk and the risk-transfer (insurance) comparator.

#' Risk-adjusted total cost of risk: ALE + spend + k x (TVaR95 - ALE).
#' @param ale,spend,tvar values in the same units
#' @param k annual cost of capital charged on unexpected loss
#' @return numeric
ratcor <- function(ale, spend, tvar, k) ale + spend + k * (tvar - ale)

#' Cost of capital at which spending breaks even against zero spend on RATCOR.
#' Solves ALE0 + k (T0 - ALE0) = ALE1 + S1 + k (T1 - ALE1) for k.
#' @param zero list(ale, tvar) at zero spend
#' @param cand list(ale, spend, tvar) for the candidate
#' @return k, or NA if spending never breaks even (it does not reduce unexpected loss)
breakeven_k <- function(zero, cand) {
  den <- (zero$tvar - zero$ale) - (cand$tvar - cand$ale)
  if (den <= 0) return(NA_real_)
  (cand$ale + cand$spend - zero$ale) / den
}

#' Recovery under an annual aggregate excess-of-loss cover.
#' @param losses annual losses (USD)
#' @param attach attachment point (USD)
#' @param limit limit (USD)
#' @return annual recoveries
insurance_recovery <- function(losses, attach, limit) pmin(pmax(losses - attach, 0), limit)

#' Limit bought by a given premium: loading x E[ceded loss] = premium.
#' @param losses annual losses (USD) after controls
#' @param attach attachment (USD)
#' @param premium premium (USD)
#' @param loading premium loading
#' @param limit_max largest limit available (USD)
#' @return list(limit, premium) where premium is the amount actually spent
solve_limit <- function(losses, attach, premium, loading, limit_max) {
  if (premium <= 0) return(list(limit = 0, premium = 0))
  f <- function(L) loading * mean(insurance_recovery(losses, attach, L)) - premium
  if (f(limit_max) < 0) return(list(limit = limit_max, premium = premium + f(limit_max)))
  list(limit = stats::uniroot(f, c(0, limit_max), tol = 1)$root, premium = premium)
}

#' Controls against insurance: split the fixed budget between premium and controls.
#' Controls use the frontier's fixed-budget optimum at the remaining budget.
#' @param reg,cfg,crn inputs
#' @param fixed_points list of optimize_budget() results
#' @param budgets their budgets (USD)
#' @param premiums premium options (USD)
#' @return data frame: premium, controls, limit, ale, tvar, spend, ratcor (USD)
transfer_comparison <- function(reg, cfg, crn, fixed_points, budgets, premiums = unlist(cfg$transfer$premiums)) {
  B <- param(reg, "BUDGET_TOTAL"); k <- param(reg, "COST_OF_CAPITAL")
  do.call(rbind, lapply(premiums, function(X) {
    ctrl <- B - X
    i <- which.min(abs(budgets - ctrl))
    sim <- simulate_allocation(fixed_points[[i]]$best_alloc, reg, cfg, crn, keep_losses = TRUE)
    sl <- solve_limit(sim$losses, param(reg, "INS_ATTACH"), X, param(reg, "INS_LOADING"), param(reg, "INS_LIMIT_MAX"))
    net <- sim$losses - insurance_recovery(sim$losses, param(reg, "INS_ATTACH"), sl$limit)
    ale <- mean(net); tv <- tvar_of(net, cfg$simulation$tail_quantile)
    spend <- budgets[i] + sl$premium
    data.frame(premium = sl$premium, controls = budgets[i], limit = sl$limit, ale = ale, tvar = tv, spend = spend,
               ratcor = ratcor(ale, spend, tv, k))
  }))
}
