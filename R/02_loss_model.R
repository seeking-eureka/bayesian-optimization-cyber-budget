# Loss model: event counts and spliced lognormal-GPD severities, driven by
# common random numbers (CRN) so that allocations are compared on the same years.

#' Scenario codes from the configuration.
#' @param cfg study configuration
#' @return character vector, e.g. c("RAN", "BEC", "DB", "TP")
scenario_codes <- function(cfg) names(cfg$scenarios)

#' Mean excess of a lognormal above a threshold, E[X - u | X > u] (closed form).
#' @param u threshold
#' @param mu,sigma lognormal parameters (log scale)
#' @return numeric
lognormal_mean_excess <- function(u, mu, sigma) {
  z <- (log(u) - mu) / sigma
  exp(mu + sigma^2 / 2) * stats::pnorm(sigma - z) / stats::pnorm(-z) - u
}

#' GPD tail parameters matched to the lognormal body's mean excess at the splice.
#' The GPD mean excess (beta + xi y) / (1 - xi) starts at the lognormal's e(u)
#' (beta = e(u) (1 - xi)), and its slope xi / (1 - xi) is set by the rule:
#' "register" uses TAIL_XI, "local" matches the lognormal's local slope of e(u),
#' "max" uses the larger of the two (default). Shapes are capped at 0.95. The scale is
#' raised further if needed so the GPD quantile never falls below the lognormal's.
#' @param median,sigma lognormal body parameters
#' @param splice_q splice quantile
#' @param xi register tail shape (TAIL_XI)
#' @param rule "max", "register" or "local"
#' @return list(u, beta, beta_me, beta_dom, xi, xi_local, capped, e_u)
tail_params <- function(median, sigma, splice_q, xi, rule = "max") {
  mu <- log(median)
  u <- stats::qlnorm(splice_q, mu, sigma)
  e_u <- lognormal_mean_excess(u, mu, sigma)
  s <- (lognormal_mean_excess(1.01 * u, mu, sigma) - e_u) / (0.01 * u)
  xi_local <- s / (1 + s)
  xi_use <- switch(rule, register = xi, local = xi_local, max = max(xi, xi_local),
                   stop("Unknown tail_xi_rule: ", rule))
  capped <- xi_use > 0.95
  xi_use <- min(xi_use, 0.95)
  beta_me <- e_u * (1 - xi_use)
  # Smallest scale at which the GPD quantile is at or above the lognormal quantile
  # everywhere above the splice; the larger scale is used, so no event is ever
  # smaller than under the plain lognormal.
  w <- 1 - 10^seq(-0.001, -9, length.out = 1000)
  excess_ln <- stats::qlnorm(splice_q + w * (1 - splice_q), mu, sigma) - u
  beta_dom <- 1.0001 * max(excess_ln * xi_use / ((1 - w)^(-xi_use) - 1))  # margin covers points between grid nodes
  list(u = u, beta = max(beta_me, beta_dom), beta_me = beta_me, beta_dom = beta_dom,
       xi = xi_use, xi_local = xi_local, capped = capped, e_u = e_u)
}

#' Severity quantile function: lognormal body spliced to a GPD tail.
#' The GPD is matched to the body's mean excess at the splice point (see tail_params()),
#' so the tail is never lighter than the lognormal it replaces.
#' @param v probabilities in (0, 1)
#' @param median,sigma lognormal body parameters (SEV_MED_*, SEV_SIGMA_*)
#' @param splice_q quantile of the body where the tail starts (TAIL_SPLICE_Q)
#' @param xi register GPD shape (TAIL_XI)
#' @param tail_model "lognormal_gpd" or "lognormal" (no tail)
#' @param xi_rule tail shape rule, see tail_params()
#' @return numeric vector of severities (USD, uncapped)
severity_quantile <- function(v, median, sigma, splice_q, xi,
                              tail_model = c("lognormal_gpd", "lognormal"), xi_rule = "max") {
  tail_model <- match.arg(tail_model)
  mu <- log(median)
  x <- stats::qlnorm(v, mu, sigma)
  if (tail_model == "lognormal") return(x)
  tp <- tail_params(median, sigma, splice_q, xi, xi_rule)
  u <- tp$u; beta <- tp$beta; xi <- tp$xi
  hi <- v > splice_q
  w <- (v[hi] - splice_q) / (1 - splice_q)
  x[hi] <- u + (beta / xi) * ((1 - w)^(-xi) - 1)
  x
}

#' Event severities from uniforms (or fresh draws), scaled and capped.
#' @param n number of events (ignored when `v` is supplied)
#' @param median,sigma,splice_q,xi severity parameters, see severity_quantile()
#' @param cap per-event cap (EVENT_CAP)
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @param v optional pre-drawn uniforms (CRN pool)
#' @param sev_mult severity multiplier from controls, in (0, 1]
#' @param xi_rule tail shape rule, see tail_params()
#' @return numeric vector of capped severities (USD)
draw_severity <- function(n, median, sigma, splice_q, xi, cap,
                          tail_model = c("lognormal_gpd", "lognormal"),
                          v = NULL, sev_mult = 1, xi_rule = "max") {
  if (is.null(v)) v <- stats::runif(n)
  pmin(severity_quantile(v, median, sigma, splice_q, xi, tail_model, xi_rule) * sev_mult, cap)
}

#' Expected annual events per scenario before controls: FREQ_s x UNDERREPORT_s.
#' The validator requires UNDERREPORT_s = 1 for insurance-based rates.
#' @param reg assumptions register
#' @param cfg study configuration
#' @return named numeric vector by scenario
base_frequencies <- function(reg, cfg) {
  sc <- scenario_codes(cfg)
  vapply(sc, function(s) param(reg, paste0("FREQ_", s)) * param(reg, paste0("UNDERREPORT_", s)), numeric(1))
}

#' Severity parameters per scenario. A CPI_ADJ_<s> row, where present, converts the
#' source median to current dollars.
#' @param reg assumptions register
#' @param cfg study configuration
#' @return data frame with scenario, median, sigma
severity_params <- function(reg, cfg) {
  sc <- scenario_codes(cfg)
  data.frame(scenario = sc,
             median = vapply(sc, function(s) {
               adj <- if (paste0("CPI_ADJ_", s) %in% reg$param_id) param(reg, paste0("CPI_ADJ_", s)) else 1
               param(reg, paste0("SEV_MED_", s)) * adj
             }, numeric(1)),
             sigma  = vapply(sc, function(s) param(reg, paste0("SEV_SIGMA_", s)), numeric(1)),
             row.names = sc)
}

#' Annual event counts from CRN uniforms.
#' Monotone in the multiplier: a lower multiplier never raises a count.
#' @param u_count uniforms, one per simulated year
#' @param mean_rate expected events per year (before controls)
#' @param size negative binomial size (NB_SIZE)
#' @param freq_mult frequency multiplier from controls, in (0, 1]
#' @return integer vector of counts
draw_counts <- function(u_count, mean_rate, size, freq_mult = 1) {
  mu <- mean_rate * freq_mult
  # Years with U at or below P(N = 0) have no events; only the rest need qnbinom.
  n <- integer(length(u_count))
  hit <- u_count > stats::dnbinom(0L, size = size, mu = mu)
  n[hit] <- as.integer(stats::qnbinom(u_count[hit], size = size, mu = mu))
  n
}

#' Build the common-random-number object for one register and seed.
#' Count uniforms are one per year and scenario; severity uniforms form a pool
#' indexed by year offset, so a given year and event always use the same uniform.
#' Rebuild whenever frequency inputs change.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param seed RNG seed
#' @param n_years number of simulated years
#' @return list(U_count, offsets, U_sev, U_dep, U_sev_dep, n_years, seed, reg_hash)
make_crn <- function(reg, cfg, seed = cfg$study$seed, n_years = cfg$simulation$n_years) {
  sc <- scenario_codes(cfg)
  freq <- base_frequencies(reg, cfg)
  size <- param(reg, "NB_SIZE")
  buffer <- cfg$simulation$sev_pool_buffer %||% 0.10
  U_count <- matrix(NA_real_, n_years, length(sc), dimnames = list(NULL, sc))
  offsets <- U_sev <- list()
  for (i in seq_along(sc)) {
    s <- sc[i]
    # One stream per scenario for counts and one for severities, so changing one
    # scenario's frequency never shifts another scenario's random numbers.
    U_count[, s] <- withr::with_seed(seed + i, stats::runif(n_years))
    n0 <- draw_counts(U_count[, s], freq[s], size)
    offsets[[s]] <- c(0L, cumsum(n0)[-n_years])
    U_sev[[s]] <- withr::with_seed(seed + 100L + i, stats::runif(ceiling(sum(n0) * (1 + buffer)) + 10L))
  }
  # Common-shock streams (DEP_RAN_DB): one trigger uniform and one breach-severity
  # uniform per ransomware event slot, on their own seeds so they never shift other streams.
  n_ran <- length(U_sev[["RAN"]])
  U_dep <- withr::with_seed(seed + 200L, stats::runif(n_ran))
  U_sev_dep <- withr::with_seed(seed + 201L, stats::runif(n_ran))
  list(U_count = U_count, offsets = offsets, U_sev = U_sev, U_dep = U_dep, U_sev_dep = U_sev_dep, n_years = n_years,
       seed = seed, reg_hash = digest::digest(reg[reg$block == "frequency", ], algo = "md5"))
}

#' Annual losses for one scenario given control multipliers, using the CRN pool.
#' @param scenario scenario code
#' @param freq_mult,sev_mult control multipliers for this scenario
#' @param reg assumptions register
#' @param cfg study configuration
#' @param crn object from make_crn()
#' @param tail_model "lognormal_gpd" or "lognormal"
#' @return numeric vector of annual losses, length n_years
simulate_scenario <- function(scenario, freq_mult, sev_mult, reg, cfg, crn,
                              tail_model = "lognormal_gpd") {
  n_years <- crn$n_years
  freq <- base_frequencies(reg, cfg)[[scenario]]
  n <- draw_counts(crn$U_count[, scenario], freq, param(reg, "NB_SIZE"), freq_mult)
  total <- sum(n)
  if (total == 0) return(numeric(n_years))
  year <- rep.int(seq_len(n_years), n)
  idx <- crn$offsets[[scenario]][year] + sequence(n)
  if (max(idx) > length(crn$U_sev[[scenario]]))
    stop("CRN severity pool too small for ", scenario, ": rebuild the CRN for this register.")
  sp <- severity_params(reg, cfg)[scenario, ]
  loss <- draw_severity(total, sp$median, sp$sigma, param(reg, "TAIL_SPLICE_Q"),
                        param(reg, "TAIL_XI"), param(reg, "EVENT_CAP"), tail_model,
                        v = crn$U_sev[[scenario]][idx], sev_mult = sev_mult,
                        xi_rule = cfg$simulation$tail_xi_rule %||% "max")
  cs <- c(0, cumsum(loss))
  ends <- cumsum(n)
  cs[ends + 1] - cs[ends - n + 1]
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' Breach losses triggered by ransomware events (common shock, DEP_RAN_DB).
#' Each ransomware event in a year triggers a breach with probability p, decided by
#' its own pre-drawn uniform, so lowering ransomware frequency can only remove triggers.
#' @param freq_mult_ran ransomware frequency multiplier
#' @param sev_mult_db breach severity multiplier
#' @param p trigger probability
#' @param reg,cfg,crn,tail_model as in simulate_scenario()
#' @return numeric vector of annual triggered breach losses
simulate_common_shock <- function(freq_mult_ran, sev_mult_db, p, reg, cfg, crn, tail_model = "lognormal_gpd") {
  n_years <- crn$n_years
  out <- numeric(n_years)
  if (p <= 0) return(out)
  n <- draw_counts(crn$U_count[, "RAN"], base_frequencies(reg, cfg)[["RAN"]], param(reg, "NB_SIZE"), freq_mult_ran)
  if (sum(n) == 0) return(out)
  year <- rep.int(seq_len(n_years), n)
  idx <- crn$offsets[["RAN"]][year] + sequence(n)
  trig <- crn$U_dep[idx] < p
  if (!any(trig)) return(out)
  sp <- severity_params(reg, cfg)["DB", ]
  loss <- draw_severity(sum(trig), sp$median, sp$sigma, param(reg, "TAIL_SPLICE_Q"), param(reg, "TAIL_XI"),
                        param(reg, "EVENT_CAP"), tail_model, v = crn$U_sev_dep[idx[trig]], sev_mult = sev_mult_db,
                        xi_rule = cfg$simulation$tail_xi_rule %||% "max")
  s <- rowsum(loss, year[trig])
  out[as.integer(rownames(s))] <- s[, 1]
  out
}

