# Loss model: event counts and spliced lognormal-GPD severities, driven by
# common random numbers (CRN) so that allocations are compared on the same years.

#' Scenario codes from the configuration.
#' @param cfg study configuration
#' @return character vector, e.g. c("RAN", "BEC", "DB", "TP")
scenario_codes <- function(cfg) names(cfg$scenarios)

#' Severity quantile function: lognormal body spliced to a GPD tail.
#' The GPD scale is set so that the density is continuous at the splice point.
#' @param v probabilities in (0, 1)
#' @param median,sigma lognormal body parameters (SEV_MED_*, SEV_SIGMA_*)
#' @param splice_q quantile of the body where the tail starts (TAIL_SPLICE_Q)
#' @param xi GPD shape (TAIL_XI)
#' @param tail_model "lognormal_gpd" or "lognormal" (no tail)
#' @return numeric vector of severities (USD, uncapped)
severity_quantile <- function(v, median, sigma, splice_q, xi,
                              tail_model = c("lognormal_gpd", "lognormal")) {
  tail_model <- match.arg(tail_model)
  mu <- log(median)
  x <- stats::qlnorm(v, mu, sigma)
  if (tail_model == "lognormal") return(x)
  u <- stats::qlnorm(splice_q, mu, sigma)
  beta <- (1 - splice_q) / stats::dlnorm(u, mu, sigma)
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
#' @return numeric vector of capped severities (USD)
draw_severity <- function(n, median, sigma, splice_q, xi, cap,
                          tail_model = c("lognormal_gpd", "lognormal"),
                          v = NULL, sev_mult = 1) {
  if (is.null(v)) v <- stats::runif(n)
  pmin(severity_quantile(v, median, sigma, splice_q, xi, tail_model) * sev_mult, cap)
}

#' Expected annual events per scenario before controls, including the
#' ransomware under-reporting adjustment (Option D).
#' @param reg assumptions register
#' @param cfg study configuration
#' @return named numeric vector by scenario
base_frequencies <- function(reg, cfg) {
  sc <- scenario_codes(cfg)
  f <- vapply(sc, function(s) param(reg, paste0("FREQ_", s)), numeric(1))
  f["RAN"] <- f["RAN"] * param(reg, "UNDERREPORT_RAN")
  f
}

#' Severity parameters per scenario.
#' @param reg assumptions register
#' @param cfg study configuration
#' @return data frame with scenario, median, sigma
severity_params <- function(reg, cfg) {
  sc <- scenario_codes(cfg)
  data.frame(scenario = sc,
             median = vapply(sc, function(s) param(reg, paste0("SEV_MED_", s)), numeric(1)),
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
  as.integer(stats::qnbinom(u_count, size = size, mu = mean_rate * freq_mult))
}

#' Build the common-random-number object for one register and seed.
#' Count uniforms are one per year and scenario; severity uniforms form a pool
#' indexed by year offset, so a given year and event always use the same uniform.
#' Rebuild whenever frequency inputs change.
#' @param reg assumptions register
#' @param cfg study configuration
#' @param seed RNG seed
#' @param n_years number of simulated years
#' @return list(U_count, offsets, U_sev, n_years, seed, reg_hash)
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
  list(U_count = U_count, offsets = offsets, U_sev = U_sev, n_years = n_years,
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
                        v = crn$U_sev[[scenario]][idx], sev_mult = sev_mult)
  cs <- c(0, cumsum(loss))
  ends <- cumsum(n)
  cs[ends + 1] - cs[ends - n + 1]
}

`%||%` <- function(a, b) if (is.null(a)) b else a
