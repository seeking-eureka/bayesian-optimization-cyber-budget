sp <- list(median = 1e6, sigma = 1.8, q = 0.95, xi = 0.5)

test_that("spliced tail: continuous at the splice, mean excess matched, never lighter than the lognormal", {
  q <- sp$q
  lo <- severity_quantile(q - 1e-9, sp$median, sp$sigma, q, sp$xi)
  hi <- severity_quantile(q + 1e-9, sp$median, sp$sigma, q, sp$xi)
  expect_lt(abs(hi - lo) / lo, 1e-6)
  for (sg in c(1.2, 1.8, 2.5, 3.2)) {
    tp <- tail_params(sp$median, sg, q, sp$xi, "max")
    # GPD mean excess at the splice is beta / (1 - xi); it matches the lognormal e(u) unless the dominance scale binds
    if (tp$beta_me >= tp$beta_dom) expect_lt(abs(tp$beta / (1 - tp$xi) / tp$e_u - 1), 0.02)
    else expect_gte(tp$beta / (1 - tp$xi), tp$e_u)
    v <- 1 - 10^seq(log10(1 - q) - 1e-6, -8, length.out = 300)
    expect_true(all(severity_quantile(v, sp$median, sg, q, sp$xi) >= qlnorm(v, log(sp$median), sg) * (1 - 1e-9)))
    expect_gte(tp$xi, sp$xi)
  }
  # mean excess closed form agrees with numerical integration
  u <- qlnorm(q, log(sp$median), sp$sigma)
  num <- integrate(function(t) plnorm(exp(t), log(sp$median), sp$sigma, lower.tail = FALSE) * exp(t), log(u), log(u) + 40)$value / (1 - q)
  expect_lt(abs(lognormal_mean_excess(u, log(sp$median), sp$sigma) / num - 1), 1e-4)
  v <- seq(0.001, 0.999, length.out = 500)
  expect_true(all(diff(severity_quantile(v, sp$median, sp$sigma, q, sp$xi)) > 0))
  expect_equal(severity_quantile(v, sp$median, sp$sigma, q, sp$xi, "lognormal"), qlnorm(v, log(sp$median), sp$sigma))
  capped <- draw_severity(NA, sp$median, sp$sigma, q, sp$xi, cap = 5e6, v = c(0.5, 0.99999))
  expect_equal(capped[2], 5e6)
})

test_that("counts never rise as the multiplier falls (CRN)", {
  u <- runif(5000)
  n1 <- draw_counts(u, 0.5, 1, 1); n2 <- draw_counts(u, 0.5, 1, 0.6); n3 <- draw_counts(u, 0.5, 1, 0.2)
  expect_true(all(n2 <= n1) && all(n3 <= n2))
})

test_that("frequency mean includes the under-reporting factors", {
  crn <- make_crn(reg, cfg, seed = 1, n_years = 200000)
  f <- base_frequencies(reg, cfg)
  for (s in scenario_codes(cfg)) expect_equal(unname(f[s]), param(reg, paste0("FREQ_", s)) * param(reg, paste0("UNDERREPORT_", s)))
  k <- param(reg, "NB_SIZE")
  for (s in scenario_codes(cfg)) {
    n <- draw_counts(crn$U_count[, s], f[s], k)
    se <- sqrt((f[s] + f[s]^2 / k) / length(n))
    expect_lt(abs(mean(n) - f[s]), 3 * se)
  }
})

test_that("CRN simulation at zero spend matches a direct simulation within 5%", {
  crn <- make_crn(reg, cfg, seed = 11, n_years = 200000)
  ale_crn <- sum(vapply(scenario_codes(cfg), function(s) mean(simulate_scenario(s, 1, 1, reg, cfg, crn)), 0))
  set.seed(12)
  sv <- severity_params(reg, cfg); f <- base_frequencies(reg, cfg)
  ale_direct <- sum(vapply(scenario_codes(cfg), function(s) {
    n <- rnbinom(200000, size = param(reg, "NB_SIZE"), mu = f[s])
    sum(draw_severity(sum(n), sv[s, "median"], sv[s, "sigma"], param(reg, "TAIL_SPLICE_Q"),
                      param(reg, "TAIL_XI"), param(reg, "EVENT_CAP"))) / 200000
  }, 0))
  expect_lt(abs(ale_crn / ale_direct - 1), 0.05)
})

test_that("changing one scenario's frequency leaves other scenarios' losses unchanged", {
  crn1 <- make_crn(reg, cfg, seed = 3, n_years = 20000)
  reg2 <- reg; reg2$base[reg2$param_id == "FREQ_RAN"] <- 0.06
  crn2 <- make_crn(reg2, cfg, seed = 3, n_years = 20000)
  for (s in setdiff(scenario_codes(cfg), "RAN"))
    expect_identical(simulate_scenario(s, 1, 1, reg, cfg, crn1), simulate_scenario(s, 1, 1, reg2, cfg, crn2))
  expect_gt(mean(simulate_scenario("RAN", 1, 1, reg2, cfg, crn2)), mean(simulate_scenario("RAN", 1, 1, reg, cfg, crn1)))
})

test_that("common shock: p = 0 is bit-identical and p > 0 raises TVaR95", {
  crn <- make_crn(reg, cfg, seed = 8, n_years = 100000)
  r0 <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn, keep_losses = TRUE)
  reg0 <- reg; reg0$base[reg0$param_id == "DEP_RAN_DB"] <- 0
  expect_identical(simulate_allocation(zero_allocation(cfg), reg0, cfg, crn, keep_losses = TRUE)$losses, r0$losses)
  reg3 <- reg; reg3$base[reg3$param_id == "DEP_RAN_DB"] <- 0.3
  expect_gt(simulate_allocation(zero_allocation(cfg), reg3, cfg, crn)$tvar, r0$tvar)
})

test_that("analytic ALE is within 3 Monte Carlo standard errors of the simulated ALE", {
  crn <- make_crn(reg, cfg)
  lv <- active_levers(cfg)
  for (a in list(zero_allocation(cfg), stats::setNames(rep(5e5, length(lv)), lv), stats::setNames(seq(0.2, 0.8, length.out = length(lv)) * 1e6, lv))) {
    r <- simulate_allocation(a, reg, cfg, crn)
    expect_lt(abs(r$ale - ale_analytic(a, reg, cfg)) / r$se_ale, 3)
  }
})

