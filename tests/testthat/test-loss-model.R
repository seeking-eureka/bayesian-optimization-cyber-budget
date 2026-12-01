sp <- list(median = 1e6, sigma = 1.8, q = 0.95, xi = 0.5)

test_that("severity is continuous at the splice, monotone, capped, lognormal option", {
  q <- sp$q
  lo <- severity_quantile(q - 1e-9, sp$median, sp$sigma, q, sp$xi)
  hi <- severity_quantile(q + 1e-9, sp$median, sp$sigma, q, sp$xi)
  expect_lt(abs(hi - lo) / lo, 1e-6)
  # density continuity: slope of the quantile function matches on both sides
  h <- 1e-7
  s_lo <- (severity_quantile(q, sp$median, sp$sigma, q, sp$xi) - severity_quantile(q - h, sp$median, sp$sigma, q, sp$xi)) / h
  s_hi <- (severity_quantile(q + h, sp$median, sp$sigma, q, sp$xi) - severity_quantile(q, sp$median, sp$sigma, q, sp$xi)) / h
  expect_lt(abs(s_hi - s_lo) / s_lo, 1e-3)
  v <- seq(0.001, 0.999, length.out = 500)
  x <- severity_quantile(v, sp$median, sp$sigma, q, sp$xi)
  expect_true(all(diff(x) > 0))
  expect_equal(severity_quantile(v, sp$median, sp$sigma, q, sp$xi, "lognormal"), qlnorm(v, log(sp$median), sp$sigma))
  far <- 1 - 1e-7  # GPD (power law) eventually dominates the lognormal; not at moderate quantiles when sigma is large
  expect_true(all(severity_quantile(far, sp$median, sp$sigma, q, sp$xi) > qlnorm(far, log(sp$median), sp$sigma)))
  capped <- draw_severity(NA, sp$median, sp$sigma, q, sp$xi, cap = 5e6, v = c(0.5, 0.99999))
  expect_equal(capped[2], 5e6)
})

test_that("counts never rise as the multiplier falls (CRN)", {
  u <- runif(5000)
  n1 <- draw_counts(u, 0.5, 1, 1); n2 <- draw_counts(u, 0.5, 1, 0.6); n3 <- draw_counts(u, 0.5, 1, 0.2)
  expect_true(all(n2 <= n1) && all(n3 <= n2))
})

test_that("frequency mean includes the ransomware adjustment", {
  crn <- make_crn(reg, cfg, seed = 1, n_years = 200000)
  f <- base_frequencies(reg, cfg)
  expect_equal(unname(f["RAN"]), param(reg, "FREQ_RAN") * param(reg, "UNDERREPORT_RAN"))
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
  reg2 <- reg; reg2$base[reg2$param_id == "UNDERREPORT_RAN"] <- 8
  crn2 <- make_crn(reg2, cfg, seed = 3, n_years = 20000)
  for (s in setdiff(scenario_codes(cfg), "RAN"))
    expect_identical(simulate_scenario(s, 1, 1, reg, cfg, crn1), simulate_scenario(s, 1, 1, reg2, cfg, crn2))
  expect_gt(mean(simulate_scenario("RAN", 1, 1, reg2, cfg, crn2)), mean(simulate_scenario("RAN", 1, 1, reg, cfg, crn1)))
})
