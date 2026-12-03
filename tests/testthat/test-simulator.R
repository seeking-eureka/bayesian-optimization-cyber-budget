crn_t <- make_crn(reg, cfg, seed = 5, n_years = 50000)
levers <- active_levers(cfg)

test_that("zero spend matches the baseline and output structure is complete", {
  r <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn_t, keep_losses = TRUE)
  direct <- rowSums(vapply(scenario_codes(cfg), function(s) simulate_scenario(s, 1, 1, reg, cfg, crn_t), numeric(50000)))
  expect_identical(r$losses, direct)
  expect_true(all(c("ale", "tvar", "p95", "p99", "spend", "tcor", "by_scenario", "se_ale", "se_tvar", "runtime_sec") %in% names(r)))
  expect_equal(r$tcor, r$ale + r$spend)
  expect_gte(r$tvar, r$p95)
})

test_that("each scenario is affected only by its own levers", {
  z <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn_t)
  em <- effect_map(reg, cfg)
  for (lv in levers) {
    r <- simulate_allocation(stats::setNames(1e6, lv), reg, cfg, crn_t)
    changed <- names(r$by_scenario)[r$by_scenario != z$by_scenario]
    expect_true(all(changed %in% em$scenario[em$lever == lv]), info = lv)
  }
})

test_that("excluded levers have no effect in the main model", {
  z <- simulate_allocation(zero_allocation(cfg), reg, cfg, crn_t)
  r <- simulate_allocation(c(TRAIN = 1e6), reg, cfg, crn_t)
  expect_equal(r$ale, z$ale)
  expect_equal(r$spend, 0)
})

test_that("CRN guard rejects a register with different frequencies", {
  reg2 <- reg; reg2$base[reg2$param_id == "FREQ_BEC"] <- 0.05
  expect_error(simulate_allocation(zero_allocation(cfg), reg2, cfg, crn_t), "rebuild")
})

test_that("runtime at production size is 0.5 seconds or less", {
  crn_p <- make_crn(reg, cfg)
  eq <- stats::setNames(rep(3e6 / length(levers), length(levers)), levers)
  tm <- median(replicate(5, simulate_allocation(eq, reg, cfg, crn_p)$runtime_sec))
  expect_lte(tm, 0.5)
})
