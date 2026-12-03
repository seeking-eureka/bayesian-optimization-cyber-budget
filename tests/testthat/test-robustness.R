test_that("apply_draw changes only the drawn rows and keeps the register valid", {
  set.seed(4)
  d <- draw_parameters(reg, 1)[1, ]
  r2 <- apply_draw(reg, d)
  expect_true(all(reg$param_id[reg$base != r2$base] %in% names(d)))
  expect_silent(validate_register(r2))
})

test_that("shrink changes only weak or gap control effects", {
  r2 <- shrink_associational(reg, 0.5)
  tgt <- reg$block == "control_effect" & reg$evidence_grade %in% c("weak", "gap")
  expect_equal(r2$base[tgt], reg$base[tgt] * 0.5)
  expect_equal(r2[!tgt, ], reg[!tgt, ])
})

test_that("widen changes only weak, expert and gap ranges, within valid limits", {
  r2 <- widen_weak_evidence(reg, 1.5)
  tgt <- reg$evidence_grade %in% c("weak", "expert", "gap") & reg$uncertainty_dist != "fixed"
  expect_equal(r2[!tgt, ], reg[!tgt, ])
  expect_equal(r2$base, reg$base)
  expect_true(all(r2$low[tgt] <= reg$low[tgt] + 1e-12 & r2$high[tgt] >= reg$high[tgt] - 1e-12))
  sh <- r2$unit %in% share_units
  expect_true(all(r2$low[sh] >= 0 & r2$high[sh] <= 1))
  expect_lt(r2$high[r2$param_id == "TAIL_XI"], 1)
  expect_silent(validate_register(r2))
})

test_that("Wilson interval and verdict rules", {
  ci <- wilson_interval(18, 20)
  expect_true(ci[["lower"]] < 0.9 && ci[["upper"]] > 0.9 && ci[["lower"]] > 0.6)
  mk <- function(a, b) rbind(data.frame(candidate = "A", regret_tvar = a), data.frame(candidate = "Equal split", regret_tvar = b))
  n <- 200
  expect_equal(robustness_verdict(mk(c(rep(0.01, 190), rep(0.2, 10)), c(rep(0.01, 100), rep(0.2, 100))), "A", cfg)$verdict, "stable")
  expect_equal(robustness_verdict(mk(c(rep(0.01, 190), rep(0.2, 10)), c(rep(0.01, 185), rep(0.2, 15))), "A", cfg)$verdict,
               "flat objective: the split matters little")
  expect_equal(robustness_verdict(mk(c(rep(0.01, 120), rep(0.2, 80)), rep(0.2, n)), "A", cfg)$verdict, "conditional")
  expect_equal(robustness_verdict(mk(c(rep(0.01, 60), rep(0.2, 140)), rep(0.2, n)), "A", cfg)$verdict, "fragile")
})

test_that("regret is never negative and normalized regret uses the achievable reduction", {
  res <- data.frame(draw = 1, candidate = c("Draw optimum (TVaR95)", "Draw optimum (ALE)", "A", "B", "Zero spend"),
                    ale = c(1, 0.9, 1.1, 0.95, 2), tvar = c(5, 5.2, 5.5, 4.8, 10), tcor = 0, spend = 3)
  rt <- regret_table(res, c("A", "B"))
  expect_true(all(rt$regret_tvar >= 0) && all(rt$regret_ale >= 0))
  expect_equal(rt$regret_tvar[rt$candidate == "B"], 0)
  expect_equal(rt$norm_tvar[rt$candidate == "A"], (5.5 - 4.8) / (10 - 4.8))
  expect_true(all(rt$optimizer_beaten))
})

test_that("risk pricing and insurance helpers", {
  expect_equal(ratcor(1, 3, 10, 0.1), 1 + 3 + 0.9)
  k <- breakeven_k(list(ale = 1, tvar = 10), list(ale = 0.5, spend = 1, tvar = 5))
  expect_equal(ratcor(1, 0, 10, k), ratcor(0.5, 1, 5, k))
  expect_true(is.na(breakeven_k(list(ale = 1, tvar = 10), list(ale = 0.5, spend = 1, tvar = 10))))
  losses <- c(0, 0, 1e6, 8e6, 3e7)
  expect_equal(insurance_recovery(losses, 5e6, 1e7), c(0, 0, 0, 3e6, 1e7))
  sl <- solve_limit(losses, 5e6, 1e6, 2, 1e8)
  expect_equal(2 * mean(insurance_recovery(losses, 5e6, sl$limit)), 1e6, tolerance = 1e-3)
})
