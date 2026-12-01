test_that("apply_draw changes only the drawn rows and keeps the register valid", {
  set.seed(4)
  d <- draw_parameters(reg, 1)[1, ]
  r2 <- apply_draw(reg, d)
  changed <- reg$param_id[reg$base != r2$base]
  expect_true(all(changed %in% names(d)))
  expect_silent(validate_register(r2))
})

test_that("shrink changes only weak or gap control effects", {
  r2 <- shrink_associational(reg, 0.5)
  tgt <- reg$block == "control_effect" & reg$evidence_grade %in% c("weak", "gap")
  expect_equal(r2$base[tgt], reg$base[tgt] * 0.5)
  expect_equal(r2[!tgt, ], reg[!tgt, ])
  expect_equal(nrow(validate_register(r2)), nrow(validate_register(reg)))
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

test_that("verdict thresholds", {
  mk <- function(x) data.frame(candidate = "A", regret_ale = x)
  expect_equal(robustness_verdict(mk(c(rep(0.01, 8), 0.2, 0.2)), "A")$verdict, "stable")
  expect_equal(robustness_verdict(mk(c(rep(0.01, 6), rep(0.2, 4))), "A")$verdict, "conditional")
  expect_equal(robustness_verdict(mk(c(rep(0.01, 4), rep(0.2, 6))), "A")$verdict, "fragile")
})

test_that("regret is zero for the best candidate in each draw", {
  res <- data.frame(draw = c(1, 1, 1), candidate = c("V1 re-optimized", "A", "B"),
                    ale = c(1, 1.1, 0.9), tvar = 1, tcor = c(4, 4.1, 3.9), spend = 3)
  rt <- regret_table(res, c("A", "B"))
  expect_equal(rt$regret_ale[rt$candidate == "B"], 0)
  expect_equal(rt$regret_ale[rt$candidate == "A"], 0.2 / 0.9)
})
