test_that("repair sums to the budget, respects the cap and is deterministic", {
  lv <- active_levers(cfg)
  set.seed(9)
  for (k in 1:50) {
    w <- stats::setNames(runif(6, 0.01, 1)^3, lv)
    a <- weights_to_allocation(w, 3e6, 0.4)
    expect_equal(sum(a), 3e6)
    expect_true(all(a / 3e6 <= 0.4 + 1e-9))
    expect_identical(a, weights_to_allocation(w, 3e6, 0.4))
  }
  extreme <- weights_to_allocation(stats::setNames(c(1, 0.01, 0.01), c("A", "B", "C")), 1, 0.4)
  expect_equal(unname(extreme), c(0.4, 0.3, 0.3))
  expect_error(weights_to_allocation(c(a = 1, b = 1), 1, 0.4), "Cap too low")
})

test_that("variable budget scales down proportionally only above the maximum", {
  x <- c(a = 3e6, b = 3e6)
  expect_equal(scale_to_budget(x, 5e6), c(a = 2.5e6, b = 2.5e6))
  expect_equal(scale_to_budget(c(a = 1e6), 5e6), c(a = 1e6))
})

test_that("search spaces have the documented bounds", {
  s1 <- build_search_space(active_levers(cfg), "fixed")
  expect_equal(unname(s1$lower), rep(0.01, 6)); expect_equal(unname(s1$upper), rep(1, 6))
  s3 <- build_search_space(active_levers(cfg), "variable", cap = 0.4, budget_max = 5e6)
  expect_equal(unname(s3$upper), rep(2, 6))
})

test_that("pareto front and frontier points behave", {
  a <- data.frame(spend = c(1, 2, 3, 2.5, 4), tvar = c(10, 8, 9, 7, 6))
  f <- pareto_front(a, c("spend", "tvar"))
  expect_equal(f$spend, c(1, 2, 2.5, 4))
})
