test_that("weight repair (comparison methods) sums to the budget, respects the cap and is deterministic", {
  lv <- active_levers(cfg)
  set.seed(9)
  for (k in 1:50) {
    w <- stats::setNames(runif(length(lv), 0.01, 1)^3, lv)
    a <- weights_to_allocation(w, 3e6, 0.4)
    expect_equal(sum(a), 3e6)
    expect_true(all(a / 3e6 <= 0.4 + 1e-9))
    expect_identical(a, weights_to_allocation(w, 3e6, 0.4))
  }
  expect_error(weights_to_allocation(c(a = 1, b = 1), 1, 0.4), "Cap too low")
})

test_that("stick-breaking maps the cube onto the simplex and inverts exactly", {
  set.seed(2)
  for (k in 1:50) {
    z <- runif(5)
    s <- stick_break(z)
    expect_equal(sum(s), 1); expect_true(all(s >= 0))
    expect_equal(stick_unbreak(s), z, tolerance = 1e-10)
  }
  # uniform cube points give uniform simplex points: each share has mean 1/K
  m <- colMeans(t(replicate(20000, stick_break(runif(5)))))
  expect_true(all(abs(m - 1 / 6) < 0.01))
})

test_that("cap feasibility and the search-space bounds", {
  expect_equal(cap_excess(c(a = 0.5, b = 0.5), 0.4), 0.1)
  expect_equal(cap_excess(c(a = 0.3, b = 0.7) * 0, 0.4), 0)
  K <- length(active_levers(cfg))
  s1 <- build_search_space(active_levers(cfg), "fixed")
  expect_equal(length(s1$ids()), K - 1)
  expect_equal(unname(s1$upper), rep(1, K - 1))
  s3 <- build_search_space(active_levers(cfg), "variable", cap = 0.4, budget_max = 5e6)
  expect_equal(unname(s3$upper), rep(2, K))
  expect_equal(scale_to_budget(c(a = 3e6, b = 3e6), 5e6), c(a = 2.5e6, b = 2.5e6))
})

test_that("pareto front, knee rule and grid size", {
  a <- data.frame(spend = c(1, 2, 3, 2.5, 4), tvar = c(10, 8, 9, 7, 6))
  expect_equal(pareto_front(a, c("spend", "tvar"))$spend, c(1, 2, 2.5, 4))
  fb <- data.frame(budget = c(0, 1, 2, 3), tvar = c(10, 6, 5, 4.5))
  expect_equal(knee_by_rate(fb, 2)$budget, 1)
  expect_true(is.na(knee_by_rate(fb, 0.1)$budget))
  expect_equal(nrow(share_grid(6, 0.05, 0.4)), 27237)
  expect_equal(nrow(share_grid(3, 0.01, 0.4)), 231)
})
