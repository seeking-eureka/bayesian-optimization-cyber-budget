test_that("register loads and validates", {
  expect_true(all(register_cols %in% names(reg)))
  expect_equal(nrow(validate_register(reg, file.path(root, "references.bib"))), 0)
})

test_that("param() rejects unknown IDs", {
  expect_error(param(reg, "NOT_AN_ID"), "Unknown parameter")
  expect_equal(param(reg, "BUDGET_TOTAL"), 3e6)
})

test_that("draws stay within ranges", {
  set.seed(1)
  d <- draw_parameters(reg, 200)
  r <- reg[match(colnames(d), reg$param_id), ]
  expect_true(all(sweep(d, 2, r$low) >= -1e-12))
  expect_true(all(sweep(d, 2, r$high) <= 1e-12))
})

test_that("validator rejects an under-reporting factor on an insurance-based rate", {
  r2 <- reg; r2$base[r2$param_id == "UNDERREPORT_RAN"] <- 5.29; r2$high[r2$param_id == "UNDERREPORT_RAN"] <- 8
  expect_error(validate_register(r2), "insurance-based")
  expect_true(all(reg$freq_basis[grepl("^FREQ_", reg$param_id)] %in% freq_bases))
})

test_that("appetite rule", {
  expect_equal(appetite_value(reg, cfg), param(reg, "ORG_APPETITE_TVAR95"))
  c2 <- cfg; c2$appetite$rule <- "ratio"
  expect_equal(appetite_value(reg, c2, 8e6), cfg$appetite$ratio * 8e6)
})

