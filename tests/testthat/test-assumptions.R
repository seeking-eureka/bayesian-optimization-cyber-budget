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
