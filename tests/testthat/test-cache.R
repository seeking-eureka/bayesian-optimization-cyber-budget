test_that("results round-trip and stale detection works", {
  withr::local_options(sf.cache_dir = withr::local_tempdir())
  withr::local_envvar(SF_CACHE_DIR = "")
  expect_null(load_result("x"))
  expect_false(has_result("x"))
  expect_true(result_is_stale("x", reg, cfg))
  save_result(list(a = 1), "x", reg, cfg)
  expect_true(has_result("x"))
  expect_equal(load_result("x"), list(a = 1))
  expect_false(result_is_stale("x", reg, cfg))
  cfg2 <- cfg; cfg2$simulation$n_years <- 1
  expect_true(result_is_stale("x", reg, cfg2))
  reg2 <- reg; reg2$base[1] <- reg2$base[1] + 1
  expect_true(result_is_stale("x", reg2, cfg))
  expect_true(all(c("reg_md5", "cfg_md5", "created", "packages") %in% names(load_result("x", meta = TRUE)$meta)))
})
