test_that("each figure function returns a ggplot on quick-run data", {
  withr::local_envvar(SF_CACHE_DIR = file.path(root, "cache", "quick"))
  skip_if_not(has_result(c("calibration", "v2", "v3", "finalists", "efficiency", "robustness", "surrogate_demo")),
              "quick cache missing: run Rscript scripts/run_all.R --quick")
  app <- param(reg, "ORG_APPETITE_TVAR95")
  v3 <- load_result("v3"); rob <- load_result("robustness"); cal <- load_result("calibration")
  fin <- load_result("finalists")
  expect_s3_class(plot_response_curves(reg, cfg), "ggplot")
  expect_s3_class(plot_board_frontier(v3$frontier, app, robustness_band_data(rob, app), cal$tvar), "ggplot")
  expect_s3_class(plot_allocation_mix(v3$frontier, cfg), "ggplot")
  pts <- data.frame(method = "Equal split", ale = 0.4, tvar = 7)
  expect_s3_class(plot_pareto(load_result("v2"), pts), "ggplot")
  expect_s3_class(plot_surrogate_steps(load_result("surrogate_demo")), "ggplot")
  expect_s3_class(plot_convergence(load_result("efficiency")), "ggplot")
  expect_s3_class(plot_robustness_band(rob, app, v3$frontier), "ggplot")
  expect_s3_class(plot_tornado(rob$tornado), "ggplot")
  expect_s3_class(plot_lec(cal$lec, fin$lec), "ggplot")
  expect_s3_class(allocation_table(fin$recommended_alloc, cfg), "gt_tbl")
  expect_s3_class(ground_truth_comparison(load_result("efficiency"), load_result("ground_truth")), "gt_tbl")
  for (p in list(plot_board_frontier(v3$frontier, app, robustness_band_data(rob, app), cal$tvar),
                 plot_convergence(load_result("efficiency")), plot_tornado(rob$tornado),
                 plot_surrogate_steps(load_result("surrogate_demo")), plot_robustness_band(rob, app, v3$frontier)))
    expect_no_error(ggplot2::ggplotGrob(p))
})
