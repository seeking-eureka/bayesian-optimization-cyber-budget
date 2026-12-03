test_that("each figure and table function runs on quick-run data", {
  withr::local_envvar(SF_CACHE_DIR = file.path(root, "cache", "quick"))
  need <- c("calibration", "v2", "frontier", "finalists", "efficiency", "robustness", "surrogate_demo", "region",
            "baselines", "ground_truth6", "transfer", "identity", "sensitivity", "v1")
  skip_if_not(has_result(need), "quick cache missing: run Rscript scripts/run_all.R --quick")
  res <- load_all()
  app <- appetite_value(reg, cfg, res$calibration$tvar)
  rf <- robust_frontier_data(res$robustness, app)
  plots <- list(
    plot_response_curves(reg, cfg),
    plot_board_frontier(res$frontier, app, data.frame(spend = rf$budget, lo = rf$p10, hi = rf$p90), res$calibration$tvar),
    plot_allocation_mix(res$frontier, cfg),
    plot_pareto(res$v2, data.frame(method = "Equal split", ale = 0.2, tvar = 4)),
    plot_surrogate_steps(res$surrogate_demo),
    plot_convergence(res$efficiency),
    plot_robust_frontier(rf),
    plot_tornado(res$robustness$tornado),
    plot_lec(res$calibration$lec, res$finalists$lec))
  for (p in plots) { expect_s3_class(p, "ggplot"); expect_no_error(ggplot2::ggplotGrob(p)) }
  expect_s3_class(range_table(res$region, res$finalists$recommended_alloc, cfg), "gt_tbl")
  expect_s3_class(ground_truth_comparison(res$efficiency), "gt_tbl")
  expect_s3_class(gt_house(methods_table_data(res)), "gt_tbl")
  expect_true(all(c("option", "ratcor", "breakeven") %in% names(ratcor_table(res, reg, cfg))))
  expect_gt(count_evaluations(res, reg, cfg), 0)
  expect_true(nchar(verdict_sentence(res$robustness$verdict)) > 50)
  st <- stress_table_data(res, cfg)
  expect_equal(nrow(st), 6)
})

test_that("no V1 or stress point dominates the reported frontier", {
  withr::local_envvar(SF_CACHE_DIR = file.path(root, "cache", "quick"))
  skip_if_not(has_result(c("frontier", "v1", "robustness")), "quick cache missing")
  fr <- load_result("frontier"); v1 <- load_result("v1"); rob <- load_result("robustness")
  pts <- data.table::rbindlist(c(lapply(c(v1$ei, v1$cb, v1$rf), `[[`, "archive"),
                                 lapply(rob$scenarios[c("budget_low", "budget_high")], function(p) data.table::as.data.table(p$best))), fill = TRUE)
  pts <- pts[feasible == TRUE]
  f <- fr$front
  dominated <- vapply(seq_len(nrow(f)), function(i)
    any(pts$spend <= f$spend[i] + 1e-9 & pts$tvar < f$tvar[i] - 1e-9), logical(1))
  expect_false(any(dominated))
})
