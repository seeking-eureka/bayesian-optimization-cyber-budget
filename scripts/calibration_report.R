# Zero-spend calibration check (Option D). Usage: Rscript scripts/calibration_report.R
source("scripts/pipeline.R")
ps <- pipeline_settings(cfg)
cal <- step_calibration(reg, ps$cfg, ps)
cat(sprintf("Simulated years: %s\n", format(cal$n_years, big.mark = ",")))
cat(sprintf("Zero-spend ALE: %s (se %s)\n", fmt_value(cal$ale, "USD"), fmt_value(cal$se_ale, "USD")))
cat(sprintf("Zero-spend TVaR95: %s (se %s); appetite %s\n", fmt_value(cal$tvar, "USD"),
            fmt_value(cal$se_tvar, "USD"), fmt_value(cal$appetite, "USD")))
cat(sprintf("P95 %s, P99 %s; share of years with a loss %.1f%%\n", fmt_value(cal$p95, "USD"),
            fmt_value(cal$p99, "USD"), 100 * cal$share_loss_years))
print(round(cal$by_scenario / 1e6, 3))
if (cal$tvar <= cal$appetite) message("STOP S1: zero-spend TVaR95 is not above the appetite.")
