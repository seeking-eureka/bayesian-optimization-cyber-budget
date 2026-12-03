# Re-score the V1 recommendation in the cached robustness draws after the recommendation
# changes, and rebuild everything in the robustness result that depends on it.
# The draw optima and other candidates do not depend on the recommendation, so the
# result is identical to rerunning the robustness step. Usage: Rscript scripts/patch_robustness.R
source("scripts/pipeline.R")
ps <- pipeline_settings(cfg, "--quick" %in% commandArgs(trailingOnly = TRUE))
start_cluster(ps$cores, cache_dir()); on.exit(stop_cluster())
cfg <- ps$cfg
t0 <- proc.time()[["elapsed"]]
rob <- load_result("robustness"); fin <- load_result("finalists")
rec <- fin$recommended_alloc; rb <- cfg$robustness
rob$candidates[["V1 recommendation"]] <- rec
rob$main <- rescore_candidate(rob$main, reg, cfg, "V1 recommendation", rec)
rob$widen <- rescore_candidate(rob$widen, widen_weak_evidence(reg, rb$widen_factor), cfg, "V1 recommendation", rec)
rob$regret <- regret_table(rob$main$results, rob$fixed)
rob$regret_widen <- regret_table(rob$widen$results, rob$fixed)
rob$verdict <- robustness_verdict(rob$regret, "V1 recommendation", cfg, "regret_tvar")
rob$verdict_ale <- robustness_verdict(rob$regret, "V1 recommendation", cfg, "regret_ale")
rob$verdict_widen <- robustness_verdict(rob$regret_widen, "V1 recommendation", cfg, "regret_tvar")
crn <- make_crn(reg, cfg)
reg_s <- shrink_associational(reg, rb$shrink_associational)
reg_d <- reg; reg_d$base[reg_d$param_id == "DEP_RAN_DB"] <- rb$dep_stress
rob$rec_under <- list(
  shrink = simulate_allocation(rec, reg_s, cfg, crn)[c("ale", "tvar")],
  lognormal = simulate_allocation(rec, reg, cfg, crn, tail_model = "lognormal")[c("ale", "tvar")],
  dependence = simulate_allocation(rec, reg_d, cfg, crn)[c("ale", "tvar")])
rob$top2_base <- names(sort(rec, decreasing = TRUE))[1:2]
grp <- list(Frequency = reg$param_id[reg$block == "frequency"], Severity = reg$param_id[reg$block == "severity"],
            `Control effects` = reg$param_id[reg$block %in% c("control_effect", "control_cost", "control_baseline", "interaction")])
rob$evppi <- evppi_by_group(rob$main, rob$fixed, grp)
rob$tornado <- tornado_swings(reg, cfg, rec)
old <- load_result("robustness", meta = TRUE)$meta$runtime_sec
save_result(rob, "robustness", reg, cfg, runtime_sec = old + proc.time()[["elapsed"]] - t0)
message(sprintf("[robustness patch] done in %.1f s", proc.time()[["elapsed"]] - t0))
