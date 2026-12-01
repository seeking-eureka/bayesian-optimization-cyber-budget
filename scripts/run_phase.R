# Rebuild one or more pipeline steps. Usage:
#   Rscript scripts/run_phase.R v1 finalists [--quick]
args <- commandArgs(trailingOnly = TRUE)
source("scripts/pipeline.R")
steps <- setdiff(args, "--quick")
unknown <- setdiff(steps, names(pipeline_steps))
if (length(unknown)) stop("Unknown step(s): ", paste(unknown, collapse = ", "),
                          ". Steps: ", paste(names(pipeline_steps), collapse = ", "))
ps <- pipeline_settings(cfg, "--quick" %in% args)
start_cluster(ps$cores, cache_dir())
on.exit(stop_cluster())
for (s in steps) {
  t0 <- proc.time()[["elapsed"]]
  val <- pipeline_steps[[s]](reg, ps$cfg, ps)
  save_result(val, s, reg, ps$cfg, runtime_sec = proc.time()[["elapsed"]] - t0)
  message(sprintf("[%s] done in %.1f s", s, proc.time()[["elapsed"]] - t0))
}
