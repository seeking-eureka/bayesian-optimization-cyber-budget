# Full pipeline. Usage (from the project root):
#   Rscript scripts/run_all.R            # production results in cache/
#   Rscript scripts/run_all.R --quick    # small runs in cache/quick/
#   Rscript scripts/run_all.R --force    # rebuild even if cached results are fresh
args <- commandArgs(trailingOnly = TRUE)
source("scripts/pipeline.R")
t0 <- proc.time()[["elapsed"]]
log <- run_pipeline(quick = "--quick" %in% args, force = "--force" %in% args)
print(log, row.names = FALSE)
message(sprintf("Total runtime: %.1f minutes", (proc.time()[["elapsed"]] - t0) / 60))
