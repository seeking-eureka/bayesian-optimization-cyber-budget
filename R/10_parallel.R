# Parallel map over runs. Uses a socket cluster (set by the pipeline in the
# "sf.cluster" option) because forked workers can crash in BLAS on macOS.
# Every run seeds itself, so results do not depend on the number of workers.

#' Map a function over a list, in parallel when a cluster is registered.
#' @param X list or vector
#' @param f function of one element
#' @return list of results
par_map <- function(X, f) {
  cl <- getOption("sf.cluster")
  if (is.null(cl) || length(X) < 2) return(lapply(X, f))
  parallel::parLapplyLB(cl, X, f)
}

#' Start a socket cluster whose workers source the project setup.
#' @param n number of workers
#' @param cd cache directory for the workers
#' @return cluster object (also stored in the "sf.cluster" option)
start_cluster <- function(n, cd = cache_dir()) {
  cl <- parallel::makePSOCKcluster(n)
  root <- getwd()
  parallel::clusterCall(cl, function(root, cd) {
    setwd(root)
    suppressMessages(source("R/_setup.R"))
    data.table::setDTthreads(1)
    options(sf.cache_dir = cd)
    invisible(TRUE)
  }, root, cd)
  options(sf.cluster = cl)
  cl
}

#' Stop the registered cluster.
#' @return NULL, invisibly
stop_cluster <- function() {
  cl <- getOption("sf.cluster")
  if (!is.null(cl)) parallel::stopCluster(cl)
  options(sf.cluster = NULL)
  invisible(NULL)
}
