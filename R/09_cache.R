# Result cache: the pipeline writes results here; the pages only read them.

#' Directory holding cached results.
#' `SF_CACHE_DIR` overrides the default, so pages can be rendered from quick-run output.
#' @return path to the cache directory
cache_dir <- function() {
  d <- Sys.getenv("SF_CACHE_DIR", "")
  if (nzchar(d)) d else getOption("sf.cache_dir", "cache")
}

#' Path of one cached result.
#' @param name result name, e.g. "v1"
#' @return file path ending in .rds
cache_path <- function(name) file.path(cache_dir(), paste0(name, ".rds"))

#' Hashes that identify the inputs a result was built from.
#' @param reg assumptions register (data frame)
#' @param cfg study configuration (list)
#' @return list of MD5 hashes
input_hashes <- function(reg, cfg) {
  list(reg_md5 = digest::digest(reg, algo = "md5"),
       cfg_md5 = digest::digest(cfg, algo = "md5"))
}

#' Save a result with its provenance.
#' @param value object to store
#' @param name result name
#' @param reg,cfg inputs the result was built from
#' @param runtime_sec optional wall-clock runtime
#' @return the file path, invisibly
save_result <- function(value, name, reg, cfg, runtime_sec = NA_real_) {
  dir.create(cache_dir(), showWarnings = FALSE, recursive = TRUE)
  pkgs <- c("mlr3mbo", "bbotk", "paradox", "mlr3learners", "DiceKriging", "ranger")
  meta <- c(input_hashes(reg, cfg), list(
    created = Sys.time(), runtime_sec = runtime_sec,
    packages = vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                                  error = function(e) NA_character_), "")))
  path <- cache_path(name)
  saveRDS(list(value = value, meta = meta), path)
  invisible(path)
}

#' Load a cached result.
#' @param name result name
#' @param meta return the provenance record as well
#' @return the stored value, or NULL if the result is missing
load_result <- function(name, meta = FALSE) {
  path <- cache_path(name)
  if (!file.exists(path)) return(NULL)
  obj <- readRDS(path)
  if (meta) obj else obj$value
}

#' Does a cached result exist?
#' @param name result name (or vector of names, all of which must exist)
#' @return logical scalar
has_result <- function(name) all(file.exists(vapply(name, cache_path, "")))

#' Is a cached result missing or built from different inputs?
#' @param name result name
#' @param reg,cfg current inputs
#' @return TRUE if the result should be rebuilt
result_is_stale <- function(name, reg, cfg) {
  obj <- load_result(name, meta = TRUE)
  if (is.null(obj)) return(TRUE)
  h <- input_hashes(reg, cfg)
  !identical(obj$meta$reg_md5, h$reg_md5) || !identical(obj$meta$cfg_md5, h$cfg_md5)
}
