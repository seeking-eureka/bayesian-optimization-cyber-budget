# Package lists. Versions are pinned in renv.lock (renv::snapshot()).

# Needed to render the pages.
core_packages <- c("yaml", "knitr", "digest", "ggplot2", "gt", "data.table")

# Needed to run the optimization pipeline.
full_packages <- c(
  "mlr3", "mlr3mbo", "bbotk", "paradox", "mlr3learners",
  "DiceKriging", "ranger", "lhs", "emoa", "nloptr",
  "data.table", "ggplot2", "gt", "digest"
)

#' Stop with a clear message if any package is missing.
#' @param pkgs character vector of package names
#' @return TRUE, invisibly
check_packages <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Missing packages: ", paste(missing, collapse = ", "),
         ". Install them or run renv::restore().", call. = FALSE)
  }
  invisible(TRUE)
}

#' Are all packages installed?
#' @param pkgs character vector of package names
#' @return logical scalar
has_packages <- function(pkgs) all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))
