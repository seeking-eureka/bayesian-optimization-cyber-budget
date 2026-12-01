# Run all tests from the project root: Rscript tests/testthat.R
setwd(normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "..")))
source("R/_setup.R")
root <- getwd()
testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
