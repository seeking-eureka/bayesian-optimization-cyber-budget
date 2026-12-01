# Shared setup sourced by every page and script.
# Loads packages, sources study functions, reads config and the assumptions register.

source("R/00_packages.R")
check_packages(core_packages)
suppressPackageStartupMessages({
  library(ggplot2)
  if (has_packages(full_packages)) {
    library(mlr3)
    library(mlr3mbo)
    library(bbotk)
    library(paradox)
    library(mlr3learners)
  }
})

for (f in sort(list.files("R", pattern = "^[0-9].*\\.R$", full.names = TRUE))) {
  if (!grepl("00_packages", f)) source(f)
}

cfg <- yaml::read_yaml("config/study.yml")
reg <- read_register("data/assumptions_register.csv")
reg_check <- validate_register(reg, bib_path = "references.bib")
set.seed(cfg$study$seed)
