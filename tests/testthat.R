# Run from the repo root: Rscript tests/testthat.R
library(testthat)
library(ggplot2)
source("R/functions.R")
test_dir("tests/testthat", env = globalenv(), stop_on_failure = TRUE)
