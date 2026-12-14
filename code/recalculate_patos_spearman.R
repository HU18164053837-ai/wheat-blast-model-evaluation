#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript recalculate_patos_spearman.R <frozen_features_csv> <record_txt>")
}

input_csv <- normalizePath(args[[1]], mustWork = TRUE)
record_txt <- args[[2]]

dat <- read.csv(input_csv, check.names = FALSE)
patos <- dat[dat$location == "Patos de Minas", , drop = FALSE]

heading_doy <- as.integer(format(as.Date(patos$heading_date), "%j"))
incidence <- patos$inc_mean
complete <- complete.cases(heading_doy, incidence)

if (nrow(patos) != 103L) stop("Expected 103 Patos de Minas observations.")
if (sum(complete) != 103L) stop("Unexpected missing values in the two analysis variables.")

test <- suppressWarnings(cor.test(
  heading_doy[complete], incidence[complete],
  method = "spearman", exact = FALSE
))
rho <- unname(test$estimate)

record <- c(
  "Spearman correlation verification",
  paste0("Source: ", basename(input_csv)),
  "Location filter: Patos de Minas",
  paste0("Total Patos observations: ", nrow(patos)),
  paste0("Complete observations: ", sum(complete)),
  paste0("Missing heading day: ", sum(is.na(heading_doy))),
  paste0("Missing head blast incidence: ", sum(is.na(incidence))),
  "Variable 1: heading day of year derived from heading_date",
  "Variable 2: original continuous head blast incidence (inc_mean)",
  "Method: Spearman rank correlation; exact = FALSE",
  sprintf("Unrounded rho: %.15f", rho),
  sprintf("Rounded rho (3 decimals): %.3f", rho),
  sprintf("Two-sided p-value: %.15g", test$p.value)
)

writeLines(record, record_txt, useBytes = TRUE)
cat(paste(record, collapse = "\n"), "\n")
