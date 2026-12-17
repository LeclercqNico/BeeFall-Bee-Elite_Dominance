###############################################################################
# 00 - Configuration
# Goal:   paths, shared settings and helper functions
# Author: Nicolas Leclercq
###############################################################################

library(here)
library(dplyr)
library(stringr)

# 1. Folders ------------------------------------------------------------------
DATA_ROOT <- here("data")
raw_root  <- file.path(DATA_ROOT, "01_raw")              # files as downloaded
std_root  <- file.path(DATA_ROOT, "02_standardized")     # Darwin Core parquet, one folder per source and release
reg_dir   <- file.path(DATA_ROOT, "10_registries")       # one table per type of information
ART_DIR   <- file.path(DATA_ROOT, "Article1_Dominance")  # article inputs, tables and figures
shp_dir   <- file.path(DATA_ROOT, "Shapefiles")          # spatial layers
dir.create(reg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(shp_dir, recursive = TRUE, showWarnings = FALSE)

# All standardised files, read as one dataset
F_PARQUET <- std_root

# 2. Study period -------------------------------------------------------------
YR_MIN <- 1950L
YR_MAX <- 2025L   # last complete year of the study

# 3. Reference set (taxonomy and checklists) ----------------------------------
# Available once 01_Checklist_Reference.R has been run
ref_file <- file.path(DATA_ROOT, "00_ref", "CURRENT.txt")
if (file.exists(ref_file)) {
  REF_VER <- readLines(ref_file)[1]
  ref_dir <- file.path(DATA_ROOT, "00_ref", REF_VER)
}

# Load one object of the reference set:
#   tax       accepted names and synonyms
#   name_lut  written name -> accepted taxon
#   main_key  accepted name x country
#   isl_key   accepted name x island
#   chk_main  country checklist
#   isr       decisions on island checklist names
#   cont_lut  country -> continent
#   eu_lut    province -> in Europe or not
ref <- function(x) readRDS(file.path(ref_dir, paste0(x, ".rds")))

# 4. Helpers ------------------------------------------------------------------
# Stop if a condition is not met
ck <- function(ok, msg) {
  if (!isTRUE(ok)) stop("CHECK FAILED: ", msg, call. = FALSE)
  cat(sprintf("  [ok]   %s\n", msg))
}

# Report a number of cases without stopping
wn <- function(n, msg) cat(sprintf("  [%s] %s: %d\n", if (n == 0) "ok" else "WARN", msg, n))

# Columns holding the scientific name and the date of a record
NAME_COLS <- c("scientificName", "species", "genus", "specificEpithet",
               "acceptedScientificName", "scientificNameAuthorship")
DATE_COLS <- c("eventDate", "verbatimEventDate", "year", "month", "day")

# One key per combination of values (empty text and NA are equivalent)
make_key <- function(...) {
  parts <- lapply(list(...), function(v) coalesce(na_if(str_squish(as.character(v)), ""), ""))
  do.call(paste, c(parts, sep = "\t"))
}
