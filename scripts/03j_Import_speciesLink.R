###############################################################################
# 03j - Import speciesLink
# Goal:   speciesLink records in the common format
# Author: Nicolas Leclercq
#
# Source: speciesLink network, downloads of 17 November 2026
#         https://specieslink.net/search/download/20261117124014-4459578-1
#         https://specieslink.net/search/download/20261117123959-1961161-1
#         https://specieslink.net/search/download/20261117123945-9332981-1
#         https://specieslink.net/search/download/20261117123927-6807637-1
#         https://specieslink.net/search/download/20261117123909-7938209-1
#         https://specieslink.net/search/download/20261117123845-0695394-1
# Input:  data/01_raw/speciesLink/*.xlsx
# Output: data/02_standardized/source=speciesLink/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Files --------------------------------------------------------------------
keep     <- get_cols()
map_from <- c("basisofrecord", "stateprovince", "institutioncode", "catalognumber", "scientificname",
              "scientificnameauthor", "yearcollected", "monthcollected", "daycollected", "collector",
              "verbatimlatitude", "verbatimlongitude", "longitude", "latitude", "coordinateprecision",
              "individualcount")
map_to   <- c("basisOfRecord", "stateProvince", "institutionCode", "catalogNumber", "scientificName",
              "scientificNameAuthorship", "year", "month", "day", "recordedBy",
              "verbatimLatitude", "verbatimLongitude", "decimalLongitude", "decimalLatitude",
              "coordinateUncertaintyInMeters", "individualCount")
rl    <- get_release("speciesLink", default = "v1")
files <- list.files(rl$dir, pattern = "\\.xlsx$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
files <- files[!str_detect(basename(files), "^~\\$")]
if (length(files) == 0)
  stop("No .xlsx file in ", rl$dir, ". Files found there: ",
       paste(head(list.files(rl$dir, recursive = TRUE), 10), collapse = ", "), call. = FALSE)
cat("  files found:", paste(basename(files), collapse = ", "), "\n")
start_release("speciesLink", rl$rel)

# 2. Reading function ---------------------------------------------------------
wanted <- unique(c(map_from, keep))
read_xl <- function(f) {
  sh <- readxl::excel_sheets(f)
  if (length(sh) > 1) cat("  WARNING: the file has", length(sh), "sheets, only the first one is read:", sh[1], "\n")
  hdr <- names(readxl::read_excel(f, sheet = 1, n_max = 0))
  idx <- match(tolower(hdr), tolower(wanted))
  cat(sprintf("  columns in the file: %d | read: %d\n", length(hdr), sum(!is.na(idx))))
  skipped <- hdr[is.na(idx)]
  if (length(skipped) > 0)
    cat("  not read:", paste(head(skipped, 25), collapse = ", "), if (length(skipped) > 25) paste0(", ... (", length(skipped), " in total)"), "\n")
  if (all(is.na(idx))) stop("No wanted column found in ", basename(f), call. = FALSE)
  raw <- readxl::read_excel(f, sheet = 1, col_types = if_else(is.na(idx), "skip", "text"), na = c("", "NA"))
  names(raw) <- wanted[idx[!is.na(idx)]]
  raw
}

# 3. Read and save ------------------------------------------------------------
# Records repeated between files are written once
z <- function(x) coalesce(x, "")
seen_id <- character()
seen_ct <- character()
n_copy  <- 0; n_same_id <- 0

for (f in files) {
  cat("\n---", basename(f), "---\n")
  raw <- read_xl(f)
  raw$specificEpithet <- blank(raw$species)
  raw$species <- NA_character_
  out <- to_std(raw, keep, map_from, map_to, source = "speciesLink") %>% mutate(dataSource = "speciesLink")

  ct   <- paste(out$rec_id, z(out$scientificName), z(out$decimalLatitude), z(out$decimalLongitude),
                z(out$year), z(out$month), z(out$day), z(out$recordedBy), z(out$locality), sep = "|")
  is_copy <- ct %in% seen_ct
  is_same <- out$rec_id %in% seen_id & !is_copy
  seen_id <- c(seen_id, out$rec_id)
  seen_ct <- c(seen_ct, ct)
  out$rec_id[is_same] <- ct[is_same]
  cat(sprintf("  copies of a record of an earlier file (removed): %s | same identifier, other content (kept): %s\n",
              format(sum(is_copy), big.mark = ","), format(sum(is_same), big.mark = ",")))
  n_copy <- n_copy + sum(is_copy); n_same_id <- n_same_id + sum(is_same)
  out <- out[!is_copy, ]
  write_std(out, "speciesLink", rl$rel, part = sub("\\.xlsx$", "", basename(f), ignore.case = TRUE))
}

cat(sprintf("\nTotal: %s copies removed, %s records with a reused identifier kept\n",
            format(n_copy, big.mark = ","), format(n_same_id, big.mark = ",")))
rm(seen_id, seen_ct)

check_source("speciesLink", rl$rel)
