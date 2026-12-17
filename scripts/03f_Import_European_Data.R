###############################################################################
# 03f - Import European data
# Goal:   European records in the common format
# Author: Nicolas Leclercq
#
# Source: Sentil et al. (2026) Scientific Data
#         https://doi.org/10.1038/s41597-026-06644-2
# Input:  data/01_raw/European_data/Bee_DB_2025-12-17.csv
# Output: data/02_standardized/source=European_data/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep <- get_cols()
REL  <- "2025-12-17"
f_in <- find_file(file.path(raw_root, "European_data"), "Bee_DB_2025-12-17.csv")
need <- c("endIndividualCount", "startEventDate", "endEventDate",
          "startYear", "startMonth", "startDay", "endYear", "endMonth", "endDay",
          "isPseudodata")
raw  <- read_text(f_in, c(keep, need))
ck("datasetName" %in% names(raw), "the column datasetName is in the file (it tells BWARS and EIS apart)")

col <- function(x) if (x %in% names(raw)) blank(raw[[x]]) else rep(NA_character_, nrow(raw))

# 2. Dates --------------------------------------------------------------------
# Start date, otherwise end date
has_s <- !is.na(col("startEventDate"))
has_e <- !is.na(col("endEventDate"))
pick  <- function(s, e) case_when(has_s ~ col(s), has_e ~ col(e), TRUE ~ NA_character_)

raw$eventDate <- pick("startEventDate", "endEventDate")
ev <- raw$eventDate
raw$eventDate <- case_when(
  str_detect(ev, "^[0-9]{4}-(NA|00)-(NA|00)$")   ~ str_sub(ev, 1, 4),
  str_detect(ev, "^[0-9]{4}-[0-9]{2}-(NA|00)$")  ~ str_sub(ev, 1, 7),
  TRUE                                           ~ ev)
raw$year      <- pick("startYear",      "endYear")
raw$month     <- pick("startMonth",     "endMonth")
raw$day       <- pick("startDay",       "endDay")

# 3. Labels -------------------------------------------------------------------
# Gridded records of BWARS and EIS Netherlands are labelled Gridded_BWARS_EIS
out <- to_std(raw, keep, map_from = "endIndividualCount", map_to = "individualCount",
              source = "European_data")
out$issue <- if_else(raw$isPseudodata %in% "TRUE", "PSEUDODATA", out$issue)
out$BeeFallSource <- if_else(raw$datasetName %in% c("BWARS", "EIS_Netherlands"),
                             "Gridded_BWARS_EIS", "European_data")

cat("\n-- Records by label --\n")
print(count(out, BeeFallSource))
ck(all(keep %in% names(out)), "all the common columns are present")

# 4. Save ---------------------------------------------------------------------
start_release("European_data", REL)
write_std(out, "European_data", REL)

check_source("European_data", REL, also = "Gridded_BWARS_EIS")
