###############################################################################
# 03h - Import Iberian data
# Goal:   Iberian records in the common format
# Author: Nicolas Leclercq
#
# Source: Bartomeus et al. (2022) Ecosistemas 31: 2380
# Input:  data/01_raw/Iberian_data/iberian_bees.csv
# Output: data/02_standardized/source=Iberian_data/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep     <- get_cols()
map_from <- c("Accepted_name", "Genus", "Species", "Country", "Province", "Locality",
              "Latitude", "Longitude", "Coordinate.precision", "Collector")
map_to   <- c("species", "genus", "specificEpithet", "country", "stateProvince", "locality",
              "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters", "recordedBy")
extra    <- c("Year", "Month", "Day", "Start.date", "End.date",
              "Female", "Male", "Worker", "Not.specified")
rl  <- get_release("Iberian_data")
raw <- read_text(find_file(rl$dir, "iberian_bees.csv"), c(keep, map_from, extra))

# 2. Sex ----------------------------------------------------------------------
# From the counts per sex; empty when several are counted
col <- function(x) if (x %in% names(raw)) blank(raw[[x]]) else rep(NA_character_, nrow(raw))

pos <- function(x) { v <- suppressWarnings(as.numeric(col(x))); !is.na(v) & v > 0 }
f <- pos("Female"); m <- pos("Male"); w <- pos("Worker")
n_sex <- f + m + w
raw$sex <- case_when(n_sex == 1 & f ~ "F", n_sex == 1 & m ~ "M", n_sex == 1 & w ~ "W",
                     TRUE ~ NA_character_)
cat(sprintf("  rows with more than one sex counted (sex left empty): %d\n", sum(n_sex > 1)))

# 3. Dates --------------------------------------------------------------------
part_date <- function(x) {
  p <- str_match(str_remove_all(str_replace_all(x, "[./]", "-"), "\\s"),
                 "^(\\d{4})(?:-(\\d{1,2}))?(?:-(\\d{1,2}))?$")
  case_when(!is.na(p[, 4]) ~ sprintf("%s-%02d-%02d", p[, 2], as.integer(p[, 3]), as.integer(p[, 4])),
            !is.na(p[, 3]) ~ sprintf("%s-%02d", p[, 2], as.integer(p[, 3])),
            !is.na(p[, 2]) ~ p[, 2],
            TRUE ~ NA_character_)
}
d0 <- part_date(col("Start.date")); d1 <- part_date(col("End.date"))
yy <- col("Year")
mm <- if_else(is.na(col("Month")), NA_character_, sprintf("%02d", suppressWarnings(as.integer(col("Month")))))
dd <- if_else(is.na(col("Day")),   NA_character_, sprintf("%02d", suppressWarnings(as.integer(col("Day")))))
ymd <- case_when(!is.na(yy) & !is.na(mm) & !is.na(dd) ~ paste(yy, mm, dd, sep = "-"),
                 !is.na(yy) & !is.na(mm)              ~ paste(yy, mm, sep = "-"),
                 !is.na(yy)                           ~ yy,
                 TRUE ~ NA_character_)
raw$year  <- yy; raw$month <- mm; raw$day <- dd
raw$eventDate         <- coalesce(d0, ymd, d1)
raw$verbatimEventDate <- coalesce(d0, d1)

# 4. Save ---------------------------------------------------------------------
out <- to_std(raw, keep, map_from, map_to, source = "Iberian_data") %>% mutate(dataSource = "Iberian_data")
start_release("Iberian_data", rl$rel)
write_std(out, "Iberian_data", rl$rel)

check_source("Iberian_data", rl$rel)
