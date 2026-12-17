###############################################################################
# 03m - Import USGS
# Goal:   USGS Droege laboratory records in the common format
# Author: Nicolas Leclercq
#
# Source: USGS Droege laboratory, obtained from
#         Dorey et al. (2023), InputData folder of the repository
#         https://doi.org/10.25451/flinders.21709757
# Input:  data/01_raw/USGS/USGS_DRO_flat.txt(.gz)
# Output: data/02_standardized/source=USGS/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep <- get_cols()
rl   <- get_release("USGS")
f_in <- list.files(rl$dir, pattern = "USGS_DRO_flat.*\\.(txt|txt\\.gz)$", recursive = TRUE,
                   full.names = TRUE, ignore.case = TRUE)
if (length(f_in) == 0) stop("No file USGS_DRO_flat.txt(.gz) in ", rl$dir, call. = FALSE)
f_in <- f_in[1]
cat("  Input file:", f_in, "\n")

map_from <- c("ID.", "name", "Latitude", "latitude", "Longitude", "longitude", "accuracy",
              "state", "country", "who")
map_to   <- c("occurrenceID", "scientificName", "decimalLatitude", "decimalLatitude",
              "decimalLongitude", "decimalLongitude", "coordinateUncertaintyInMeters",
              "stateProvince", "country", "recordedBy")
extra    <- c("time1", "how0", "how1", "how2", "how3", "how4")
raw <- suppressWarnings(read_text(f_in, c(map_from, extra), delim = "$", quote = "", enc = "windows-1252"))
col <- function(x) if (x %in% names(raw)) blank(raw[[x]]) else rep(NA_character_, nrow(raw))

# 2. Dates --------------------------------------------------------------------
t1 <- str_sub(str_remove_all(col("time1"), "[^0-9]"), 1, 8)
d  <- suppressWarnings(as.Date(t1, format = "%Y%m%d"))
d[nchar(t1) != 8] <- NA
raw$eventDate <- format(d, "%Y-%m-%d")
raw$year      <- format(d, "%Y")
raw$month     <- format(d, "%m")
raw$day       <- format(d, "%d")

# 3. Sampling protocol --------------------------------------------------------
bar_join <- function(...) {
  Reduce(function(a, b) case_when(is.na(a) ~ b, is.na(b) ~ a, TRUE ~ paste(a, b, sep = "|")), list(...))
}
piece <- function(label, x) if_else(is.na(x), NA_character_, paste0(label, x))
raw$samplingProtocol <- bar_join(
  piece("Technique used: ", col("how0")), piece("Bowls full upon collection: ", col("how1")),
  piece("Sampling Bowl/trap size: ", col("how2")), piece("Trap colour: ", col("how3")),
  piece("Trap liquid: ", col("how4")))

# 4. Save ---------------------------------------------------------------------
out <- to_std(raw, keep, map_from, map_to, source = "USGS") %>%
  mutate(id = occurrenceID, recordId = occurrenceID, dataSource = "USGS",
         datasetName = "USGS_DRO database", institutionCode = "USGS")
start_release("USGS", rl$rel)
write_std(out, "USGS", rl$rel)

check_source("USGS", rl$rel)
