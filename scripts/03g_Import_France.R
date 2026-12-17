###############################################################################
# 03g - Import France
# Goal:   records from south-eastern France in the common format
# Author: Nicolas Leclercq
#
# Source: Meunier et al. (2023) Biodiversity Data Journal 11: e99650
# Input:  data/01_raw/France/Apoidea_data_SE_France.csv
# Output: data/02_standardized/source=France/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep     <- get_cols()
map_from <- c("Year", "Month", "Day", "Country", "InstitutionCode", "RecordedBy", "CatalogNumber",
              "CollectionCode", "coordinatesUncertaintyInMeters", "OrganismQuantity")
map_to   <- c("year", "month", "day", "country", "institutionCode", "recordedBy", "catalogNumber",
              "collectionID", "coordinateUncertaintyInMeters", "individualCount")
rl  <- get_release("France")
raw <- read_text(find_file(rl$dir, "Apoidea_data_SE_France.csv"), c(keep, map_from), delim = "\t", quote = "")

out <- to_std(raw, keep, map_from, map_to, source = "France") %>% mutate(dataSource = "France")

# 2. Save ---------------------------------------------------------------------
start_release("France", rl$rel)
write_std(out, "France", rl$rel)

check_source("France", rl$rel)
