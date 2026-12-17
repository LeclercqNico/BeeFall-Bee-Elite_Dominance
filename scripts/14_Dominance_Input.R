###############################################################################
# 14 - Input table of the article
# Goal:    Take the world product and keep the
#          records with a usable date between YR_MIN and YR_MAX. The result is
#          one table, read by the scripts that need the list of records and by the
#          models. It is the base on which script 15 looks for the origin of
#          each record and script 16 builds the table of the descriptive scripts.
# Input:   <DATA_ROOT>/40_products/world_public
# Output:  <IN_DIR>/dominance_records.rds
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(arrow)

# Columns kept (the article does not need the others)
COLS <- c("rec_id", "BeeFallSource", "bbc_accepted", "lat8", "lon8",
          "year_clean", "basisOfRecord", "adm1_part_id", "pop_density",
          paste0("cell_id_", c(10, 100), "km"),
          paste0("dist_rtp", 1:4),
          "coordinateUncertaintyInMeters", "is_pseudo", "date_ok")

# 2. Read the product and filter ----------------------------------------------
# Only records with a usable date, in the year range. Pseudodata have no date,
# so they leave with this filter.
rec <- open_dataset(file.path(PROD_DIR, "world_public")) %>%
  select(all_of(COLS)) %>%
  filter(date_ok, !is_pseudo, year_clean >= YR_MIN, year_clean <= YR_MAX) %>%
  collect() %>%
  rename(sp_name = bbc_accepted, decimalLatitude = lat8, decimalLongitude = lon8) %>%
  select(-is_pseudo, -date_ok)

# 3. Checks --------------------------------------------------------------------
cat("\n== Checks ==\n")
cat(sprintf("  records kept:         %s\n", format(nrow(rec), big.mark = ",")))
cat(sprintf("  species (accepted):   %s\n", format(n_distinct(rec$sp_name), big.mark = ",")))
cat(sprintf("  years:                %d to %d\n", min(rec$year_clean), max(rec$year_clean)))
cat(sprintf("  without species name: %d\n", sum(is.na(rec$sp_name))))
cat(sprintf("  without coordinates:  %d\n", sum(is.na(rec$decimalLatitude) | is.na(rec$decimalLongitude))))
show(count(rec, BeeFallSource, sort = TRUE), "Records per source")

# 4. Save ----------------------------------------------------------------------
saveRDS(rec, file.path(IN_DIR, "dominance_records.rds"))
cat(sprintf("\nSaved: %s\nDone.\n", file.path(IN_DIR, "dominance_records.rds")))
