###############################################################################
# 16 - Table of records read by the descriptive scripts
# Goal:    Build, once, the table that the scripts 22 to 27 read. One row per record
#          of the article, with its year, cell (100 km) and sub-cell (10 km), its
#          continent, its basis of record, its type and whether it exists only
#          through iNaturalist. It also saves the list of land cells with their
#          continent, the elite (the N_TOP most-recorded species) and the year in
#          which iNaturalist is created
#          Type of a record (ty): "Only through iNaturalist" when every copy of the
#          record comes from iNaturalist, whatever its basis of record; the other
#          records are split by basis of record (specimens, other observations,
#          unknown basis).
# Input:   <IN_DIR>/dominance_records.rds     (script 14, number of records and years)
#          <CACHE_DIR>/platform_flags.rds     (script 15)
#          <DATA_ROOT>/40_products/world_public
#          <REF_DIR>/eu_lut.rds, <SHP_DIR>/grid_world_100km.gpkg
# Output:  <IN_DIR>/records.rds, cells.rds, meta.rds
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(arrow); library(sf)

need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R")
need(file.path(CACHE_DIR, "platform_flags.rds"), "15_Platform_Origin.R")
KEY <- c("acc_id", "lat8", "lon8", "eventDate_clean")   # a record = species, point (6 decimals), date

# 2. Records and platform flags ------------------------------------------------
n_dom <- nrow(readRDS(file.path(IN_DIR, "dominance_records.rds")))
flags <- readRDS(file.path(CACHE_DIR, "platform_flags.rds")) %>% select(all_of(KEY), only_inat)

rec <- open_dataset(file.path(PROD_DIR, "world_public")) %>%
  filter(date_ok, !is_pseudo, year_clean >= YR_MIN, year_clean <= YR_MAX) %>%
  select(all_of(KEY), sp_name = bbc_accepted, yr = year_clean, adm1_part_id,
         cell = cell_id_100km, sub = cell_id_10km, bas = basisOfRecord, src = BeeFallSource) %>%
  collect() %>%
  mutate(lat8 = round(lat8, 6), lon8 = round(lon8, 6), cell = as.character(cell),
         sub = as.character(sub), adm1_part_id = as.character(adm1_part_id)) %>%
  left_join(flags, by = KEY, relationship = "one-to-one")
stopifnot(nrow(rec) == n_dom, !anyNA(rec$only_inat))
rm(flags); invisible(gc())

# 3. Continent of each record and of each land cell ----------------------------
# Russia and Turkey: European provinces in Europe, the others in Asia
lut <- readRDS(file.path(REF_DIR, "eu_lut.rds")) %>%
  transmute(adm1_part_id = as.character(adm1_part_id),
            cont = case_when(is_eu ~ "Europe", iso3 %in% c("RUS", "TUR") ~ "Asia", TRUE ~ cont))

# Land cells of the world grid (without Antarctica)
shp <- st_read(file.path(SHP_DIR, "grid_world_100km.gpkg"), layer = "grid_100km", quiet = TRUE)
shp <- st_make_valid(shp[, c("cell_id_100km", "adm1_part_id")])
shp$cell <- as.character(shp$cell_id_100km)
lat <- st_coordinates(st_transform(st_centroid(shp), 4326))[, 2]
shp <- shp[!is.na(lat) & lat >= -60, ]
cells <- st_drop_geometry(shp) %>%
  distinct(cell, .keep_all = TRUE) %>%
  mutate(adm1_part_id = as.character(adm1_part_id)) %>%
  left_join(lut, by = "adm1_part_id") %>%
  transmute(cell, cont = coalesce(cont, "Unassigned"))

# 4. Basis of record, elite and type of record ---------------------------------
# Elite: the N_TOP most-recorded species of the whole data set
elite <- rec %>% count(sp_name, sort = TRUE) %>% slice_head(n = N_TOP) %>% pull(sp_name)

rec <- rec %>%
  left_join(lut, by = "adm1_part_id") %>%
  mutate(cont = coalesce(cont, "Unassigned"), is_el = sp_name %in% elite, bas = bas_cls(bas),
         ty = factor(case_when(only_inat            ~ "Only through iNaturalist",
                               bas == "Observation" ~ "Other observations",
                               bas == "Specimen"    ~ "Specimens",
                               TRUE                 ~ "Unknown basis"), TY)) %>%
  select(sp_name, yr, cont, cell, sub, src, bas, ty, is_el, only_inat)

# 5. Records found only through iNaturalist before its launch ------------------
n_early <- sum(rec$only_inat & rec$yr < INAT_FROM)
cat(sprintf("\nRecords found only through iNaturalist and dated before %d: %s\n",
            INAT_FROM, format(n_early, big.mark = ",")))

# 6. Save ----------------------------------------------------------------------
saveRDS(rec, file.path(IN_DIR, "records.rds"))
saveRDS(cells, file.path(IN_DIR, "cells.rds"))
saveRDS(list(elite = elite, n_rec = nrow(rec),
             yr_range = range(rec$yr)), file.path(IN_DIR, "meta.rds"))
show(count(rec, ty) %>% mutate(pct = round(100 * n / sum(n), 1)), "Records by type")
cat("\nDone.\n")
