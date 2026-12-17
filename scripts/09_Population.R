###############################################################################
# 09 - Population density
# Goal:   human population density at each distinct point
# Author: Nicolas Leclercq
#
# Input:  data/10_registries/spatial_registry.rds
#         GPWv4 population density 2020, 10 arc-minutes (downloaded by geodata
#         into data/Rasters/ at the first run)
# Output: data/10_registries/points_raster_registry.rds
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(terra)
  library(geodata)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
CHUNK      <- 1e6
F_SP       <- file.path(reg_dir, "spatial_registry.rds")
F_RT       <- file.path(reg_dir, "points_raster_registry.rds")
raster_dir <- file.path(DATA_ROOT, "Rasters")
dir.create(raster_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Distinct points ----------------------------------------------------------
pts <- readRDS(F_SP) %>% filter(!is.na(lat_final), !is.na(lon_final)) %>%
  transmute(lat8 = round(lat_final, 8), lon8 = round(lon_final, 8)) %>% distinct()
cat(sprintf("\n── Distinct points to do: %s ──\n", format(nrow(pts), big.mark = ",")))

# 3. Read the raster ----------------------------------------------------------
cat("\n── Population density ──\n")
r     <- geodata::population(year = 2020, res = 10, path = raster_dir)
parts <- split(seq_len(nrow(pts)), ceiling(seq_len(nrow(pts)) / CHUNK))
pts$pop_density <- unlist(map(parts, function(i) {
  v <- terra::vect(data.frame(lon = pts$lon8[i], lat = pts$lat8[i]), geom = c("lon", "lat"), crs = "EPSG:4326")
  terra::extract(r, v)[, 2]
}))
cat(sprintf("  with a value: %s of %s\n", format(sum(!is.na(pts$pop_density)), big.mark = ","), format(nrow(pts), big.mark = ",")))

# 4. Checks and save ----------------------------------------------------------
cat("\n── Checks ──\n")
ck(!anyDuplicated(pts[c("lat8", "lon8")]), "one row per point")
ck(all(pts$pop_density >= 0, na.rm = TRUE), "population density is never negative")
saveRDS(pts, F_RT)
cat(sprintf("\n  Saved: %s (%s rows)\n", F_RT, format(nrow(pts), big.mark = ",")))
