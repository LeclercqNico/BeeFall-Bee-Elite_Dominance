###############################################################################
# 08 - Point layers
# Goal:   grid cell of each distinct point and flags for default locations
# Author: Nicolas Leclercq
#
# Input:  data/10_registries/spatial_registry.rds
#         data/Shapefiles/grid_world_10km.gpkg, grid_world_100km.gpkg
# Output: data/10_registries/points_registry.rds
#
# Flags from CoordinateCleaner (Zizka et al. 2019): TRUE = the point passes.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(sf)
  library(purrr)
  library(CoordinateCleaner)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
TOL_M   <- 10000
CHUNK   <- 500000L
F_SP    <- file.path(reg_dir, "spatial_registry.rds")
F_PT    <- file.path(reg_dir, "points_registry.rds")
GRIDS   <- c(10, 100)

# 2. Distinct points ----------------------------------------------------------
sp <- readRDS(F_SP) %>% filter(!is.na(lat_final), !is.na(lon_final)) %>%
  mutate(lat8 = round(lat_final, 8), lon8 = round(lon_final, 8))
pts <- sp %>% distinct(lat8, lon8)

# 3. Functions ----------------------------------------------------------------
find_in <- function(lat, lon, polys, crs) {
  n <- length(lat); out <- rep(NA_integer_, n)
  parts <- split(seq_len(n), ceiling(seq_len(n) / CHUNK))
  for (k in seq_along(parts)) {
    i   <- parts[[k]]
    p   <- st_as_sf(data.frame(lon = lon[i], lat = lat[i]), coords = c("lon", "lat"), crs = 4326L)
    if (crs != 4326L) p <- st_transform(p, crs)
    hit <- st_intersects(p, polys)
    inp <- lengths(hit) > 0L
    o   <- rep(NA_integer_, length(i)); o[inp] <- vapply(hit[inp], `[`, 1L, 1L)
    rem <- which(!inp)
    if (length(rem) > 0L) {
      nn <- st_nearest_feature(p[rem, ], polys)
      d  <- as.numeric(st_distance(p[rem, ], polys[nn, ], by_element = TRUE))
      o[rem[d < TOL_M]] <- nn[d < TOL_M]
    }
    out[i] <- o
    cat(sprintf("    %s / %s\n", format(max(i), big.mark = ","), format(n, big.mark = ",")))
  }
  out
}
read_layer <- function(file, layer) {
  g <- st_read(file.path(shp_dir, file), layer = layer, quiet = TRUE) %>% st_make_valid()
  if (is.na(st_crs(g))) st_crs(g) <- if (str_detect(file, "grid")) 6933L else 4326L
  g
}

# 4. Grid cells ---------------------------------------------------------------
sf_use_s2(FALSE)
for (km in GRIDS) {
  cat(sprintf("\n── Grid %d km ──\n", km))
  id_col <- sprintf("cell_id_%dkm", km)
  f      <- sprintf("grid_world_%dkm.gpkg", km)
  if (!file.exists(file.path(shp_dir, f))) stop("Grid file not found: ", f, call. = FALSE)
  g  <- read_layer(f, sprintf("grid_%dkm", km))
  ck(id_col %in% names(g), paste("the layer has the column", id_col))
  ig <- find_in(pts$lat8, pts$lon8, g, 6933L)
  pts[[id_col]] <- as.character(g[[id_col]][ig])
  cat(sprintf("  with a cell: %s of %s\n", format(sum(!is.na(ig)), big.mark = ","), format(nrow(pts), big.mark = ",")))
  rm(g); gc(verbose = FALSE)
}
sf_use_s2(TRUE)

# 5. Coordinate flags ---------------------------------------------------------
cat("\n── Coordinate flags ──\n")
FLAGS <- c(".val", ".equ", ".zer", ".cap", ".cen", ".gbf", ".inst")
parts <- split(seq_len(nrow(pts)), ceiling(seq_len(nrow(pts)) / 1e6))
fl <- map_dfr(parts, function(i) {
  x <- data.frame(decimalLatitude = pts$lat8[i], decimalLongitude = pts$lon8[i], species = "unknown")
  r <- clean_coordinates(x, lon = "decimalLongitude", lat = "decimalLatitude", species = "species",
                         tests = c("capitals", "centroids", "equal", "gbif", "institutions", "zeros"),
                         capitals_rad = 1000, centroids_rad = 500, centroids_detail = "both",
                         inst_rad = 100, zeros_rad = 0.5, value = "spatialvalid", verbose = FALSE, report = FALSE)
  cat(sprintf("    %s / %s\n", format(max(i), big.mark = ","), format(nrow(pts), big.mark = ",")))
  as_tibble(r)[, FLAGS]
})
pts <- bind_cols(pts, fl)

# 6. Checks and save ----------------------------------------------------------
cat("\n── Checks ──\n")
ck(!anyDuplicated(pts[c("lat8", "lon8")]), "one row per point")
ck(all(sprintf("cell_id_%dkm", GRIDS) %in% names(pts)) && all(FLAGS %in% names(pts)), "all layers and flags are there")
cat("\n── Summary (distinct points) ──\n")
cat(sprintf("  without a cell at 10 km: %s | at 100 km: %s\n",
            format(sum(is.na(pts$cell_id_10km)), big.mark = ","), format(sum(is.na(pts$cell_id_100km)), big.mark = ",")))
print(tibble(flag = FLAGS, n_flagged = map_int(FLAGS, ~ sum(!pts[[.x]], na.rm = TRUE))))

reg <- pts
saveRDS(reg, F_PT)
cat(sprintf("\n  Saved: %s (%s rows)\n", F_PT, format(nrow(reg), big.mark = ",")))
