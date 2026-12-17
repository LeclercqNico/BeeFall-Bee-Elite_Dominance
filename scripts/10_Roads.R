###############################################################################
# 10 - Distance to roads
# Goal:   distance from each distinct point to the nearest road of classes 1 to 4
# Author: Nicolas Leclercq
#
# Input:  data/10_registries/spatial_registry.rds
#         data/Shapefiles/Roads/: GRIP4 road vectors, regions 1 to 7 (Meijer et al. 2018),
#         not included. Download the shapefiles from
#         https://www.globio.info/download-grip-dataset (also https://zenodo.org/records/6420961)
#         and unzip them in data/Shapefiles/Roads/
# Output: data/10_registries/points_roads_registry.rds (dist_rtp1 to dist_rtp4, metres)
#
# Long run (hours). If interrupted, run again: finished regions are kept.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(sf)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
CHUNK   <- 5e4L
BUFFER  <- 7500
F_SP    <- file.path(reg_dir, "spatial_registry.rds")
F_RD    <- file.path(reg_dir, "points_roads_registry.rds")
F_PART  <- file.path(reg_dir, "points_roads_partial.rds")
ROAD_DIR <- file.path(shp_dir, "Roads")

CRS_MAP <- c(grip4_region1 = "EPSG:5070",
             grip4_region2 = "ESRI:102033",
             grip4_region3 = "ESRI:102022",
             grip4_region4 = "EPSG:3035",
             grip4_region5 = "ESRI:102025",
             grip4_region6 = "ESRI:102028",
             grip4_region7 = "EPSG:3577")
RTP     <- 1:4
D_COLS  <- paste0("dist_rtp", RTP)
sf_use_s2(FALSE)

# 2. Distinct points ----------------------------------------------------------
pts <- readRDS(F_SP) %>% filter(!is.na(lat_final), !is.na(lon_final)) %>%
  transmute(lat8 = round(lat_final, 8), lon8 = round(lon_final, 8)) %>% distinct()
n <- nrow(pts)
cat(sprintf("\n── Distinct points to do: %s ──\n", format(n, big.mark = ",")))

# 3. Functions ----------------------------------------------------------------
nearest_road <- function(p, roads) {
  d <- rep(NA_real_, nrow(p))
  for (s in seq(1, nrow(p), by = CHUNK)) {
    e <- min(s + CHUNK - 1L, nrow(p))
    k <- st_nearest_feature(p[s:e, ], roads)
    d[s:e] <- as.numeric(st_distance(p[s:e, ], roads[k, ], by_element = TRUE))
  }
  d
}

# 4. Distances, region by region ----------------------------------------------
# Distances are measured in an equal-area or conic projection of each region
files <- list.files(ROAD_DIR, pattern = "grip4_region[1-7]\\.shp$", full.names = TRUE,
                    recursive = TRUE, ignore.case = TRUE)
if (length(files) != 7L)
  stop("GRIP4 road shapefiles of regions 1 to 7 are needed in ", ROAD_DIR, " (", length(files), " found).\n",
       "Download them from https://www.globio.info/download-grip-dataset and unzip them there.", call. = FALSE)
res <- matrix(NA_real_, n, length(RTP), dimnames = list(NULL, D_COLS))
done <- character(0)
tag <- rlang::hash(list(pts$lat8, pts$lon8, RTP))
if (file.exists(F_PART)) {
  part <- readRDS(F_PART)
  if (identical(part$tag, tag)) { res <- part$res; done <- part$done
    cat("  resuming; regions already done:", paste(done, collapse = ", "), "\n") }
}

for (shp in files) {
  nm <- tools::file_path_sans_ext(basename(shp))
  if (nm %in% done) next
  crs_m <- unname(CRS_MAP[str_extract(str_to_lower(nm), "grip4_region[0-9]+")])
  if (is.na(crs_m)) stop("No projection defined for ", nm, " (see CRS_MAP)", call. = FALSE)
  t0 <- Sys.time()
  roads <- st_read(shp, quiet = TRUE)
  ck("GP_RTP" %in% names(roads), paste(nm, "has the column GP_RTP"))
  roads <- roads[roads$GP_RTP %in% RTP, ] %>% st_zm(drop = TRUE) %>% st_make_valid()
  roads <- suppressWarnings(st_cast(roads, "LINESTRING", warn = FALSE))
  roads <- roads[!st_is_empty(roads), ] %>% st_transform(crs_m)

  xy  <- st_coordinates(st_transform(st_as_sf(pts, coords = c("lon8", "lat8"), crs = 4326L), crs_m))
  bbm <- st_bbox(roads) + c(-BUFFER, -BUFFER, BUFFER, BUFFER)
  idx <- which(is.finite(xy[, 1]) & is.finite(xy[, 2]) &
               xy[, 1] >= bbm["xmin"] & xy[, 1] <= bbm["xmax"] & xy[, 2] >= bbm["ymin"] & xy[, 2] <= bbm["ymax"])
  pm  <- st_as_sf(data.frame(x = xy[idx, 1], y = xy[idx, 2]), coords = c("x", "y"), crs = crs_m)
  rm(xy)
  cat(sprintf("\n[%s] %s: %s points inside\n", format(Sys.time(), "%H:%M"), nm, format(length(idx), big.mark = ",")))

  if (length(idx) > 0L) for (k in RTP) {
    rk <- roads[roads$GP_RTP == k, ]
    if (nrow(rk) == 0L) next
    v   <- nearest_road(pm, rk)
    cur <- res[idx, k]
    upd <- is.na(cur) | (!is.na(v) & v < cur)
    res[idx[upd], k] <- v[upd]
    cat(sprintf("  class %d: %s roads | %.1f min since the start of the region\n", k,
                format(nrow(rk), big.mark = ","), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  done <- c(done, nm)
  saveRDS(list(tag = tag, res = res, done = done), F_PART)
  rm(roads, pm); gc(verbose = FALSE)
}

# 5. Checks and save ----------------------------------------------------------
out <- bind_cols(pts, as_tibble(res))
cat("\n── Checks ──\n")
ck(!anyDuplicated(out[c("lat8", "lon8")]), "one row per point")
ck(all(out$dist_rtp1 >= 0, na.rm = TRUE), "no negative distance")
cat(sprintf("  points with a distance to a class-1 road: %s of %s\n",
            format(sum(!is.na(out$dist_rtp1)), big.mark = ","), format(n, big.mark = ",")))
cat(sprintf("  points with no distance to any road class: %s of %s\n",
            format(sum(rowSums(!is.na(res)) == 0L), big.mark = ","), format(n, big.mark = ",")))
reg <- out
saveRDS(reg, F_RD)
if (file.exists(F_PART)) file.remove(F_PART)
cat(sprintf("\n  Saved: %s (%s rows)\n", F_RD, format(nrow(reg), big.mark = ",")))
