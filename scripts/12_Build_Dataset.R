###############################################################################
# 12 - Build the occurrence dataset
# Goal:   join all registries to the records, filter them and remove duplicates
# Author: Nicolas Leclercq
#
# Input:  data/02_standardized/
#         data/10_registries/ (dates, names, coordinates, spatial, points,
#         population, roads, record flags)
#         data/00_ref/ (checklists), data/Shapefiles/states_parts_final.gpkg
# Output: data/30_build/flat/            all records with the step removing them
#         data/40_products/world_public/ filtered records without duplicates
#         data/40_products/funnel.csv, products_summary.csv, sources_in_products.csv
#         data/40_products/dup_sensitivity.csv
#
# Ten filters applied in sequence, then duplicate removal. Records without a
# usable date are kept in the product (date_ok = FALSE).
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(tidyr)
  library(purrr)
  library(arrow)
  library(sf)
})
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))   # standard columns (COLS_STD)

# 1. Settings -----------------------------------------------------------------
DATE_MIN  <- 1750L     # range of a usable date; the study period is applied later
DATE_MAX  <- 2026L
PREC_MIN  <- 2L        # minimum number of decimals of a coordinate
UNC_ROAD  <- 1000      # road distance kept if uncertainty is below this (m) or unknown
DUP_ROUND <- 6         # decimals of a point compared for duplicates
KEEP_SP   <- c("ok", "ok_near_border", "no_written_country", "swap_fixed", "rescaled", "wrong_country")
STEPS     <- c("absent", "basis", "licence", "gbif_issue", "name", "coord_status",
               "precision", "coord_flags", "date", "checklist")
FLAT_DIR  <- file.path(DATA_ROOT, "30_build", "flat")
OUT_DIR   <- file.path(DATA_ROOT, "40_products")
PROD_DIR  <- file.path(OUT_DIR, "world_public")

# Order of preference between equally complete duplicates (1 = preferred)
SOURCES <- tribble(
  ~src,                         ~prio,
  "European_data",                  1,
  "Gridded_BWARS_EIS",              2,
  "Iberian_data",                   3,
  "France",                         4,
  "Chile_Lopez-Aliste_2021",        5,
  "USGS",                           6,
  "Chesshire_et_al_2023",           7,
  "BeeBDC_Additional_Datasets",     8,
  "SCAN",                           9,
  "Symbiota",                      10,
  "speciesLink",                   11,
  "iDigBio",                       12,
  "ALA",                           13,
  "GBIF",                          14)

OUT_COLS <- c("rec_id", "BeeFallSource", "dataSource", "std_release", "acc_id", "bbc_accepted",
              "family", "subfamily", "tribe", "genus", "subgenus", "species_acc", "author_acc",
              "name_how", "scientificName_raw", "lat8", "lon8", "coord_prec", "coord_source",
              "sp_status", "sp_method", "iso3_sp", "geounit_sp", "adm1_part_id", "adm1_name",
              "cell_id_10km", "cell_id_100km", "pop_density", paste0("dist_rtp", 1:4),
              "eventDate_clean", "eventDate_precision", "year_clean", "month_clean", "day_clean",
              "date_source", "coordinateUncertaintyInMeters", "individualCount", "basisOfRecord",
              "recordedBy", "sex", "institutionCode", "datasetName", "occurrenceID",
              "chk_status", "is_pseudo", "date_ok")

# 2. Registries and checklists ------------------------------------------------
cat("\n── Registries ──\n")
rd <- function(f) readRDS(file.path(reg_dir, f))

dates   <- rd("dates_registry.rds") %>%
  select(date_key, eventDate_clean, eventDate_precision, year_clean, month_clean, day_clean, date_source)
nms     <- rd("names_registry.rds") %>%
  select(name_key, acc_id, name_ok, name_how, bbc_accepted, family, subfamily, tribe, genus, subgenus,
         species_acc = species, author_acc = scientificNameAuthorship)
crd     <- rd("coords_registry.rds") %>% select(coord_key, coord_source)
spatial <- rd("spatial_registry.rds") %>%
  filter(!is.na(lat_final)) %>%
  transmute(coord_key, ctry_key, lat8 = round(lat_final, 8), lon8 = round(lon_final, 8),
            sp_status, sp_method, iso3_sp, geounit_sp, adm1_part_id, adm1_name)
pts <- rd("points_registry.rds") %>%
  rename(flag_val = .val, flag_equ = .equ, flag_zer = .zer, flag_cap = .cap,
         flag_cen = .cen, flag_gbf = .gbf, flag_inst = .inst)
pop   <- rd("points_raster_registry.rds")
roads <- rd("points_roads_registry.rds")
rf    <- rd("record_flags_registry.rds")

ck(!anyDuplicated(dates$date_key) && !anyDuplicated(nms$name_key) && !anyDuplicated(crd$coord_key),
   "dates, names and coordinates: one row per key")
ck(!anyDuplicated(spatial[c("coord_key", "ctry_key")]), "spatial: one row per coordinate and country")
ck(!anyDuplicated(pts[c("lat8", "lon8")]) && !anyDuplicated(pop[c("lat8", "lon8")]) &&
     !anyDuplicated(roads[c("lat8", "lon8")]), "point registries: one row per point")
ck(all(vapply(rf, function(x) !anyDuplicated(x$key), logical(1))), "record flags: one row per key")

# Province -> country code and island identifiers
lkp <- st_read(file.path(shp_dir, "states_parts_final.gpkg"), layer = "states_parts_final", quiet = TRUE) %>%
  st_drop_geometry() %>%
  as_tibble() %>%
  distinct(adm1_part_id, chk_iso3 = iso3, flag_islands, island_ids_str)
ck(!anyDuplicated(lkp$adm1_part_id), "province table: one row per province")
ck(!any(str_detect(coalesce(as.character(lkp$island_ids_str), ""), fixed("|"))),
   "province table: one island identifier per polygon")

main_key <- ref("main_key")
isl_key  <- ref("isl_key")

# 3. Join the registries and apply the filters, file by file ------------------
# TRUE in a filter = the record is removed. A record is counted at the first
# filter that removes it. Unknown verdicts remove nothing, except for the name
# and the coordinate.
files <- list.files(std_root, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)
ck(length(files) > 0, "standardised files found")

unlink(FLAT_DIR, recursive = TRUE)
dir.create(FLAT_DIR, recursive = TRUE, showWarnings = FALSE)

n_dec <- function(x) {                       # number of decimals (max 8)
  s <- sub("0+$", "", sprintf("%.8f", x))
  nchar(sub("^[^.]*\\.?", "", s))
}
safe <- function(x) str_replace_all(x, "[^A-Za-z0-9._-]+", "_")
yes  <- function(x) !is.na(x) & x

fun_n  <- list()      # records kept after each step, per source
fun_sp <- list()      # species kept after each step, per source

for (f in files) {
  rel  <- str_match(f, "release=([^/\\\\]+)")[, 2]
  sdir <- str_match(f, "source=([^/\\\\]+)")[, 2]
  part <- paste(sdir, rel, sub("\\.parquet$", "", basename(f)), sep = "|")

  x <- read_parquet(f) %>% as_tibble()
  cat(sprintf("%s | %s rows\n", part, format(nrow(x), big.mark = ",")))
  num <- suppressWarnings(as.numeric(x$individualCount))

  x <- x %>%
    mutate(
      part = part, row_id = row_number(), std_release = rel,
      n_filled = unname(rowSums(!is.na(across(any_of(COLS_STD))))),
      scientificName_raw = scientificName,
      name_key  = make_key(scientificName, species, genus, specificEpithet,
                           acceptedScientificName, scientificNameAuthorship),
      date_key  = make_key(eventDate, verbatimEventDate, year, month, day),
      coord_key = make_key(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude),
      ctry_key  = make_key(country, countryCode),
      k_basis   = make_key(basisOfRecord),
      k_absent  = make_key(occurrenceStatus, !is.na(num) & num == 0),
      k_license = make_key(license, rights, accessRights),
      k_issue   = make_key(issue),
      coordinateUncertaintyInMeters = suppressWarnings(as.numeric(coordinateUncertaintyInMeters))) %>%
    select(-any_of(c("species", "genus", "scientificName", "specificEpithet", "country", "countryCode",
                     "license", "rights", "accessRights", "issue", "eventDate", "year", "month", "day"))) %>%
    left_join(nms,     by = "name_key",  relationship = "many-to-one") %>%
    left_join(dates,   by = "date_key",  relationship = "many-to-one") %>%
    left_join(crd,     by = "coord_key", relationship = "many-to-one") %>%
    left_join(spatial, by = c("coord_key", "ctry_key"), relationship = "many-to-one") %>%
    left_join(pts,     by = c("lat8", "lon8"), relationship = "many-to-one") %>%
    left_join(pop,     by = c("lat8", "lon8"), relationship = "many-to-one") %>%
    left_join(roads,   by = c("lat8", "lon8"), relationship = "many-to-one") %>%
    left_join(select(rf$basis,   k_basis = key, flag_basis),     by = "k_basis",   relationship = "many-to-one") %>%
    left_join(select(rf$absent,  k_absent = key, flag_absent),   by = "k_absent",  relationship = "many-to-one") %>%
    left_join(select(rf$license, k_license = key, flag_license), by = "k_license", relationship = "many-to-one") %>%
    left_join(select(rf$issue,   k_issue = key, flag_issue, is_pseudo), by = "k_issue", relationship = "many-to-one") %>%
    left_join(lkp, by = "adm1_part_id", relationship = "many-to-one")

  # Decimals of the final coordinate, checklist status, road distances
  dp <- x %>%
    distinct(lat8, lon8) %>%
    filter(!is.na(lat8)) %>%
    mutate(coord_prec = pmin(n_dec(lat8), n_dec(lon8)))
  yr <- suppressWarnings(as.integer(x$year_clean))

  x <- x %>%
    left_join(dp, by = c("lat8", "lon8")) %>%
    mutate(chk_status = case_when(
      flag_islands == "mainland" ~
        if_else(paste(bbc_accepted, chk_iso3) %in% main_key, "mainland_ok", "mainland_fail"),
      flag_islands == "islands_with_checklist" ~
        if_else(paste(bbc_accepted, island_ids_str) %in% isl_key, "island_ok", "island_fail"),
      flag_islands == "islands_without_checklist" ~ "island_no_checklist",
      TRUE ~ "unclassified"))

  road_ok <- is.na(x$coordinateUncertaintyInMeters) | x$coordinateUncertaintyInMeters < UNC_ROAD
  for (k in paste0("dist_rtp", 1:4)) x[[k]] <- if_else(road_ok, x[[k]], NA_real_)

  drop <- list(
    absent       = yes(!x$flag_absent),
    basis        = yes(!x$flag_basis),
    licence      = yes(!x$flag_license),
    gbif_issue   = yes(!x$flag_issue),
    name         = !yes(x$name_ok),
    coord_status = !(x$sp_status %in% KEEP_SP),
    precision    = !is.na(x$coord_prec) & x$coord_prec < PREC_MIN,
    coord_flags  = yes(!x$flag_val) | yes(!x$flag_equ) | yes(!x$flag_zer) | yes(!x$flag_cap) |
                   yes(!x$flag_cen) | yes(!x$flag_gbf) | yes(!x$flag_inst),
    date         = is.na(x$eventDate_clean) | is.na(yr) | yr < DATE_MIN | yr > DATE_MAX,
    checklist    = x$chk_status %in% c("mainland_fail", "island_fail"))

  # Funnel counts
  keep <- rep(TRUE, nrow(x))
  nodate <- rep(TRUE, nrow(x))
  noprec <- rep(TRUE, nrow(x))
  for (s in STEPS) {
    keep <- keep & !drop[[s]]
    if (s != "date") nodate <- nodate & !drop[[s]]
    if (s != "precision") noprec <- noprec & !drop[[s]]
    for (src in unique(x$BeeFallSource)) {
      i <- x$BeeFallSource == src
      fun_n[[length(fun_n) + 1L]] <- tibble(src = src, step = s, n = sum(keep & i))
      key <- paste(src, s)
      fun_sp[[key]] <- union(fun_sp[[key]], as.character(na.omit(unique(x$acc_id[keep & i]))))
    }
  }
  fun_n[[length(fun_n) + 1L]] <- x %>% count(src = BeeFallSource, name = "n") %>% mutate(step = "0_initial")

  # fail_step: number of the first filter removing the record (0 = none)
  fail <- rep(0L, nrow(x))
  for (i in rev(seq_along(STEPS))) fail[drop[[STEPS[i]]]] <- i
  stopifnot(identical(fail == 0L, keep))

  x$fail_step   <- fail
  x$pass        <- keep      # passes all filters
  x$pass_nodate <- nodate    # passes all filters except the date
  x$pass_noprec <- noprec    # passes all filters except the coordinate precision
  x$date_ok     <- !drop$date

  out_dir <- file.path(FLAT_DIR, paste0("source=", sdir))
  dir.create(out_dir, showWarnings = FALSE)
  xo <- x %>% select(part, row_id, n_filled, fail_step, pass, pass_nodate, pass_noprec, any_of(OUT_COLS))
  xo <- as_tibble(lapply(xo, function(v) { names(v) <- NULL; v }))
  write_parquet(xo, file.path(out_dir, paste0(safe(part), ".parquet")))
  rm(x, xo, drop); gc(verbose = FALSE)
}

# 4. Funnel -------------------------------------------------------------------
cat("\n── Funnel ──\n")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
sp_n <- tibble(key = names(fun_sp), n_sp = lengths(fun_sp)) %>%
  mutate(src = str_remove(key, " [a-z_]+$"), step = str_extract(key, "[a-z_]+$")) %>%
  select(src, step, n_sp)
fun <- bind_rows(fun_n) %>%
  group_by(src, step) %>%
  summarise(n_rec = sum(n), .groups = "drop") %>%
  left_join(sp_n, by = c("src", "step")) %>%
  mutate(step = factor(step, levels = c("0_initial", STEPS))) %>%
  arrange(src, step)
readr::write_csv(fun, file.path(OUT_DIR, "funnel.csv"))
print(fun %>% group_by(step) %>% summarise(n_rec = sum(n_rec), .groups = "drop"), n = 20)

unk <- setdiff(unique(fun$src), SOURCES$src)
ck(length(unk) == 0, paste("every source is listed in SOURCES", paste(unk, collapse = ", ")))

# 5. Duplicates ---------------------------------------------------------------
# Same species, same point and same date. The most completely documented record
# is kept, then the source order of preference.
cat("\n── Duplicates ──\n")
fl <- open_dataset(FLAT_DIR, partitioning = hive_partition(source = utf8()))

cand <- fl %>%
  filter(pass_nodate) %>%
  select(part, row_id, BeeFallSource, acc_id, lat8, lon8, eventDate_clean, n_filled) %>%
  collect() %>%
  mutate(prio = SOURCES$prio[match(BeeFallSource, SOURCES$src)])

kept <- cand %>%
  arrange(desc(n_filled), prio, part, row_id) %>%
  mutate(la = round(lat8, DUP_ROUND), lo = round(lon8, DUP_ROUND)) %>%
  distinct(acc_id, la, lo, eventDate_clean, .keep_all = TRUE)

smry <- tibble(product = "world_public", sources = n_distinct(cand$BeeFallSource),
               before = nrow(cand), after = nrow(kept), duplicates = nrow(cand) - nrow(kept),
               species = n_distinct(kept$acc_id))
print(smry)
readr::write_csv(smry, file.path(OUT_DIR, "products_summary.csv"))
readr::write_csv(SOURCES, file.path(OUT_DIR, "sources_in_products.csv"))

# 6. Sensitivity of the duplicate rule ----------------------------------------
# Unique records according to the minimum number of decimals required, the
# rounding of the points (NA = no rounding) and the use of the collector name.
# Dated records passing all the other filters.
cat("\n── Sensitivity of the duplicate rule ──\n")
cs <- fl %>%
  filter(pass_noprec) %>%
  select(acc_id, lat8, lon8, eventDate_clean, coord_prec, recordedBy) %>%
  collect() %>%
  mutate(coll = str_to_lower(str_squish(recordedBy))) %>%
  select(-recordedBy)

n_uni <- function(k, r, by_coll) {
  d <- filter(cs, !is.na(coord_prec), coord_prec >= k)
  if (!is.na(r)) d <- mutate(d, lat8 = round(lat8, r), lon8 = round(lon8, r))
  n_distinct(select(d, acc_id, lat8, lon8, eventDate_clean, any_of(if (by_coll) "coll")))
}
sens <- crossing(collector = c(FALSE, TRUE), min_decimals = 0:4, round_decimals = c(3, 4, 5, 6, NA)) %>%
  mutate(unique_records = pmap_int(list(min_decimals, round_decimals, collector), n_uni))
print(sens %>% pivot_wider(names_from = round_decimals, values_from = unique_records,
                           names_prefix = "round_"), n = Inf)
readr::write_csv(sens, file.path(OUT_DIR, "dup_sensitivity.csv"))
rm(cs); gc(verbose = FALSE)

# 7. Write the dataset --------------------------------------------------------
unlink(PROD_DIR, recursive = TRUE)
dir.create(PROD_DIR, recursive = TRUE)
rows <- split(kept$row_id, safe(kept$part))
n_out <- 0L
for (f in list.files(FLAT_DIR, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)) {
  pn <- sub("\\.parquet$", "", basename(f))
  if (is.null(rows[[pn]])) next
  x <- read_parquet(f) %>% filter(row_id %in% rows[[pn]]) %>% select(any_of(OUT_COLS))
  write_parquet(x, file.path(PROD_DIR, paste0(pn, ".parquet")))
  n_out <- n_out + nrow(x)
}

# 8. Checks -------------------------------------------------------------------
cat("\n── Checks ──\n")
ck(n_out == nrow(kept), "every kept record was written")
ck(!anyNA(kept$acc_id), "all kept records have a species")
ck(!anyNA(kept$lat8) && !anyNA(kept$lon8), "all kept records have coordinates")
cat(sprintf("  Records written: %s -> %s\n", format(n_out, big.mark = ","), PROD_DIR))
