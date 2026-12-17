###############################################################################
# 07 - Spatial check
# Goal:   country and province of each point, checked against the written country
# Author: Nicolas Leclercq
#
# Input:  data/10_registries/coords_registry.rds
#         data/02_standardized/ (coordinate and country fields)
#         data/Shapefiles/states_parts_final.gpkg
#         07a_Country_Fixes.R
# Output: data/10_registries/spatial_registry.rds
#
# A coordinate is changed only when exactly one correction is possible.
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
source(here::here("scripts", "07a_Country_Fixes.R"), encoding = "UTF-8")

# 1. Settings -----------------------------------------------------------------
TOL_M    <- 10000
CHUNK    <- 500000L
DIVISORS <- c(1, 10, 100, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9)
F_COORDS <- file.path(reg_dir, "coords_registry.rds")
F_SP     <- file.path(reg_dir, "spatial_registry.rds")
F_STATES <- file.path(shp_dir, "states_parts_final.gpkg")
NEED     <- c("iso3", "adm0_a3", "sov_a3", "geounit_new", "admin0_name", "adm1_part_id", "adm1_name_fixed")

lat_ok <- function(x) !is.na(x) & x >= -90  & x <= 90
lon_ok <- function(x) !is.na(x) & x >= -180 & x <= 180
blank  <- function(x) { x <- str_squish(as.character(x)); if_else(is.na(x) | x == "", NA_character_, x) }

cat("\n── Map of states ──\n")

# 2. Map of countries and states ----------------------------------------------
sf_use_s2(TRUE)
world_sf <- st_read(F_STATES, layer = "states_parts_final", quiet = TRUE) %>% st_make_valid()
if (is.na(st_crs(world_sf))) st_crs(world_sf) <- 4326L
world_dt <- st_drop_geometry(world_sf) %>% as_tibble()
ck(all(NEED %in% names(world_dt)), "the map has all the needed columns")

SOV_FIX <- c(FR1 = "FRA", GB1 = "GBR", US1 = "USA", CH1 = "CHN", NL1 = "NLD", AU1 = "AUS",
             NZ1 = "NZL", DN1 = "DNK", FI1 = "FIN", CU1 = "CUB", KA1 = "KAZ")
world_dt <- world_dt %>%
  mutate(sov = if_else(sov_a3 %in% names(SOV_FIX), unname(SOV_FIX[sov_a3]), sov_a3),
         rid = row_number())
cat(sprintf("  polygons: %d | countries (geounit): %d\n", nrow(world_dt), n_distinct(world_dt$geounit_new)))

sov_lut <- bind_rows(world_dt %>% transmute(id = iso3,    sov),
                     world_dt %>% transmute(id = adm0_a3, sov)) %>%
  filter(!is.na(id)) %>% distinct(id, .keep_all = TRUE)
sov_of  <- function(id) sov_lut$sov[match(id, sov_lut$id)]
rows_of <- function(id) world_dt$rid[which(world_dt$iso3 == id | world_dt$adm0_a3 == id)]

name_lut <- bind_rows(world_dt %>% transmute(nm = str_to_lower(geounit_new), id = coalesce(iso3, adm0_a3)),
                      world_dt %>% transmute(nm = str_to_lower(admin0_name), id = coalesce(iso3, adm0_a3))) %>%
  filter(!is.na(nm), !is.na(id)) %>% distinct(nm, .keep_all = TRUE)

cat("\n── Distinct pairs in the occurrence data ──\n")

# 3. Distinct pairs of coordinate and country ---------------------------------
ds <- open_dataset(F_PARQUET, partitioning = hive_partition(source = utf8(), release = utf8()))
cmb <- ds %>%
  select(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude, country, countryCode) %>%
  group_by(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude, country, countryCode) %>%
  summarise(n = n(), .groups = "drop") %>% collect() %>%
  mutate(coord_key = make_key(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude),
         ctry_key  = make_key(country, countryCode))
cat(sprintf("  distinct combinations: %s | records: %s\n",
            format(nrow(cmb), big.mark = ","), format(sum(cmb$n), big.mark = ",")))

cat("\n── Written countries ──\n")

# 4. Written country ----------------------------------------------------------
# Read from the two-letter code and the name; left empty if they disagree
ctry <- cmb %>% group_by(ctry_key) %>%
  summarise(country = first(country), countryCode = first(countryCode), n = sum(n), .groups = "drop")

fix_name <- function(x) {
  x <- blank(x)
  hit <- x %in% names(COUNTRY_NAME_FIX)
  x[hit] <- unname(COUNTRY_NAME_FIX[x[hit]])
  x
}
ctry <- ctry %>%
  mutate(nm   = fix_name(country),
         cc   = str_to_upper(blank(countryCode)),
         iso_c = unname(ISO2_TO_ISO3[cc]),
         iso_c = if_else(!is.na(iso_c) & iso_c %in% c(world_dt$iso3, world_dt$adm0_a3), iso_c, NA_character_),
         iso_n = name_lut$id[match(str_to_lower(nm), name_lut$nm)],
         cc_n  = if_else(str_detect(coalesce(nm, ""), "^[A-Z]{2}$") & nm != "NA", unname(ISO2_TO_ISO3[nm]), NA_character_),
         iso_n = coalesce(iso_n, if_else(!is.na(cc_n) & cc_n %in% c(world_dt$iso3, world_dt$adm0_a3), cc_n, NA_character_)),
         conflict = !is.na(iso_c) & !is.na(iso_n) & sov_of(iso_c) != sov_of(iso_n),
         decl = case_when(conflict ~ NA_character_, !is.na(iso_c) ~ iso_c, TRUE ~ iso_n),
         decl_via = case_when(conflict ~ "conflict", !is.na(iso_c) ~ "code", !is.na(iso_n) ~ "name",
                              TRUE ~ "none"))
ctry <- ctry %>% mutate(amb = if_else(is.na(decl) & str_to_lower(blank(country)) %in% names(COUNTRY_SEVERAL),
                                      str_to_lower(blank(country)), NA_character_))
cat(sprintf("  distinct (country, code): %d | understood: %d | several possible countries: %d | code and name disagree: %d\n",
            nrow(ctry), sum(!is.na(ctry$decl)), sum(!is.na(ctry$amb)), sum(ctry$conflict)))
cat("  Biggest written countries NOT understood (name or code written but no country):\n")
print(ctry %>% filter(is.na(decl), !is.na(country) | !is.na(countryCode)) %>% arrange(desc(n)) %>%
        select(country, countryCode, decl_via, n) %>% head(25), n = 25)

# 5. Pairs to check -----------------------------------------------------------
cr <- readRDS(F_COORDS) %>% select(coord_key, lat_clean, lon_clean, coord_status, lat_raw, lon_raw)
pairs <- cmb %>% group_by(coord_key, ctry_key) %>% summarise(n = sum(n), .groups = "drop") %>%
  inner_join(cr, by = "coord_key") %>%
  filter(coord_status %in% c("resolved", "pending_rescale")) %>%
  left_join(ctry %>% select(ctry_key, decl, amb), by = "ctry_key")

cat(sprintf("\n── Pairs to check: %s (resolved: %s | to rescale: %s) ──\n",
            format(nrow(pairs), big.mark = ","), format(sum(pairs$coord_status == "resolved"), big.mark = ","),
            format(sum(pairs$coord_status == "pending_rescale"), big.mark = ",")))

# 6. Functions ----------------------------------------------------------------
assign_states <- function(lat, lon, rows = world_dt$rid) {
  n <- length(lat); idx <- rep(NA_integer_, n); how <- rep(NA_character_, n)
  if (n == 0L) return(tibble(rid = idx, how = how))
  polys <- world_sf[rows, ]
  pts   <- st_as_sf(data.frame(lon = lon, lat = lat), coords = c("lon", "lat"), crs = 4326L)
  hit   <- st_intersects(pts, polys)
  inp   <- lengths(hit) > 0L
  idx[inp] <- rows[vapply(hit[inp], `[`, 1L, 1L)]; how[inp] <- "in_polygon"
  rem <- which(!inp)
  if (length(rem) > 0L) {
    pr <- pts[rem, ]
    nn <- st_nearest_feature(pr, polys)
    d  <- as.numeric(st_distance(pr, polys[nn, ], by_element = TRUE))
    ok <- d < TOL_M
    idx[rem[ok]] <- rows[nn[ok]]; how[rem[ok]] <- "nearest"
  }
  tibble(rid = idx, how = how)
}
assign_chunks <- function(lat, lon) {
  n <- length(lat); parts <- split(seq_len(n), ceiling(seq_len(n) / CHUNK))
  map_dfr(seq_along(parts), function(k) {
    i <- parts[[k]]; cat(sprintf("  points %s / %s\n", format(max(i), big.mark = ","), format(n, big.mark = ",")))
    assign_states(lat[i], lon[i])
  })
}
near <- function(lat, lon, rows) !is.na(assign_states(lat, lon, rows)$rid)

# 7. Points on the map --------------------------------------------------------
cat("\n── Resolved points on the map ──\n")
res <- pairs %>% filter(coord_status == "resolved")
pt  <- res %>% distinct(lat_clean, lon_clean)
pt  <- bind_cols(pt, assign_chunks(pt$lat_clean, pt$lon_clean)) %>%
  rename(rid_sp = rid, how_sp = how)
res <- res %>% left_join(pt, by = c("lat_clean", "lon_clean")) %>%
  mutate(iso_sp = world_dt$iso3[rid_sp], sov_sp = world_dt$sov[rid_sp],
         sov_decl = sov_of(decl),
         sp_status = case_when(is.na(rid_sp) ~ "not_on_land",
                               is.na(decl) ~ "no_written_country",
                               sov_sp == sov_decl ~ "ok",
                               TRUE ~ "mismatch"),
         lat_final = lat_clean, lon_final = lon_clean, sp_method = how_sp, rid = rid_sp)
cat("  First verdict (before any fix):\n")
print(res %>% count(sp_status, wt = n, name = "records"))

# 8. Names shared by several countries ----------------------------------------
# The position of the point decides
cat("\n── Names with several possible countries ──\n")
sev <- res %>% filter(sp_status == "no_written_country", !is.na(amb)) %>% distinct(amb) %>% pull(amb)
for (k in sev) {
  ids <- COUNTRY_SEVERAL[[k]]; sv <- sov_of(ids)
  i   <- which(res$sp_status == "no_written_country" & res$amb %in% k)
  m  <- match(res$sov_sp[i], sv)
  a  <- !is.na(m) & !is.na(res$sov_sp[i])
  res$decl[i[a]] <- ids[m[a]]; res$sp_status[i[a]] <- "ok"
  j <- i[!a]
  if (length(j) > 0L) {
    h  <- do.call(cbind, lapply(ids, function(id) { r <- rows_of(id); if (length(r) == 0L) rep(FALSE, length(j)) else near(res$lat_clean[j], res$lon_clean[j], r) }))
    ns <- apply(h, 1, function(z) n_distinct(sv[z]))
    b  <- ns == 1L
    res$decl[j[b]] <- ids[apply(h[b, , drop = FALSE], 1, which.max)]; res$sp_status[j[b]] <- "ok_near_border"
    for (t in j[b]) {
      r <- assign_states(res$lat_clean[t], res$lon_clean[t], rows_of(res$decl[t]))
      res$rid[t] <- r$rid; res$sp_method[t] <- r$how
    }
  }
  cat(sprintf("  %-38s records: %6d | placed in a possible country: %6d | near the border of one: %4d | left without country: %6d\n",
              k, sum(res$n[res$amb %in% k]), sum(res$n[res$amb %in% k & res$sp_status == "ok"]),
              sum(res$n[res$amb %in% k & res$sp_status == "ok_near_border"]), sum(res$n[res$amb %in% k & res$sp_status == "no_written_country"])))
}
if (length(sev) == 0L) cat("  none\n")

# 9. Points outside the written country ---------------------------------------
# Near the border, or fixed by one swap or sign change only
cat("\n── Mismatches ──\n")
CAND <- list(swap = \(a, o) list(a = o, o = a), neg_lat = \(a, o) list(a = -a, o = o),
             neg_lon = \(a, o) list(a = a, o = -o), neg_both = \(a, o) list(a = -a, o = -o),
             swap_neg_lat = \(a, o) list(a = -o, o = a), swap_neg_lon = \(a, o) list(a = o, o = -a),
             swap_neg_both = \(a, o) list(a = -o, o = -a))
for (d in unique(res$decl[res$sp_status == "mismatch"])) {
  i    <- which(res$sp_status == "mismatch" & res$decl == d)
  rows <- rows_of(d)
  if (length(rows) == 0L) { res$sp_status[i] <- "wrong_country"; next }
  a <- assign_states(res$lat_clean[i], res$lon_clean[i], rows)
  nb <- !is.na(a$rid)
  res$sp_status[i[nb]] <- "ok_near_border"; res$rid[i[nb]] <- a$rid[nb]; res$sp_method[i[nb]] <- a$how[nb]
  j <- i[!nb]; if (length(j) == 0L) next
  tab <- as_tibble(map(CAND, function(f) {
    v  <- f(res$lat_clean[j], res$lon_clean[j])
    ok <- lat_ok(v$a) & lon_ok(v$o)
    ok[ok] <- near(v$a[ok], v$o[ok], rows)
    ok
  }))
  n_ok <- rowSums(tab)
  one  <- which(n_ok == 1L)
  for (k in one) {
    nm <- names(tab)[which(unlist(tab[k, ]))]
    v  <- CAND[[nm]](res$lat_clean[j[k]], res$lon_clean[j[k]])
    r  <- assign_states(v$a, v$o, rows)
    res$lat_final[j[k]] <- v$a; res$lon_final[j[k]] <- v$o
    res$rid[j[k]] <- r$rid; res$sp_method[j[k]] <- paste0(nm, "_", r$how)
    res$sp_status[j[k]] <- "swap_fixed"
  }
  res$sp_status[j[n_ok != 1L]] <- "wrong_country"
}
print(res %>% count(sp_status, wt = n, name = "records"))

# 10. Numbers out of range ----------------------------------------------------
# Divided by powers of ten; applied only if one solution fits the country
cat("\n── Rescaling ──\n")
rs <- pairs %>% filter(coord_status == "pending_rescale") %>%
  mutate(lat_final = NA_real_, lon_final = NA_real_, rid = NA_integer_, sp_method = NA_character_,
         sp_status = "unresolved")
g_same <- crossing(d = DIVISORS, sl = c(1, -1), so = c(1, -1)) %>% mutate(dl = d, dlo = d)
g_all  <- crossing(dl = DIVISORS, dlo = DIVISORS, sl = c(1, -1), so = c(1, -1))
STAGES <- list(same = list(g = g_same, sw = FALSE), same_swap = list(g = g_same, sw = TRUE),
               all = list(g = g_all, sw = FALSE), all_swap = list(g = g_all, sw = TRUE))
for (d in unique(na.omit(rs$decl))) {
  rows <- rows_of(d); if (length(rows) == 0L) next
  todo <- which(rs$decl == d & rs$sp_status == "unresolved")
  for (st in names(STAGES)) {
    if (length(todo) == 0L) break
    g  <- STAGES[[st]]$g
    la <- if (STAGES[[st]]$sw) rs$lon_raw[todo] else rs$lat_raw[todo]
    lo <- if (STAGES[[st]]$sw) rs$lat_raw[todo] else rs$lon_raw[todo]
    cand <- crossing(i = seq_along(todo), g) %>%
      mutate(la_c = la[i] * sl / dl, lo_c = lo[i] * so / dlo) %>%
      filter(lat_ok(la_c), lon_ok(lo_c))
    if (nrow(cand) == 0L) next
    cand$ok <- near(cand$la_c, cand$lo_c, rows)
    win <- cand %>% filter(ok) %>% group_by(i) %>% filter(n() == 1L) %>% ungroup()
    amb <- cand %>% filter(ok) %>% count(i) %>% filter(n > 1L) %>% pull(i)
    for (k in seq_len(nrow(win))) {
      t <- todo[win$i[k]]; r <- assign_states(win$la_c[k], win$lo_c[k], rows)
      rs$lat_final[t] <- win$la_c[k]; rs$lon_final[t] <- win$lo_c[k]; rs$rid[t] <- r$rid
      rs$sp_method[t] <- sprintf("rescale_%s_div%g_%g", st, win$dl[k], win$dlo[k]); rs$sp_status[t] <- "rescaled"
    }
    todo <- setdiff(todo, todo[c(win$i, amb)])
  }
}
print(rs %>% count(sp_status, wt = n, name = "records"))

# 11. Attributes, checks and save ---------------------------------------------
new <- bind_rows(res, rs) %>%
  mutate(iso3_sp = world_dt$iso3[rid], adm0_sp = world_dt$adm0_a3[rid], sov_sp = world_dt$sov[rid],
         geounit_sp = world_dt$geounit_new[rid], admin0_sp = world_dt$admin0_name[rid],
         adm1_part_id = world_dt$adm1_part_id[rid], adm1_name = world_dt$adm1_name_fixed[rid],
         country_ok = case_when(sp_status %in% c("ok", "ok_near_border", "swap_fixed", "rescaled") ~ TRUE,
                                sp_status == "wrong_country" ~ FALSE, TRUE ~ NA)) %>%
  select(coord_key, ctry_key, n, decl, lat_final, lon_final, sp_status, sp_method, country_ok,
         iso3_sp, adm0_sp, sov_sp, geounit_sp, admin0_sp, adm1_part_id, adm1_name)

cat("\n── Checks ──\n")
ck(!anyDuplicated(new[c("coord_key", "ctry_key")]), "one row per pair")
ck(all(lat_ok(new$lat_final) | is.na(new$lat_final)) && all(lon_ok(new$lon_final) | is.na(new$lon_final)),
   "every final coordinate is inside the valid range")
ck(all(!is.na(new$lat_final) | new$sp_status == "unresolved"), "only unresolved pairs have no coordinate")
wn(sum(new$sp_status == "swap_fixed" & is.na(new$country_ok)), "fixed pairs without a country")

reg <- new %>% select(-n)
saveRDS(reg, F_SP)
cat("\n── Summary (records) ──\n")
print(new %>% count(sp_status, wt = n, name = "records") %>% arrange(desc(records)))
cat("\n  Methods of the fixed pairs:\n")
print(new %>% filter(sp_status %in% c("swap_fixed", "rescaled")) %>% count(sp_method, wt = n, name = "records") %>%
        arrange(desc(records)), n = 30)
cat(sprintf("\n  Saved: %s (%s rows)\n", F_SP, format(nrow(reg), big.mark = ",")))
