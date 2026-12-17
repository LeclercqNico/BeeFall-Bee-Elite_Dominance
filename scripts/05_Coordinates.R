###############################################################################
# 05 - Coordinates
# Goal:   one latitude and longitude per combination of the raw coordinate fields
# Author: Nicolas Leclercq
#
# Input:  data/02_standardized/ (coordinate fields only)
#         05a_Coordinate_Decisions.R
# Output: data/10_registries/coords_registry.rds
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(purrr)
  library(arrow)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
COORD_COLS <- c("decimalLatitude", "decimalLongitude", "verbatimLatitude", "verbatimLongitude")
F_REG      <- file.path(reg_dir, "coords_registry.rds")
source(here::here("scripts", "05a_Coordinate_Decisions.R"), encoding = "UTF-8")

# 2. Functions ----------------------------------------------------------------
NO_COORD <- c("0", "0.0", "00", "000", "", "NA", "na", "NaN", "NULL", "null", "N/A", "?", "0/0",
              "unknown", "Unknown", "Upper Marlboro", "Sands Rd.",
              "deconsiderado", "desconsiderado", "desconsiderar", "descosiderar",
              "desclassificado", "desclassificado (meliponario)", "desconsiderada",
              "no confiavel", "no confirmado", "no confivel")

FILLER <- c("99 99 99 N", "999 99 99 E", "999 99 99 W", "99 99 99 N ; 99 99 99 N",
            "999 99 99 E ; 999 99 99 E", "999 99 99 W ; 999 99 99 W",
            "9999 9999 99 N", "9999 9999 99 E")

as_num <- function(x) suppressWarnings(as.numeric(x))
yes    <- function(x) x %in% TRUE

clean_txt <- function(x) {
  x <- iconv(as.character(x), from = "UTF-8", to = "UTF-8", sub = "")
  x <- str_squish(x)
  if_else(x %in% NO_COORD, NA_character_, x)
}

fix_dec <- function(x) {
  x <- str_remove(x, "[,.]$")
  x <- if_else(yes(str_detect(x, "^-?\\d+,\\d+$")), str_replace_all(x, ",", "."), x)
  str_replace(x, "^--", "-")
}

lat_ok <- function(x) !is.na(x) & x >= -90  & x <= 90  & x != 0
lon_ok <- function(x) !is.na(x) & x >= -180 & x <= 180 & x != 0

take <- function(d, ok, lat, lon, src) {
  h <- d$status == "pending" & yes(ok)
  d %>% mutate(lat_clean    = if_else(h, lat, lat_clean),
               lon_clean    = if_else(h, lon, lon_clean),
               coord_source = if_else(h, src, coord_source),
               status       = if_else(h, "resolved", status))
}

show_state <- function(d, label) {
  cat(sprintf("  %-34s resolved %9d | pending %9d | empty %8d\n", label,
              sum(d$status == "resolved"), sum(d$status == "pending"), sum(d$status == "empty")))
}

dms_one <- function(x, type = "lat") {
  if (is.na(x) || str_trim(x) == "") return(NA_real_)
  x <- x %>%
    str_replace_all(regex("\\[degrees\\]", ignore_case = TRUE), "°") %>%
    str_replace_all("[º`]", "°") %>%
    str_replace_all('"+', '"') %>% str_trim()
  sg    <- if (type == "lat") { if (str_detect(x, "[Ss]")) -1 else 1 } else { if (str_detect(x, "[Ww]")) -1 else 1 }
  parts <- x %>% str_replace_all("[NSEWnsew°'\"\\s]", " ") %>% str_squish() %>%
    str_split("\\s+") %>% .[[1]] %>% as_num()
  parts <- parts[!is.na(parts)]
  if (length(parts) == 0) return(NA_real_)
  val <- if (length(parts) == 1) parts[1]
         else if (length(parts) == 2) parts[1] + parts[2] / 60
         else parts[1] + parts[2] / 60 + parts[3] / 3600
  val * sg
}

dms_glued <- function(x) {
  if (is.na(x) || str_trim(x) == "") return(NA_real_)
  sg <- if (str_detect(x, "[SsWw]")) -1 else 1
  parts <- x %>%
    str_replace_all("[NSEWnsew°'\"#?`º\\[\\]]", " ") %>%
    str_replace_all(regex("degrees", ignore_case = TRUE), " ") %>% str_squish() %>%
    str_split(" ") %>% .[[1]] %>% as_num()
  parts <- parts[!is.na(parts)]
  if (length(parts) == 0) return(NA_real_)
  if (length(parts) >= 2 && parts[2] > 60) {
    m <- as.character(round(parts[2]))
    parts[2] <- as_num(paste0(str_sub(m, 1, 2), ".", str_sub(m, 3)))
  }
  val <- if (length(parts) == 1) parts[1]
         else if (length(parts) == 2) parts[1] + parts[2] / 60
         else parts[1] + parts[2] / 60 + parts[3] / 3600
  val * sg
}

fix_dot <- function(x) {
  if (is.na(x)) return(x)
  if (str_detect(x, "^-?\\d+\\.\\d+\\.\\d+$")) str_replace(x, "(^-?\\d+\\.\\d+)\\.(\\d+$)", "\\1\\2") else x
}

read_pair <- function(vlat, vlon) {
  no     <- list(lat = NA_real_, lon = NA_real_, src = NA_character_)
  swp    <- (yes(str_detect(vlat, "[EeWw]")) & !yes(str_detect(vlat, "[NnSs]"))) |
            (yes(str_detect(vlon, "[NnSs]")) & !yes(str_detect(vlon, "[EeWw]")))
  a <- if (swp) vlon else vlat
  b <- if (swp) vlat else vlon
  if (is.na(a) && is.na(b)) return(no)
  zero <- "^0[°\\s]*0?[°'\\s]*[0\\s]*[NSEWnsew]?$"
  if (!is.na(a) && yes(str_detect(str_trim(a), zero))) return(no)
  if (!is.na(b) && yes(str_detect(str_trim(b), zero))) return(no)
  la <- tryCatch(dms_one(a, "lat"), error = function(e) NA_real_)
  lo <- tryCatch(dms_one(b, "lon"), error = function(e) NA_real_)
  if (is.na(la) || is.na(lo)) return(no)
  list(lat = la, lon = lo, src = if (swp) "C3_verbatim_parsed_swapped" else "C3_verbatim_parsed")
}

fix_pair <- function(vlat, vlon, lraw, lnum) {
  no  <- list(lat = NA_real_, lon = NA_real_, src = NA_character_)
  scales <- c(10, 100, 1e3, 1e4, 1e5, 1e6)
  a <- as_num(fix_dot(vlat)); b <- as_num(fix_dot(vlon))
  if (lat_ok(a) && lon_ok(b)) return(list(lat = a, lon = b, src = "C4_double_dot_fixed"))
  if (is.na(a) && lat_ok(lraw)) a <- lraw
  if (lat_ok(a) && !is.na(b) && !lon_ok(b)) {
    for (s in scales) if (lon_ok(b / s)) return(list(lat = a, lon = b / s, src = "C4_lon_rescaled"))
  }
  if (!is.na(a) && !lat_ok(a) && lat_ok(b) && lon_ok(a)) return(list(lat = b, lon = a, src = "C4_lat_lon_swapped"))
  la <- tryCatch(dms_glued(vlat), error = function(e) NA_real_)
  lo <- tryCatch(dms_glued(vlon), error = function(e) NA_real_)
  if (lat_ok(la) && lon_ok(lo)) return(list(lat = la, lon = lo, src = "C4_dms_concat"))
  la <- tryCatch(dms_glued(vlon), error = function(e) NA_real_)
  lo <- tryCatch(dms_glued(vlat), error = function(e) NA_real_)
  if (lat_ok(la) && lon_ok(lo)) return(list(lat = la, lon = lo, src = "C4_dms_swapped"))
  if (lat_ok(lraw) && !is.na(lnum) && !lon_ok(lnum)) {
    for (s in scales) if (lon_ok(lnum / s)) return(list(lat = lraw, lon = lnum / s, src = "C4_decimal_lat_lon_rescaled"))
  }
  no
}

n_dec <- function(x) {
  s   <- formatC(abs(x), format = "f", digits = 10) %>% str_remove("0+$") %>% str_remove("\\.$")
  pos <- str_locate(s, "\\.")[, 1]
  if_else(is.na(x), NA_integer_, if_else(is.na(pos), 0L, as.integer(str_length(s) - pos)))
}

# 3. Distinct coordinate combinations -----------------------------------------
ds <- open_dataset(F_PARQUET, partitioning = hive_partition(source = utf8(), release = utf8()))
ck(all(COORD_COLS %in% names(ds)), "the merged file has the 4 coordinate columns")
dk <- ds %>% select(all_of(COORD_COLS)) %>% distinct() %>% collect() %>% as_tibble() %>%
  mutate(across(all_of(COORD_COLS), as.character),
         coord_key = make_key(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude)) %>%
  distinct(coord_key, .keep_all = TRUE)
cat(sprintf("  distinct coordinate combinations in the data: %d\n", nrow(dk)))

# 4. Working columns ----------------------------------------------------------
dk <- dk %>%
  mutate(la_w = fix_dec(clean_txt(decimalLatitude)),  lo_w = fix_dec(clean_txt(decimalLongitude)),
         va_w = clean_txt(verbatimLatitude),          vo_w = clean_txt(verbatimLongitude),
         la_n = as_num(la_w), lo_n = as_num(lo_w), va_n = as_num(va_w), vo_n = as_num(vo_w),
         has_v = !is.na(va_w) | !is.na(vo_w),
         lat_clean = NA_real_, lon_clean = NA_real_, coord_source = NA_character_,
         status = if_else((is.na(la_n) | la_n == 0) & (is.na(lo_n) | lo_n == 0) & !has_v, "empty", "pending"),
         coord_source = if_else(status == "empty", "A_no_coordinate_info", coord_source))
cat("\n  State of the rows before the steps:\n"); show_state(dk, "start")

# D. Valid decimal fields -----------------------------------------------------
cat("\n── D: valid decimal coordinates ──\n")
dk <- take(dk, lat_ok(dk$la_n) & lon_ok(dk$lo_n), dk$la_n, dk$lo_n, "D_decimal_valid")
show_state(dk, "after D")

# C1. Valid decimal verbatim fields -------------------------------------------
cat("\n── C1: valid decimal verbatim coordinates ──\n")
dk <- take(dk, dk$has_v & lat_ok(dk$va_n) & lon_ok(dk$vo_n), dk$va_n, dk$vo_n, "C1_verbatim_decimal_valid")
dk <- dk %>%
  mutate(v_fill = has_v & (va_w %in% FILLER | is.na(va_w) | yes(va_n == 0) |
                           vo_w %in% FILLER | is.na(vo_w) | yes(vo_n == 0)))
cat(sprintf("  verbatim pairs that are fillers or incomplete (not tried further): %d\n",
            sum(dk$status == "pending" & dk$v_fill)))
show_state(dk, "after C1")

# C3. Degrees, minutes, seconds -----------------------------------------------
cat("\n── C3: degrees-minutes-seconds ──\n")
todo <- which(dk$status == "pending" & dk$has_v & !dk$v_fill)
res  <- map2(dk$va_w[todo], dk$vo_w[todo], read_pair)
lat3 <- lon3 <- rep(NA_real_, nrow(dk)); src3 <- rep(NA_character_, nrow(dk))
lat3[todo] <- map_dbl(res, "lat"); lon3[todo] <- map_dbl(res, "lon"); src3[todo] <- map_chr(res, "src")
dk <- take(dk, lat_ok(lat3) & lon_ok(lon3), lat3, lon3, src3)
cat(sprintf("  rows read: %d\n", length(todo)))
show_state(dk, "after C3")

# C4. Other cases -------------------------------------------------------------
# Double dot, wrong scale, swapped values, glued minutes
cat("\n── C4: special cases ──\n")
todo <- which(dk$status == "pending" & dk$has_v & !dk$v_fill)
res  <- pmap(list(dk$va_w[todo], dk$vo_w[todo], dk$la_n[todo], dk$lo_n[todo]), fix_pair)
lat4 <- lon4 <- rep(NA_real_, nrow(dk)); src4 <- rep(NA_character_, nrow(dk))
lat4[todo] <- map_dbl(res, "lat"); lon4[todo] <- map_dbl(res, "lon"); src4[todo] <- map_chr(res, "src")
dk <- take(dk, lat_ok(lat4) & lon_ok(lon4), lat4, lon4, src4)
cat(sprintf("  rows tried: %d\n", length(todo)))
show_state(dk, "after C4")

# Unread rows -----------------------------------------------------------------
# pending_rescale: rescaled later with the help of the country
cat("\n── Rows no step could read ──\n")
resc <- dk$status == "pending" & !is.na(dk$la_n) & !is.na(dk$lo_n) & dk$la_n != 0 & dk$lo_n != 0
dk <- dk %>%
  mutate(coord_source = case_when(resc                       ~ "pending_rescale",
                                  status == "pending" & v_fill ~ "C2_verbatim_filler_or_incomplete",
                                  status == "pending" & has_v  ~ "C5_verbatim_unreadable",
                                  status == "pending"          ~ "D4_incomplete_decimal",
                                  TRUE                         ~ coord_source),
         status = case_when(resc ~ "pending_rescale", status == "pending" ~ "unusable", TRUE ~ status))
show_state(dk, "final")
cat(sprintf("  pending_rescale: %d | unusable: %d\n", sum(dk$status == "pending_rescale"), sum(dk$status == "unusable")))

# Manual decisions ------------------------------------------------------------
cat("\n── Hand-checked coordinates ──\n")
man <- COORD_MAN %>%
  mutate(coord_key = make_key(decimalLatitude, decimalLongitude, verbatimLatitude, verbatimLongitude)) %>%
  distinct(coord_key, .keep_all = TRUE) %>% select(coord_key, m_lat = lat, m_lon = lon)
dk <- dk %>% left_join(man, by = "coord_key") %>%
  mutate(m_ok = status %in% c("pending_rescale", "unusable") & lat_ok(m_lat) & lon_ok(m_lon),
         lat_clean    = if_else(m_ok, m_lat, lat_clean),
         lon_clean    = if_else(m_ok, m_lon, lon_clean),
         coord_source = if_else(m_ok, "M_manual_check", coord_source),
         status       = if_else(m_ok, "resolved", status))
cat(sprintf("  manual decisions: %d | applied: %d | not applied (row already read or absent): %d\n",
            nrow(man), sum(dk$m_ok), nrow(man) - sum(dk$m_ok)))
show_state(dk, "after manual checks")

# Decimal precision -----------------------------------------------------------
dk <- dk %>%
  mutate(prec = pmin(n_dec(lat_clean), n_dec(lon_clean)),
         prec_flag = case_when(is.na(prec) ~ NA_character_,
                               prec == 0L  ~ "0_deg",
                               prec == 1L  ~ "1_dec",
                               prec == 2L  ~ "2_dec",
                               prec == 3L  ~ "3_dec",
                               TRUE        ~ "4plus_dec"))

# Checks ----------------------------------------------------------------------
cat("\n── Checks ──\n")
ck(!anyDuplicated(dk$coord_key), "one row per coordinate combination")
ck(!any(dk$status == "pending"), "no row is left pending")
ck(all(dk$status != "resolved" | (lat_ok(dk$lat_clean) & lon_ok(dk$lon_clean))), "every resolved coordinate is inside the valid range")
ck(all(dk$status == "resolved" | is.na(dk$lat_clean)), "only resolved rows have a coordinate")
ck(!any(is.na(dk$coord_source)), "every row has a source")

cat("\n── Summary (distinct combinations) ──\n")
print(dk %>% count(status, sort = TRUE))
cat("\n  How the coordinates were obtained:\n")
print(dk %>% count(coord_source, sort = TRUE), n = 30)
cat("\n  Decimal precision of the resolved coordinates:\n")
print(dk %>% filter(status == "resolved") %>% count(prec_flag))

# Save ------------------------------------------------------------------------
reg <- dk %>%
  transmute(coord_key, lat_clean, lon_clean, coord_source, coord_status = status,
            lat_raw = if_else(status == "pending_rescale", la_n, NA_real_),
            lon_raw = if_else(status == "pending_rescale", lo_n, NA_real_),
            coord_prec = prec, coord_prec_flag = prec_flag)
saveRDS(reg, F_REG)
cat(sprintf("\n  Saved: %s (%d rows)\n", F_REG, nrow(reg)))
