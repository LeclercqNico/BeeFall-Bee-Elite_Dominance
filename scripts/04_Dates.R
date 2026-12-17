###############################################################################
# 04 - Dates
# Goal:   one clean date per combination of the raw date fields
# Author: Nicolas Leclercq
#
# Input:  data/02_standardized/ (date fields only)
#         04a_Date_Decisions.R
#         data/04_date_review/review_unusable_exact.csv
# Output: data/10_registries/dates_registry.rds
#
# A date that cannot be read with certainty is left empty.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(arrow)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
MIN_Y    <- 1750L
MAX_Y    <- 2026L
CUR2     <- MAX_Y %% 100L

F_UNUSABLE <- file.path(DATA_ROOT, "04_date_review", "review_unusable_exact.csv")
F_REG      <- file.path(reg_dir, "dates_registry.rds")
source(here::here("scripts", "04a_Date_Decisions.R"), encoding = "UTF-8")
ck(file.exists(F_UNUSABLE), "list of unusable dates present")

# 2. Functions ----------------------------------------------------------------
NO_VALUE <- c("", "NA", "Na", "na", "NaN", "nan", "NULL", "null", "N/A", "//", "?",
              "0", "00", "000", "0000", "0000/00/00", "0000-00-00")

clean_txt <- function(x) {
  x <- iconv(as.character(x), from = "UTF-8", to = "UTF-8", sub = "")
  x <- str_squish(x)
  if_else(x %in% NO_VALUE, NA_character_, x)
}

as_int <- function(x) suppressWarnings(as.integer(x))
yes    <- function(x) x %in% TRUE

year_ok <- function(y) { y <- as_int(y); !is.na(y) & y >= MIN_Y & y <= MAX_Y }

is_ymd <- function(x) yes(str_detect(x, "^\\d{4}-\\d{2}-\\d{2}$")) & !is.na(as.Date(x, format = "%Y-%m-%d"))
is_ym  <- function(x) yes(str_detect(x, "^\\d{4}-\\d{2}$"))        & !is.na(as.Date(paste0(x, "-01"), format = "%Y-%m-%d"))

mk_ymd <- function(y, m, d) {
  y <- as_int(y); m <- as_int(m); d <- as_int(d)
  if_else(!is.na(y) & !is.na(m) & !is.na(d), sprintf("%04d-%02d-%02d", y, m, d), NA_character_)
}
mk_ym <- function(y, m) {
  y <- as_int(y); m <- as_int(m)
  if_else(!is.na(y) & !is.na(m), sprintf("%04d-%02d", y, m), NA_character_)
}

y2_to_y4 <- function(y2) { y2 <- as_int(y2); if_else(y2 <= 30L, 2000L + y2, 1900L + y2) }

MONTHS <- c(jan = 1L, january = 1L, janv = 1L, janvier = 1L,
            feb = 2L, february = 2L, fevr = 2L, fevrier = 2L,
            mar = 3L, march = 3L, mars = 3L,
            apr = 4L, april = 4L, avr = 4L, avril = 4L,
            may = 5L, mei = 5L, mai = 5L,
            jun = 6L, june = 6L, juni = 6L, juin = 6L,
            jul = 7L, july = 7L, juli = 7L, juil = 7L, juillet = 7L,
            aug = 8L, august = 8L, aout = 8L,
            sep = 9L, sept = 9L, september = 9L, septembre = 9L,
            oct = 10L, october = 10L, octobre = 10L,
            nov = 11L, november = 11L, novembre = 11L,
            dec = 12L, december = 12L, decembre = 12L,
            i = 1L, ii = 2L, iii = 3L, iv = 4L, v = 5L, vi = 6L,
            vii = 7L, viii = 8L, ix = 9L, x = 10L, xi = 11L, xii = 12L)
month_to_int <- function(x) {
  x0 <- x %>% as.character() %>% str_remove_all("\\.") %>% str_squish() %>% str_to_lower()
  x0 <- if_else(x0 %in% c("", "na", "nan", "null"), NA_character_, x0)
  coalesce(as_int(x0), unname(MONTHS[x0]))
}

hit <- function(ok, clean, prec, src, status = "resolved") {
  ok <- yes(ok)
  tibble(clean  = if_else(ok, clean,  NA_character_),
         prec   = if_else(ok, prec,   NA_character_),
         src    = if_else(ok, src,    NA_character_),
         status = if_else(ok, status, NA_character_))
}
first_hit <- function(...) {
  rules <- list(...)
  out   <- rules[[1]]
  for (r in rules[-1]) {
    take <- is.na(out$src) & !is.na(r$src)
    out[take, ] <- r[take, ]
  }
  out
}
apply_step <- function(d, r) {
  h <- d$status == "pending" & !is.na(r$src)
  d %>% mutate(eventDate_clean     = if_else(h, r$clean,  eventDate_clean),
               eventDate_precision = if_else(h, r$prec,   eventDate_precision),
               date_source         = if_else(h, r$src,    date_source),
               status              = if_else(h, r$status, status))
}

ymd_in <- function(x, pat, src) {
  s <- str_match(x, pat)[, 2]
  hit(is_ymd(s) & year_ok(str_sub(s, 1, 4)), s, "day", src)
}
date3 <- function(x, pat, ord, src) {
  g <- str_match(x, pat)
  k <- strsplit(ord, "")[[1]]
  d <- g[, 1 + which(k == "d")]
  m <- g[, 1 + which(k == "m")]
  y <- as_int(g[, 1 + which(k == "y")])
  s <- mk_ymd(y, month_to_int(m), d)
  hit(is_ymd(s) & year_ok(y), s, "day", src)
}

show_state <- function(d, label) {
  cat(sprintf("  %-34s resolved %8d | unusable %6d | pending %8d | empty %7d\n", label,
              sum(d$status == "resolved"), sum(d$status == "unusable"),
              sum(d$status == "pending"),  sum(d$status == "empty")))
}

# 3. Distinct date combinations -----------------------------------------------
ds <- open_dataset(F_PARQUET, partitioning = hive_partition(source = utf8(), release = utf8()))
ck(all(DATE_COLS %in% names(ds)), "the merged file has the 5 date columns")
dk <- ds %>% select(all_of(DATE_COLS)) %>% distinct() %>% collect() %>% as_tibble() %>%
  mutate(across(all_of(DATE_COLS), as.character),
         date_key = make_key(eventDate, verbatimEventDate, year, month, day)) %>%
  distinct(date_key, .keep_all = TRUE)
cat(sprintf("  distinct date combinations in the data: %d\n", nrow(dk)))

# 4. Working columns ----------------------------------------------------------
dk <- dk %>%
  mutate(ev = clean_txt(eventDate), vb = clean_txt(verbatimEventDate),
         yw = clean_txt(year),      mw = clean_txt(month), dw = clean_txt(day),
         yw = if_else(yes(str_length(yw) == 3 & between(as_int(yw), 900L, 999L)), as.character(as_int(yw) + 1000L), yw),
         yw = if_else(year_ok(yw), yw, NA_character_),
         yn = as_int(yw), mn = month_to_int(mw), dn = as_int(dw),
         y_ok = year_ok(yn),
         m_ok = !is.na(mn) & mn >= 1L & mn <= 12L,
         d_ok = !is.na(dn) & dn >= 1L & dn <= 31L,
         eventDate_clean = NA_character_, eventDate_precision = NA_character_,
         date_source = NA_character_, date_conflict = FALSE,
         status = if_else(is.na(ev) & is.na(vb) & is.na(yw), "empty", "pending"))
cat("\n  State of the rows before the steps:\n"); show_state(dk, "start")

# S1. eventDate already valid -------------------------------------------------
cat("\n── S1: eventDate already valid ──\n")
dk <- dk %>% apply_step(first_hit(
  hit(is_ymd(dk$ev) & year_ok(str_sub(dk$ev, 1, 4)), dk$ev, "day",   "S1_eventDate_YMD"),
  hit(is_ym(dk$ev)  & year_ok(str_sub(dk$ev, 1, 4)), dk$ev, "month", "S1_eventDate_YM"),
  hit(yes(str_detect(dk$ev, "^\\d{4}$")) & year_ok(dk$ev), dk$ev, "year", "S1_eventDate_Y")))
show_state(dk, "after S1")

# S2. Other clear formats of eventDate ----------------------------------------
# A range gets the precision of the period it covers
cat("\n── S2: eventDate in another clear format ──\n")
x  <- dk$ev
x0 <- str_remove_all(x, "\\.")
iv <- str_match(x, "^(\\d{4}-\\d{2}-\\d{2})/(\\d{4}-\\d{2}-\\d{2})$")
i2 <- str_match(x, "^(\\d{4}-\\d{2}-\\d{2})/(\\d{2}-\\d{2})$")
i3 <- str_match(x, "^(\\d{4}-\\d{2}-\\d{2})/(\\d{2})$")
i4 <- str_match(x, "^(\\d{4}-\\d{2}-\\d{2})-(\\d{4}-\\d{2}-\\d{2})$")
range_rules <- function(s, e, src) {
  ok <- is_ymd(s) & is_ymd(e) & year_ok(str_sub(s, 1, 4)) & year_ok(str_sub(e, 1, 4))
  same_m <- str_sub(s, 1, 7) == str_sub(e, 1, 7); same_y <- str_sub(s, 1, 4) == str_sub(e, 1, 4)
  dy <- as_int(str_sub(e, 1, 4)) - as_int(str_sub(s, 1, 4))
  first_hit(
    hit(ok & s == e,               s,                "day",   src),
    hit(ok & s != e & same_m,      str_sub(s, 1, 7), "month", src),
    hit(ok & !same_m & same_y,     str_sub(s, 1, 4), "year",  src),
    hit(ok & dy == 1L,             str_sub(e, 1, 4), "year",  src),
    hit(ok & !same_y & !yes(dy == 1L), NA_character_, NA_character_, "S2_interval_multi_year", status = "unusable"))
}
ym2 <- str_match(x, "^(\\d{4}-\\d{2})/(\\d{4}-\\d{2})$")
ym_range_rules <- function(s, e, src) {
  ok <- is_ym(s) & is_ym(e) & year_ok(str_sub(s, 1, 4)) & year_ok(str_sub(e, 1, 4))
  dy <- as_int(str_sub(e, 1, 4)) - as_int(str_sub(s, 1, 4))
  first_hit(
    hit(ok & s == e,                  s,                "month", src),
    hit(ok & s != e & dy == 0L,       str_sub(s, 1, 4), "year",  src),
    hit(ok & dy == 1L,                str_sub(e, 1, 4), "year",  src),
    hit(ok & !yes(dy %in% c(0L, 1L)), NA_character_, NA_character_, "S2_interval_multi_year", status = "unusable"))
}
dm <- str_match(x0, "^(\\d{1,2})-([A-Za-z]+)-(\\d{2,4})$")
yy <- if_else(str_length(dm[, 4]) == 4, as_int(dm[, 4]),
              if_else(yes(dk$yn %% 100L == as_int(dm[, 4])), y2_to_y4(dm[, 4]), NA_integer_))
s_dm <- mk_ymd(yy, month_to_int(dm[, 3]), dm[, 2])
ym0  <- str_match(x, "^(\\d{4}-\\d{2})-00$")[, 2]
yr2  <- str_match(x, "^(\\d{4})/(\\d{4})$")
y_a  <- as_int(yr2[, 2]); y_b <- as_int(yr2[, 3])
ymt  <- str_match(x, "^(\\d{4}-\\d{2})-$")[, 2]
ymu  <- str_match(x, "^(\\d{4})-(\\d{1,2})$")
ym1  <- mk_ym(ymu[, 2], ymu[, 3])
dk <- dk %>% apply_step(first_hit(
  ymd_in(x, "^(\\d{4}-\\d{2}-\\d{2})[T ]", "S2_datetime"),
  date3(x, "^(\\d{4})-(\\d{1,2})-(\\d{1,2})$", "ymd", "S2_YMD_unpadded"),
  date3(x, "^(\\d{4})/(\\d{2})/(\\d{2})$", "ymd", "S2_YMD_slash"),
  range_rules(iv[, 2], iv[, 3], "S2_interval"),
  range_rules(i2[, 2], str_c(str_sub(i2[, 2], 1, 4), "-", i2[, 3]), "S2_interval_YMD_MMDD"),
  range_rules(i3[, 2], str_c(str_sub(i3[, 2], 1, 7), "-", i3[, 3]), "S2_interval_YMD_DD"),
  range_rules(i4[, 2], i4[, 3], "S2_double_YMD"),
  ymd_in(x, "^/(\\d{4}-\\d{2}-\\d{2})$",              "S2_leading_slash_YMD"),
  hit(is_ymd(s_dm) & year_ok(yy), s_dm, "day", "S2_DD_Mon_Y"),
  date3(x0, "^(\\d{1,2}) ([A-Za-z]+) (\\d{4})$", "dmy", "S2_DD_MonthName_YYYY"),
  date3(x,  "^(\\d{1,2})/(\\d{1,2})/(\\d{4})$",   "mdy", "S2_MDY"),
  hit(is_ym(ym0) & year_ok(str_sub(ym0, 1, 4)), ym0, "month", "S2_YM_day00"),
  hit(year_ok(y_a) & !is.na(y_b) & y_b == y_a, sprintf("%04d", y_a), "year", "S2_Y_slash_Y_same"),
  hit(year_ok(y_a) & year_ok(y_b) & y_b == y_a + 1L, sprintf("%04d", y_b), "year", "S2_Y_slash_Y_consecutive"),
  hit(year_ok(y_a) & !is.na(y_b) & y_b != y_a & y_b != y_a + 1L, NA_character_, NA_character_, "S2_interval_multi_year", status = "unusable"),
  ym_range_rules(ym2[, 2], ym2[, 3], "S2_interval_YM"),
  hit(is_ym(ymt) & year_ok(str_sub(ymt, 1, 4)), ymt, "month", "S2_YM_trailing_dash"),
  hit(is_ym(ym1) & year_ok(ymu[, 2]), ym1, "month", "S2_YM_unpadded")))
show_state(dk, "after S2")
cat(sprintf("  ranges over several years, left without date: %d\n", sum(dk$date_source %in% "S2_interval_multi_year")))

# S3. Date rebuilt from year, month and day -----------------------------------
cat("\n── S3: date rebuilt from year, month, day ──\n")
full_ok <- dk$y_ok & dk$m_ok & dk$d_ok & is_ymd(mk_ymd(dk$yn, dk$mn, dk$dn))
ym_ok   <- dk$y_ok & dk$m_ok
dk <- dk %>% apply_step(first_hit(
  hit(full_ok,   mk_ymd(dk$yn, dk$mn, dk$dn), "day",   "S3_YMD_parts"),
  hit(ym_ok,     mk_ym(dk$yn, dk$mn),         "month", "S3_YM_parts"),
  hit(dk$y_ok,   sprintf("%04d", dk$yn),      "year",  "S3_Y_parts")))
show_state(dk, "after S3")

# S4. Precision and contradictions --------------------------------------------
cat("\n── S4: precision and contradictions ──\n")
dk <- dk %>%
  mutate(ymd_p  = if_else(y_ok & m_ok & d_ok, mk_ymd(yn, mn, dn), NA_character_),
         ym_p   = if_else(y_ok & m_ok,        mk_ym(yn, mn),     NA_character_),
         ymd_ok = is_ymd(ymd_p),
         ym_ok  = is_ym(ym_p))

promote <- function(d, p, new, prec, tag) {
  p <- yes(p)
  d %>% mutate(eventDate_clean     = if_else(p, new,  eventDate_clean),
               eventDate_precision = if_else(p, prec, eventDate_precision),
               date_source         = if_else(p, str_c(date_source, tag), date_source))
}
p_day   <- with(dk, status == "resolved" & !yes(str_detect(date_source, "interval|double")) & eventDate_precision %in% "year" & ymd_ok & as_int(eventDate_clean) == yn)
dk      <- promote(dk, p_day, dk$ymd_p, "day", "+S4_promoted_to_day")
p_month <- with(dk, status == "resolved" & !yes(str_detect(date_source, "interval|double")) & eventDate_precision %in% "year" & ym_ok & !ymd_ok & as_int(eventDate_clean) == yn)
dk      <- promote(dk, p_month, dk$ym_p, "month", "+S4_promoted_to_month")
p_day2  <- with(dk, status == "resolved" & !yes(str_detect(date_source, "interval|double")) & eventDate_precision %in% "month" & ymd_ok & str_sub(ymd_p, 1, 7) == eventDate_clean)
dk      <- promote(dk, p_day2, dk$ymd_p, "day", "+S4_promoted_month_to_day")
cat(sprintf("  promoted to day (from year): %d | to month (from year): %d | to day (from month): %d\n",
            sum(yes(p_day)), sum(yes(p_month)), sum(yes(p_day2))))

vm    <- str_match(dk$vb, "^(\\d{1,2})/(\\d{1,2})/(\\d{4})$")
sm    <- str_match(dk$vb, "(?<![0-9])((?:19|20)[0-9]{2})(0[1-9]|1[0-2])(0[1-9]|[12][0-9]|3[01])")
dk <- dk %>%
  mutate(v_ymd  = mk_ymd(vm[, 4], vm[, 2], vm[, 3]),
         st_ymd = mk_ymd(sm[, 2], sm[, 3], sm[, 4]),
         st_ok  = is_ymd(st_ymd) & as_int(sm[, 2]) == yn,
         ey = as_int(str_sub(eventDate_clean, 1, 4)),
         em = as_int(str_sub(eventDate_clean, 6, 7)),
         ed = as_int(str_sub(eventDate_clean, 9, 10)),
         conf = status == "resolved" & str_detect(date_source, "^S[12]") & ymd_ok &
                !is.na(ey) & !is.na(yn) & ey != yn,
         conf = yes(conf),
         fix = case_when(
           !conf                                                 ~ NA_character_,
           !year_ok(ey)                                          ~ "S4_conflict_bad_year_replaced_by_parts",
           ey == yn & em == dn & ed == mn                        ~ "S4_conflict_month_day_swapped",
           yes(st_ok)                                            ~ "S4_conflict_verbatim_stamp",
           v_ymd == eventDate_clean                              ~ "+S4_conflict_cleared_by_verbatim",
           v_ymd == ymd_p & v_ymd != eventDate_clean             ~ "S4_conflict_eventDate_wrong_verbatim_confirmed",
           TRUE                                                  ~ NA_character_),
         use_parts = fix %in% c("S4_conflict_bad_year_replaced_by_parts", "S4_conflict_month_day_swapped",
                                "S4_conflict_eventDate_wrong_verbatim_confirmed"),
         use_stamp = fix %in% "S4_conflict_verbatim_stamp",
         eventDate_clean     = case_when(use_stamp ~ st_ymd, use_parts ~ ymd_p, TRUE ~ eventDate_clean),
         eventDate_precision = if_else(use_parts | use_stamp, "day", eventDate_precision),
         date_source         = case_when(use_parts | use_stamp ~ fix,
                                         fix %in% "+S4_conflict_cleared_by_verbatim" ~ str_c(date_source, fix),
                                         TRUE ~ date_source),
         date_conflict       = conf & is.na(fix)) %>%
  select(-ey, -em, -ed, -conf, -use_parts, -use_stamp, -st_ymd, -st_ok)
cat(sprintf("  contradictions settled: %d | still unsettled (checked in S8): %d\n",
            sum(!is.na(dk$fix)), sum(dk$date_conflict)))
dk <- dk %>% select(-fix, -v_ymd)
show_state(dk, "after S4")

# S5. Date as written on the label (verbatimEventDate) ------------------------
cat("\n── S5: verbatimEventDate ──\n")
v   <- dk$vb
v0  <- str_remove_all(v, "\\.")
v_t <- str_remove(v, "\\s+\\d{1,2}:\\d{2}(:\\d{2})?(\\s+[AP]M)?$")
y2  <- as_int(str_match(v0, "(?:^|[^0-9])'?(\\d{2})$")[, 2])
sure <- !is.na(y2) & y2 > 31L & y2 > CUR2 & year_ok(1900L + y2) & (is.na(dk$yn) | dk$yn %% 100L == y2)
yfull <- 1900L + y2
g1 <- str_match(v0, "^(\\d{1,2})[\\s_-]([A-Za-z]+)[\\s_-]'?(\\d{2})$")
s1 <- mk_ymd(yfull, month_to_int(g1[, 3]), g1[, 2])
g2 <- str_match(v0, "^(\\d{1,2})[/\\-](\\d{1,2})[/\\-]'?(\\d{2})$")
s2 <- mk_ymd(yfull, g2[, 3], g2[, 2])
g3 <- str_match(v0, "^([A-Za-z]+)[\\s_/-]'?(\\d{2})$")
s3 <- mk_ym(yfull, month_to_int(g3[, 2]))
yx <- as_int(str_extract(v, "[0-9]{4}"))
mo <- str_match(v0, "^([A-Za-z]+)-(\\d{4})$")
s_mo <- mk_ym(mo[, 3], month_to_int(mo[, 2]))
dk <- dk %>% apply_step(first_hit(
  hit(is_ymd(v) & year_ok(str_sub(v, 1, 4)), v, "day", "S5_verbatim_YMD"),
  date3(v_t, "^(\\d{1,2})/(\\d{1,2})/(\\d{4}).*$", "mdy", "S5_MDY_datetime"),
  date3(v0,  "^(\\d{1,2})-([A-Za-z]+)-(\\d{4})$",  "dmy", "S5_D_Mon_YYYY"),
  date3(v,   "^(\\d{1,2})/(\\d{1,2})/(\\d{4})$",   "dmy", "S5_DMY_slash"),
  date3(v,   "^(\\d{1,2})\\.(\\d{1,2})\\.(\\d{4})$", "dmy", "S5_DMY_dot"),
  hit(is_ym(s_mo) & year_ok(mo[, 3]), s_mo, "month", "S5_Mon_YYYY"),
  hit(yes(str_detect(v, "^\\d{4}$")) & year_ok(v), v, "year", "S5_Y_only"),
  hit(sure & is_ymd(s1), s1, "day",   "S5_unambiguous_2digit_year"),
  hit(sure & is_ymd(s2), s2, "day",   "S5_unambiguous_2digit_year"),
  hit(sure & is_ym(s3),  s3, "month", "S5_unambiguous_2digit_year"),
  hit(sure, sprintf("%04d", yfull), "year", "S5_unambiguous_2digit_year"),
  hit(year_ok(yx) & (is.na(dk$yn) | dk$yn == yx), sprintf("%04d", yx), "year", "S5_verbatim_year_extract")))
dk <- dk %>% apply_step(
  hit(yes(str_detect(dk$vb, "^\\d{1,2}/\\d{1,2}/\\d{4}")), NA_character_, NA_character_,
      "S5_MDY_year_impossible", status = "unusable"))
show_state(dk, "after S5")

two_dig <- yes(str_detect(dk$vb, "^\\d{1,2}[/\\-]\\d{1,2}[/\\-]\\d{2}$")) |
           yes(str_detect(dk$vb, "^\\d{1,2}[\\- ][A-Za-z]+[\\- ]\\d{2}$"))
no_year <- !dk$y_ok & !yes(str_detect(dk$ev, "\\d{4}")) & !yes(str_detect(dk$vb, "\\d{4}")) & !two_dig
dk <- dk %>% apply_step(hit(no_year, NA_character_, NA_character_,
                            "S5_no_year_information", status = "unusable"))
show_state(dk, "after S5b")

left <- dk$status == "pending"
dk <- dk %>% apply_step(hit(left, NA_character_, NA_character_,
                            case_when(two_dig ~ "S5_two_digit_year_century_unknown",
                                      yes(str_detect(dk$ev, "\\d{4}")) | yes(str_detect(dk$vb, "\\d{4}")) |
                                        !is.na(dk$yw) | !is.na(dk$yn) ~ "S5_implausible_year",
                                      TRUE ~ "S5_unreadable"), status = "unusable"))
print(dk %>% filter(date_source %in% c("S5_two_digit_year_century_unknown", "S5_implausible_year", "S5_unreadable")) %>%
        group_by(date_source) %>%
        summarise(rows = n(), examples = str_c(head(coalesce(vb, ev), 3), collapse = " | "), .groups = "drop"))
show_state(dk, "after S5c")

# S6. Manual decisions --------------------------------------------------------
cat("\n── S6: manual decisions ──\n")

rr <- DATE_MAN %>%
  mutate(date_key = make_key(eventDate, verbatimEventDate, year, month, day)) %>%
  transmute(date_key, m_clean = clean_txt(eventDate_clean)) %>%
  filter(!is.na(m_clean)) %>%
  distinct(date_key, .keep_all = TRUE)
dk <- dk %>%
  left_join(rr, by = "date_key") %>%
  mutate(man = !is.na(m_clean) & status != "empty",
         eventDate_clean     = if_else(man, m_clean, eventDate_clean),
         eventDate_precision = if_else(man, NA_character_, eventDate_precision),
         date_source         = if_else(man, "S6_resolve_csv", date_source),
         date_conflict       = if_else(man, FALSE, date_conflict),
         status              = if_else(man, "resolved", status)) %>%
  select(-m_clean, -man)
cat(sprintf("  dates read by hand: %d | found in the data: %d\n", nrow(rr), sum(rr$date_key %in% dk$date_key)))

ru <- read_csv(F_UNUSABLE, col_types = cols(.default = col_character()), na = c("", "NA"), progress = FALSE) %>%
  mutate(date_key = make_key(eventDate, verbatimEventDate, year, month, day)) %>%
  distinct(date_key)
dk <- dk %>%
  mutate(man = date_key %in% ru$date_key & status != "empty",
         eventDate_clean     = if_else(man, NA_character_, eventDate_clean),
         eventDate_precision = if_else(man, NA_character_, eventDate_precision),
         date_source         = if_else(man, "S6_unusable_csv", date_source),
         date_conflict       = if_else(man, FALSE, date_conflict),
         status              = if_else(man, "unusable", status)) %>%
  select(-man)
cat(sprintf("  unusable dates listed: %d | found in the data: %d\n", nrow(ru), sum(ru$date_key %in% dk$date_key)))
show_state(dk, "after S6")

# S7. Final format ------------------------------------------------------------
final_format <- function(x) {
  x  <- clean_txt(x)
  x2 <- if_else(yes(str_detect(x, "^\\d{2}[-/]\\d{2}[-/]\\d{4}$")),
                str_c(str_sub(x, 7, 10), str_sub(x, 4, 5), str_sub(x, 1, 2), sep = "-"), x)
  case_when(is_ymd(x2) & year_ok(str_sub(x2, 1, 4))                       ~ x2,
            is_ym(x2)  & year_ok(str_sub(x2, 1, 4))                       ~ x2,
            yes(str_detect(x2, "^\\d{4}$")) & year_ok(x2)                 ~ x2,
            TRUE                                                          ~ NA_character_)
}
dk <- dk %>%
  mutate(eventDate_clean = final_format(eventDate_clean),
         status = if_else(status == "resolved" & is.na(eventDate_clean), "unusable", status),
         eventDate_precision = case_when(is.na(eventDate_clean)          ~ NA_character_,
                                         str_length(eventDate_clean) == 10 ~ "day",
                                         str_length(eventDate_clean) == 7  ~ "month",
                                         TRUE                              ~ "year"))
cat("\n── S7: final format ──\n"); show_state(dk, "after S7")

# S8. Suspicious years --------------------------------------------------------
# A year is changed only when two sources agree
dk <- dk %>%
  mutate(yc = as_int(str_sub(eventDate_clean, 1, 4)),
         yp = if_else(y_ok, yn, NA_integer_),
         yv = as_int(str_extract(vb, "[0-9]{4}")),
         yv = if_else(year_ok(yv), yv, NA_integer_),
         sus = yes(status == "resolved" & !str_starts(date_source, "S6") & !is.na(yp) & !is.na(yc) & yp != yc) |
               date_conflict,
         maj = case_when(yc == yv ~ yc,
                         yp == yv ~ yp,
                         TRUE     ~ NA_integer_),
         new = case_when(yes(maj == yp) & ymd_ok ~ ymd_p,
                         yes(maj == yp) & ym_ok  ~ ym_p,
                         yes(maj == yp)          ~ sprintf("%04d", maj),
                         TRUE                    ~ NA_character_),
         to_fix       = sus & !is.na(maj) & yes(maj != yc) & !is.na(final_format(new)),
         date_suspect = sus & is.na(maj),
         eventDate_clean = case_when(to_fix ~ new, date_suspect ~ NA_character_, TRUE ~ eventDate_clean),
         date_source = case_when(to_fix       ~ str_c(date_source, "+S8_year_fix"),
                                 date_suspect ~ str_c(date_source, "+S8_unresolved_conflict"),
                                 TRUE         ~ date_source),
         status = if_else(date_suspect, "unusable", status))
cat(sprintf("  suspicious dates: %d | corrected (two sources agree): %d | set to empty (no agreement): %d\n",
            sum(dk$sus), sum(dk$to_fix), sum(dk$date_suspect)))
dk <- dk %>% select(-yc, -yp, -yv, -sus, -maj, -new, -to_fix)

# S9. Year, month and day -----------------------------------------------------
dk <- dk %>%
  mutate(eventDate_precision = case_when(is.na(eventDate_clean)            ~ NA_character_,
                                         str_length(eventDate_clean) == 10 ~ "day",
                                         str_length(eventDate_clean) == 7  ~ "month",
                                         TRUE                              ~ "year"),
         year_clean  = as_int(str_sub(eventDate_clean, 1, 4)),
         month_clean = if_else(str_length(eventDate_clean) >= 7,  as_int(str_sub(eventDate_clean, 6, 7)),  NA_integer_),
         day_clean   = if_else(str_length(eventDate_clean) == 10, as_int(str_sub(eventDate_clean, 9, 10)), NA_integer_),
         date_missing = is.na(eventDate_clean))

# Checks ----------------------------------------------------------------------
cat("\n── Checks ──\n")
ck(!anyDuplicated(dk$date_key), "one row per date combination")
ck(!any(dk$status == "pending"), "no row is left pending")
ck(all(is.na(dk$year_clean) | (dk$year_clean >= MIN_Y & dk$year_clean <= MAX_Y)), "every year is plausible")
ck(all(dk$date_missing == (dk$status != "resolved")), "a date is missing exactly when the row is not resolved")
ck(all(is.na(dk$eventDate_clean) | is_ymd(dk$eventDate_clean) | is_ym(dk$eventDate_clean) | str_detect(dk$eventDate_clean, "^\\d{4}$")),
   "every date has a valid format")

cat("\n── Summary (distinct combinations) ──\n")
show_state(dk, "final")
cat("\n  How the dates were obtained:\n")
print(dk %>% filter(status == "resolved") %>% count(date_source, sort = TRUE), n = 40)
cat("\n  Precision of the dates:\n")
print(dk %>% filter(status == "resolved") %>% count(eventDate_precision, sort = TRUE))

# Save ------------------------------------------------------------------------
reg <- dk %>%
  transmute(date_key,
            former_eventDate = eventDate, former_verbatimEventDate = verbatimEventDate,
            former_year = year, former_month = month, former_day = day,
            eventDate_clean, eventDate_precision, year_clean, month_clean, day_clean,
            date_source, date_status = status, date_conflict, date_suspect, date_missing)
saveRDS(reg, F_REG)
cat(sprintf("\n  Saved: %s (%d rows)\n", F_REG, nrow(reg)))
