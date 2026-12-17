###############################################################################
# 25 - Types of records: mix and concentration through time
# Goal:    Four types of records: specimens, other observations, observations found only through iNaturalist,
#          and unknown basis. For each type: share of the records, share held by the elite (the N_TOP most-
#          recorded species) and value at the start and the end of the series.
#          Periods: whole data set, since the launch of iNaturalist (2008), last decade.
# Input:   <IN_DIR>/records.rds, meta.rds (script 16)
# Output:  <CACHE_DIR>/res_types.rds (figure objects and result tables, read by figures, final tables and values report)
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
rt <- load_records()
RES <- list()                       # tables kept for the final tables and the values report
stopifnot(!is.null(PRD))

# 2. Records per year and type ---------------------------------------------------
# Four types of records (ty): specimens, other observations, observations found only
# through iNaturalist, unknown basis. Elite = top 50 species of the whole data set.
# Per year and group: records, share of the year's records (w) and share of the
# group's records held by the elite (el)
yg <- rt %>%
  group_by(yr, ty) %>% summarise(n = n(), el = 100 * mean(is_el), .groups = "drop") %>%
  group_by(yr) %>% mutate(w = 100 * n / sum(n)) %>% ungroup()
# Same for all records together
ya <- rt %>% group_by(yr) %>% summarise(n = n(), el = 100 * mean(is_el), .groups = "drop")

# Observations as one group (other observations and records found only through
# iNaturalist): records and elite share per year
yo <- rt %>% filter(ty %in% OBS) %>%
  group_by(yr) %>% summarise(n = n(), el = 100 * mean(is_el), .groups = "drop") %>%
  left_join(select(ya, yr, nt = n), by = "yr")


# Records, share of the period's records (w) and share held by the elite (el) of each
# group and of all records, in each period
t_per <- imap(PRD, function(y, p) {
  d <- filter(rt, yr >= y[1], yr <= y[2])
  bind_rows(
    d %>% group_by(ty = as.character(ty)) %>%
      summarise(n = n(), el = 100 * mean(is_el), .groups = "drop"),
    d %>% filter(ty %in% OBS) %>% summarise(ty = "All observations", n = n(), el = 100 * mean(is_el)),
    d %>% summarise(ty = "All records", n = n(), el = 100 * mean(is_el))
  ) %>% mutate(w = 100 * n / nrow(d), per = p)
}) %>% list_rbind() %>% mutate(w = round(w, 1), el = round(el, 1)) %>% select(per, ty, n, w, el)
show(t_per, "A and B. Records, share of the period's records (w) and elite share (el), by period and group")
RES[["23_F1_by_period"]] <- t_per
# What the groups contain: sources of the observation groups
t_src <- rt %>%
  filter(ty %in% c("Other observations", "Unknown basis")) %>%
  count(ty, src, sort = TRUE) %>%
  group_by(ty) %>% mutate(pct = round(100 * n / sum(n), 1)) %>% slice_head(n = 8) %>% ungroup()
show(t_src, "A. Main sources of the groups 'Other observations' and 'Unknown basis'")
RES[["23_F2_sources"]] <- t_src
# Check: basis of record of the records found only through iNaturalist (they are
# classed by their origin, so this shows whether all of them are observations)
t_chk <- rt %>% filter(ty == "Only through iNaturalist") %>%
  count(bas) %>% mutate(pct = round(100 * n / sum(n), 2))
show(t_chk, "A. Basis of record of the records found only through iNaturalist")
RES[["23_F3_inat_basis"]] <- t_chk
# Years with at least MIN_N records of the type. The records found only through iNaturalist are
# followed from the launch of the platform (INAT_FROM): the few records dated before it are
# observations uploaded later with an older observation date.
yg_ok <- yg %>% filter(n >= MIN_N, ty != TY[3] | yr >= INAT_FROM)

# Value at the first and the last year of each series, years with at least MIN_N records.
# The share of the year's records (A) is a count, so the value of the year is used. The
# share of the group's records held by the elite (B) is noisier, so the LOESS fit (span
# 0.4, as in the figure) is used.
ends_raw <- function(d) {
  d <- arrange(d, yr)
  tibble(from = min(d$yr), to = max(d$yr), start = first(d$v), end = last(d$v))
}
ends_fit <- function(d) {
  fit <- loess(v ~ yr, d, span = 0.4)
  tibble(from = min(d$yr), to = max(d$yr),
         start = predict(fit, data.frame(yr = min(d$yr))), end = predict(fit, data.frame(yr = max(d$yr))))
}
# Share of the year's records of each group: all years with enough records in total, a
# group absent in a year counting as 0
yw <- yg %>% complete(yr, ty, fill = list(w = 0)) %>% filter(yr %in% ya$yr[ya$n >= MIN_N])
ser <- bind_rows(
  yw %>% transmute(q = "A. share of records", g = as.character(ty), yr, v = w),
  yw %>% filter(ty %in% OBS) %>% group_by(yr) %>% summarise(v = sum(w), .groups = "drop") %>%
    mutate(q = "A. share of records", g = "All observations"),
  yg_ok %>% transmute(q = "B. elite share", g = as.character(ty), yr, v = el),
  filter(yo, n >= MIN_N) %>% transmute(q = "B. elite share", g = "All observations", yr, v = el),
  filter(ya, n >= MIN_N) %>% transmute(q = "B. elite share", g = "All records", yr, v = el))
t_ends <- ser %>% group_by(q, g) %>%
  group_modify(~ if (.y$q == "A. share of records") ends_raw(.x) else ends_fit(.x)) %>% ungroup() %>%
  mutate(across(c(start, end), ~ round(.x, 1)), chg = round(end - start, 1))
show(t_ends, "A and B. Value at the first and the last year of each series (A: observed, B: LOESS fit)")
RES[["23_F5_start_end"]] <- t_ends
# 3. Objects for the figures ----------------------------------------------------
saveRDS(list(yg = yg, yg_ok = yg_ok, ya = ya, tables = RES), file.path(CACHE_DIR, "res_types.rds"))
cat("\nDone.\n")
