###############################################################################
# 24 - What iNaturalist changes: species, long tail, cells and concentration
# Goal:    Results of the contribution of iNaturalist. A record "exists only through iNaturalist" when every
#          copy of it comes from iNaturalist. "Without iNaturalist" = all records except these.
#            2 A  records, species and elite share, by period
#            3 B  long tail: classes of species by number of records
#            4 C  cells without record, with too few data, with sufficient data; new cells
#            5 D  mean sample completeness and coverage; change due to iNaturalist; without the elite;
#                 why completeness can fall although species are added
#            6 E  share of the records held by the most-recorded species, year by year
#          Nothing is saved as csv: the result tables and the objects used by the figures are
#          kept in <CACHE_DIR>/res_inat.rds (read by the figures, the final tables and the values report).
#          Fast script (a few minutes): the slow indices come from script 22.
# Input:   <IN_DIR>/records.rds, cells.rds, meta.rds (script 16); <CACHE_DIR>/indices.csv (script 22)
# Output:  <CACHE_DIR>/res_inat.rds
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
# Records with a cell and a sub-cell, and the land cells
rec   <- load_records()
rp    <- filter(rec, !is.na(cell), !is.na(sub))
cells <- load_cells()
n_land <- bind_rows(count(cells, cont, name = "n_land"), tibble(cont = "World", n_land = nrow(cells)))

stopifnot(!is.null(PRD))
RES <- list()                       # tables kept for the final tables and the values report

# 2. A - Records, species and the elite ----------------------------------------
#   pct_inat   % of the records that exist only through iNaturalist
#   sp_inat    species recorded only through iNaturalist
#   elite_all  % of the records held by the elite, all data
#   elite_wo   the same without iNaturalist
win_stats <- function(d) {
  s <- d %>% group_by(sp_name) %>% summarise(only = all(only_inat), .groups = "drop")
  tibble(n_rec = nrow(d), pct_inat = round(100 * mean(d$only_inat), 1),
         n_sp = nrow(s), sp_inat = sum(s$only),
         elite_all = round(100 * mean(d$is_el), 1),
         elite_wo  = round(100 * mean(d$is_el[!d$only_inat]), 1))
}
t_a <- map(PRD, ~ win_stats(filter(rec, yr >= .x[1], yr <= .x[2]))) %>% list_rbind(names_to = "period")
show(t_a, "A1: records, species and elite share by period")
RES[["22_A1_windows"]] <- t_a
# Share of the records of the last decade that exist only through iNaturalist
t_cont <- rec %>% filter(yr >= NEW_FROM) %>%
  { bind_rows(., mutate(., cont = "World")) } %>%
  filter(cont %in% CONT) %>%
  group_by(cont) %>%
  summarise(n_rec = n(), pct_inat = round(100 * mean(only_inat), 1), .groups = "drop") %>%
  arrange(desc(n_rec))
show(t_cont, sprintf("A2: records that exist only through iNaturalist, %s, by continent", RECENT))
RES[["22_A2_continents"]] <- t_cont
# Mean number of species recorded per year in each period, with all data and without iNaturalist
spy <- rec %>% group_by(yr) %>%
  summarise(all = n_distinct(sp_name), wo = n_distinct(sp_name[!only_inat]), .groups = "drop")
t_spy <- map(PRD, ~ spy %>% filter(yr >= .x[1], yr <= .x[2]) %>%
               summarise(sp_all = round(mean(all), 1), sp_wo = round(mean(wo), 1))) %>%
  list_rbind(names_to = "period")
show(t_spy, "A3: species recorded per year, with all data (sp_all) and without iNaturalist (sp_wo)")
RES[["22_A3_species_per_year"]] <- t_spy
# 3. B - The long tail ---------------------------------------------------------
# Records of a period and a data set (all records, with or without a cell)
recs <- function(pe, dat) {
  d <- if (pe == ALL) rec else filter(rec, yr >= NEW_FROM)
  if (dat == DAT[1]) d <- filter(d, !only_inat)
  d
}

# One row per species and period, with its number of records (n) and its class (cl)
# without iNaturalist (_wo) and with all data (_all). "No record": the species is
# absent from the data set, so it exists only through iNaturalist.
spw <- expand_grid(pe = PER, dat = c("wo", "all")) %>%
  pmap(function(pe, dat) {
    recs(pe, if (dat == "wo") DAT[1] else DAT[2]) %>%
      count(sp_name, name = "n") %>% mutate(pe = pe, dat = dat)
  }) %>% list_rbind() %>%
  mutate(cl = cut(n, c(0, 1, 2, 10, 100, 1000, Inf), labels = TCL)) %>%
  pivot_wider(names_from = dat, values_from = c(n, cl)) %>%
  mutate(cl_wo  = factor(coalesce(as.character(cl_wo), "No record"), TCL0),
         cl_all = factor(as.character(cl_all), TCL0))

# Table: species per class
#   n_wo, n_all  species of the class without iNaturalist and with all data
#   n_only       species of the class (all data) that exist only through iNaturalist
#   pct_only     the same in % of the species of the class
cnt <- function(d, v, nm) d %>% count(pe, cl = .data[[v]], name = nm)
t_tail <- cnt(spw, "cl_all", "n_all") %>%
  left_join(cnt(spw, "cl_wo", "n_wo"), by = c("pe", "cl")) %>%
  left_join(cnt(filter(spw, cl_wo == "No record"), "cl_all", "n_only"), by = c("pe", "cl")) %>%
  mutate(cl = factor(as.character(cl), TCL),
         across(c(n_wo, n_only), ~ coalesce(.x, 0L))) %>%
  complete(pe, cl, fill = list(n_all = 0L, n_wo = 0L, n_only = 0L)) %>%
  mutate(pct_only = if_else(n_all > 0, round(100 * n_only / n_all, 1), NA_real_)) %>%
  arrange(pe, cl)
show(t_tail, "B1: species per class of records, without iNaturalist and with all data")
RES[["22_B1_tail_classes"]] <- t_tail
# Table: class of each species without iNaturalist (from) against all data
#   n_sp      species of the class
#   pct_up    % that reach a higher class when iNaturalist is added
#   pct_unc   % that reach 11 records or more (class 5 of TCL0 and above)
t_move <- spw %>% group_by(pe, from = cl_wo) %>%
  summarise(n_sp = n(),
            pct_up  = round(100 * mean(as.integer(cl_all) > as.integer(cl_wo)), 1),
            pct_unc = round(100 * mean(as.integer(cl_all) >= 5), 1), .groups = "drop") %>%
  arrange(pe, from)
show(t_move, "B2: species by class without iNaturalist and share moved to a higher class")
RES[["22_B2_class_change"]] <- t_move
RES[["22_B2_class_flow"]] <- count(spw, pe, from = cl_wo, to = cl_all, name = "n_sp")
# Table: the tail in numbers (tail = 1 to 10 records)
#   n_added      species that exist only through iNaturalist
#   tail_all     species with 10 records or fewer, all data
#   tail_only    of these, species that exist only through iNaturalist
#   tail_wo      species with 1 to 10 records without iNaturalist
#   lifted       of these, species with 11 records or more with all data
t_pos <- spw %>% group_by(pe) %>%
  summarise(n_all = n(), n_added = sum(cl_wo == "No record"),
            tail_all  = sum(as.integer(cl_all) <= 4),
            tail_only = sum(as.integer(cl_all) <= 4 & cl_wo == "No record"),
            tail_wo   = sum(as.integer(cl_wo) %in% 2:4),
            lifted    = sum(as.integer(cl_wo) %in% 2:4 & as.integer(cl_all) >= 5),
            .groups = "drop") %>%
  mutate(pct_tail_only = round(100 * tail_only / tail_all, 1),
         pct_lifted    = round(100 * lifted / tail_wo, 1))
show(t_pos, "B3: species that exist only through iNaturalist and species lifted out of the tail")
RES[["22_B3_tail_summary"]] <- t_pos
# 4. C - Cells with sufficient data -------------------------------------------
# Table: land cells without any record, with too few data, with sufficient data
#   n_rec    cells with at least one record
#   n_suf    cells with sufficient data
#   pct_*    % of the land cells of the continent
cs <- expand_grid(pe = PER, dat = DAT) %>%
  pmap(function(pe, dat) {
    d <- sel(rp, pe, dat)
    tibble(cell = unique(d$cell), suf = unique(d$cell) %in% enough(d), pe = pe, dat = dat)
  }) %>% list_rbind()
t_cells <- cs %>% by_cont() %>%
  group_by(cont, pe, dat) %>%
  summarise(n_rec = n(), n_suf = sum(suf), .groups = "drop") %>%
  left_join(mutate(n_land, cont = factor(cont, CONT)), by = "cont") %>%
  mutate(pct_none = round(100 * (n_land - n_rec) / n_land, 1),
         pct_few  = round(100 * (n_rec - n_suf) / n_land, 1),
         pct_suf  = round(100 * n_suf / n_land, 1),
         pe = factor(pe, PER), dat = factor(dat, DAT)) %>%
  arrange(cont, pe, dat)
show(t_cells, "C1: % of land cells without record (none), with too few data (few) and sufficient (suf)")
RES[["22_C1_cells"]] <- t_cells
# Cells that have sufficient data only with iNaturalist ("new" cells)
#   why   what they miss without iNaturalist, first criterion that fails
new_tab <- function(pe) {
  ok_wo <- enough(sel(rp, pe, DAT[1]))
  s_all <- stats(sel(rp, pe, DAT[2]))
  s_wo  <- stats(sel(rp, pe, DAT[1]))
  s_all %>% filter(S >= 5, n_sub >= 5, U > S) %>%
    left_join(s_wo, by = "cell", suffix = c("_all", "_wo")) %>%
    mutate(across(ends_with("_wo"), ~ coalesce(.x, 0L)),
           new = !cell %in% ok_wo,
           why = case_when(!new ~ "Sufficient without iNaturalist",
                           n_rec_wo == 0 ~ "No record without iNaturalist",
                           S_wo < 5 ~ "Fewer than 5 species",
                           n_sub_wo < 5 ~ "Fewer than 5 sub-cells",
                           TRUE ~ "Too few presences"),
           pe = pe)
}
tab <- map(PER, new_tab) %>% list_rbind()

#   n_new                       cells that are sufficient only with iNaturalist
#   pct_none, _sp, _sub, _pres  % with no record at all without iNaturalist, or
#                               failing first on species, sub-cells, presences
#   S_wo, sub_wo, S_all, sub_all  median species and sub-cells without / with it
#   pct_inat                    median % of the records of the cell that exist
#                               only through iNaturalist
t_new <- tab %>% filter(new) %>% by_cont() %>%
  group_by(cont, pe) %>%
  summarise(n_new = n(),
            pct_none = round(100 * mean(why == "No record without iNaturalist"), 1),
            pct_sp   = round(100 * mean(why == "Fewer than 5 species"), 1),
            pct_sub  = round(100 * mean(why == "Fewer than 5 sub-cells"), 1),
            pct_pres = round(100 * mean(why == "Too few presences"), 1),
            S_wo = median(S_wo), sub_wo = median(n_sub_wo),
            S_all = median(S_all), sub_all = median(n_sub_all),
            pct_inat = round(median(100 * (n_rec_all - n_rec_wo) / n_rec_all), 1),
            .groups = "drop") %>%
  arrange(cont, pe)
show(t_new, "C2: cells that are sufficient only thanks to iNaturalist")
RES[["22_C2_new_cells"]] <- t_new
# 5. D - Sample completeness and coverage --------------------------------------
# The indices are computed by script 22 (slow) and read here.
idx <- read_csv(need(file.path(CACHE_DIR, "indices.csv"), "22_Completeness_Indices.R"), show_col_types = FALSE) %>%
  mutate(cell = as.character(cell))

# Table: mean q0 and q1 (%) of all cells with sufficient data, in each case
t_mean <- idx %>% filter(grp == GRP[1]) %>% by_cont() %>%
  group_by(cont, pe, dat) %>%
  summarise(n_cells = n(), q0 = round(100 * mean(q0), 1), q1 = round(100 * mean(q1), 1),
            .groups = "drop") %>%
  mutate(pe = factor(pe, PER), dat = factor(dat, DAT)) %>%
  arrange(cont, pe, dat)
show(t_mean, "D1: mean q0 and q1 (%) of the cells with sufficient data in each case")
RES[["22_D1_mean_indices"]] <- t_mean
# Table: the cells that have sufficient data in all four cases (period x data set),
# so that the four cases are compared on the same cells
same <- idx %>% filter(grp == GRP[1]) %>% count(cell) %>% filter(n == 4) %>% pull(cell)
t_four <- idx %>% filter(grp == GRP[1], cell %in% same) %>% by_cont() %>%
  group_by(cont, pe, dat) %>%
  summarise(n_cells = n(), q0 = round(100 * mean(q0), 1), q1 = round(100 * mean(q1), 1),
            .groups = "drop") %>%
  mutate(pe = factor(pe, PER), dat = factor(dat, DAT)) %>%
  arrange(cont, pe, dat)
show(t_four, "D2: the same cells in all four cases (period x data set)")
RES[["22_D2_same_cells_four_cases"]] <- t_four
# All species, one row per cell: indices without iNaturalist (wo) and with all data
wide <- idx %>% filter(grp == GRP[1]) %>%
  mutate(dat = if_else(dat == DAT[1], "wo", "all")) %>%
  select(cell, pe, dat, q0, q1) %>%
  pivot_wider(names_from = dat, values_from = c(q0, q1)) %>%
  mutate(d0 = 100 * (q0_all - q0_wo), d1 = 100 * (q1_all - q1_wo))

# Table: change due to iNaturalist on the same cells (d = change in points)
t_chg <- wide %>% filter(!is.na(d0)) %>% by_cont() %>%
  group_by(cont, pe) %>%
  summarise(n_cells = n(),
            q0_wo = round(100 * mean(q0_wo), 1), q0_all = round(100 * mean(q0_all), 1),
            d0 = round(mean(d0), 1),
            q1_wo = round(100 * mean(q1_wo), 1), q1_all = round(100 * mean(q1_all), 1),
            d1 = round(mean(d1), 1), .groups = "drop") %>%
  arrange(cont, pe)
show(t_chg, "D3: same cells, without iNaturalist (wo) and all data (all); d = change in points")
RES[["22_D3_change_due_to_inat"]] <- t_chg
# Table: cells that exist only thanks to iNaturalist, compared with the others
# (indices with all data, same period)
t_dep <- idx %>% filter(grp == GRP[1], dat == DAT[2]) %>%
  left_join(select(filter(idx, grp == GRP[1], dat == DAT[1]), cell, pe, has_wo = q0),
            by = c("cell", "pe")) %>%
  mutate(group = if_else(is.na(has_wo), "Only with iNaturalist", "Also without iNaturalist")) %>%
  by_cont() %>%
  group_by(cont, pe, group) %>%
  summarise(n_cells = n(), q0 = round(100 * mean(q0), 1), q1 = round(100 * mean(q1), 1),
            .groups = "drop") %>%
  arrange(cont, pe, group)
show(t_dep, "D4: indices of the cells that depend on iNaturalist or not")
RES[["22_D4_cells_depending_on_inat"]] <- t_dep
# Table: result without the elite, on cells that have sufficient data for all species
# and without the elite, with and without iNaturalist
#   d0, d1    change in points when iNaturalist is added (mean over cells)
#   _all, _ne all species, without the elite
both <- idx %>%
  pivot_wider(names_from = c(grp, dat), values_from = c(q0, q1), names_sep = "|") %>%
  drop_na()
chg <- function(d, g) {
  d %>% transmute(cell, pe,
                  d0 = 100 * (.data[[paste0("q0|", g, "|", DAT[2])]] - .data[[paste0("q0|", g, "|", DAT[1])]]),
                  d1 = 100 * (.data[[paste0("q1|", g, "|", DAT[2])]] - .data[[paste0("q1|", g, "|", DAT[1])]]))
}
t_ne <- inner_join(chg(both, GRP[1]), chg(both, GRP[3]), by = c("cell", "pe"), suffix = c("_all", "_ne")) %>%
  by_cont() %>%
  group_by(cont, pe) %>%
  summarise(n_cells = n(),
            sd1_all = round(sd(d1_all), 1), sd1_ne = round(sd(d1_ne), 1),
            d0_all = round(mean(d0_all), 1), d0_ne = round(mean(d0_ne), 1),
            d1_all = round(mean(d1_all), 1), d1_ne = round(mean(d1_ne), 1),
            .groups = "drop") %>%
  select(cont, pe, n_cells, d0_all, d0_ne, d1_all, d1_ne, sd1_all, sd1_ne) %>%
  arrange(cont, pe)
show(t_ne, "D5: change due to iNaturalist (points), all species (_all) and without the elite (_ne)")
RES[["22_D5_without_elite"]] <- t_ne
# Why completeness can fall although species are added: q0 = S / S_est, so
# S_est = S / q0. A species seen in one sub-cell only raises S_est more than S.
#   pct_fall     % of cells where q0 is lower with iNaturalist than without
#   d_obs        mean number of species added per cell
#   d_est        mean change in the estimated richness per cell
#   p1_wo, p1_all  mean % of species seen in one sub-cell only, without / with
#   new_1        % of the added species seen in one sub-cell only
kk <- expand_grid(pe = PER, dat = DAT) %>%
  mutate(d = map2(pe, dat, ~ count(pres(rp, .x, .y), cell, sp_name, name = "k")))
kget <- function(pe, dat) kk$d[[which(kk$pe == pe & kk$dat == dat)]]

fall <- kk %>%
  mutate(s = map(d, ~ .x %>% group_by(cell) %>%
                   summarise(S = n(), f1 = sum(k == 1), .groups = "drop"))) %>%
  select(pe, dat, s) %>% unnest(s) %>%
  inner_join(select(filter(idx, grp == GRP[1]), cell, pe, dat, q0), by = c("cell", "pe", "dat")) %>%
  mutate(dat = if_else(dat == DAT[1], "wo", "all")) %>%
  pivot_wider(names_from = dat, values_from = c(S, f1, q0)) %>%
  drop_na() %>%
  mutate(dS = S_all - S_wo, dest = S_all / q0_all - S_wo / q0_wo,
         p1_wo = 100 * f1_wo / S_wo, p1_all = 100 * f1_all / S_all,
         dq0 = 100 * (q0_all - q0_wo),
         grp = if_else(dq0 < 0, "q0 falls", "q0 rises or stays"))

nw <- map(PER, function(pe) {
  anti_join(kget(pe, DAT[2]), kget(pe, DAT[1]), by = c("cell", "sp_name")) %>%
    group_by(cell) %>% summarise(n_new = n(), new1 = sum(k == 1), .groups = "drop") %>%
    mutate(pe = pe)
}) %>% list_rbind()
fall <- fall %>% left_join(nw, by = c("cell", "pe")) %>%
  mutate(n_new = coalesce(n_new, 0L), new1 = coalesce(new1, 0L))
stopifnot(all(fall$n_new == fall$dS))             # every added species is counted once

t_fall <- fall %>% by_cont() %>%
  group_by(cont, pe) %>%
  summarise(n_cells = n(), pct_fall = round(100 * mean(dq0 < 0), 1), dq0 = round(mean(dq0), 1),
            d_obs = round(mean(dS), 1), d_est = round(mean(dest), 1),
            p1_wo = round(mean(p1_wo), 1), p1_all = round(mean(p1_all), 1), .groups = "drop") %>%
  arrange(cont, pe)
show(t_fall, "D6: change in q0, species added and estimated richness, same cells")
RES[["22_D6_why_q0_falls"]] <- t_fall
t_fall_w <- fall %>%
  group_by(pe, grp) %>%
  summarise(n_cells = n(), S_wo = round(mean(S_wo), 1), d_obs = round(mean(dS), 1),
            d_est = round(mean(dest), 1), dq0 = round(mean(dq0), 1),
            p1_wo = round(mean(p1_wo), 1), p1_all = round(mean(p1_all), 1),
            new_1 = round(100 * sum(new1) / sum(n_new), 1), .groups = "drop") %>%
  arrange(pe, grp)
show(t_fall_w, "D7: cells where q0 falls compared with cells where it rises, world")
RES[["22_D7_falling_vs_rising"]] <- t_fall_w
# 6. E - Concentration on the most-recorded species through time ---------------
# Species are ranked by their number of records over the whole data set (all years,
# all data). A "set" is the top 1, 5, 10, 50, 100 or 500 species. A "band" is a slice
# of ranks that does not overlap with the others (1, 2-5, 6-10, 11-50, 51-100, 101-500,
# above 500). For each year, three groups of records are compared
#   Without iNaturalist        records that exist outside iNaturalist
#   Only through iNaturalist   records whose every copy comes from iNaturalist
#   With iNaturalist           all records
# The share of a group is only computed in years with at least MIN_N records of the group.
TOPS  <- c(1, 5, 10, 50, 100, 500)
BANDS <- paste("Rank", c("1", "2-5", "6-10", "11-50", "51-100", "101-500", ">500"))
ON    <- "Only through iNaturalist"
GR3   <- c(DAT[1], ON, DAT[2])
GCOL  <- setNames(c(C_WO, "#6889D0", C_ALL), GR3)

# Records per species and year, with all data (n_all) and without iNaturalist (n_wo)
spy_n <- rec %>% group_by(yr, sp_name) %>%
  summarise(n_all = n(), n_wo = sum(!only_inat), .groups = "drop")
rk <- spy_n %>% group_by(sp_name) %>% summarise(n = sum(n_all), .groups = "drop") %>%
  arrange(desc(n), sp_name) %>% mutate(rank = row_number()) %>% select(sp_name, rank)

# Records of each group, species and year, with the rank band of the species
ysp <- spy_n %>% left_join(rk, by = "sp_name") %>%
  transmute(yr, rank, wo = n_wo, on = n_all - n_wo, al = n_all) %>%
  pivot_longer(c(wo, on, al), names_to = "grp", values_to = "n") %>%
  mutate(grp  = factor(grp, c("wo", "on", "al"), GR3),
         band = cut(rank, c(0, 1, 5, 10, 50, 100, 500, Inf), labels = BANDS))

# Share of the records of each year held by each set and each band
#   tot    records of the group in the year
#   n      records of the set or band
#   share  n in % of tot
ye_set <- map(TOPS, ~ ysp %>% group_by(yr, grp) %>%
                summarise(tot = sum(n), n = sum(n[rank <= .x]), .groups = "drop") %>%
                mutate(kind = "Cumulative set", k = paste("Top", .x))) %>% list_rbind()
ye_band <- ysp %>% group_by(yr, grp, band) %>% summarise(n = sum(n), .groups = "drop") %>%
  complete(nesting(yr, grp), band, fill = list(n = 0)) %>%
  group_by(yr, grp) %>% mutate(tot = sum(n)) %>% ungroup() %>%
  transmute(yr, grp, tot, n, kind = "Band", k = as.character(band))
ye <- bind_rows(ye_set, ye_band) %>%
  mutate(share = if_else(tot > 0, 100 * n / tot, NA_real_),
         k = factor(k, c(paste("Top", TOPS), BANDS)))
ye_ok <- filter(ye, tot >= MIN_N)
RES[["22_E1_share_by_year"]] <- arrange(ye_ok, kind, k, grp, yr)
# Share of the records held by each set or band, pooled over the period
#   change_inat  with iNaturalist minus without iNaturalist (percentage points)
pool_tbl <- function(kd) {
  imap(PRD, function(y, p) ye %>% filter(kind == kd, yr >= y[1], yr <= y[2]) %>%
        group_by(k, grp) %>% summarise(share = round(100 * sum(n) / sum(tot), 1), .groups = "drop") %>%
        mutate(pe = p)) %>% list_rbind() %>%
    pivot_wider(names_from = grp, values_from = share) %>%
    mutate(change_inat = round(.data[[DAT[2]]] - .data[[DAT[1]]], 1)) %>% arrange(pe, k)
}
t_e1 <- pool_tbl("Cumulative set")
t_e2 <- pool_tbl("Band")
show(t_e1, "E1: share of the records held by the top 1 to 500 species, by group")
show(t_e2, "E2: share of the records held by each band of ranks, by group")
RES[["22_E2_sets_pooled"]] <- t_e1
RES[["22_E3_bands_pooled"]] <- t_e2
# Data of the figure of the bands (script 27): yearly shares of the groups with and without
# iNaturalist, and LOESS fit (span 0.4) at the start and at the end of each series
bd_dat <- ye_ok %>% filter(kind == "Band", grp %in% DAT) %>%
  mutate(k = factor(as.character(k), BANDS))
bd_end <- bd_dat %>% group_by(grp, k) %>%
  group_modify(~ {
    fit <- loess(share ~ yr, .x, span = 0.4)
    yy  <- range(.x$yr)
    tibble(yr = yy, share = predict(fit, data.frame(yr = yy)), pos = c("start", "end"))
  }) %>% ungroup()
RES[["22_E4_bands_loess_ends"]] <- mutate(bd_end, share = round(share, 1))
# 7. Objects for the figures ----------------------------------------------------
saveRDS(list(t_tail = t_tail, spw = spw, tab = tab, bd_dat = bd_dat, bd_end = bd_end, tables = RES),
        file.path(CACHE_DIR, "res_inat.rds"))
cat("\nDone.\n")
