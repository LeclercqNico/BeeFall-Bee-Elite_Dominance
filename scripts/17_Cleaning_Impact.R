###############################################################################
# 17 - Impact of the cleaning filters on species dominance
# Goal:    Follow the records of all sources through the cleaning steps, one after the other,
#          and answer four questions for the article:
#            T1  Data sources: records and species before and after cleaning
#            Q1  Does the list of the most-recorded species (top 10-100) change?
#            Q2  Are rare species removed more than common ones (rarity classes)?
#            Q3  How many records does the checklist step remove, by continent, and how are the
#                final records shared among continents?
#          The counting is slow: its result is saved in the cache folder and read again at the next
#          run (delete <CACHE_DIR>/cleaning.rds to count again). The figure is drawn at every run.
#          The steps are cumulative (a record removed by a step is not counted in the next ones):
#          0 initial, 1 absent, 2 basis, 3 licence, 4 gbif_issue, 5 name,
#          6 coord_status, 7 precision, 8 coord_flags, 9 date (usable date, YR_MIN to YR_MAX),
#          10 checklist, 11 duplicates (same taxon, same point, same date).
# Input:   <DATA_ROOT>/30_build/flat (every record with the number of the first filter that removes it),
#          <PROD_DIR>/products_summary.csv, sources_in_products.csv, funnel.csv,
#          <REF_DIR>/eu_lut.rds, <IN_DIR>/dominance_records.rds (script 14, used as a check)
# Output:  <CACHE_DIR>/cleaning.rds (tables read by the final tables and the values report),
#          <FIG_DIR>/Clean_ED1_cleaning.png and .pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(arrow); library(patchwork)

# 2. Settings -----------------------------------------------------------------
FLAT_DIR <- file.path(DATA_ROOT, "30_build", "flat")
DUP_ROUND <- 6                                             # decimals of a point compared for duplicates (as in the products)
TOPN     <- c(10, 20, 50, 100)                             # sizes of the top lists
STEPS    <- c("0_initial", "1_absent", "2_basis", "3_licence", "4_gbif_issue", "5_name",
              "6_coord_status", "7_precision", "8_coord_flags", "9_date", "10_checklist", "11_duplicates")
STEP_LAB <- c("Initial", "Absent", "Basis", "Licence", "GBIF", "Name", "CoordStatus",
              "CoordPrec", "CoordFlags", "Date", "Checklist", "Duplicates")
RAR_BRK  <- c(0, 1, 2, 10, 100, 1000, Inf)                 # rarity classes, from the initial record count
RAR_LAB  <- c("singleton (1)", "doubleton (2)", "rare (3-10)", "uncommon (11-100)",
              "common (101-1,000)", "very common (>1,000)")
step_chr <- function(s) factor(s, levels = STEPS)

cl <- cached_rds("cleaning", function() {
# 3. Counting (slow: the result is saved and read again at the next run; delete it to count again)
# 3.0 Records of all sources, with the step that removes them ------------------
src_tab <- readr::read_csv(file.path(PROD_DIR, "sources_in_products.csv"), show_col_types = FALSE)

fl <- open_dataset(FLAT_DIR, partitioning = hive_partition(source = utf8()))

# 3a. Duplicates. The same rule as in the products is applied again here on the flat records of the
#     sources that passed every filter but the date: two records are duplicates when they have
#     the same taxon, the same point (rounded to DUP_ROUND decimals) and the same date. The record kept
#     is the most filled one, then the source with the smallest prio. (part, row_id) identifies a record.
cand <- fl %>%
  filter(pass_nodate) %>%
  select(part, row_id, BeeFallSource, acc_id, lat8, lon8, eventDate_clean, n_filled) %>%
  collect() %>%
  mutate(prio = src_tab$prio[match(BeeFallSource, src_tab$src)],
         la = round(lat8, DUP_ROUND), lo = round(lon8, DUP_ROUND)) %>%
  arrange(desc(n_filled), prio, part, row_id) %>%
  distinct(acc_id, la, lo, eventDate_clean, .keep_all = TRUE) %>%
  transmute(part, row_id, in_prod = TRUE)

pub_n <- readr::read_csv(file.path(PROD_DIR, "products_summary.csv"), show_col_types = FALSE) %>%
  filter(product == "world_public") %>% pull(after)
cat(sprintf("Records kept after the duplicates: %s (product: %s) %s\n",
            format(nrow(cand), big.mark = ","), format(pub_n, big.mark = ","),
            if (nrow(cand) == pub_n) "[ok]" else "[DIFFERENT: the duplicate rule differs from the products]"))
stopifnot(nrow(cand) == pub_n)

# 3b. Step of each record. The date step of the article is YR_MIN - YR_MAX: a record that
#     passes the other filters but has a year outside this range is removed at the date step.
rec <- fl %>%
  select(BeeFallSource, part, row_id, bbc_accepted, adm1_part_id, chk_status, year_clean, fail_step) %>%
  collect() %>%
  left_join(cand, by = c("part", "row_id"), relationship = "one-to-one") %>%
  mutate(
    bad_year = is.na(year_clean) | year_clean < YR_MIN | year_clean > YR_MAX,
    stp = case_when(
      fail_step %in% c(0L, 10L) & bad_year ~ 9L,           # passes the other steps but not the date
      fail_step > 0L                       ~ fail_step,
      is.na(in_prod)                       ~ 11L,          # passes everything but is a duplicate
      TRUE                                 ~ 12L)) %>%     # kept
  select(-in_prod, -part, -row_id, -bad_year, -year_clean, -fail_step)
rm(cand, fl); invisible(gc())
# stp = the number of the step that removes the record (1-11), or 12 = the record is kept

cat(sprintf("\nInitial records: %s | kept after the 11 steps: %s\n",
            format(nrow(rec), big.mark = ","), format(sum(rec$stp == 12L), big.mark = ",")))

# 3.1 Checks -------------------------------------------------------------------
dom <- readRDS(need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R"))
cat("\n── Checks ──\n")
cat(sprintf("  kept records here / records of the article input table: %s / %s  %s\n",
            format(sum(rec$stp == 12L), big.mark = ","), format(nrow(dom), big.mark = ","),
            if (sum(rec$stp == 12L) == nrow(dom)) "[ok]" else "[DIFFERENT: check the two scripts use the same years]"))
stopifnot(sum(rec$stp == 12L) == nrow(dom))
rm(dom)

# The initial records must match the funnel of the products script (step 0)
fn0 <- readr::read_csv(file.path(PROD_DIR, "funnel.csv"), show_col_types = FALSE) %>%
  filter(step == "0_initial") %>% summarise(n = sum(n_rec)) %>% pull(n)
cat(sprintf("  initial records here / in the funnel of the products: %s / %s  %s\n",
            format(nrow(rec), big.mark = ","), format(fn0, big.mark = ","), if (nrow(rec) == fn0) "[ok]" else "[DIFFERENT]"))
stopifnot(nrow(rec) == fn0)

# 3.2 Counts per species and per step ------------------------------------------
# kept(s) = records that are still there after step s. A record with stp = k is kept for the
# steps 0 to k-1.
sp_step <- map_dfr(0:11, function(s) {
  rec %>% filter(stp > s, !is.na(bbc_accepted)) %>%
    count(sp = bbc_accepted, name = "n") %>% mutate(step = STEPS[s + 1])
}) %>%
  pivot_wider(names_from = step, values_from = n, values_fill = 0L)
# Species with no record at all at the initial step cannot exist: every species has n >= 1 at step 0
sp_step <- sp_step %>% select(sp, all_of(STEPS))


# How are the records spread among species after the last step? (species with at least one record)
rps <- sp_step %>%
  filter(.data[["11_duplicates"]] > 0) %>%
  summarise(n_sp = n(), n_rec = sum(.data[["11_duplicates"]]),
            median = median(.data[["11_duplicates"]]), mean = round(mean(.data[["11_duplicates"]]), 1))

# 3.3 T1 - table of data sources -----------------------------------------------
# Records and species at the start and at the end, for each source and in total.
t1_src <- rec %>%
  group_by(src = BeeFallSource) %>%
  summarise(rec_init = n(), rec_final = sum(stp == 12L),
            sp_init = n_distinct(bbc_accepted, na.rm = TRUE),
            sp_final = n_distinct(bbc_accepted[stp == 12L]), .groups = "drop")
t1_tot <- rec %>%
  summarise(src = "Total", rec_init = n(), rec_final = sum(stp == 12L),
            sp_init = n_distinct(bbc_accepted, na.rm = TRUE), sp_final = n_distinct(bbc_accepted[stp == 12L]))
t1 <- bind_rows(arrange(t1_src, desc(rec_init)), t1_tot) %>%
  mutate(pct_rec = round(100 * rec_final / rec_init, 1), pct_sp = round(100 * sp_final / sp_init, 1))
cat("\n── T1: data sources ──\n"); print(t1, n = 30)

# Records removed at each step, by source (a record with stp = k is removed by step k; stp = 12 is kept).
stp_src <- rec %>%
  mutate(step = if_else(stp == 12L, "kept", STEPS[stp + 1L])) %>%
  count(src = BeeFallSource, step, name = "n") %>%
  pivot_wider(names_from = step, values_from = n, values_fill = 0L) %>%
  select(src, any_of(c(STEPS[-1], "kept")))
cat("\n── Records removed at each step, by source (last column = records kept) ──\n")
print(stp_src, width = Inf)

# Funnel: records and species left after each step
funnel <- map_dfr(0:11, function(s) {
  k <- rec %>% filter(stp > s)
  tibble(step = STEPS[s + 1], n_rec = nrow(k), n_sp = n_distinct(k$bbc_accepted, na.rm = TRUE))
}) %>% mutate(pct_rec = round(100 * n_rec / n_rec[1], 1), pct_sp = round(100 * n_sp / n_sp[1], 1))
cat("\n── Funnel ──\n"); print(funnel, n = 20)

# 3.4 Q1 - does the top-N list change? -----------------------------------------
top_set <- function(s, n) sp_step$sp[order(-sp_step[[s]])][seq_len(n)]

turn <- expand_grid(n = TOPN, step = STEPS) %>%
  mutate(base = map2(n, step, ~ top_set(STEPS[1], .x)),
         cur  = map2(n, step, ~ top_set(.y, .x)),
         pct_base = map2_dbl(cur, base, ~ length(intersect(.x, .y))) / n)

cat("\n── Q1: % of the initial top N still in the top N ──\n")
print(turn %>% select(n, step, pct_base) %>% mutate(pct_base = round(100 * pct_base, 1)) %>%
        pivot_wider(names_from = n, values_from = pct_base, names_prefix = "top"), n = 20)

# 3.5 Q2 - rare species versus common species ----------------------------------
sp_step <- sp_step %>% mutate(rar = cut(.data[[STEPS[1]]], RAR_BRK, RAR_LAB, right = TRUE))
rar <- map_dfr(STEPS, function(s) {
  sp_step %>% group_by(rar) %>%
    summarise(n_sp0 = n(), n_sp = sum(.data[[s]] > 0), n_rec0 = sum(.data[[STEPS[1]]]), n_rec = sum(.data[[s]]),
              .groups = "drop") %>% mutate(step = s)
}) %>% mutate(pct_sp = round(100 * n_sp / n_sp0, 1), pct_rec = round(100 * n_rec / n_rec0, 1))
cat("\n── Q2: % of species and of records kept at the last step, by rarity class ──\n")
print(rar %>% filter(step == "11_duplicates") %>% select(rar, n_sp0, pct_sp, pct_rec))
cat("\n── Q2: same, after the checklist step (10) ──\n")
print(rar %>% filter(step == "10_checklist") %>% select(rar, n_sp0, pct_sp, pct_rec))

# Records removed at each step, by rarity class of their species (the step that matters most for each class)
lost <- rec %>% filter(!is.na(bbc_accepted)) %>%
  left_join(sp_step %>% select(bbc_accepted = sp, rar), by = "bbc_accepted") %>%
  count(rar, stp) %>% filter(stp < 12L) %>%
  group_by(rar) %>% mutate(pct_of_lost = round(100 * n / sum(n), 1)) %>% ungroup() %>%
  mutate(step = STEPS[stp + 1])

# Very common species with no record left after cleaning: which ones, and which steps removed their records
gone <- sp_step %>%
  filter(rar == "very common (>1,000)", .data[["11_duplicates"]] == 0) %>%
  select(sp, n0 = all_of(STEPS[1]))                        # n0 = initial number of records
dom_lost <- rec %>%
  filter(bbc_accepted %in% gone$sp) %>%
  count(sp = bbc_accepted, stp) %>%                        # records removed by each step
  mutate(step = STEPS[stp + 1]) %>%
  left_join(gone, by = "sp") %>%
  mutate(pct = round(100 * n / n0, 1)) %>%
  arrange(desc(n0), sp, stp) %>%
  select(sp, n0, step, n, pct)
cat("\n── Q2: very common species lost completely ──\n"); print(as.data.frame(dom_lost))

# Country of the records of these species that are removed by the checklist (step 10)
iso <- readRDS(file.path(REF_DIR, "eu_lut.rds")) %>% select(adm1_part_id, iso3)
dom_lost_cty <- rec %>%
  filter(bbc_accepted %in% gone$sp, stp == 10L) %>%
  left_join(iso, by = "adm1_part_id") %>%
  count(sp = bbc_accepted, iso3) %>%
  arrange(sp, desc(n))
cat("\n── Q2: countries of their records removed by the checklist ──\n"); print(as.data.frame(dom_lost_cty))

# 3.6 Q3 - records removed by the checklist, by continent ----------------------
# Records that reach the checklist step = those that pass steps 1 to 9 (including the date).
# Continent of each record from its province: Russia and Turkey are split into Europe / Asia.
eu <- readRDS(file.path(REF_DIR, "eu_lut.rds")) %>%
  transmute(adm1_part_id, cont = case_when(is_eu ~ "Europe", iso3 %in% c("RUS", "TUR") ~ "Asia", TRUE ~ cont))

chk <- rec %>% filter(stp >= 10L) %>%                         # reached step 10 (stp 10, 11 or 12)
  left_join(eu, by = "adm1_part_id") %>% mutate(cont = coalesce(cont, "Unassigned"))
q3 <- chk %>% group_by(cont) %>%
  summarise(n_in = n(), n_removed = sum(stp == 10L), n_final = sum(stp == 12L),   # n_final = records kept by all 11 steps
            n_sp_in = n_distinct(bbc_accepted, na.rm = TRUE), .groups = "drop") %>%
  mutate(pct_removed = round(100 * n_removed / n_in, 2))
# Species that lose ALL their records of the continent at this step
q3_sp <- chk %>% group_by(cont, bbc_accepted) %>% summarise(all_lost = all(stp == 10L), .groups = "drop") %>%
  group_by(cont) %>% summarise(n_sp_lost = sum(all_lost), .groups = "drop")
q3 <- q3 %>% left_join(q3_sp, by = "cont") %>% mutate(pct_sp_lost = round(100 * n_sp_lost / n_sp_in, 2)) %>%
  arrange(desc(n_in))
q3_w <- chk %>% summarise(cont = "World", n_in = n(), n_removed = sum(stp == 10L), n_final = sum(stp == 12L),
                          n_sp_in = n_distinct(bbc_accepted, na.rm = TRUE)) %>%
  mutate(pct_removed = round(100 * n_removed / n_in, 2))
q3 <- bind_rows(q3, q3_w) %>%
  mutate(pct_final = round(100 * n_final / n_final[cont == "World"], 1))   # share of all final records
# Europe + North America together: share of the final records
eu_na <- q3 %>% filter(cont %in% c("Europe", "North America")) %>% summarise(n_final = sum(n_final))
cat(sprintf("\nFinal records in Europe + North America: %s (%.1f%% of %s)\n",
            format(eu_na$n_final, big.mark = ","), 100 * eu_na$n_final / q3$n_final[q3$cont == "World"],
            format(q3$n_final[q3$cont == "World"], big.mark = ",")))
cat("\n── Q3: records removed by the checklist step, by continent ──\n"); print(q3)


# 3.7 Records kept on islands with no checklist -------------------------------
# These records pass the checklist step without being tested against a list of species.
isl <- rec %>% filter(stp == 12L) %>%
  summarise(n_final = n(), n_isl = sum(chk_status == "island_no_checklist", na.rm = TRUE)) %>%
  mutate(pct_isl = round(100 * n_isl / n_final, 2))
cat(sprintf("\nFinal records on islands without a checklist: %s (%.2f%% of %s)\n",
            format(isl$n_isl, big.mark = ","), isl$pct_isl, format(isl$n_final, big.mark = ",")))

list(t1 = t1, stp_src = stp_src, funnel = funnel, turn = turn, rar = rar, lost = lost,
     dom_lost = dom_lost, dom_lost_cty = dom_lost_cty, q3 = q3, rps = rps, eu_na = eu_na, isl = isl)
})
list2env(cl, environment())

# 4. Figure: two panels in one (a, b) ------------------------------------
thm_c <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        axis.text.y = element_text(size = 14, face = "bold"),
        axis.text.x = element_text(size = 14, face = "bold", angle = 45, hjust = 1),
        axis.title = element_text(size = 14, face = "bold"),
        legend.position = "bottom", legend.text = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 14, face = "bold"), plot.title = element_blank(),
        strip.text = element_text(size = 14, face = "bold"),
        strip.background = element_rect(fill = "white", colour = NA),
        plot.tag = element_text(size = 20, face = "bold"))
sx <- scale_x_discrete(limits = STEPS, labels = STEP_LAB)

# Panel a: species and record retention, by rarity class
rar_l <- rar %>% select(rar, step, pct_sp, pct_rec) %>%
  pivot_longer(c(pct_sp, pct_rec), names_to = "metric", values_to = "pct") %>%
  mutate(metric = factor(metric, c("pct_sp", "pct_rec"), c("Species retention", "Record retention")))
p1 <- ggplot(rar_l, aes(step, pct, colour = metric, group = metric)) +
  geom_line(linewidth = 1.5) + geom_point(size = 2.5) + facet_wrap(~ rar, nrow = 2) + sx +
  scale_colour_manual(name = NULL, values = c("Species retention" = "#2E75B6", "Record retention" = "#BF8F00")) +
  labs(x = NULL, y = "Retention (%)") + thm_c

# Panel b: share of the initial top N still in the top N
p2 <- ggplot(turn, aes(step, pct_base, colour = factor(n), group = n)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 1.5) + geom_point(size = 2.5) + sx +
  scale_colour_viridis_d(name = "Top N") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(x = NULL, y = "% of the initial top N\nstill in the top N") + thm_c

# Assembly: a on top, b below
fig <- wrap_elements(full = p1 + labs(tag = "a")) /
  wrap_elements(full = p2 + labs(tag = "b")) +
  plot_layout(heights = c(1.35, 1))

save_fig_in(fig, "Clean_ED1_cleaning", 356, 330)


cat("\nDone.\n")
