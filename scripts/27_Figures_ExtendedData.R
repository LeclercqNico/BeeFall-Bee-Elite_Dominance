###############################################################################
# 27 - Figures on iNaturalist, concentration bands and types of records
# Goal:    Draw the figures that come from the iNaturalist and record-type results (nothing is
#          estimated here). The files carry no figure number, so the numbering of the manuscript can
#          change without changing this script.
#            iNat_tail_classes    long tail: species per class of records, with and without iNaturalist
#            iNat_new_cells       cells that have sufficient data only thanks to iNaturalist
#            Elite_share_bands    share of the yearly records held by each band of ranks
#            Record_types         types of records: mix and elite share
# Input:   <CACHE_DIR>/res_inat.rds (script 24), res_types.rds (script 25)
# Output:  <FIG_DIR>/iNat_*.png/.pdf, Elite_share_bands.png/.pdf, Record_types.png/.pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(patchwork); library(scico); library(ggrepel)

# 2. Data and map layers ---------------------------------------------------------
ml <- map_layers(); grid <- ml$grid; land <- ml$land; ASP <- ml$ASP; crop <- ml$crop
res <- readRDS(need(file.path(CACHE_DIR, "res_inat.rds"), "24_iNaturalist_Results.R"))
typ <- readRDS(need(file.path(CACHE_DIR, "res_types.rds"), "25_Record_Types.R"))
t_tail <- res$t_tail; spw <- res$spw; tab <- res$tab; bd_dat <- res$bd_dat; bd_end <- res$bd_end
yg <- typ$yg; yg_ok <- typ$yg_ok; ya <- typ$ya
BANDS <- paste("Rank", c("1", "2-5", "6-10", "11-50", "51-100", "101-500", ">500"))

# 3. Long tail ---------------------------------------------------------------------
# The long tail, with and without iNaturalist
# a  Species of each class (class defined with all data): split into species also
#    recorded without iNaturalist and species that exist only through it. The
#    number above a bar is the total, the label is the % that exist only through it.
# b  Species of each class without iNaturalist ("No record" = species absent without
#    it): bars show the class they reach once iNaturalist is added (% of the species).
lab_cl <- scales::label_wrap(9)
ORI <- c("Also recorded without iNaturalist", "Only through iNaturalist")
fa <- t_tail %>%
  transmute(pe = factor(pe, PER), cl, n_all, pct_only,
            a1 = n_all - n_only, a2 = n_only) %>%
  pivot_longer(c(a1, a2), names_to = "ori", values_to = "n") %>%
  mutate(ori = factor(ORI[match(ori, c("a1", "a2"))], rev(ORI)))
pa <- ggplot(fa, aes(cl, n, fill = ori)) +
  geom_col(width = 0.75) +
  geom_text(data = distinct(fa, pe, cl, n_all, pct_only),
            aes(x = cl, y = n_all, label = scales::comma(n_all)),
            inherit.aes = FALSE, vjust = -0.3, size = 2.1, fontface = "bold") +
  geom_text(data = distinct(fa, pe, cl, n_all, pct_only),
            aes(x = cl, y = n_all, label = if_else(n_all > 0, paste0(pct_only, "%"), "")),
            inherit.aes = FALSE, vjust = -1.6, size = 2.1, fontface = "bold", colour = C_ALL) +
  facet_wrap(~ pe) +
  scale_fill_manual(values = setNames(c(C_WO, C_ALL), ORI), breaks = ORI, name = NULL) +
  scale_x_discrete(labels = lab_cl) +
  scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Species per class of records (all data)",
       subtitle = "Black number: all species of the class. Red %: share of these species that exist only through iNaturalist",
       x = NULL, y = "Species") + thm

fl <- count(spw, pe, from = cl_wo, to = cl_all, name = "n_sp") %>%
  group_by(pe, from) %>% mutate(pct = 100 * n_sp / sum(n_sp), tot = sum(n_sp)) %>% ungroup() %>%
  mutate(pe = factor(pe, PER), to = factor(to, TCL))
pb <- ggplot(fl, aes(from, pct, fill = to)) +
  geom_col(width = 0.75) +
  geom_text(data = distinct(fl, pe, from, tot), aes(x = from, y = 100, label = paste0("n = ", scales::comma(tot))),
            inherit.aes = FALSE, vjust = -0.4, size = 2.5, fontface = "bold") +
  facet_wrap(~ pe) +
  scale_fill_scico_d(palette = "batlow", direction = -1, name = "Class with all data") +
  scale_x_discrete(labels = scales::label_wrap(9)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12)), breaks = seq(0, 100, 25)) +
  labs(title = "Class reached with iNaturalist, by class without it",
       x = "Class without iNaturalist", y = "Species (%)") + thm +
  theme(axis.text.x = element_text(size = 6)) +
  guides(fill = guide_legend(nrow = 2))
fig_tail <- pa / pb + plot_annotation(tag_levels = "a")
save_fig(fig_tail, "iNat_tail_classes", 180, 140)

# 4. Cells that depend on iNaturalist ----------------------------------------------
# Where iNaturalist creates sufficient data. Grey: insufficient data.
LEV <- c("Sufficient without iNaturalist",
         "Only with iNaturalist, some records without it",
         "Only with iNaturalist, no record without it", "Insufficient data")
COL <- setNames(c(C_WO, C_ALL, "#5F1415", C_INS), LEV)
land_c <- mutate(land, cat = factor(LEV[4], LEV))

new_map <- function(p, title) {
  d <- tab %>% filter(pe == p) %>%
    mutate(cat = factor(case_when(!new ~ LEV[1], n_rec_wo == 0 ~ LEV[3], TRUE ~ LEV[2]), LEV))
  d <- inner_join(grid, d, by = "cell", relationship = "many-to-many")
  ggplot() +
    geom_sf(data = land_c, aes(fill = cat), colour = NA) +
    geom_sf(data = d, aes(fill = cat, colour = cat), linewidth = 0.1) +
    scale_fill_manual(values = COL, drop = FALSE, name = NULL) +
    scale_colour_manual(values = COL, guide = "none") +
    crop +
    labs(title = paste0(IND, title)) +
    thm_map
}
fig_new <- (new_map(ALL, ALL) | new_map(RECENT, RECENT)) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom") & guides(fill = guide_legend(nrow = 2))
save_fig(fig_new, "iNat_new_cells", 180, round(88 * ASP + 28))

# 5. Concentration bands -----------------------------------------------------------
# Share of the records of each year held by each band of ranks, all data. Thin
# lines: yearly values. Thick lines: LOESS fits. The labels give the fitted share at the
# start and at the end of the period.
BAND_COL <- setNames(c("#001A3D", "#2C6E96", "#6889D0", "#D3DBF4", "#CB6F70", "#5F1415", "grey60"), BANDS)

d7 <- filter(bd_dat, grp == DAT[2])
e7 <- filter(bd_end, grp == DAT[2])
fig_band <- ggplot(d7, aes(yr, share, colour = k, group = k)) +
  geom_line(linewidth = 0.3, alpha = 0.35) +
  geom_smooth(method = "loess", span = 0.4, se = FALSE, linewidth = 0.8) +
  geom_text_repel(data = filter(e7, pos == "end"), aes(label = paste0(k, ": ", round(share), "%")),
                  nudge_x = 3, hjust = 0, size = 4, fontface = "bold", direction = "y",
                  box.padding = 0.2, min.segment.length = 0, segment.size = 0.2,
                  segment.color = "grey50", max.overlaps = Inf) +
  geom_text_repel(data = filter(e7, pos == "start"), aes(label = paste0(round(share), "%")),
                  nudge_x = -3, hjust = 1, size = 4, fontface = "bold", direction = "y",
                  box.padding = 0.2, min.segment.length = 0, segment.size = 0.2,
                  segment.color = "grey50", max.overlaps = Inf) +
  scale_colour_manual(values = BAND_COL, guide = "none") +
  scale_x_continuous(breaks = seq(1950, 2025, 10), expand = expansion(mult = c(0.12, 0.30))) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "% of annual records") +
  thm + coord_cartesian(ylim = c(-5, 40), clip = "off")
save_fig(fig_band, "Elite_share_bands", 180, 80)

# 6. Types of records --------------------------------------------------------------
# a  share of the year's records held by each type
# b  share of the records of each type held by the elite (thin: years, thick: LOESS; dashed: all records)
pa <- ggplot(complete(yg, yr, ty, fill = list(w = 0)), aes(yr, w, fill = ty)) +
  geom_area(linewidth = 0) +
  scale_fill_manual(values = TCOL, name = NULL) +
  scale_x_continuous(breaks = seq(1950, 2025, 10), expand = expansion(mult = c(0.01, 0.01))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0))) +
  labs(title = "Mix of records", x = NULL, y = "% of annual records") +
  thm + guides(fill = guide_legend(nrow = 2))

# Panel b leaves out the group with unknown basis: it holds few records in recent years,
# so its fit is unstable there
pb <- ggplot(filter(yg_ok, ty != "Unknown basis"), aes(yr, el, colour = ty, group = ty)) +
  geom_line(linewidth = 0.3, alpha = 0.35) +
  geom_smooth(method = "loess", span = 0.4, se = FALSE, linewidth = 0.8) +
  geom_smooth(data = filter(ya, n >= MIN_N), aes(yr, el), inherit.aes = FALSE, method = "loess",
              span = 0.4, se = FALSE, linewidth = 0.8, colour = "black", linetype = "dashed") +
  scale_colour_manual(values = TCOL, guide = "none") +
  scale_x_continuous(breaks = seq(1950, 2025, 10)) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(0, 100)) +
  labs(title = "Elite share in each group (dashed: all records)", x = NULL,
       y = sprintf("%% of records in the top %d species", N_TOP)) +
  thm

fig_typ <- (pa | pb) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom", legend.justification = "center")
save_fig(fig_typ, "Record_types", 180, 88)

cat("\nDone.\n")
