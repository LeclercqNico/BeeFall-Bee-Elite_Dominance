###############################################################################
# 26 - Maps of sample completeness and coverage
# Goal:    Draw the maps of the indices from the saved results (nothing is estimated here, so a
#          figure can be changed and drawn again in a few seconds). The two figures have the same layout:
#          the four cases (two periods, with and without iNaturalist), one 100 km cell per square.
#            Fig2_completeness   sample completeness (q = 0), main text
#            Coverage_q1_map     sample coverage (q = 1), Extended Data
# Input:   <CACHE_DIR>/indices.csv (script 22), <IN_DIR>/cells.rds (script 16)
# Output:  <FIG_DIR>/Fig2_completeness.png/.pdf and Coverage_q1_map.png/.pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(patchwork); library(scico); library(ggnewscale); library(ggrepel)

# 2. Data and map layers ---------------------------------------------------------
# Map layers and indices
ml <- map_layers(); grid <- ml$grid; land <- ml$land; ASP <- ml$ASP; crop <- ml$crop
cells <- load_cells()
idx <- read_csv(need(file.path(CACHE_DIR, "indices.csv"), "22_Completeness_Indices.R"), show_col_types = FALSE) %>%
  mutate(cell = as.character(cell))
# Size of the figure (mm). Each map has a 1 mm margin on its left and right (2 mm between two maps), so two maps
# fill the 180 mm of the width. The height is
# the two rows of maps (each map is MAP_W * ASP high, plus its title and subtitle) and the legend below them,
# so that the maps fill the page without white space around them.
MAP_W <- 88                                    # width of one map (90 mm minus its margins)
TIT_H <- 8                                     # height of the title and subtitle of one map
LEG_H <- 15                                    # height of the legend
H_MAP <- round(2 * (MAP_W * ASP + TIT_H) + LEG_H)

# 3. Maps ---------------------------------------------------------------------
# Maps of the indices: completeness (q0) and coverage (q1)
# One cell = one 100 km cell with sufficient data in the case shown. Grey: land with
# insufficient data. Same colours as the maps of the main analysis. The legend is the same for the four
# maps: it is drawn once, centred below them, in a larger size.
q_map <- function(col, p, ds, leg) {
  d <- filter(idx, grp == GRP[1], .data$pe == p, .data$dat == ds)
  g <- inner_join(grid, select(d, cell, v = all_of(col)), by = "cell", relationship = "many-to-many")
  ggplot() +
    geom_sf(data = mutate(land, cat = "Insufficient data"), aes(fill = cat), colour = NA) +
    scale_fill_manual(values = c("Insufficient data" = C_INS), name = NULL,
                      guide = guide_legend(order = 2, keywidth = unit(5, "mm"), keyheight = unit(5, "mm"))) +
    ggnewscale::new_scale_fill() +
    geom_sf(data = g, aes(fill = v, colour = v), linewidth = 0.1) +
    scale_fill_scico(palette = "batlow", direction = -1, limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = scales::percent, name = leg,
                     guide = guide_colorbar(barwidth = unit(40, "mm"), barheight = unit(4, "mm"),
                                            title.position = "top", title.hjust = 0,
                                            direction = "horizontal", order = 1)) +
    scale_colour_scico(palette = "batlow", direction = -1, limits = c(0, 1), guide = "none") +
    crop +
    labs(title = paste0(IND, p, ", ",
                        if (ds == DAT[1]) "without iNaturalist" else "with iNaturalist"),
         subtitle = sprintf(paste0(IND, "%.1f%% of land cells, mean %.1f%%"),
                            100 * nrow(d) / nrow(cells), 100 * mean(d[[col]]))) +
    thm_map
}
# Space between the colour bar and the key of the insufficient data (mm). Newer versions of ggplot2 let the
# space between a key and its label be set apart (legend.key.spacing.x); older ones use one space for both.
newer <- packageVersion("ggplot2") >= "3.5.0"
SP_LEG <- if (newer) 10 else 4
q_fig <- function(col, leg) {
  m <- map2(rep(PER, each = 2), rep(DAT, 2), ~ q_map(col, .x, .y, leg))
  # The four maps share one legend (identical guides are merged), centred below the maps.
  # Almost no margin around the maps, and a tight title, so that the maps take all the room.
  ((m[[1]] | m[[2]]) / (m[[3]] | m[[4]])) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(plot.margin = margin(0, 0, 0, 0, "mm"),
          plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(0, 0, 0.5, 0, "mm")),
          plot.subtitle = element_text(size = 7, color = "grey35", hjust = 0, margin = margin(0, 0, 1, 0, "mm")),
          legend.position = "bottom", legend.justification = "center", legend.box = "horizontal",
          legend.box.just = "center",
          legend.margin = margin(0, 0, 0, 0, "mm"), legend.box.spacing = unit(1, "mm"),
          legend.spacing.x = unit(SP_LEG, "mm"),
          legend.title = element_text(size = 9.5, face = "bold"),
          legend.text = element_text(size = 9, face = "bold")) &
    (if (newer) theme(legend.key.spacing.x = unit(2, "mm")) else theme())
}

# 4. Save the two figures ----------------------------------------------------------
save_fig(q_fig("q0", "Sample completeness"), "Fig2_completeness", 180, H_MAP)
save_fig(q_fig("q1", "Sample coverage"), "Coverage_q1_map", 180, H_MAP)
cat("\nDone.\n")
