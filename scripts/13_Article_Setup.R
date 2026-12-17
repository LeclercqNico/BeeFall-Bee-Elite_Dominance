###############################################################################
# 13 - Setup of the analysis scripts
# Goal:   paths, periods, colours, plot themes and small functions shared by the
#         analysis scripts (16 to 32). The scripts source it, it is not run alone:
#             source(here::here("scripts", "00_Config.R"))
#             source(here::here("scripts", "13_Article_Setup.R"))
# Author: Nicolas Leclercq
#
# Scripts, in the order in which they are run (after 12_Build_Dataset.R)
#   16 Dominance_Input        records with a usable date (input of the models)
#   17 Platform_Origin        records that exist only through iNaturalist (slow, run once)
#   18 Records_Table          one table of records, read by the descriptive scripts
#   19 Cleaning_Impact        effect of the cleaning filters
#   20 Global_Model           species-level model of the number of records, world
#   21 Europe_Trait_Model     same question in Europe, with functional traits
#   22 Functional_Space       trait space of the most-recorded European species
#   23 Model_Comparison       choice of the error structure of the three models
#   24 Completeness_Indices   sufficient cells, sample completeness and coverage (slow, run once)
#   25 Taxonomic_Patterns     taxonomic and phylogenetic patterns of the elite
#   26 iNaturalist_Results    species, long tail and elite with and without iNaturalist
#   27 Record_Types           specimens and observations through time
#   28 Figures_Main           figures of the main text
#   29 Figures_ExtendedData   Extended Data figures
#   30 Figures_Models         figures of the models (global, Europe, trait space)
#   31 Final_Tables           one xlsx per table of the article (reads the saved results)
#   32 Manuscript_Values      every number of the text, in one text file
# Calculation scripts save their results; figure scripts only read them, so a
# figure can be changed and drawn again in seconds.
# Periods: 1950-2025 (whole data set), 2008-2025 (since iNaturalist is created) and
#          2016-2025 (last decade). No other period is used in the article.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(readr); library(ggplot2); library(here)
})

# 1. Paths ---------------------------------------------------------------------
# DATA_ROOT, ART_DIR, shp_dir and ref_dir come from 00_Config.R
if (!exists("ref_dir")) stop("Reference set not found: run 01_Checklist_Reference.R first.", call. = FALSE)
PROD_DIR  <- file.path(DATA_ROOT, "40_products")             # data products (12_Build_Dataset.R)
SHP_DIR   <- shp_dir
REF_DIR   <- ref_dir
IN_DIR    <- file.path(ART_DIR, "05_input")                   # tables of records
CACHE_DIR <- file.path(ART_DIR, "06_cache")                   # slow results, read again by later runs
AUD_DIR   <- file.path(ART_DIR, "07_audit")
TBL_DIR   <- file.path(AUD_DIR, "tables")                     # tables (csv)
FIG_DIR   <- file.path(ART_DIR, "08_dominance", "figures")    # figures (png, pdf)
invisible(lapply(c(IN_DIR, CACHE_DIR, TBL_DIR, FIG_DIR), dir.create, recursive = TRUE, showWarnings = FALSE))

# 2. Settings ------------------------------------------------------------------
# YR_MIN and YR_MAX (first and last year of the article) are set in 00_Config.R
NEW_FROM <- 2016L                                        # first year of the last decade
N_TOP    <- 50L                                          # size of the elite
MIN_N    <- 100L                                         # minimum records of a group in a year to compute its share
INAT_FROM <- 2008L                                       # year iNaturalist was launched

# Elite and number of records, written by script 16 (NULL before it has run)
META      <- if (file.exists(file.path(IN_DIR, "meta.rds"))) readRDS(file.path(IN_DIR, "meta.rds")) else NULL


# The three periods (named by their years). PRD: first and last year of each.
ALL    <- sprintf("%d-%d", YR_MIN, YR_MAX)
RECENT <- sprintf("%d-%d", NEW_FROM, YR_MAX)
BEFORE <- sprintf("%d-%d", YR_MIN, NEW_FROM - 1)
PER    <- c(ALL, RECENT)                                 # periods of the maps and the cell tables
if (!is.na(INAT_FROM)) stopifnot("iNaturalist should appear before the last decade" = INAT_FROM < NEW_FROM)
PRD    <- if (is.na(INAT_FROM)) NULL else
  setNames(list(c(YR_MIN, YR_MAX), c(INAT_FROM, YR_MAX), c(NEW_FROM, YR_MAX)),
           sprintf("%d-%d", c(YR_MIN, INAT_FROM, NEW_FROM), YR_MAX))

# Data sets, groups of species, continents, classes of records per species
DAT  <- c("Without iNaturalist", "With iNaturalist")
GRP  <- c("All species", "Elite only", "Without the elite")
CONT <- c("World", "Europe", "North America", "Asia", "South America", "Oceania", "Africa")
TCL  <- c("Singleton", "Doubleton", "Rare (3-10)", "Uncommon (11-100)",
          "Common (101-1,000)", "Very common (>1,000)")
TCL0 <- c("No record", TCL)                              # "No record": species absent from the data set

# Types of records. "Only through iNaturalist": every copy of the record comes from iNaturalist.
TY   <- c("Specimens", "Other observations", "Only through iNaturalist", "Unknown basis")
OBS  <- TY[2:3]                                          # the two types of observations

# 3. Colours -------------------------------------------------------------------
C_WO  <- "#001A3D"      # without iNaturalist
C_ALL <- "#CB6F70"      # all data
C_INS <- "#BFBFBF"      # land with insufficient data
TCOL  <- setNames(c("#CB6F70", "#6889D0", "#001A3D", "#BFBFBF"), TY)
fam_pal <- c("Stenotritidae" = "#001A3D", "Colletidae" = "#002F70", "Andrenidae" = "#6889D0",
             "Halictidae" = "#D3DBF4", "Melittidae" = "#F7D3D3", "Megachilidae" = "#CB6F70",
             "Apidae" = "#5F1415")
COL_POS <- "#001A3D"; COL_NEG <- "#CB6F70"; COL_REF <- "grey60"; COL_GRY <- "grey40"

# 4. Plot themes -----------------------------------------------------------------
# Figures of 180 mm width: bold text of 7 pt
thm <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 7, face = "bold"),
    axis.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 7, face = "bold"),
    legend.title = element_text(size = 7, face = "bold"),
    plot.title = element_text(size = 7.5, face = "bold"),
    plot.subtitle = element_text(size = 6.5, color = "grey35"),
    strip.text = element_text(size = 6.5, face = "bold"),
    line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
    legend.position = "bottom", plot.tag = element_text(size = 10, face = "bold")
  )
# The same theme with the large text of the figures of the models
thm_nee <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 14, face = "bold"),
    legend.title = element_text(size = 14, face = "bold"),
    plot.title = element_text(size = 7.5, face = "bold"),
    plot.subtitle = element_text(size = 6.5, color = "grey35"),
    strip.text = element_text(size = 6.5, face = "bold"),
    line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3)
  )
# Maps (no axes). The panel letter sits in the top left corner of the panel, on the line of
# the title; titles start with a blank (IND) to leave room for it.
IND <- "  "
thm_map <- theme_void(base_size = 7) +
  theme(
    plot.title = element_text(size = 7.5, face = "bold", hjust = 0),
    plot.subtitle = element_text(size = 6.5, color = "grey35", hjust = 0),
    plot.title.position = "plot",
    legend.title = element_text(size = 7, face = "bold"),
    legend.text = element_text(size = 7, face = "bold"),
    legend.position = "bottom", legend.box = "horizontal",
    plot.tag = element_text(size = 10, face = "bold", hjust = 0, vjust = 1),
    plot.tag.position = c(0, 1)
  )
# Newer versions of ggplot2 need the letter placed in the plot, not in a margin
if (packageVersion("ggplot2") >= "3.5.0") thm_map <- thm_map + theme(plot.tag.location = "plot")

# Legend of the maps with four panels (completeness and coverage maps): position inside the panel c (0 to 1,
# from the bottom left) and width of the colour bar (mm)
LEG_POS <- c(0.03, 0.03)
LEG_W   <- 34

# 5. Functions -----------------------------------------------------------------
# Stops with a clear message when the file of an earlier script is missing
need <- function(path, script) {
  if (!file.exists(path)) stop(sprintf("%s is missing: run %s first.", basename(path), script), call. = FALSE)
  path
}
save_csv <- function(x, name) write_csv(x, file.path(TBL_DIR, paste0(name, ".csv")))
save_fig <- function(p, name, w, h) {                    # size in mm (180 mm = full page width)
  for (ext in c("png", "pdf")) {
    ggsave(file.path(FIG_DIR, paste0(name, ".", ext)), p,
           width = w, height = h, units = "mm", dpi = 400, bg = "white")
  }
}
show <- function(x, title) {
  cat(sprintf("\n== %s ==\n", title))
  print(as_tibble(x), n = 300, width = Inf)
}
# Runs a slow step once, saves its table in the cache folder and reads it again at the next run.
# Delete the file to compute the step again.
cached <- function(name, f) {
  path <- file.path(CACHE_DIR, paste0(name, ".csv"))
  if (file.exists(path)) return(read_csv(path, show_col_types = FALSE))
  x <- f()
  write_csv(x, path)
  x
}
# Records table made by script 16 (one row per record)
load_records <- function() {
  need(file.path(IN_DIR, "records.rds"), "16_Records_Table.R")
  readRDS(file.path(IN_DIR, "records.rds"))
}

# Basis of record in three classes. Strings are reduced to letters before matching
# (case, spaces and underscores do not matter).
bas_cls <- function(x) {
  z <- toupper(gsub("[^A-Za-z]", "", as.character(x)))
  case_when(
    z %in% c("HUMANOBSERVATION", "OBSERVATION", "MACHINEOBSERVATION") ~ "Observation",
    z %in% c("PRESERVEDSPECIMEN", "MATERIALSAMPLE", "LIVINGSPECIMEN", "FOSSILSPECIMEN",
             "SPECIMEN", "PINNED", "PINNEDSPECIMEN", "CARDEDPOINTED", "EJEMPLARPRESERVADO",
             "EJEMPLARCONSERVADO", "MUESTRAPRESERVADA", "EJEMPLOPRESERVADO") ~ "Specimen",
    TRUE ~ "Unknown")
}

# Land cells and their continent (script 16); `cells` and `n_land` are used by by_cont()
load_cells <- function() {
  need(file.path(IN_DIR, "cells.rds"), "16_Records_Table.R")
  readRDS(file.path(IN_DIR, "cells.rds"))
}
# Adds the rows "World" to a table with a column cell, and the continent of each cell
by_cont <- function(d, cells = get("cells", envir = parent.frame())) {
  d %>% left_join(cells, by = "cell") %>%
    { bind_rows(., mutate(., cont = "World")) } %>%
    filter(cont %in% CONT) %>% mutate(cont = factor(cont, CONT))
}

# Records of a period (pe: ALL or RECENT) and a data set (dat: DAT), from a table d of records
# with a cell and a sub-cell, for all species, the elite only or without the elite
sel <- function(d, pe, dat, grp = GRP[1]) {
  d <- if (pe == ALL) d else filter(d, yr >= NEW_FROM)
  if (dat == DAT[1]) d <- filter(d, !only_inat)
  if (grp == GRP[2]) d <- filter(d, is_el)
  if (grp == GRP[3]) d <- filter(d, !is_el)
  d
}
# Presences: species in a 10 km sub-cell (the incidence unit of the estimators)
pres <- function(d, ...) distinct(sel(d, ...), cell, sub, sp_name)

# Per cell: n_rec records, S species, n_sub occupied sub-cells, U presences
stats <- function(d) {
  p <- d %>% distinct(cell, sub, sp_name) %>% group_by(cell) %>%
    summarise(S = n_distinct(sp_name), n_sub = n_distinct(sub), U = n(), .groups = "drop")
  d %>% count(cell, name = "n_rec") %>% left_join(p, by = "cell")
}
# Cells with sufficient data: at least 5 species, 5 occupied sub-cells and more presences than species
enough <- function(d) filter(stats(d), S >= 5, n_sub >= 5, U > S)$cell

# Map layers in the Equal Earth projection: the grid of cells, the land, and the cropped frame
# (ASP = height / width of the cropped map)
map_layers <- function() {
  suppressPackageStartupMessages(library(sf))
  to_ee <- function(x) {
    sf_use_s2(FALSE); x <- st_transform(x, 8857); sf_use_s2(TRUE)
    st_make_valid(x)
  }
  shp <- st_read(file.path(SHP_DIR, "grid_world_100km.gpkg"), layer = "grid_100km", quiet = TRUE)
  shp <- st_make_valid(shp[, "cell_id_100km"]); shp$cell <- as.character(shp$cell_id_100km)
  lat <- st_coordinates(st_transform(st_centroid(shp), 4326))[, 2]
  grid <- to_ee(shp[!is.na(lat) & lat >= -60, "cell"])
  grid <- grid[as.numeric(st_area(grid)) <= 5e10, ]            # drop reprojection artefacts
  land <- st_make_valid(st_read(file.path(SHP_DIR, "states_parts_final.gpkg"),
                                layer = "states_parts_final", quiet = TRUE))
  llat <- st_coordinates(st_transform(st_centroid(land), 4326))[, 2]
  land <- land[!is.na(llat) & llat >= -60, ]
  land <- st_make_valid(st_wrap_dateline(land, options = c("WRAPDATELINE=YES", "DATELINEOFFSET=180")))
  land <- st_sf(geometry = st_make_valid(st_union(to_ee(land))))
  BB   <- st_bbox(land)
  list(grid = grid, land = land, BB = BB,
       ASP = unname((BB["ymax"] - BB["ymin"]) / (BB["xmax"] - BB["xmin"])),
       crop = coord_sf(crs = st_crs(8857), xlim = BB[c("xmin", "xmax")], ylim = BB[c("ymin", "ymax")],
                       expand = FALSE))
}

# 6. Helpers of the model scripts ----------------------------------------------
# Display labels of the predictors: one list for every figure and table of the models
VAR_LABS <- c(
  "(Intercept)"     = "Intercept",
  "rng_pc1"         = "Geographic Range (PC1)",
  "rng_pc1_sq"      = "Geographic Range (PC1)²",
  "n_nat_ctry_z"    = "Checklist Country Richness",
  "n_nat_ctry_z_sq" = "Checklist Country Richness²",
  "lat_median_z"    = "Latitudinal Position",
  "lat_median_z_sq" = "Latitudinal Position²",
  "yrs_in_data_z"   = "Years Since First Record",
  "yrs_in_data_z_sq"= "Years Since First Record²",
  "yrs_since_last_z"    = "Years Since Last Record",
  "yrs_since_last_z_sq" = "Years Since Last Record²",
  "regularity_z"    = "Temporal Regularity",
  "regularity_z_sq" = "Temporal Regularity²",
  "one_yr"          = "Single-year Species",
  "dist_road_med_z" = "Distance to Road",
  "dist_road_med_z_sq" = "Distance to Road²",
  "pop_dens_med_z"  = "Population Density",
  "pop_dens_med_z_sq" = "Population Density²",
  "n_rec"           = "Number of Occurrence Records",
  "lat_median"      = "Median Latitude",
  "aoo_cells"       = "AOO (N 10 km cells)",
  "eoo_km2"         = "EOO (km²)",
  "lat_range"       = "Latitudinal Range (°)",
  "dist_road_med"   = "Distance to Road (km)",
  "pop_dens_med"    = "Population Density (people/km²)",
  "n_nat_ctry"      = "Checklist Country Richness",
  "yrs_in_data"     = "Years Since First Record",
  "regularity"      = "Temporal Regularity",
  "yrs_since_last"  = "Years Since Last Record",
  "bias_realm"      = "Listed in Europe/N. America",
  "bias_realmYes"   = "Listed in Europe/N. America"
)
lab_lookup <- function(x) {
  s <- sub("^cond\\((.*)\\)$", "\\1", x)
  ifelse(s %in% names(VAR_LABS), VAR_LABS[s], s)
}
sig_stars <- function(p) case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", p < 0.1 ~ ".", TRUE ~ "")

# Figures of the models, sized in mm (journal width 183 mm)
save_fig_nee <- function(p, name, width_mm = 89, height_mm = 60) {
  stopifnot(width_mm <= 183, height_mm <= 170)
  save_fig_in(p, name, width_mm, height_mm)
}
save_fig_wide <- function(p, name, width_mm = 183, height_mm = 170, dpi = 300) save_fig_in(p, name, width_mm, height_mm, dpi)
save_fig_in <- function(p, name, width_mm, height_mm, dpi = 300) {
  for (ext in c("png", "pdf"))
    ggsave(file.path(FIG_DIR, paste0(name, ".", ext)), p, width = width_mm / 25.4,
           height = height_mm / 25.4, dpi = dpi, bg = "white")
}
# Progress line with the time since the start of the script
T0 <- Sys.time()
log_step <- function(lbl) cat(sprintf("[%s] %s | %.1f min\n", format(Sys.time(), "%H:%M:%S"), lbl,
                                      as.numeric(difftime(Sys.time(), T0, units = "mins"))))
# Same as cached(), for any R object (saved as rds). With a key, the saved object is used only if it
# was made with the same key; otherwise it is computed again and saved. src_key() gives a key that
# changes when the input file or the study years change, so a result is never kept after its input changes.
cached_rds <- function(name, f, key = NULL) {
  path <- file.path(CACHE_DIR, paste0(name, ".rds"))
  if (file.exists(path)) {
    x <- readRDS(path)
    if (is.null(key) || identical(attr(x, "key"), key)) return(x)
  }
  x <- f()
  attr(x, "key") <- key
  saveRDS(x, path)
  x
}
src_key <- function(file) {
  i <- file.info(file)
  list(size = i$size, mtime = format(i$mtime, "%Y-%m-%d %H:%M:%S"), yr_min = YR_MIN, yr_max = YR_MAX)
}

