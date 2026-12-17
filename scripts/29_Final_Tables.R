###############################################################################
# 29 - Final tables of the article
# Goal:    Build every table of the article, formatted for the journal, one xlsx file per table
#          in one folder (Final_Tables). Each table has a title, plain column names, rounded
#          values and a note. Supplementary Fig. 4 (residual diagnostics of the final models)
#          is also assembled here. No model is fitted and nothing is counted again: the script
#          only reads what the calculation scripts saved in the cache folder.
#          Periods: whole data set, since iNaturalist appears in the data, last decade.
# Input:   <CACHE_DIR>/cleaning.rds (04), global_model.rds (10), europe_model.rds (11),
#          functional_space.rds (12), model_comparison.rds (13), taxonomy.rds (21),
#          res_inat.rds (22), res_types.rds (23)
#          <FIG_DIR>/*_residual_diagnostics*.png (scripts 18 and 19)
# Output:  <ART_DIR>/Final_Tables/*.xlsx
#          <FIG_DIR>/Supplementary_Fig4_residual_diagnostics.png and .pdf
# TABLES:  ED1  data sources before and after cleaning
#          S1   cleaning filters: top lists, rarity classes, checklist step
#          S2   genus-level representation
#          S3   types of records (specimens and observations)
#          S4   sample completeness and coverage by continent
#          S5   iNaturalist: tail, cells and elite
#          S6   taxonomic clustering
#          S7   species used in the models
#          S8   models: coefficients, collinearity, skewness, dispersion
#          S9   functional space of the most-recorded species
#          S10  model checks
#          S11  trait availability by family
#          S12  sensitivity analyses
#          S13  sensitivity of the duplicate rule
#          (S1, S2, ... = Supplementary Table 1, 2, ..., numbered in order of citation; ED1 = Extended Data Table 1)
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({library(openxlsx); library(png); library(grid)})

FINAL_DIR <- file.path(ART_DIR, "Final_Tables")
dir.create(FINAL_DIR, showWarnings = FALSE)
# Tables of an earlier run are removed so that only the current set remains in the folder
unlink(list.files(FINAL_DIR, "\\.xlsx$", full.names = TRUE))

rd_rds <- function(name, script) readRDS(need(file.path(CACHE_DIR, paste0(name, ".rds")), script))
cl  <- rd_rds("cleaning",         "17_Cleaning_Impact.R")
gm  <- rd_rds("global_model",     "18_Global_Model.R")
em  <- rd_rds("europe_model",     "19_Europe_Trait_Model.R")
fsp <- rd_rds("functional_space", "20_Functional_Space.R")
mc  <- rd_rds("model_comparison", "21_Model_Comparison.R")
tx  <- rd_rds("taxonomy",         "23_Taxonomic_Patterns.R")
ri  <- rd_rds("res_inat",         "24_iNaturalist_Results.R")
rty <- rd_rds("res_types",        "25_Record_Types.R")

# 2. Functions and labels ------------------------------------------------------
# Number formats used in the sheets
F0 <- "#,##0"; F1 <- "0.0"; F2 <- "0.00"; F3 <- "0.000"

# Adds one formatted sheet: title (row 1), header (row 3), data, note under the table
#   fmt = named vector: column name -> number format
add_sheet <- function(wb, sheet, df, title, note = NULL, fmt = NULL) {
  df <- as.data.frame(df)
  nc <- ncol(df); nr <- nrow(df)
  addWorksheet(wb, sheet, gridLines = FALSE)
  base <- function(...) createStyle(fontName = "Arial", fontSize = 10, ...)

  writeData(wb, sheet, title, startRow = 1)
  addStyle(wb, sheet, base(textDecoration = "bold"), rows = 1, cols = 1)

  writeData(wb, sheet, df, startRow = 3, keepNA = FALSE)
  addStyle(wb, sheet, base(textDecoration = "bold", wrapText = TRUE, valign = "bottom",
                           border = "TopBottom"), rows = 3, cols = seq_len(nc), gridExpand = TRUE)
  addStyle(wb, sheet, base(), rows = 3 + seq_len(nr), cols = seq_len(nc), gridExpand = TRUE)
  for (v in intersect(names(fmt), names(df))) {
    addStyle(wb, sheet, base(numFmt = fmt[[v]], halign = "right"),
             rows = 3 + seq_len(nr), cols = match(v, names(df)))
  }
  for (j in grep("^P value|^P \\(", names(df))) {                   # P values are text: align them like numbers
    addStyle(wb, sheet, base(halign = "right"), rows = 3 + seq_len(nr), cols = j)
  }
  addStyle(wb, sheet, createStyle(border = "bottom"), rows = 3 + nr, cols = seq_len(nc),
           gridExpand = TRUE, stack = TRUE)

  # Column width from the longest value (the title and the note do not widen the first column)
  w <- vapply(seq_len(nc), function(i) {
    max(nchar(as.character(df[[i]]), type = "width"), nchar(names(df)[i]) * 0.6, na.rm = TRUE)
  }, numeric(1))
  w <- pmin(pmax(w + 3, 11), 48)
  setColWidths(wb, sheet, cols = seq_len(nc), widths = w)
  # Note: merged over the width of the table and wrapped
  if (!is.null(note)) {
    writeData(wb, sheet, note, startRow = 5 + nr)
    mergeCells(wb, sheet, cols = seq_len(nc), rows = 5 + nr)
    addStyle(wb, sheet, base(textDecoration = "italic", wrapText = TRUE, valign = "top"), rows = 5 + nr, cols = 1)
    setRowHeights(wb, sheet, rows = 5 + nr, heights = 14 * ceiling(nchar(note) / (sum(w) * 1.05)))
  }
  pageSetup(wb, sheet, orientation = "landscape", paperSize = 9, fitToWidth = TRUE, fitToHeight = FALSE)
  freezePane(wb, sheet, firstActiveRow = 4)
}

save_table <- function(wb, file) {
  saveWorkbook(wb, file.path(FINAL_DIR, paste0(file, ".xlsx")), overwrite = TRUE)
  cat(sprintf("  saved: %s.xlsx\n", file))
}

# P values written as text, "<0.001" below that limit
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# Replaces codes by labels; a code without a label is kept as it is
lab <- function(x, dic) coalesce(unname(dic[as.character(x)]), as.character(x))

# Predictor names of the coefficient tables, written in sentence case
nice_pred <- function(x) {
  x <- gsub("(Intercept)", "Intercept", x, fixed = TRUE)
  x <- gsub("Europe/N. America", "Europe/North America", x, fixed = TRUE)
  keep <- c("PC1" = "pc1", "Europe" = "europe", "North America" = "north america", "AOO" = "aoo", "EOO" = "eoo")
  x <- tolower(x)
  for (k in names(keep)) x <- gsub(keep[[k]], k, x, fixed = TRUE)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

# Text values of traits: "obligate_inquiline" -> "Obligate inquiline"
tidy_txt <- function(x) {
  x <- gsub("_", " ", x)
  ifelse(is.na(x), NA, paste0(toupper(substr(x, 1, 1)), substring(x, 2)))
}

# Column names of the result tables of scripts 23 to 25, in plain words.
# A name without a label is written with spaces instead of underscores.
COL_LAB <- c(
  pe = "Period", per = "Period", period = "Period", dat = "Data set", grp = "Species set",
  cont = "Continent", ty = "Type of records", src = "Source", step = "Step", kind = "Kind", k = "Set or band",
  n = "Number", n_rec = "Records", n_sp = "Species", n_cells = "Cells", n_land = "Land cells",
  n_suf = "Cells with sufficient data", n_all = "Species (all data)", n_added = "Species added by iNaturalist",
  pct = "Share (%)", w = "Share of the period's records (%)", el = "Held by the elite (%)",
  pct_inat = "Records found only through iNaturalist (%)", sp_inat = "Species found only through iNaturalist",
  elite_all = "Elite share, all data (%)", elite_wo = "Elite share, without iNaturalist (%)",
  sp_all = "Species per year, all data", sp_wo = "Species per year, without iNaturalist",
  pct_none = "Cells without records (%)", pct_few = "Cells with too few data (%)", pct_suf = "Cells with sufficient data (%)",
  q0 = "Sample completeness, q = 0 (%)", q1 = "Sample coverage, q = 1 (%)",
  from = "Class without iNaturalist", to = "Class with iNaturalist", pct_up = "Moved to a higher class (%)",
  pct_unc = "Now uncommon or more (%)", tail_all = "Tail species, all data", tail_only = "Tail species added by iNaturalist",
  tail_wo = "Tail species without iNaturalist", lifted = "Tail species lifted out of the tail",
  group = "Group", share = "Share (%)", bas = "Basis of record")
nice_names <- function(d) {
  d <- as.data.frame(d)
  names(d) <- ifelse(names(d) %in% names(COL_LAB), COL_LAB[names(d)], gsub("_", " ", names(d)))
  d %>% mutate(across(where(is.factor), as.character))
}
# Number formats of a table with nice names: counts without decimals, the rest with one
auto_fmt <- function(d) {
  num <- names(d)[vapply(d, is.numeric, logical(1))]
  setNames(ifelse(grepl("^Records$|^Species$|^Cells$|^Number$|^Land cells|^Cells with sufficient data$",
                        num), F0, F1), num)
}

SRC_LAB <- c(
  "European_data" = "European dataset", "Chesshire_et_al_2023" = "Chesshire et al. 2023",
  "Symbiota" = "Symbiota (Ecdysis)", "ALA" = "Atlas of Living Australia",
  "BeeBDC_Additional_Datasets" = "Additional datasets (Dorey et al. 2023)",
  "Iberian_data" = "Iberian dataset", "Chile_Lopez-Aliste_2021" = "Chile (López-Aliste et al. 2021)",
  "France" = "French dataset", "Gridded_BWARS_EIS" = "European dataset (gridded records)")

# Model terms as written by the models
TERM_LAB <- c(
  "(Intercept)" = "Intercept",
  "rng_pc1" = "Geographic range (PC1)",
  "n_nat_ctry_z" = "Checklist country richness",
  "lat_median_z" = "Latitudinal position",
  "yrs_in_data_z" = "Years since first record",
  "yrs_since_last_z" = "Years since last record",
  "regularity_z" = "Temporal regularity",
  "one_yr" = "Single-year species",
  "dist_road_med_z" = "Distance to road",
  "pop_dens_med_z" = "Population density",
  "bias_realmYes" = "Listed in Europe/North America",
  "size_pc1" = "Body size (PC1)",
  "n_flight_seasons_z" = "Number of flight seasons",
  "Socialityeusocial" = "Sociality: eusocial",
  "Socialityfacultative_inquiline" = "Sociality: facultative inquiline",
  "Socialityobligate_inquiline" = "Sociality: obligate inquiline",
  "Socialityparasocial" = "Sociality: parasocial",
  "Socialityparasocial_(semisocial)" = "Sociality: semisocial",
  "Socialitysolitary" = "Sociality: solitary",
  "Larval_diet_breadthpolylectic" = "Larval diet: polylectic",
  "Larval_diet_breadtholigolectic" = "Larval diet: oligolectic",
  "Buzz_pollinator" = "Buzz pollination", "Buzz_pollinatoryes" = "Buzz pollination",
  "voltinism_max2" = "Voltinism: 2 generations",
  "voltinism_max>2" = "Voltinism: >2 generations",
  "nesting_dommason" = "Nesting: mason",
  "nesting_dommultiple" = "Nesting: multiple",
  "nesting_domrenter" = "Nesting: renter")
# Squared terms: same label followed by a squared sign
term_lab <- function(x) {
  sq <- grepl("_sq$", x)
  paste0(lab(sub("_sq$", "", x), TERM_LAB), ifelse(sq, "²", ""))
}

MOD_LAB <- c("global" = "Global", "europe_traits" = "Europe, traits only", "europe_full" = "Europe, full",
             "eu_traits" = "Europe, traits only", "eu_full" = "Europe, full")

cat("Writing the final tables in", FINAL_DIR, "\n")

# 3. ED1 - data sources before and after cleaning -------------------------------
t1 <- cl$t1 %>%
  transmute(Source = lab(src, SRC_LAB),
            `Records (initial)` = rec_init, `Records (final)` = rec_final,
            `Records retained (%)` = pct_rec,
            `Species (initial)` = sp_init, `Species (final)` = sp_final,
            `Species retained (%)` = pct_sp)
wb <- createWorkbook()
add_sheet(wb, "Data sources", t1,
          "Extended Data Table 1 | Data sources: records and species before and after cleaning",
          "Species totals are the number of distinct species across sources, not the sum of the rows.",
          c(`Records (initial)` = F0, `Records (final)` = F0, `Records retained (%)` = F1,
            `Species (initial)` = F0, `Species (final)` = F0, `Species retained (%)` = F1))
save_table(wb, "Extended_Data_Table_1_data_sources")

# 4. Supplementary Table 4 - sample completeness and coverage by continent ------------------------
# One row per continent, period and data set (with and without iNaturalist)
s1 <- ri$tables[["22_C1_cells"]] %>%
  left_join(ri$tables[["22_D1_mean_indices"]] %>% select(cont, pe, dat, q0, q1), by = c("cont", "pe", "dat")) %>%
  mutate(empty = n_land - n_rec, low = n_rec - n_suf) %>%
  arrange(cont, pe, dat) %>%
  transmute(Continent = as.character(cont), Period = as.character(pe), `Data set` = as.character(dat),
            `Land cells` = n_land, `Cells without records` = empty,
            `Cells with too few records` = low, `Cells with sufficient data` = n_suf,
            `Without records (%)` = pct_none, `Too few records (%)` = pct_few,
            `Sufficient data (%)` = pct_suf,
            `Mean sample completeness, q = 0 (%)` = q0, `Mean sample coverage, q = 1 (%)` = q1)
wb <- createWorkbook()
add_sheet(wb, "Table 4", s1, "Supplementary Table 4 | Sample completeness and coverage by continent",
          paste("100 × 100 km grid cells. Sufficient data = at least five species, five occupied 10 × 10 km sub-cells and",
                "more presences (species in a sub-cell) than species. Completeness and coverage are means across the cells",
                "with sufficient data, all species together."),
          c(`Land cells` = F0, `Cells without records` = F0, `Cells with too few records` = F0,
            `Cells with sufficient data` = F0, `Without records (%)` = F1, `Too few records (%)` = F1,
            `Sufficient data (%)` = F1, `Mean sample completeness, q = 0 (%)` = F1,
            `Mean sample coverage, q = 1 (%)` = F1))
save_table(wb, "Supplementary_Table_04_sample_completeness_and_coverage")

# 5. Supplementary Table 2 - genus-level representation --------------------------------------------
s2 <- tx$tables[["Tax_genus_bias"]] %>% as.data.frame() %>%
  arrange(desc(ratio), genus) %>%
  transmute(Genus = genus, Family = family,
            `Species in checklist` = n_pool, Records = n_rec,
            `Share of species pool (%)` = pct_pool, `Share of records (%)` = pct_rec,
            `Representation ratio` = ratio)
wb <- createWorkbook()
add_sheet(wb, "Table 2", s2, "Supplementary Table 2 | Representation of bee genera in occurrence records",
          "Representation ratio = share of records / share of species pool; values above 1 indicate over-representation.",
          c(`Species in checklist` = F0, Records = F0, `Share of species pool (%)` = F3,
            `Share of records (%)` = F3, `Representation ratio` = F2))
save_table(wb, "Supplementary_Table_02_genus_representation")

# 6. Supplementary Table 3 - types of records -------------------------------------------------------
# Specimens, other observations, observations found only through iNaturalist, unknown basis
r3 <- rty$tables
s3a <- r3[["23_F1_by_period"]] %>% nice_names()
s3b <- r3[["23_F2_sources"]] %>% mutate(src = lab(src, SRC_LAB)) %>% nice_names()
s3c <- r3[["23_F3_inat_basis"]] %>% nice_names()
wb <- createWorkbook()
add_sheet(wb, "By period", s3a, "Supplementary Table 3 | Types of records by period",
          paste("Elite = the 50 most-recorded species of the whole data set. 'All observations' = other observations plus",
                "records found only through iNaturalist. Periods: whole data set, since iNaturalist appears in the data, last decade."),
          c(Number = F0, `Share of the period's records (%)` = F1, `Held by the elite (%)` = F1))
add_sheet(wb, "Main sources", s3b, "Supplementary Table 3 | Main sources of the groups 'Other observations' and 'Unknown basis'",
          NULL, c(Number = F0, `Share (%)` = F1))
add_sheet(wb, "Basis, iNaturalist", s3c, "Supplementary Table 3 | Basis of record of the records found only through iNaturalist",
          NULL, c(Number = F0, `Share (%)` = F2))
save_table(wb, "Supplementary_Table_03_record_types")

# 7. Supplementary Table 6 - taxonomic clustering ---------------------------------------------------
s4 <- tx$tables[["Tax_SES_MPD"]] %>% as.data.frame() %>%
  transmute(`Most-recorded species (top N)` = top_n, `Observed MPD` = mpd_obs, `Null mean MPD` = mpd_null,
            `Null standard deviation` = null_sd, SES = ses_mpd, `P value` = fmt_p(p_emp),
            `Random draws` = n_rand_used)
wb <- createWorkbook()
add_sheet(wb, "Table 6", s4, "Supplementary Table 6 | Taxonomic clustering of the most-recorded species",
          paste("MPD = mean pairwise taxonomic distance; SES = standardised effect size. Negative values indicate",
                "clustering. Two-sided empirical P values."),
          c(`Most-recorded species (top N)` = F0, `Observed MPD` = F3, `Null mean MPD` = F3,
            `Null standard deviation` = F3, SES = F2, `Random draws` = F0))
save_table(wb, "Supplementary_Table_06_taxonomic_clustering")

# 8. Supplementary Table 7 - species used in the models ---------------------------------------------
clean_species <- function(d) {
  d <- as.data.frame(d)
  names(d) <- lab(names(d), c(
    "N records" = "Records", "N European records" = "European records",
    "N years observed" = "Years observed",
    "AOO (N 10km cells)" = "AOO (10 × 10 km cells)", "EOO (km2)" = "EOO (km²)",
    "Latitudinal range (deg)" = "Latitudinal range (°)",
    "Listed in Europe/N.America" = "Listed in Europe/North America",
    "N flight seasons" = "Number of flight seasons", "Max voltinism" = "Maximum voltinism"))
  d %>% mutate(across(any_of(c("Sociality", "Larval diet breadth", "Buzz pollinator",
                               "Dominant nesting behaviour")), tidy_txt))
}
SP_FMT <- c(Records = F0, `European records` = F0, `Temporal regularity` = F2,
            `AOO (10 × 10 km cells)` = F0, `EOO (km²)` = F0, `Median latitude` = F2,
            `Latitudinal range (°)` = F2, `Median distance to road (km)` = F2,
            `Median population density` = F1, `Geographic range (PC1)` = F3,
            `Inter-tegular distance (mm)` = F2, `Tongue length (mm)` = F2)
wb <- createWorkbook()
add_sheet(wb, "Global", clean_species(tx$tables[["Global_topall_species_full_table"]]),
          "Supplementary Table 7 | Species included in the global model, ranked by number of records",
          paste("AOO = area of occupancy; EOO = extent of occurrence; PC1 = first principal component.",
                "Temporal regularity is empty for species recorded in a single year."), SP_FMT)
add_sheet(wb, "Europe", clean_species(em$run_log$species_table),
          "Supplementary Table 7 | European species with all functional traits, ranked by number of European records",
          paste("All trait-complete species, including those without every predictor used in the models.",
                "Temporal regularity is empty for species recorded in a single year."), SP_FMT)
save_table(wb, "Supplementary_Table_07_species")

# 9. Supplementary Table 8 - models: coefficients, collinearity, skewness, dispersion ---------------
# Coefficient table of a model (as saved by the model scripts) in the layout of the article
coef_tab <- function(d) {
  as.data.frame(d) %>%
    transmute(Predictor = nice_pred(ifelse(term %in% names(TERM_LAB), TERM_LAB[term], label)),
              Estimate = estimate, `Standard error` = std.error, `z value` = statistic,
              `P value` = fmt_p(p.value),
              `95% confidence interval` = sprintf("%.3f to %.3f", conf.low, conf.high))
}
CF_FMT <- c(Estimate = F3, `Standard error` = F3, `z value` = F2)
CF_NOTE <- paste("Zero-truncated negative binomial GLMM (log link), family as random intercept, dispersion",
                 "estimated per family. Continuous predictors are standardised. Species recorded in a single year have no",
                 "temporal regularity: they are identified by a binary term when regularity is in the model.")
wb <- createWorkbook()
add_sheet(wb, "Global model", coef_tab(gm$coef_nb),
          "Supplementary Table 8 | Coefficients of the global model", CF_NOTE, CF_FMT)
add_sheet(wb, "Europe traits only", coef_tab(em$coef_traits),
          "Supplementary Table 8 | Coefficients of the European model with functional traits only", CF_NOTE, CF_FMT)
add_sheet(wb, "Europe full", coef_tab(em$coef_full),
          "Supplementary Table 8 | Coefficients of the full European model", CF_NOTE, CF_FMT)

vif_of <- function(v, model) tibble(Model = model, Predictor = nice_pred(lab_lookup(names(v))), VIF = as.numeric(v))
vif <- bind_rows(vif_of(gm$run_log$collinearity_resolution$vif_final, "Global"),
                 vif_of(em$run_log$collinearity_resolution_eu$vif_final, "Europe, full"))
add_sheet(wb, "VIF", vif, "Supplementary Table 8 | Variance inflation factors of the retained predictors", NULL, c(VIF = F2))

VAR_RAW <- c("aoo_cells" = "AOO (10 × 10 km cells)", "eoo_km2" = "EOO (km²)", "lat_range" = "Latitudinal range",
             "lat_median" = "Median latitude", "n_nat_ctry" = "Checklist country richness",
             "dist_road_med" = "Distance to road", "pop_dens_med" = "Population density",
             "yrs_in_data" = "Years since first record", "yrs_since_last" = "Years since last record",
             "regularity" = "Temporal regularity", "ITD_F_mm" = "Inter-tegular distance (mm)",
             "Tongue_F_mm" = "Tongue length (mm)", "n_flight_seasons" = "Number of flight seasons")
skw <- bind_rows(as.data.frame(gm$run_log$skewness_check) %>% mutate(Dataset = "Global"),
                 as.data.frame(em$run_log$skewness_check_eu) %>% mutate(Dataset = "Europe")) %>%
  transmute(Dataset, Variable = lab(variable, VAR_RAW), Skewness = skew_raw,
            `Log-transformed` = ifelse(log_transform, "Yes", "No"))
add_sheet(wb, "Skewness", skw, "Supplementary Table 8 | Skewness of the continuous variables before transformation",
          "Variables with skewness above 1 were log-transformed.", c(Skewness = F2))

disp <- bind_rows(as.data.frame(gm$run_log$dispersion_by_family), as.data.frame(em$run_log$dispersion_by_family)) %>%
  transmute(Model = lab(model, MOD_LAB), Family = family, Species = n_sp, `Dispersion parameter` = phi)
add_sheet(wb, "Dispersion", disp, "Supplementary Table 8 | Dispersion parameter estimated for each family",
          "A larger value indicates less variation around the predicted mean.",
          c(Species = F0, `Dispersion parameter` = F3))
save_table(wb, "Supplementary_Table_08_models")

# 10. Supplementary Table 12 - sensitivity analyses -----------------------------------------------------
# Models without Apis mellifera: one row per predictor
apis <- function(sens) {
  sens$comparison %>% as.data.frame() %>%
    transmute(Predictor = nice_pred(lab_lookup(term)),
              `Estimate (all species)` = estimate_full, `P value (all species)` = fmt_p(p.value_full),
              `Estimate (without A. mellifera)` = estimate_no_apis,
              `P value (without A. mellifera)` = fmt_p(p.value_no_apis),
              `Change (%)` = pct_change,
              `Change of sign` = ifelse(sign_flip, "Yes", "No"),
              `Change of significance` = ifelse(sig_flip, "Yes", "No"))
}
AP_FMT <- c(`Estimate (all species)` = F3, `Estimate (without A. mellifera)` = F3, `Change (%)` = F1)

SET_LAB <- c("final" = "Final model", "no_range" = "Without geographic range",
             "no_range_hist" = "Without geographic range and temporal sampling")

# Coefficients side by side: one row per predictor, estimate and P value for each model
rec_wide <- function(cf) {
  d <- as.data.frame(cf) %>% mutate(Predictor = term_lab(term), p = fmt_p(p))
  out <- tibble(Predictor = unique(d$Predictor))
  for (m in names(SET_LAB)) {
    x <- d %>% filter(model == m) %>% select(Predictor, est, p)
    names(x)[2:3] <- paste0(c("Estimate: ", "P value: "), tolower(SET_LAB[[m]]))
    out <- left_join(out, x, by = "Predictor")
  }
  out
}
est_fmt <- function(d) setNames(rep(F3, sum(grepl("^Estimate", names(d)))), grep("^Estimate", names(d), value = TRUE))

rfit <- bind_rows(as.data.frame(gm$run_log$record_sens$fit) %>% mutate(Scale = "Global"),
                  as.data.frame(em$run_log$record_sens$fit) %>% mutate(Scale = "Europe, full")) %>%
  transmute(Scale, Model = lab(model, SET_LAB), `Model terms` = n_terms,
            Converged = ifelse(converged, "Yes", "No"), AIC, `Spearman's rho` = rho)

wb <- createWorkbook()
add_sheet(wb, "Without Apis, global", apis(gm$run_log$sensitivity_no_apis),
          "Supplementary Table 12 | Global model refitted without Apis mellifera", NULL, AP_FMT)
add_sheet(wb, "Without Apis, Europe", apis(em$run_log$sensitivity_no_apis),
          "Supplementary Table 12 | Full European model refitted without Apis mellifera", NULL, AP_FMT)
g <- rec_wide(gm$run_log$record_sens$coef); e <- rec_wide(em$run_log$record_sens$coef)
H_NOTE <- paste("Temporal sampling = years since first record, years since last record, temporal regularity and the",
                "single-year term, when retained.",
                "Empty cell: predictor not included in that model. Squared terms are marked ².")
add_sheet(wb, "Record-derived, global", g,
          "Supplementary Table 12 | Global model without the predictors computed from the records", H_NOTE, est_fmt(g))
add_sheet(wb, "Record-derived, Europe", e,
          "Supplementary Table 12 | Full European model without the predictors computed from the records", H_NOTE, est_fmt(e))
add_sheet(wb, "Record-derived, fit", rfit,
          "Supplementary Table 12 | Fit of the models with and without record-derived predictors",
          "Spearman's rho: rank correlation between observed and predicted numbers of records.",
          c(`Model terms` = F0, AIC = "#,##0.0", `Spearman's rho` = F3))
# Models refitted on species recorded in at least two years (exist when regularity is in the model)
for (sc in c("Global", "Europe")) {
  two <- (if (sc == "Global") gm else em)$run_log$sensitivity_two_years
  if (is.null(two)) next
  two <- as.data.frame(two)
  x <- two %>%
    transmute(Predictor = term_lab(term),
              `Estimate (all species)` = est_final, `P value (all species)` = fmt_p(p_final),
              `Estimate (two or more years)` = est_two_yrs, `P value (two or more years)` = fmt_p(p_two_yrs),
              `Change of sign` = ifelse(sign_flip, "Yes", "No"),
              `Change of significance` = ifelse(sig_flip, "Yes", "No"))
  add_sheet(wb, paste("Two or more years,", sc), x,
            paste("Supplementary Table 12 |", ifelse(sc == "Global", "Global model", "Full European model"),
                  "refitted on species recorded in at least two years"),
            sprintf("%d of %d species. The single-year term is not included in the refitted model.",
                    two$n_sp_two_yrs[1], two$n_sp_final[1]),
            c(`Estimate (all species)` = F3, `Estimate (two or more years)` = F3))
}
save_table(wb, "Supplementary_Table_12_sensitivity_analyses")

# 11. Supplementary Table 9 - functional space of the most-recorded species ----------------------------
s8 <- as.data.frame(fsp$null_tbl) %>%
  transmute(`Species set` = tier, Species = n_sp, Axes = gsub("PC", "PCo", axes),
            `Observed hull size` = obs, `Null mean` = null_mean, `Null standard deviation` = null_sd,
            `Share of the full pool (%)` = pct_of_pool, SES = ses, `P value` = fmt_p(p))
wb <- createWorkbook()
add_sheet(wb, "Table 9", s8, "Supplementary Table 9 | Functional space occupied by the most-recorded European species",
          paste("Convex hull area (two axes) or volume (three axes), compared with random species sets of the same size.",
                "SES = standardised effect size; two-sided P values."),
          c(Species = F0, `Observed hull size` = F3, `Null mean` = F3, `Null standard deviation` = F3,
            `Share of the full pool (%)` = F1, SES = F2))
save_table(wb, "Supplementary_Table_09_functional_space")

# 12. Supplementary Table 10 - model checks ---------------------------------------------------------------
VER_LAB <- c("A" = "Negative binomial", "B" = "Zero-truncated negative binomial",
             "C" = "Zero-truncated negative binomial, dispersion by family")
cmp <- mc$fit_tab %>%
  transmute(Model = lab(set, MOD_LAB), `Error structure` = lab(version, VER_LAB), Species = n_sp,
            AIC, `Delta AIC` = dAIC, `KS D` = ks_D, `P (uniformity)` = fmt_p(ks_p),
            `Dispersion ratio` = disp, `P (dispersion)` = fmt_p(disp_p),
            `P (Levene, families)` = fmt_p(levene_p), `Spearman's rho` = rho)
dia <- bind_rows(as.data.frame(gm$run_log$diagnostics), as.data.frame(em$run_log$diagnostics)) %>%
  transmute(Model = lab(model, MOD_LAB), Converged = ifelse(converged, "Yes", "No"), AIC,
            `KS D` = ks_D, `P (uniformity)` = fmt_p(ks_p),
            `Dispersion ratio` = disp, `P (dispersion)` = fmt_p(disp_p),
            `Levene F` = levene_F, `P (Levene, families)` = fmt_p(levene_p), `Spearman's rho` = rho)
CHK_FMT <- c(Species = F0, AIC = "#,##0.0", `Delta AIC` = F1, `KS D` = F3, `Dispersion ratio` = F2,
             `Levene F` = F2, `Spearman's rho` = F3)
CHK_NOTE <- "Tests on simulated (DHARMa) residuals. KS = Kolmogorov-Smirnov test of uniformity."
wb <- createWorkbook()
add_sheet(wb, "Error structures", cmp, "Supplementary Table 10 | Comparison of error structures", CHK_NOTE, CHK_FMT)
add_sheet(wb, "Final models", dia, "Supplementary Table 10 | Residual diagnostics of the final models", CHK_NOTE, CHK_FMT)
save_table(wb, "Supplementary_Table_10_model_checks")

# 13. Supplementary Table 11 - trait availability by family ---------------------------------------------
TRAIT_LAB <- c(
  "Sociality" = "Sociality", "ITD_.inter.tegular_distance._ITD_F_mm" = "Inter-tegular distance",
  "Tongue_length_TongueLength_F_mm" = "Tongue length", "Buzz_pollinator" = "Buzz pollination",
  "Larval_diet_breadth" = "Larval diet breadth",
  "Number_of_generations_<1" = "Generations: <1", "Number_of_generations.1_1" = "Generations: 1",
  "Number_of_generations.2_2" = "Generations: 2", "Number_of_generations.3_>2" = "Generations: >2",
  "Flight_period_.season._early_spring_(March)" = "Flight: March",
  "Flight_period_.season..1_spring_(April,_May)" = "Flight: April-May",
  "Flight_period_.season..2_early_summer_(June)" = "Flight: June",
  "Flight_period_.season..3_summer_(July,_August)" = "Flight: July-August",
  "Flight_period_.season..4_autumn_(September,_October,_November)" = "Flight: September-November",
  "Flight_period_.season..5_winter_(December,_January,_February)" = "Flight: December-February",
  "Nesting_behavior_excavator" = "Nesting: excavator", "Nesting_behavior.1_mason" = "Nesting: mason",
  "Nesting_behavior.2_renter" = "Nesting: renter")
s10 <- as.data.frame(em$run_log$family_trait_filter)
names(s10) <- c("Family", "Species in the trait dataset", "Species with all traits",
                paste("Missing:", lab(names(s10)[-(1:3)], TRAIT_LAB)))
s10 <- s10 %>% mutate(Family = ifelse(Family == "unknown", "Not reported", Family))
wb <- createWorkbook()
add_sheet(wb, "Table 11", s10, "Supplementary Table 11 | Availability of functional traits by family",
          "Columns headed 'Missing' give the number of species without a value for the trait.",
          setNames(rep(F0, ncol(s10) - 1), names(s10)[-1]))
save_table(wb, "Supplementary_Table_11_trait_availability")

# 14. Supplementary Table 5 - iNaturalist: tail, cells and elite ---------------------------------------
# The result tables of script 24, one sheet each (including the two tables that explain why
# completeness falls in some cells when iNaturalist records are added).
INAT_SHEETS <- c(
  "22_A1_windows" = "Periods", "22_A2_continents" = "Last decade by continent",
  "22_A3_species_per_year" = "Species per year", "22_B1_tail_classes" = "Tail classes",
  "22_B2_class_change" = "Class change", "22_B3_tail_summary" = "Tail summary",
  "22_C1_cells" = "Cells", "22_C2_new_cells" = "New cells",
  "22_D1_mean_indices" = "Mean indices", "22_D2_same_cells_four_cases" = "Same cells",
  "22_D3_change_due_to_inat" = "Change due to iNat", "22_D4_cells_depending_on_inat" = "Cells depending on iNat",
  "22_D5_without_elite" = "Without the elite", "22_D6_why_q0_falls" = "Why completeness falls",
  "22_D7_falling_vs_rising" = "Falling vs rising cells", "22_E2_sets_pooled" = "Concentration, sets",
  "22_E3_bands_pooled" = "Concentration, bands", "22_E4_bands_loess_ends" = "Bands, start and end")
wb <- createWorkbook()
for (nm in names(INAT_SHEETS)) {
  d <- nice_names(ri$tables[[nm]])
  add_sheet(wb, INAT_SHEETS[[nm]], d, paste("Supplementary Table 5 | iNaturalist:", tolower(INAT_SHEETS[[nm]])),
            NULL, auto_fmt(d))
}
save_table(wb, "Supplementary_Table_05_iNaturalist")

# 15. Supplementary Table 1 - cleaning filters --------------------------------------------------------
# Top lists, rarity classes and the checklist step. Steps are cumulative.
s12_top <- cl$turn %>% transmute(`Top N` = n, Step = step, `Initial top N still in the top N (%)` = round(100 * pct_base, 1))
s12_rar <- cl$rar %>% filter(step %in% c("10_checklist", "11_duplicates")) %>%
  transmute(`Rarity class` = as.character(rar), Step = step, `Species at the start` = n_sp0,
            `Species kept (%)` = pct_sp, `Records kept (%)` = pct_rec)
s12_chk <- cl$q3 %>% transmute(Continent = cont, `Records reaching the step` = n_in,
                               `Removed by the checklist` = n_removed, `Removed (%)` = pct_removed,
                               `Final records` = n_final, `Share of the final records (%)` = pct_final)
s12_dom <- cl$dom_lost %>% transmute(Species = sp, `Initial records` = n0, Step = step,
                                     `Records removed` = n, `Share of its records (%)` = pct)
wb <- createWorkbook()
add_sheet(wb, "Top lists", s12_top, "Supplementary Table 1 | Stability of the list of most-recorded species through the cleaning steps",
          NULL, c(`Top N` = F0, `Initial top N still in the top N (%)` = F1))
add_sheet(wb, "Rarity classes", s12_rar, "Supplementary Table 1 | Species and records kept, by rarity class of the initial data",
          "Rarity classes are defined from the number of records of each species before cleaning.",
          c(`Species at the start` = F0, `Species kept (%)` = F1, `Records kept (%)` = F1))
add_sheet(wb, "Checklist step", s12_chk, "Supplementary Table 1 | Records removed by the checklist step, by continent",
          NULL, c(`Records reaching the step` = F0, `Removed by the checklist` = F0, `Removed (%)` = F2,
                  `Final records` = F0, `Share of the final records (%)` = F1))
add_sheet(wb, "Species lost", s12_dom, "Supplementary Table 1 | Very common species with no record left after cleaning",
          NULL, c(`Initial records` = F0, `Records removed` = F0, `Share of its records (%)` = F1))
isl <- cl$isl %>% transmute(`Final records` = n_final, `Records on islands without a checklist` = n_isl,
                            `Share of the final records (%)` = pct_isl)
add_sheet(wb, "Islands without checklist", isl,
          "Supplementary Table 1 | Final records on islands for which no checklist exists",
          "These records pass the checklist step without being compared with a list of species.",
          c(`Final records` = F0, `Records on islands without a checklist` = F0, `Share of the final records (%)` = F2))
save_table(wb, "Supplementary_Table_01_cleaning")

# 16. Supplementary Table 13 - sensitivity of the duplicate rule -----------------------------------------
# Number of unique records (species, point, date) among the dated records that pass the other filters,
# for other choices of the minimum number of decimals, the rounding of the point and the collector name.
dup <- readr::read_csv(need(file.path(PROD_DIR, "dup_sensitivity.csv"), "12_Build_Dataset.R"), show_col_types = FALSE)
s13 <- dup %>%
  transmute(`Collector name in the key` = ifelse(collector, "Yes", "No"), `Minimum decimals` = min_decimals,
            Rounding = ifelse(is.na(round_decimals), "No rounding", paste(round_decimals, "decimals")),
            unique_records) %>%
  pivot_wider(names_from = Rounding, values_from = unique_records)
wb <- createWorkbook()
add_sheet(wb, "Table 13", s13, "Supplementary Table 13 | Sensitivity of the duplicate rule",
          paste("Unique records according to the minimum number of decimals of the coordinates, the rounding of the points and",
                "the use of the collector name. The rule used in the article: at least 2 decimals, points rounded to 6",
                "decimals, collector name not used."),
          setNames(rep(F0, ncol(s13) - 1), names(s13)[-1]))
save_table(wb, "Supplementary_Table_13_duplicate_rule")

# 17. Supplementary Fig. 4 - residual diagnostics of the final models ---------------
# The three diagnostic figures saved by the model scripts are stacked and given a panel letter:
# a, global model; b, European model with functional traits only; c, full European model.
pan <- c(a = "Global_residual_diagnostics",
         b = "Europe_residual_diagnostics_traits",
         c = "Europe_residual_diagnostics_full")
img <- lapply(file.path(FIG_DIR, paste0(pan, ".png")), readPNG)

wd <- 180                                          # figure width in mm (two-column width)
lw <- 5                                            # margin holding the letters
ph <- (wd - lw) * nrow(img[[1]]) / ncol(img[[1]])  # height of one panel
ht <- ph * length(img)                             # figure height

draw_f4 <- function() {
  grid.newpage()
  for (i in seq_along(img)) {
    top <- unit(ht - (i - 1) * ph, "mm")           # upper edge of panel i
    grid.raster(img[[i]], x = unit(lw, "mm"), y = top, just = c("left", "top"),
                width = unit(wd - lw, "mm"), height = unit(ph, "mm"))
    grid.text(names(pan)[i], x = unit(1, "mm"), y = top, just = c("left", "top"),
              gp = gpar(fontface = "bold", fontsize = 8))
  }
}
f4 <- file.path(FIG_DIR, "Supplementary_Fig4_residual_diagnostics")
png(paste0(f4, ".png"), width = wd, height = ht, units = "mm", res = 600)
draw_f4(); invisible(dev.off())
pdf(paste0(f4, ".pdf"), width = wd / 25.4, height = ht / 25.4)
draw_f4(); invisible(dev.off())
cat("  saved: Supplementary_Fig4_residual_diagnostics (.png, .pdf)\n")

cat("\nDone:", length(list.files(FINAL_DIR, "\\.xlsx$")), "files in Final_Tables.\n")
