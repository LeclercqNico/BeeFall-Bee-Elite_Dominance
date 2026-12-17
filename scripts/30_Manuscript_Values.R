###############################################################################
# 30 - Values report for the manuscript
# Goal:    Collect, in one text file, every number needed to write the Methods and the Results:
#          sample sizes, coefficients, model fit, trait space, cleaning, taxonomic patterns,
#          iNaturalist, types of records. Nothing is computed here except means over the three
#          periods of the article (whole data set, since the launch of iNaturalist (2008), last
#          decade), means over the first decade and the last five years of the yearly series,
#          the sampling depth of the whole checklist and the share of the species known only
#          through iNaturalist that are rare: the script otherwise only reads what the
#          calculation scripts saved.
# Input:   <CACHE_DIR>/cleaning.rds (04), global_model.rds (10), europe_model.rds (11),
#          functional_space.rds (12), model_comparison.rds (13), taxonomy.rds (21),
#          res_inat.rds (22), res_types.rds (23), <IN_DIR>/meta.rds (03)
# Output:  <AUD_DIR>/Manuscript_values_report.txt
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
dir.create(AUD_DIR, showWarnings = FALSE, recursive = TRUE)

rd_rds <- function(name, script) readRDS(need(file.path(CACHE_DIR, paste0(name, ".rds")), script))
cl  <- rd_rds("cleaning",         "17_Cleaning_Impact.R")
gm  <- rd_rds("global_model",     "18_Global_Model.R")
em  <- rd_rds("europe_model",     "19_Europe_Trait_Model.R")
fsp <- rd_rds("functional_space", "20_Functional_Space.R")
mc  <- rd_rds("model_comparison", "21_Model_Comparison.R")
tx  <- rd_rds("taxonomy",         "23_Taxonomic_Patterns.R")
ri  <- rd_rds("res_inat",         "24_iNaturalist_Results.R")
rty <- rd_rds("res_types",        "25_Record_Types.R")

# 2. Functions ------------------------------------------------------------------
rpt <- character()
add <- function(...) rpt <<- c(rpt, sprintf(...))                       # one line
add_tbl <- function(x, n = 80) {                                          # a table, as text
  x <- as.data.frame(x)
  rpt <<- c(rpt, paste(capture.output(print(head(x, n), row.names = FALSE)), collapse = "\n"))
  if (nrow(x) > n) add("  ... %d more rows", nrow(x) - n)
}
# Every single number or text of a list (the values logged by the model scripts)
add_scalars <- function(l) {
  for (nm in names(l)) {
    x <- l[[nm]]
    if (is.atomic(x) && length(x) == 1 && !is.na(x)) add("  %-45s %s", nm, format(x, digits = 6))
  }
}
# Terms with p < 0.05 of a coefficient table (tidy output of the models)
add_sig <- function(cf) {
  s <- as.data.frame(cf) %>% filter(p.value < 0.05, term != "(Intercept)")
  for (i in seq_len(nrow(s)))
    add("  %-38s est = %.3f  p = %s", s$label[i], s$estimate[i], formatC(s$p.value[i], format = "e", digits = 2))
}
# Mean of a yearly series in each period of the article
per_mean <- function(d, yr, val, what) {
  for (p in names(PRD)) {
    v <- d[[val]][d[[yr]] >= PRD[[p]][1] & d[[yr]] <= PRD[[p]][2]]
    add("  %-40s %s: mean = %.3f", what, p, mean(v, na.rm = TRUE))
  }
}
head_line <- function(x) { add(""); add("=== %s ===", x) }

# 3. Global model ---------------------------------------------------------------
gl <- gm$run_log
head_line("1. GLOBAL MODEL")
add("Model: zero-truncated negative binomial, dispersion by family, family random intercept")
add_scalars(gl)
add("Spearman rho (observed vs fitted): %.3f", gm$rho_final)
add("Geographic-range PCA, PC1 variance explained: %.1f%%", 100 * gm$pca_geo$sdev[1]^2 / sum(gm$pca_geo$sdev^2))
add("Removed for collinearity (VIF >= 5): %s", paste(gl$collinearity_resolution$dropped_vars, collapse = ", "))
add("Model selection: %s", gl$final_model_choice)
add("-- Descriptive statistics --")
add_tbl(tx$tables[["Global_descriptive_stats"]])
add("-- Significant terms (p < 0.05) --")
add_sig(gm$coef_nb)
add("-- Turning points of the quadratic terms --")
add_tbl(gm$turning_pts)
add("-- Sensitivity: without Apis mellifera (agreement r = %.3f, sign flips %d, significance flips %d) --",
    gm$sens_global$r_agreement, gm$sens_global$n_sign_flip, gm$sens_global$n_sig_flip)
add_tbl(gm$sens_global$comparison[, c("term", "estimate_full", "estimate_no_apis", "pct_change")])
add("-- Residual diagnostics --");              add_tbl(gl$diagnostics)
add("-- Dispersion by family --");              add_tbl(gl$dispersion_by_family)
add("-- Fit with and without record-derived predictors --");  add_tbl(gl$record_sens$fit)
add_tbl(gl$record_sens$coef)
if (!is.null(gl$sensitivity_two_years)) {
  add("-- Species recorded in at least two years --"); add_tbl(gl$sensitivity_two_years)
}

# 4. Cleaning ---------------------------------------------------------------------
head_line("2. CLEANING IMPACT")
add("-- Data sources (public): records and species before and after cleaning --"); add_tbl(cl$t1)
add("-- Funnel: records and species left after each step --");  add_tbl(cl$funnel)
add("-- Records per species after the last step --");           add_tbl(cl$rps)
add("-- Share of the initial top N still in the top N after the last step --")
add_tbl(filter(cl$turn, step == "11_duplicates") %>% select(n, step, pct_base))
add("-- Rarity classes: species and records kept after the last step --")
add_tbl(filter(cl$rar, step == "11_duplicates") %>% select(rar, n_sp0, pct_sp, pct_rec))
add("-- Records removed by the checklist step, by continent --"); add_tbl(cl$q3)
add("-- Final records on islands without a checklist --"); add_tbl(cl$isl)
add("Final records in Europe and North America: %s", format(cl$eu_na$n_final, big.mark = ","))
add("-- Very common species with no record left --");           add_tbl(cl$dom_lost)
add("-- Sensitivity of the duplicate rule: unique records --")
add_tbl(readr::read_csv(need(file.path(PROD_DIR, "dup_sensitivity.csv"), "12_Build_Dataset.R"), show_col_types = FALSE))

# 5. Taxonomic patterns -----------------------------------------------------------
head_line("3. TAXONOMIC PATTERNS")
tt <- tx$tables
add_scalars(tx$run_log)
add("-- Sampling depth of each family (share of its species pool) --")
add_tbl(arrange(as.data.frame(tt[["Tax_family_coverage"]]), desc(pct)))
add("-- Genus representation: ten most over-represented genera --")
gb <- as.data.frame(tt[["Tax_genus_bias"]])
add_tbl(head(arrange(gb, desc(ratio)), 10))
add("-- Ten most under-represented genera --");  add_tbl(head(arrange(gb, ratio), 10))
add("-- Selected genera --")
add_tbl(gb %>% filter(genus %in% c("Apis", "Bombus", "Andrena", "Lasioglossum", "Nomada", "Hylaeus", "Megachile")) %>%
          select(genus, n_pool, n_rec, ratio) %>% arrange(desc(ratio)))
sp_year <- as.data.frame(tt[["Tax_family_species_by_year"]]) %>% group_by(year_clean) %>% summarise(v = sum(value))
rc_year <- as.data.frame(tt[["Tax_family_records_by_year_norm"]]) %>% group_by(year_clean) %>% summarise(v = sum(value))
add("-- Species recorded per year and records per year, by period --")
if (!is.null(PRD)) { per_mean(sp_year, "year_clean", "v", "Species per year"); per_mean(rc_year, "year_clean", "v", "Records per year") }
add("-- Records per species of the family pool, by period and family --")
fam_n <- as.data.frame(tt[["Tax_family_records_by_year_norm"]])
if (!is.null(PRD)) for (f in unique(as.character(fam_n$family)))
  per_mean(filter(fam_n, family == f), "year_clean", "value_norm", f)
jc <- as.data.frame(tt[["Tax_jaccard_top50"]])
add("-- Jaccard similarity of the top 50 from one year to the next: min %.3f, max %.3f --", min(jc$jaccard), max(jc$jaccard))
if (!is.null(PRD)) per_mean(jc, "yr", "jaccard", "Jaccard")
add_tbl(tt[["Tax_jaccard_top50_startend"]])
add("-- Share of the annual records held by the top N species: first and last year, and smoothed ends --")
dm <- as.data.frame(tt[["Tax_dominance_topN_time"]])
add_tbl(dm %>% filter(yr %in% range(yr)) %>% arrange(top_n, yr))
add_tbl(tt[["Tax_dominance_topN_startend"]])
if (!is.null(PRD)) for (k in sort(unique(dm$top_n))) per_mean(filter(dm, top_n == k), "yr", "pct", sprintf("Top %d share (%%)", k))
top50 <- as.data.frame(tt[["Tax_top50_species"]]) %>% arrange(grank)
add("-- Ten most-recorded species --"); add_tbl(head(top50, 10))
for (k in c(10, 20, 50)) add("  top %d: Apidae = %.0f%%  Bombus = %.0f%%", k,
                             100 * mean(top50$family[top50$grank <= k] == "Apidae"),
                             100 * mean(top50$genus[top50$grank <= k] == "Bombus"))
add("-- Taxonomic clustering (SES of the mean pairwise distance) --"); add_tbl(tt[["Tax_SES_MPD"]])

# 6. iNaturalist and types of records ----------------------------------------------
head_line("4. INATURALIST")
# Records that exist only through iNaturalist but are dated before its launch (INAT_FROM):
# observations uploaded later with an older observation date
n_inat   <- sum(rty$yg$n[rty$yg$ty == TY[3]])
n_before <- sum(rty$yg$n[rty$yg$ty == TY[3] & rty$yg$yr < INAT_FROM])
add("-- Records found only through iNaturalist and dated before its launch (%d) --", INAT_FROM)
add("  %s of %s records (%.1f%%)", format(n_before, big.mark = ","), format(n_inat, big.mark = ","),
    100 * n_before / n_inat)
for (nm in setdiff(names(ri$tables), "22_E1_share_by_year")) {
  add(""); add("-- %s --", nm); add_tbl(ri$tables[[nm]])
}
head_line("5. TYPES OF RECORDS")
for (nm in names(rty$tables)) { add(""); add("-- %s --", nm); add_tbl(rty$tables[[nm]]) }

# 7. European trait models ----------------------------------------------------------
el <- em$run_log
head_line("6. EUROPEAN TRAIT MODELS")
add_scalars(el)
add("-- Species per family before and after the all-traits filter (other columns: species lacking the trait) --")
add_tbl(el$family_trait_filter)
add("-- Model species per family --")
add_tbl(em$mdat_fd_cc %>% as.data.frame() %>% count(family, sort = TRUE))
add("Body-size PCA, PC1 variance explained: %.1f%%", 100 * em$pca_size$sdev[1]^2 / sum(em$pca_size$sdev^2))
add_tbl(round(em$pca_size$rotation[, 1, drop = FALSE], 3))
add("Geographic-range PCA, PC1 variance explained: %.1f%%", 100 * em$pca_geo_fd$sdev[1]^2 / sum(em$pca_geo_fd$sdev^2))
add_tbl(round(em$pca_geo_fd$rotation[, 1, drop = FALSE], 3))
add("Spearman rho: traits only %.3f | full model %.3f", em$rho_traits, em$rho_full)
add("Removed for collinearity (VIF >= 5): %s", paste(el$collinearity_resolution_eu$dropped_vars, collapse = ", "))
add("-- Traits-only model: significant terms --"); add_sig(em$coef_traits)
add("-- Full model: significant terms --");         add_sig(em$coef_full)
add("-- Sensitivity: without Apis mellifera (agreement r = %.3f, sign flips %d, significance flips %d) --",
    em$sens_eu$r_agreement, em$sens_eu$n_sign_flip, em$sens_eu$n_sig_flip)
add_tbl(em$sens_eu$comparison[, c("term", "estimate_full", "estimate_no_apis", "pct_change")])
add("-- Residual diagnostics --");  add_tbl(el$diagnostics)
add("-- Dispersion by family --");  add_tbl(el$dispersion_by_family)
add("-- Fit with and without record-derived predictors --"); add_tbl(el$record_sens$fit)
add_tbl(el$record_sens$coef)
if (!is.null(el$sensitivity_two_years)) {
  add("-- Species recorded in at least two years --"); add_tbl(el$sensitivity_two_years)
}
add("Model selection: %s", el$model_selection_note)
add("-- Model species per category of each trait (first category = reference level) --")
for (v in c("Sociality", "Larval_diet_breadth", "Buzz_pollinator", "voltinism_max", "nesting_dom"))
  add_tbl(em$mdat_fd_cc %>% as.data.frame() %>% count(.data[[v]]))
gn <- em$mdat_fd_cc %>% as.data.frame() %>% count(genus)
add("Genera of the model species: %.1f%% with one species, %.1f%% with one or two (n genera = %d)",
    100 * mean(gn$n == 1), 100 * mean(gn$n <= 2), nrow(gn))
add("-- Choice of the error structure (A negative binomial, B zero-truncated, C truncated with dispersion by family) --")
add_tbl(mc$fit_tab)

# 8. Functional space -----------------------------------------------------------------
head_line("7. EUROPEAN FUNCTIONAL SPACE")
add("Species in the trait space: %d", nrow(fsp$fd_pool))
add("Axes retained: %d", fsp$N_DIM)
add("-- Quality of the PCoA spaces (mad, ranked) --"); add_tbl(fsp$qual_tbl)
add("-- Convex hull area per set of species (PC1-PC2) --"); add_tbl(fsp$hull_area_12)
if (!is.null(fsp$hull_area_13)) { add("-- (PC1-PC3) --"); add_tbl(fsp$hull_area_13) }
add("-- Hull size against random species sets --"); add_tbl(fsp$null_tbl)

# 9. Values quoted in the text and not given by the tables above ----------------------
# First decade and last five years of the yearly series, sampling depth of the whole checklist
# and share of the species known only through iNaturalist that have ten records or fewer
head_line("8. VALUES QUOTED IN THE TEXT")
FIRST_DEC <- c(1950, 1959)
LAST_5    <- c(2021, 2025)
mean_in <- function(d, yr, val, rg) mean(d[[val]][d[[yr]] >= rg[1] & d[[yr]] <= rg[2]], na.rm = TRUE)
last_per <- PRD[[length(PRD)]]                                              # last decade
add("-- Yearly series: first decade, last decade and fold change --")
sp_a <- mean_in(sp_year, "year_clean", "v", FIRST_DEC); sp_b <- mean_in(sp_year, "year_clean", "v", last_per)
rc_a <- mean_in(rc_year, "year_clean", "v", FIRST_DEC); rc_b <- mean_in(rc_year, "year_clean", "v", last_per)
ap   <- filter(fam_n, family == "Apidae")
ap_a <- mean_in(ap, "year_clean", "value_norm", FIRST_DEC); ap_b <- mean_in(ap, "year_clean", "value_norm", last_per)
add("  Species per year:                %.0f -> %.0f (x %.2f)", sp_a, sp_b, sp_b / sp_a)
add("  Records per year:                %.0f -> %.0f (x %.1f)", rc_a, rc_b, rc_b / rc_a)
add("  Apidae records per species:      %.2f -> %.2f (x %.1f)", ap_a, ap_b, ap_b / ap_a)
add("  Jaccard of the top 50 (years %d-%d): %.3f | last decade %.3f | last five years (%d-%d) %.3f",
    FIRST_DEC[1], FIRST_DEC[2], mean_in(jc, "yr", "jaccard", FIRST_DEC), mean_in(jc, "yr", "jaccard", last_per),
    LAST_5[1], LAST_5[2], mean_in(jc, "yr", "jaccard", LAST_5))
add("-- Sampling depth of the whole checklist (number of years in which a species was recorded) --")
fc    <- as.data.frame(tt[["Tax_family_coverage"]]) %>% mutate(family = as.character(family))
n_chk <- fc %>% distinct(family, n_pool) %>% pull(n_pool) %>% sum()
dep   <- fc %>% group_by(samp_cat) %>% summarise(n_sp = sum(n)) %>% mutate(pct = 100 * n_sp / n_chk)
add_tbl(dep)
add("  Checklist species: %d | never recorded: %.1f%% | recorded in ten years or fewer (never recorded included): %.1f%%",
    n_chk, dep$pct[dep$samp_cat == "Not observed"], 100 - dep$pct[dep$samp_cat == ">10 years"])
add("-- Species known only through iNaturalist: share with ten records or fewer (last decade) --")
tl <- as.data.frame(ri$tables[["22_B1_tail_classes"]])
tl <- filter(tl, pe == tail(unique(pe), 1))
n_only <- sum(tl$n_only); n_tail <- sum(tl$n_only[grepl("^(Singleton|Doubleton|Rare)", tl$cl)])
add("  %d species known only through iNaturalist, %d (%.1f%%) with ten records or fewer", n_only, n_tail, 100 * n_tail / n_only)

# 10. Writing --------------------------------------------------------------------------
path <- file.path(AUD_DIR, "Manuscript_values_report.txt")
writeLines(rpt, path)
cat(sprintf("Report written: %s (%d lines)\n", path, length(rpt)))
