###############################################################################
# 18 - Global model of sampling dominance
# Goal:    World scale (all accepted bee species): build the predictors of each
#          species, fit the model of sampling dominance, check it, and test how
#          much the results depend on single species or on predictors built from
#          the records. This is the slow script of the models: its results are saved
#          and read by the figure script (28) and the final tables.
#          Model: zero-truncated negative binomial (every modelled species has at least
#          one record), with one dispersion value per family and a random effect of
#          family (many genera have only one or two species, too few for a genus-level
#          variance).
#          Geographic range is one principal component (rng_pc1) of area of occupancy,
#          extent of occurrence and latitudinal range. The number of countries listing
#          the species is a separate predictor. The checklist is given by country, so
#          Russia cannot be split: it is not counted as Europe for the predictor
#          "listed in Europe or North America". The last year analysed is YR_MAX
#          (set in 00_Config.R).
# SECTIONS 1 records, taxonomy, species pool       2 predictors per species
#          3 predictor table (skewness, z-scores, collinearity)
#          4 correlations                           5 screening of quadratic terms
#          6 full model and drop1                   7 final model (selected from drop1)
#          8 diagnostics, sensitivity analyses      9 coefficient table
#          10 turning points of the quadratic terms and saving
# Input:   <IN_DIR>/dominance_records.rds (script 14), the reference set (taxonomy, checklists)
# Output:  <CACHE_DIR>/global_model.rds, <FIG_DIR>/Global_residual_diagnostics.png/.pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({
  library(data.table); library(glmmTMB); library(broom.mixed); library(car)
  library(DHARMa); library(sf); library(geosphere)
})

need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R")
TOP_HL   <- 50L                         # number of dominant species highlighted in the partial-effect figure
RTP_COLS <- paste0("dist_rtp", 1:4)

# Raw variables of the geographic-range PCA: a modelling choice made here. The variables that
# are log-transformed before the z-scores are decided from their skewness (section 3).
GEO_CL <- c("aoo_cells_z", "eoo_km2_z", "lat_range_z")

run_log <- list()

# ══════════════════════════════════════════════════════════════════════════════
# 1 — LOAD DATA, TAXONOMY, SPECIES POOL
# ══════════════════════════════════════════════════════════════════════════════
log_step("1 - Load data, taxonomy, species pool")

# The per-species predictors need the 8 million records and a convex hull per species (slow). They are
# computed once and saved in the cache folder. They are computed again only if the input file or the
# study years change (delete <CACHE_DIR>/species_predictors.rds to force it).
f_rec <- file.path(IN_DIR, "dominance_records.rds")
sp_pred <- cached_rds("species_predictors", function() {
  # Public records with a usable date (years YR_MIN to last year), made by the input script
  dt <- readRDS(file.path(IN_DIR, "dominance_records.rds"))
  setDT(dt)
  dt[, decimalLatitude  := suppressWarnings(as.numeric(as.character(decimalLatitude)))]
  dt[, decimalLongitude := suppressWarnings(as.numeric(as.character(decimalLongitude)))]
  dt[, dist_road := do.call(pmin, c(lapply(.SD, as.numeric), na.rm = TRUE)), .SDcols = RTP_COLS]

  # Taxonomy of the reference set: the same one that gave the accepted name of every record
  taxo_raw <- as.data.table(readRDS(file.path(REF_DIR, "tax.rds")))
  tax_ranks <- c("family", "subfamily", "tribe", "subtribe", "genus", "subgenus")

  pool <- taxo_raw[taxonomic_status == "accepted",
                   c("sp_name" = "validName", tax_ranks), with = FALSE]
  setnames(pool, "validName", "sp_name")
  pool <- unique(pool, by = "sp_name")
  cat(sprintf("  Accepted species pool: %d\n", nrow(pool)))

  dt_yr <- dt[year_clean >= YR_MIN & year_clean <= YR_MAX]
  # Check: species recorded but absent from the pool of accepted species are lost from the model
  n_lost <- dt_yr[!sp_name %in% pool$sp_name, uniqueN(sp_name)]
  cat(sprintf("  Recorded species not in the species pool: %d\n", n_lost))
  if (n_lost > 0) print(head(dt_yr[!sp_name %in% pool$sp_name, .N, by = sp_name][order(-N)], 10))
  cat(sprintf("  Records [%d-%d]: %s\n", YR_MIN, YR_MAX, format(nrow(dt_yr), big.mark = ",")))
  run_log$n_species_pool <- nrow(pool)
  run_log$n_records_used <- nrow(dt_yr)


  # ══════════════════════════════════════════════════════════════════════════════
  # 2 — PER-SPECIES PREDICTORS
  # ══════════════════════════════════════════════════════════════════════════════
  log_step("2 - Per-species predictors")

  # ── 2.1 Response + temporal ───────────────────────────────────────────────────
  sp_nrec <- dt_yr[, .(n_rec = .N), by = sp_name]
  sp_time <- dt_yr[, .(yr_first = min(year_clean), yr_last = max(year_clean),
                       n_yrs = uniqueN(year_clean)), by = sp_name]
  sp_time[, yrs_in_data    := YR_MAX - yr_first]
  sp_time[, yrs_since_last := YR_MAX - yr_last]
  sp_time[, yr_span        := yr_last - yr_first + 1L]
  # Temporal regularity cannot be estimated from a single year: these species are
  # flagged (one_yr = 1) and their regularity is missing
  sp_time[, one_yr         := as.integer(n_yrs == 1L)]
  sp_time[, regularity     := fifelse(one_yr == 1L, NA_real_, n_yrs / yr_span)]

  # ── 2.2 AOO (10km cells) ───────────────────────────────────────────────────────
  sp_aoo <- dt_yr[!is.na(cell_id_10km), .(aoo_cells = uniqueN(cell_id_10km)), by = sp_name]

  # ── 2.3 EOO (convex hull area, km2, IUCN convention) ──────────────────────────
  calc_eoo <- function(lat, lon) {
    pts <- unique(data.frame(lon = lon, lat = lat)); n <- nrow(pts)
    if (n == 1L) return(0)
    if (n == 2L) return((geosphere::distHaversine(c(pts$lon[1], pts$lat[1]), c(pts$lon[2], pts$lat[2])) / 1000)^2)
    crs_ea <- sprintf("+proj=laea +lat_0=%.4f +lon_0=%.4f +datum=WGS84 +units=m", mean(pts$lat), mean(pts$lon))
    hull <- sf::st_convex_hull(sf::st_union(sf::st_transform(
      sf::st_as_sf(pts, coords = c("lon", "lat"), crs = 4326), crs = sf::st_crs(crs_ea))))
    as.numeric(sf::st_area(hull)) / 1e6
  }
  sp_eoo <- dt_yr[!is.na(decimalLatitude) & !is.na(decimalLongitude),
                  .(eoo_km2 = calc_eoo(decimalLatitude, decimalLongitude)), by = sp_name]

  # ── 2.4 Latitudinal distribution, road accessibility, population density ─────
  sp_lat <- dt_yr[!is.na(decimalLatitude), .(
    lat_median = median(decimalLatitude, na.rm = TRUE),
    lat_range  = max(decimalLatitude, na.rm = TRUE) - min(decimalLatitude, na.rm = TRUE)), by = sp_name]
  sp_road    <- dt_yr[!is.na(dist_road), .(dist_road_med = median(dist_road / 1000, na.rm = TRUE)), by = sp_name]
  sp_popdens <- dt_yr[!is.na(pop_density), .(pop_dens_med = median(pop_density, na.rm = TRUE)), by = sp_name]


  list(pool = pool, sp_nrec = sp_nrec, sp_time = sp_time, sp_aoo = sp_aoo, sp_eoo = sp_eoo,
       sp_lat = sp_lat, sp_road = sp_road, sp_popdens = sp_popdens,
       n_species_pool = nrow(pool), n_records_used = nrow(dt_yr))
}, key = src_key(f_rec))
invisible(list2env(sp_pred[c("pool", "sp_nrec", "sp_time", "sp_aoo", "sp_eoo", "sp_lat", "sp_road", "sp_popdens")], environment()))
run_log$n_species_pool <- sp_pred$n_species_pool
run_log$n_records_used <- sp_pred$n_records_used
cat(sprintf("  Species pool: %d | records used: %s\n", sp_pred$n_species_pool,
            format(sp_pred$n_records_used, big.mark = ",")))

# ══════════════════════════════════════════════════════════════════════════════
# 2b — Checklist COUNTRY RICHNESS AND CONTINENT CLASSIFICATION
# ══════════════════════════════════════════════════════════════════════════════
log_step("2b - Checklist country richness")

# Continent of each country (reference set). Russia is counted as Asia for this country-level
# predictor, because the checklist has no sub-national detail (see the header note).
iso_grp <- as.data.table(readRDS(file.path(REF_DIR, "cont_lut.rds")))[, .(iso3, continent = cont)]
iso_grp[iso3 == "RUS", continent := "Asia"]

# Continent of each province (reference set): Russia and Turkey are split into their European and
# Asian provinces. Used only by the coverage-map continent breakdown (section 10).
cont_lut <- as.data.table(readRDS(file.path(REF_DIR, "eu_lut.rds")))[, .(
  adm1_part_id,
  continent = fifelse(is_eu, "Europe", fifelse(iso3 %in% c("RUS", "TUR"), "Asia", cont)))]

run_log$rus_adm1_europe_n <- sum(grepl("^RUS", cont_lut$adm1_part_id) & cont_lut$continent == "Europe")
run_log$tur_adm1_europe_n <- sum(grepl("^TUR", cont_lut$adm1_part_id) & cont_lut$continent == "Europe")

# Country checklist (reference set): one row per accepted species x country
chk <- as.data.table(readRDS(file.path(REF_DIR, "chk_main.rds")))
setnames(chk, "sp", "sp_name")
chk_cont <- iso_grp[chk[, .(sp_name, iso3)], on = "iso3"]

sp_nat <- chk_cont[!is.na(continent), .(
  n_nat_cont = uniqueN(continent), n_nat_ctry = uniqueN(iso3),
  nat_conts  = paste(sort(unique(continent)), collapse = " + "),
  bias_realm = as.integer(any(continent %in% c("Europe", "North America"))),
  endemic    = as.integer(uniqueN(iso3) == 1L)
), by = sp_name]
sp_nat[, nat_realm := fifelse(n_nat_cont >= 3L, "Cosmopolitan", nat_conts)]
cat(sprintf("  Species with checklist data: %d\n", nrow(sp_nat)))
run_log$n_nat_species_matched <- nrow(sp_nat)

run_log$n_species_native_russia            <- chk_cont[iso3 == "RUS", uniqueN(sp_name)]
run_log$n_species_russia_only_bias_realm_no <- sp_nat[
  sp_name %in% chk_cont[iso3 == "RUS", unique(sp_name)] & bias_realm == 0, .N]
cat(sprintf("  Species listed Russia: %d | of these, bias_realm = No (no other Europe/N.Am country): %d\n",
            run_log$n_species_native_russia, run_log$n_species_russia_only_bias_realm_no))


# ══════════════════════════════════════════════════════════════════════════════
# 3 — ASSEMBLE PREDICTOR TABLE, COMPLETE-CASE FILTER
# ══════════════════════════════════════════════════════════════════════════════
log_step("3 - Assemble predictor table")

sp_genus_rich <- pool[, .(n_spp_genus = .N), by = genus]

pred <- pool[sp_nrec,       on = "sp_name"]
pred <- sp_time[pred,       on = "sp_name"]
pred <- sp_aoo[pred,        on = "sp_name"]
pred <- sp_eoo[pred,        on = "sp_name"]
pred <- sp_lat[pred,        on = "sp_name"]
pred <- sp_road[pred,       on = "sp_name"]
pred <- sp_popdens[pred,    on = "sp_name"]
pred <- sp_genus_rich[pred, on = "genus"]
pred <- sp_nat[, .(sp_name, n_nat_ctry, bias_realm, endemic, nat_realm, nat_conts)][pred, on = "sp_name"]

pred[is.na(aoo_cells),   aoo_cells   := 0L]
pred[is.na(n_spp_genus), n_spp_genus := 1L]
pred[is.na(n_nat_ctry),  n_nat_ctry  := 0L]
pred[is.na(bias_realm),  bias_realm  := 0L]
pred[is.na(endemic),     endemic     := 0L]
pred[is.na(nat_realm),   nat_realm   := "Unknown"]
pred[is.na(nat_conts),   nat_conts   := "Unknown"]
cat(sprintf("  Full predictor table: %d species\n", nrow(pred)))

# Complete cases: excludes species without taxonomy, road data, population
# density data, or checklist native-range entry. No imputation anywhere.
mdat <- pred[!is.na(family) & !is.na(genus) & !is.na(dist_road_med) &
               !is.na(pop_dens_med) & nat_realm != "Unknown" & nat_conts != "Unknown"]
cat(sprintf("  Complete cases: %d species\n", nrow(mdat)))
run_log$n_species_model_input <- nrow(mdat)
# Species left out of the model: how many per family, and which information is missing
excl <- pred[!sp_name %in% mdat$sp_name,
             .(family, no_road = is.na(dist_road_med), no_pop = is.na(pop_dens_med), no_chk = nat_realm == "Unknown")]
cat("  Species left out of the model, by family (and missing information):\n")
print(excl[, .(n_left_out = .N, no_road = sum(no_road), no_pop = sum(no_pop), no_chk = sum(no_chk)),
           by = family][order(-n_left_out)])

sp_nr <- pred[is.na(dist_road_med), sp_name]
print(dt_yr[sp_name %in% sp_nr, .(n_rec = .N,
                                  pct_unc_over_1000 = round(100 * mean(coordinateUncertaintyInMeters >= 1000, na.rm = TRUE), 1),
                                  pct_unc_missing   = round(100 * mean(is.na(coordinateUncertaintyInMeters)), 1))])
cat("  Species per family in the model:\n"); print(mdat[, .N, by = family][order(-N)])

mdat[, family     := factor(family, levels = names(sort(table(family), decreasing = TRUE)))]
mdat[, bias_realm := factor(bias_realm, levels = c(0L, 1L), labels = c("No", "Yes"))]
mdat[, endemic    := factor(endemic,    levels = c(0L, 1L), labels = c("No", "Yes"))]
mdat[, genus      := factor(genus)]
mdat_sc <- copy(mdat)


# ══════════════════════════════════════════════════════════════════════════════
# 3a — SKEWNESS CHECK AND LOG-TRANSFORMATION DECISIONS
# Rather than assume which continuous predictors need a log transform
# before z-scoring, each candidate's skewness is checked directly on its
# raw distribution. A skewness above 1 is taken as the threshold for a
# right-skewed distribution likely to distort a linear model term (and,
# for the geographic-range candidates below, likely to distort a PCA
# built on them); variables at or below this threshold are z-scored
# untransformed.
# ══════════════════════════════════════════════════════════════════════════════
log_step("3a - Skewness check and log-transformation decisions")

skew <- function(x) {
  x <- x[!is.na(x)]
  m <- mean(x); s <- sd(x)
  mean((x - m)^3) / s^3
}

candidate_vars <- c("aoo_cells", "eoo_km2", "lat_range", "n_nat_ctry",
                    "dist_road_med", "pop_dens_med", "yrs_in_data",
                    "yrs_since_last", "regularity", "lat_median")

skew_check <- data.table(
  variable = candidate_vars,
  skew_raw = sapply(candidate_vars, function(v) round(skew(mdat_sc[[v]]), 2))
)
skew_check[, log_transform := skew_raw > 1]
setorder(skew_check, -skew_raw)
cat("\n-- Skewness of candidate continuous predictors --\n")
print(skew_check)
run_log$skewness_check <- skew_check

LOG_VARS <- skew_check[log_transform == TRUE, variable]
cat(sprintf("  Log1p-transformed before scaling: %s\n", paste(LOG_VARS, collapse = ", ")))
run_log$log_vars_used <- LOG_VARS


# ══════════════════════════════════════════════════════════════════════════════
# 3b — STANDARDISATION
# ══════════════════════════════════════════════════════════════════════════════
log_step("3b - Standardisation")

scale_vars <- c("aoo_cells", "eoo_km2", "lat_median", "lat_range",
                "yrs_in_data", "yrs_since_last", "regularity",
                "dist_road_med", "pop_dens_med", "n_spp_genus", "n_nat_ctry")
scale_params <- setNames(lapply(scale_vars, function(v) {
  src <- if (v %in% LOG_VARS) log1p(mdat_sc[[v]]) else mdat_sc[[v]]
  list(mn = mean(src, na.rm = TRUE), sd = sd(src, na.rm = TRUE), log = v %in% LOG_VARS)
}), scale_vars)
for (v in scale_vars) {
  src <- if (v %in% LOG_VARS) log1p(mdat_sc[[v]]) else mdat_sc[[v]]
  mdat_sc[[paste0(v, "_z")]] <- (src - scale_params[[v]]$mn) / scale_params[[v]]$sd
}

# Single-year species take 0 for regularity. Their own term (one_yr) absorbs this
# value, so they do not inform the effect of regularity. The mean and SD used
# above come from species recorded in at least two years
mdat_sc$regularity_z[mdat_sc$one_yr == 1L] <- 0
cat(sprintf("  Species recorded in a single year: %d of %d\n", sum(mdat_sc$one_yr), nrow(mdat_sc)))
run_log$n_single_year_species <- sum(mdat_sc$one_yr)
# ══════════════════════════════════════════════════════════════════════════════
# 3c — COLLINEARITY RESOLUTION
# Stage 1: AOO, EOO and latitudinal range merged into a single PCA axis
#   (rng_pc1) -- the only variable group treated as one a priori concept.
# Stage 2: VIF of all remaining candidates checked jointly; any variable
#   with VIF >= 5 is dropped (never merged) until all remaining terms
#   clear the threshold (Zuur et al. 2010, sequential elimination).
# ══════════════════════════════════════════════════════════════════════════════
log_step("3c - Collinearity resolution")

make_pca_axis <- function(data, vars, axis_name) {
  cor_mat <- cor(data[, ..vars], use = "pairwise.complete.obs", method = "spearman")
  cat(sprintf("\n  Pairwise Spearman r within %s:\n", axis_name)); print(round(cor_mat, 3))
  pca_v <- prcomp(data[, ..vars], center = FALSE, scale. = FALSE)
  pct_var <- 100 * summary(pca_v)$importance[2, 1]
  cat(sprintf("  %s = %s -> PC1 explains %.1f%% of variance\n",
              axis_name, paste(vars, collapse = " + "), pct_var))
  # The score is sign-reversed and rescaled to mean 0 and SD 1, so that its coefficient is
  # comparable with those of the other standardised predictors
  data[[axis_name]] <- as.numeric(scale(-pca_v$x[, 1]))
  list(data = data, pct_var = pct_var, pca = pca_v)
}

# ── Stage 1: geographic range PCA ───────────────────────────────────────────
rng_built   <- make_pca_axis(mdat_sc, GEO_CL, "rng_pc1")
mdat_sc     <- rng_built$data
pca_geo     <- rng_built$pca
pca_geo_rot <- pca_geo$rotation

# ── Stage 2: sequential VIF elimination, candidates only (fixed terms
# -- the PCA axis and the rest of the geographic/temporal context -- are
# never dropped; if one of them inflates VIF, the most correlated
# candidate is dropped instead) ─────────────────────────────────────────
drop_high_vif <- function(data, fixed, candidates, response, vif_thresh = 5) {
  working <- candidates
  dropped <- character(0)
  repeat {
    # one_yr goes with regularity: both are in the check, or neither
    terms <- c(fixed, working,
               if ("regularity_z" %in% working && any(data$one_yr == 1L)) "one_yr")
    f <- as.formula(paste(response, "~", paste(terms, collapse = " + ")))
    vif_vals <- car::vif(lm(f, data = data))
    if (all(vif_vals < vif_thresh)) break
    worst <- names(vif_vals)[which.max(vif_vals)]
    if (worst %in% working) {
      cat(sprintf("  DROP: %s (VIF = %.2f >= %d)\n", worst, max(vif_vals), vif_thresh))
      dropped <- c(dropped, worst)
      working <- setdiff(working, worst)
    } else {
      if (length(working) == 0) stop("Fixed term '", worst, "' has VIF >= ", vif_thresh,
                                     " with no candidate left to drop.")
      cors <- sapply(working, function(v) cor(data[[v]], data[[worst]], method = "spearman"))
      culprit <- working[which.max(abs(cors))]
      cat(sprintf("  DROP: %s (inflates fixed term %s, r=%.3f)\n",
                  culprit, worst, cors[which.max(abs(cors))]))
      dropped <- c(dropped, culprit)
      working <- setdiff(working, culprit)
    }
  }
  list(terms = c(fixed, working), dropped = dropped, vif_final = vif_vals)
}

fixed_terms_global <- c("rng_pc1", "lat_median_z", "dist_road_med_z", "pop_dens_med_z")
candidate_terms     <- c("n_nat_ctry_z", "yrs_in_data_z", "yrs_since_last_z", "regularity_z")
vif_resolved <- drop_high_vif(mdat_sc, fixed_terms_global, candidate_terms, "log(n_rec + 1)")
final_terms_global <- vif_resolved$terms

# Indicator of single-year species: in the models whenever regularity is
reg_flag <- if ("regularity_z" %in% final_terms_global && any(mdat_sc$one_yr == 1L)) "one_yr"

cat(sprintf("\n  Final resolved term set: %s\n", paste(final_terms_global, collapse = ", ")))
cat("\n-- Final VIF, resolved predictor set --\n"); print(round(vif_resolved$vif_final, 2))
if (length(vif_resolved$dropped) > 0) {
  cat(sprintf("  Dropped for collinearity: %s\n", paste(vif_resolved$dropped, collapse = ", ")))
}


run_log$collinearity_resolution <- list(
  rng_pc1_vars    = GEO_CL,
  rng_pc1_pct_var = rng_built$pct_var,
  dropped_vars    = vif_resolved$dropped,
  final_terms     = final_terms_global,
  vif_final       = round(vif_resolved$vif_final, 2)
)
# ══════════════════════════════════════════════════════════════════════════════
# 4 — COLLINEARITY DIAGNOSTICS, FULL PREDICTOR SET
# ══════════════════════════════════════════════════════════════════════════════
log_step("4 - Collinearity diagnostics, full predictor set")

mod_z <- final_terms_global
cor_mod <- cor(mdat_sc[, ..mod_z], use = "complete.obs", method = "spearman")

cat("\n-- Spearman r, full model predictor set --\n")
print(round(cor_mod, 2))
run_log$collinearity_check <- cor_mod


# ══════════════════════════════════════════════════════════════════════════════
# 5 — SYSTEMATIC QUADRATIC TERM SCREENING
# Each continuous predictor's quadratic term tested individually against
# the linear base model (not cumulative). Threshold: Delta AIC > 5 retained.
# ══════════════════════════════════════════════════════════════════════════════
log_step("5 - Systematic quadratic term screening")

# ERROR STRUCTURE
# Only species with at least one record are modelled, so the response can never be
# zero: a zero-truncated negative binomial is used. Its dispersion is estimated
# separately for each family, because the spread of record numbers differs among
# families. The same structure is used for every fit of this script.
stopifnot(min(mdat_sc$n_rec) >= 1)   # a truncated model is only valid without zeros

m_base_linear <- glmmTMB(
  as.formula(paste("n_rec ~", paste(c(final_terms_global, "bias_realm", reg_flag), collapse = " + "), "+ (1 | family)")),
  data = mdat_sc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)

continuous_preds <- final_terms_global
for (v in continuous_preds) mdat_sc[[paste0(v, "_sq")]] <- mdat_sc[[v]]^2

quad_screen <- rbindlist(lapply(continuous_preds, function(v) {
  sq_term <- paste0(v, "_sq")
  f_expanded <- update(formula(m_base_linear), as.formula(paste(". ~ . +", sq_term)))
  m_expanded <- tryCatch(
    glmmTMB(f_expanded, data = mdat_sc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE),
    error = function(e) NULL
  )
  if (is.null(m_expanded)) return(data.table(predictor = v, delta_aic = NA_real_))
  data.table(predictor = v, delta_aic = AIC(m_base_linear) - AIC(m_expanded))
}))
setorder(quad_screen, -delta_aic)
print(quad_screen)
run_log$quad_screen <- quad_screen

QUAD_TERMS <- quad_screen[delta_aic > 5, predictor]
cat(sprintf("  Quadratic terms retained (Delta AIC > 5): %s\n", paste(QUAD_TERMS, collapse = ", ")))
run_log$quad_terms_retained <- QUAD_TERMS


# ══════════════════════════════════════════════════════════════════════════════
# 6 — BASE FULL MODEL WITH QUADRATIC TERMS, VIF, VARIABLE SELECTION (drop1)
# ══════════════════════════════════════════════════════════════════════════════
log_step("6 - Base full model with quadratics, VIF, drop1")

linear_terms     <- paste(c(final_terms_global, "bias_realm", reg_flag), collapse = " + ")
quad_formula_add <- paste(paste0(QUAD_TERMS, "_sq"), collapse = " + ")

m_base_full <- glmmTMB(
  as.formula(paste("n_rec ~", linear_terms, "+", quad_formula_add, "+ (1 | family)")),
  data = mdat_sc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
cat(sprintf("  AIC: linear = %.1f | with quadratics = %.1f\n", AIC(m_base_linear), AIC(m_base_full)))
print(summary(m_base_full))

lm_vif_formula <- paste("log(n_rec + 1) ~", linear_terms, "+", quad_formula_add)
lm_vif <- lm(as.formula(lm_vif_formula), data = mdat_sc)
cat("\n-- VIF (proxy lm, with quadratics) --\n")
cat("  NOTE: elevated VIF between a quadratic term and its own linear\n",
    "  counterpart is structural polynomial collinearity, not a genuine\n",
    "  multicollinearity problem.\n")
print(round(car::vif(lm_vif), 2))
run_log$vif_full <- round(car::vif(lm_vif), 2)

drop1_full <- drop1(m_base_full, test = "Chisq")
cat("\n-- drop1: full model (with quadratics) --\n"); print(drop1_full)
run_log$drop1_full <- as.data.frame(drop1_full)

# ══════════════════════════════════════════════════════════════════════════════
# 7 — FINAL MODEL, SELECTED FROM drop1
# Rule: a term is kept when its drop1 test is significant (p < 0.05). A linear
# term is also kept when its own squared term is kept. The selection is automatic,
# so it follows the data each time the script is run.
# ══════════════════════════════════════════════════════════════════════════════
log_step("7 - Final model (from drop1)")

keep_terms <- function(d1) {
  tt <- setdiff(rownames(d1), "<none>")
  p  <- setNames(d1[tt, "Pr(>Chi)"], tt)
  ok <- tt[!is.na(p) & p < 0.05]
  ok <- union(ok, sub("_sq$", "", ok[grepl("_sq$", ok)]))
  # one_yr stays if, and only if, regularity stays
  ok <- setdiff(ok, "one_yr")
  if (any(c("regularity_z", "regularity_z_sq") %in% ok)) ok <- c(ok, "one_yr")
  tt[tt %in% ok]
}
final_terms <- keep_terms(drop1_full)
gone        <- setdiff(setdiff(rownames(drop1_full), "<none>"), final_terms)
gone_txt    <- if (length(gone) == 0) "none" else
  paste(sprintf("%s (p = %.3f)", gone, drop1_full[gone, "Pr(>Chi)"]), collapse = ", ")
cat(sprintf("  Dropped terms: %s\n", gone_txt))

f_final <- as.formula(paste("n_rec ~", paste(final_terms, collapse = " + "), "+ (1 | family)"))
m_final <- glmmTMB(f_final, data = mdat_sc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE)
cat(sprintf("  AIC: full model = %.1f | final model = %.1f\n", AIC(m_base_full), AIC(m_final)))
print(summary(m_final))

run_log$final_terms        <- final_terms
run_log$final_model_choice <- paste("Terms with drop1 p >= 0.05 are dropped. Dropped:", gone_txt)

# ══════════════════════════════════════════════════════════════════════════════
# 8 — GLMM DIAGNOSTICS (DHARMa, Spearman rho)
# ══════════════════════════════════════════════════════════════════════════════
log_step("8 - GLMM diagnostics")

sim_final <- simulateResiduals(m_final, n = 1000, plot = FALSE)
cat("\n-- DHARMa: final model --\n")
print(testUniformity(sim_final, plot = FALSE))
print(testDispersion(sim_final, plot = FALSE))

# Fit is described by the Spearman correlation between observed and predicted records
rho_final <- cor(mdat_sc$n_rec, predict(m_final, type = "response"), method = "spearman")
cat(sprintf("  Spearman rho: %.3f\n", rho_final))

stopifnot(m_final$sdr$pdHess)       # the final model must have converged
run_log$glmm_rho <- rho_final


# ══════════════════════════════════════════════════════════════════════════════
# 8b — CAPTURE DIAGNOSTIC VALUES + VIF ON THE ACTUAL FINAL MODEL
# ══════════════════════════════════════════════════════════════════════════════
ks_test   <- testUniformity(sim_final, plot = FALSE)
disp_test <- testDispersion(sim_final, plot = FALSE)
run_log$dharma_ks_D         <- unname(ks_test$statistic)
run_log$dharma_ks_p         <- ks_test$p.value
run_log$dharma_dispersion   <- unname(disp_test$statistic)
run_log$dharma_dispersion_p <- disp_test$p.value

lm_vif_final <- lm(
  as.formula(paste("log(n_rec + 1) ~", paste(final_terms, collapse = " + "))),
  data = mdat_sc
)
cat("\n-- VIF: final model --\n")
print(round(car::vif(lm_vif_final), 2))
run_log$vif_final_model <- round(car::vif(lm_vif_final), 2)
run_log$family_random_effect_variance <- as.numeric(VarCorr(m_final)$cond$family)

# With thousands of species, the uniformity (KS) test of DHARMa detects very small departures, so
# its statistic D is read together with the dispersion test, the Spearman rho, the residual figure
# and a test of the residual spread among families (Levene test below).
lev <- car::leveneTest(residuals(sim_final) ~ factor(mdat_sc$family))
cat(sprintf("  Levene test of the DHARMa residuals among families: F = %.2f, p = %.3g\n",
            lev$`F value`[1], lev$`Pr(>F)`[1]))
# Residual figure: QQ plot, residuals against predictions, residuals by family
save_diag <- function(sim, fam, name) {
  draw <- function() {
    op <- par(mfrow = c(1, 3), mar = c(9, 4, 3, 1))
    on.exit(par(op))
    plotQQunif(sim)
    plotResiduals(sim)
    # Residuals by family, drawn directly so that all family names are readable
    boxplot(residuals(sim) ~ fam, las = 2, xlab = "", ylab = "Scaled residual", col = "grey85",
            main = "Residuals by family")
    abline(h = c(0.25, 0.5, 0.75), lty = 2)
  }
  png(file.path(FIG_DIR, paste0(name, ".png")), width = 3900, height = 1500, res = 300)
  draw(); dev.off()
  pdf(file.path(FIG_DIR, paste0(name, ".pdf")), width = 13, height = 5)
  draw(); dev.off()
}

# One row of diagnostic values per model
diag_row <- function(name, m, sim, fam, rho) {
  ks  <- testUniformity(sim, plot = FALSE)
  dsp <- testDispersion(sim, plot = FALSE)
  lv  <- car::leveneTest(residuals(sim) ~ fam)
  data.frame(model = name, converged = m$sdr$pdHess, AIC = AIC(m),
             ks_D = unname(ks$statistic), ks_p = ks$p.value,
             disp = unname(dsp$statistic), disp_p = dsp$p.value,
             levene_F = lv$`F value`[1], levene_p = lv$`Pr(>F)`[1], rho = rho)
}

# Dispersion estimated for each family (larger value = less variation around the mean)
disp_by_family <- function(name, m, d) {
  phi <- predict(m, type = "disp")
  fam <- as.character(d$family)
  data.frame(model = name, family = sort(unique(fam)),
             n_sp = as.vector(table(fam)[sort(unique(fam))]),
             phi  = as.vector(tapply(phi, fam, mean)[sort(unique(fam))]))
}

diag_tab <- diag_row("global", m_final, sim_final, factor(mdat_sc$family), rho_final)
print(diag_tab)
run_log$diagnostics <- diag_tab
save_diag(sim_final, factor(mdat_sc$family), "Global_residual_diagnostics")

disp_tab <- disp_by_family("global", m_final, mdat_sc)
print(disp_tab)
run_log$dispersion_by_family <- disp_tab
run_log$dharma_uniformity_note <- sprintf(
  paste("DHARMa uniformity: KS D = %.3f, p = %.3g. Dispersion: p = %.3f. Spearman rho = %.3f.",
        "Levene test of the residuals among families: p = %.3g."),
  run_log$dharma_ks_D, run_log$dharma_ks_p, run_log$dharma_dispersion_p,
  rho_final, lev$`Pr(>F)`[1])

# ══════════════════════════════════════════════════════════════════════════════
# 8c — SENSITIVITY ANALYSIS: EXCLUDING APIS MELLIFERA
# Refits the final model on data with the single most oversampled species
# removed, to check whether it drives the reported effects. Pattern-based
# match (not exact string) so any trailing authorship/subspecies notation
# in sp_name is still caught; a hard stopifnot guards against silent
# non-matches.
# ══════════════════════════════════════════════════════════════════════════════
log_step("8c - Sensitivity analysis (excluding Apis mellifera)")

APIS_MELL_PATTERN <- "^Apis[[:space:]]+mellifera\\b"

run_sensitivity_excl <- function(model_final, data, excl_regex, sp_col = "sp_name") {
  excl_idx <- grepl(excl_regex, data[[sp_col]], ignore.case = TRUE)
  stopifnot(sum(excl_idx) == 1L)  # species-level table: exactly one match expected
  m_sens <- update(model_final, data = data[!excl_idx])   # same error structure
  stopifnot(m_sens$sdr$pdHess)
  
  cf_full <- broom.mixed::tidy(model_final, effects = "fixed", component = "cond")
  cf_sens <- broom.mixed::tidy(m_sens,      effects = "fixed", component = "cond")
  cmp <- merge(cf_full[, c("term", "estimate", "p.value")],
               cf_sens[, c("term", "estimate", "p.value")],
               by = "term", suffixes = c("_full", "_no_apis"))
  cmp$pct_change <- 100 * (cmp$estimate_no_apis - cmp$estimate_full) / abs(cmp$estimate_full)
  cmp$sign_flip  <- sign(cmp$estimate_full) != sign(cmp$estimate_no_apis)
  cmp$sig_flip   <- (cmp$p.value_full < 0.05) != (cmp$p.value_no_apis < 0.05)
  
  list(model = m_sens, comparison = cmp,
       r_agreement = cor(cmp$estimate_full, cmp$estimate_no_apis, method = "pearson"),
       n_sign_flip = sum(cmp$sign_flip), n_sig_flip = sum(cmp$sig_flip))
}

sens_global <- run_sensitivity_excl(m_final, mdat_sc, APIS_MELL_PATTERN)
cat("\n-- Sensitivity analysis: coefficient comparison, with vs without A. mellifera --\n")
print(sens_global$comparison)
cat(sprintf("  Coefficient agreement (Pearson r): %.3f | sign flips: %d | significance flips: %d\n",
            sens_global$r_agreement, sens_global$n_sign_flip, sens_global$n_sig_flip))


run_log$sensitivity_no_apis <- sens_global


# ══════════════════════════════════════════════════════════════════════════════
# 8d — SENSITIVITY ANALYSIS: PREDICTORS BUILT FROM THE RECORDS THEMSELVES
# Geographic range and sampling history are computed from the same records that are counted in the
# response, so a better sampled species tends to look more widespread and older. The final model is
# refitted (1) without geographic range and (2) without geographic range and sampling history, to see
# how much of the fit, and of the other effects, depends on these predictors.
# ══════════════════════════════════════════════════════════════════════════════
log_step("8d - Sensitivity analysis (record-derived predictors)")

rng_t  <- c("rng_pc1", "rng_pc1_sq")
hist_t <- paste0(c("yrs_in_data_z", "yrs_since_last_z", "regularity_z"),
                 rep(c("", "_sq"), each = 3))
hist_t <- c(hist_t, "one_yr")

# The three sets of predictors compared (same species, same response, same random effect)
sets <- list(final         = final_terms,
             no_range      = setdiff(final_terms, rng_t),
             no_range_hist = setdiff(final_terms, c(rng_t, hist_t)))

mods <- lapply(sets, function(tt)
  glmmTMB(reformulate(c(tt, "(1 | family)"), response = "n_rec"),
          data = mdat_sc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE))

# Fit of each model (converged = FALSE would mean the estimates cannot be trusted).
# rho = Spearman correlation between observed and predicted numbers of records.
rec_fit <- do.call(rbind, lapply(names(mods), function(nm) {
  m <- mods[[nm]]
  data.frame(model = nm, n_terms = length(sets[[nm]]), converged = m$sdr$pdHess, AIC = AIC(m),
             rho = cor(mdat_sc$n_rec, predict(m, type = "response"), method = "spearman"))
}))

# Coefficients of each model
rec_cf <- do.call(rbind, lapply(names(mods), function(nm) {
  cf <- summary(mods[[nm]])$coefficients$cond
  data.frame(model = nm, term = rownames(cf), est = cf[, 1], se = cf[, 2], p = cf[, 4],
             row.names = NULL)
}))

cat("\n-- Fit with and without record-derived predictors --\n");  print(rec_fit)
cat("\n-- Coefficients with and without record-derived predictors --\n"); print(rec_cf)
run_log$record_sens <- list(fit = rec_fit, coef = rec_cf)


# ══════════════════════════════════════════════════════════════════════════════
# SENSITIVITY: SPECIES RECORDED IN AT LEAST TWO YEARS
# ══════════════════════════════════════════════════════════════════════════════
# Sensitivity: species recorded in at least two years
# Same predictors (without one_yr), error structure and standardised values
if ("one_yr" %in% final_terms) {
  d_2yr <- mdat_sc[mdat_sc$one_yr == 0L, ]
  m_2yr <- glmmTMB(reformulate(c(setdiff(final_terms, "one_yr"), "(1 | family)"), response = "n_rec"),
                   data = d_2yr, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE)
  stopifnot(m_2yr$sdr$pdHess)
  cf_all <- summary(m_final)$coefficients$cond
  cf_2yr <- summary(m_2yr)$coefficients$cond
  tm     <- rownames(cf_2yr)
  two_yr <- data.frame(term = tm,
                       est_final = cf_all[tm, 1], p_final = cf_all[tm, 4],
                       est_two_yrs = cf_2yr[, 1], p_two_yrs = cf_2yr[, 4],
                       sign_flip = sign(cf_all[tm, 1]) != sign(cf_2yr[, 1]),
                       sig_flip  = (cf_all[tm, 4] < 0.05) != (cf_2yr[, 4] < 0.05),
                       n_sp_final = nrow(mdat_sc), n_sp_two_yrs = nrow(d_2yr), row.names = NULL)
  cat("\n-- Global model: species recorded in at least two years --\n"); print(two_yr)
  run_log$sensitivity_two_years <- two_yr
}

# ══════════════════════════════════════════════════════════════════════════════
# 9 — COEFFICIENT TABLE (publication-ready)
# ══════════════════════════════════════════════════════════════════════════════
log_step("9 - Coefficient table")

coef_nb <- setDT(broom.mixed::tidy(m_final, conf.int = TRUE, effects = "fixed", component = "cond"))
coef_nb[, term  := sub("^cond\\((.*)\\)$", "\\1", term)]
coef_nb[, sig   := fcase(p.value < 0.001, "***", p.value < 0.01, "**",
                         p.value < 0.05, "*", p.value < 0.1, ".", default = "ns")]
coef_nb[, label := lab_lookup(term)]

run_log$coef_table <- coef_nb


# 10. Turning points and saving ------------------------------------------------
# Turning point of every term kept with its square, on the original scale
quad_kept <- sub("_sq$", "", final_terms[grepl("_sq$", final_terms)])
turning_pts <- rbindlist(lapply(quad_kept, function(z) {
  b      <- fixef(m_final)$cond
  z_star <- unname(-b[z] / (2 * b[paste0(z, "_sq")]))
  raw    <- sub("_z$", "", z)
  x_star <- z_star
  obs    <- mdat_sc[[z]]
  if (z != "rng_pc1") {
    sp     <- scale_params[[raw]]
    x_star <- z_star * sp$sd + sp$mn
    if (sp$log) x_star <- expm1(x_star)
    obs    <- mdat_sc[[raw]]
  }
  data.table(variable = lab_lookup(if (z == "rng_pc1") z else raw),
             turning_point_raw = round(x_star, 2),
             obs_min = round(min(obs, na.rm = TRUE), 2), obs_max = round(max(obs, na.rm = TRUE), 2),
             in_observed_range = z_star >= min(mdat_sc[[z]]) & z_star <= max(mdat_sc[[z]]))
}))
print(turning_pts)
run_log$quadratic_turning_points <- turning_pts

saveRDS(
  list(m_final = m_final, coef_nb = coef_nb, rho_final = rho_final, mdat_sc = mdat_sc,
       scale_params = scale_params, final_terms = final_terms, pca_geo = pca_geo,
       pca_geo_rot = pca_geo_rot, quad_screen = quad_screen, drop1_full = drop1_full,
       sens_global = sens_global, turning_pts = turning_pts, run_log = run_log),
  file.path(CACHE_DIR, "global_model.rds")
)
log_step("Done: model saved in the cache folder")
