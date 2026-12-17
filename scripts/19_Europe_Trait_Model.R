###############################################################################
# 19 - Europe: do functional traits explain which species dominate the records?
# Goal:    Build the adult trait matrix (EuPollTrait, Milicic et al. 2026), count the European
#          records of each species and fit two models of sampling dominance: traits only, and
#          traits plus geographic, temporal and accessibility predictors. The results are saved;
#          the figures are drawn by script 28.
#          Only species with all eight traits are used. No value is imputed. Names missing from
#          the checklist are removed from the trait pool. Europe follows the province list of the
#          reference set (Russia and Turkey are split; Macaronesian islands are included).
#          Predictors are built as in the global model (script 18), from European records only,
#          except the number of countries listing the species (whole world).
#          Model: zero-truncated negative binomial (every modelled species has at least one
#          European record), one dispersion value per family, random effect of family. Final
#          models: a term is kept when its drop1 p-value is below 0.05; a linear term stays when
#          its squared term stays.
# SECTIONS 1-2 trait tables; species with all traits    3-4 add names without subgenus to the
#          checklist; match trait names                  5 recode traits
#          7 European records per species                8 European predictors
#          9 model table, skewness, z-scores, collinearity
#          10 correlations   11 screening of quadratic terms   12 full models and drop1
#          13 final models   14 diagnostics, sensitivity analyses
#          15-17 coefficient tables, table of all species, saving
# Input:   <IN_DIR>/dominance_records.rds (script 14), the reference set, the trait tables
# Output:  <CACHE_DIR>/europe_model.rds, <FIG_DIR>/Europe_residual_diagnostics_*.png/.pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({
  library(data.table); library(sf); library(patchwork); library(scales)
  library(glmmTMB); library(broom.mixed); library(car); library(DHARMa); library(geosphere)
})

need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R")
# EuPollTrait (Milicic et al. 2026), downloaded from https://doi.org/10.5281/zenodo.18032357 and
# unzipped anywhere in data/Traits/
f_traits <- list.files(file.path(DATA_ROOT, "Traits"), "^trait_data_input\\.csv$", recursive = TRUE, full.names = TRUE)[1]
f_taxa   <- list.files(file.path(DATA_ROOT, "Traits"), "^dwc_taxon_core_bees_hoverflies\\.csv$", recursive = TRUE, full.names = TRUE)[1]
if (is.na(f_traits) || is.na(f_taxa)) {
  stop("EuPollTrait files not found. Download them from https://doi.org/10.5281/zenodo.18032357 ",
       "and unzip in data/Traits/", call. = FALSE)
}
run_log <- list()

# ══════════════════════════════════════════════════════════════════════════════
# 1 — IMPORT & CLEAN EUPOLLTRAIT TABLES
# ══════════════════════════════════════════════════════════════════════════════
log_step("1 - Import EuPollTrait tables")

traits_raw <- read.csv(
  f_traits,
  colClasses = "character", stringsAsFactors = FALSE, na.strings = c("", "NA")
)
taxon_core <- read.csv(
  f_taxa,
  stringsAsFactors = FALSE
)

traits_raw[] <- lapply(traits_raw, function(x)
  if (is.character(x)) iconv(x, from = "", to = "UTF-8", sub = "byte") else x)
taxon_core[] <- lapply(taxon_core, function(x)
  if (is.character(x)) iconv(x, from = "Windows-1252", to = "UTF-8") else x)

sub_labels <- as.character(traits_raw[1, ])
new_names  <- ifelse(!is.na(sub_labels) & nzchar(sub_labels),
                     paste(names(traits_raw), sub_labels, sep = "_"), names(traits_raw))
names(traits_raw) <- make.unique(new_names)
traits_raw <- traits_raw[-1, ]

traits_raw <- merge(
  traits_raw, taxon_core[, c("scientificName", "family", "order")],
  by.x = "Genus_and_species", by.y = "scientificName", all.x = TRUE
)
traits_bees <- traits_raw[traits_raw$order != "Diptera", ]
traits_bees$Larval_diet_breadth[traits_bees$Larval_diet_breadth == "na"] <- NA
run_log$n_bee_records_raw <- nrow(traits_bees)


# ══════════════════════════════════════════════════════════════════════════════
# 2 — TRAIT SHORTLIST & COMPLETENESS FILTER
# ══════════════════════════════════════════════════════════════════════════════
log_step("2 - Trait shortlist and completeness filter")

trait_cols <- c(
  "Sociality", "ITD_.inter.tegular_distance._ITD_F_mm", "Tongue_length_TongueLength_F_mm",
  "Buzz_pollinator", "Larval_diet_breadth",
  "Number_of_generations_<1", "Number_of_generations.1_1",
  "Number_of_generations.2_2", "Number_of_generations.3_>2",
  "Flight_period_.season._early_spring_(March)",
  "Flight_period_.season..1_spring_(April,_May)",
  "Flight_period_.season..2_early_summer_(June)",
  "Flight_period_.season..3_summer_(July,_August)",
  "Flight_period_.season..4_autumn_(September,_October,_November)",
  "Flight_period_.season..5_winter_(December,_January,_February)",
  "Nesting_behavior_excavator", "Nesting_behavior.1_mason", "Nesting_behavior.2_renter"
)

# Per family: species in the trait tables, species with all eight traits, and number of species
# lacking each trait. This shows whether some families are lost by the "all traits" filter.
fam_id  <- ifelse(is.na(traits_bees$family), "unknown", traits_bees$family)
fam_na  <- is.na(traits_bees[, trait_cols])
fam_tab <- data.frame(family     = sort(unique(fam_id)),
                      n_dataset  = as.vector(table(fam_id)),
                      n_complete = as.vector(tapply(rowSums(fam_na) == 0, fam_id, sum)),
                      rowsum(fam_na * 1, fam_id), check.names = FALSE, row.names = NULL)
print(fam_tab)
run_log$family_trait_filter <- fam_tab

fd_traits <- traits_bees[, c("Genus_and_species", trait_cols)]
fd_traits$pct_complete <- rowMeans(!is.na(fd_traits[, trait_cols])) * 100
fd_traits$Sociality[fd_traits$Genus_and_species == "Bombus terrestris"] <- "eusocial"

fd_pool_raw <- setDT(fd_traits[fd_traits$pct_complete == 100, ])
fd_pool_raw[, pct_complete := NULL]
run_log$n_trait_pool_100pct_prededup <- nrow(fd_pool_raw)
cat(sprintf("  Trait pool at 100%% completeness (pre-resolution): %d species\n", nrow(fd_pool_raw)))


# ══════════════════════════════════════════════════════════════════════════════
# 3 — CHECKLIST ENRICHMENT: GENERALISED SUBGENUS BARE-NAME SYNONYMS
# ══════════════════════════════════════════════════════════════════════════════
log_step("3 - Checklist enrichment (bare-name synonym generation)")

# Taxonomy of the reference set: the same one that gave the accepted name of every record
taxo_raw <- as.data.table(readRDS(file.path(REF_DIR, "tax.rds")))

all_subgenus <- taxo_raw[grepl("^[A-Z][a-z]+ \\([A-Za-z]+\\) [a-z-]+$", canonical)]
all_subgenus[, bare_canonical       := trimws(gsub(" \\([^)]+\\)", "", canonical))]
all_subgenus[, resolved_accepted_id := fifelse(taxonomic_status == "accepted", id, accid)]
all_subgenus <- all_subgenus[!(bare_canonical == "Seladonia kessleri" & accid != 29727)]

conflict_tbl <- all_subgenus[, .(n_distinct_targets = uniqueN(resolved_accepted_id)), by = bare_canonical]
conflicts    <- conflict_tbl[n_distinct_targets > 1, bare_canonical]
run_log$taxo_ambiguous_bare_names_excluded <- conflicts

candidate_rows <- all_subgenus[!bare_canonical %in% conflicts]
candidate_rows <- candidate_rows[!bare_canonical %in% taxo_raw$canonical]
candidate_rows <- unique(candidate_rows, by = "bare_canonical")

next_id <- max(taxo_raw$id, na.rm = TRUE) + seq_len(nrow(candidate_rows))
new_synonym_rows <- data.table(
  flags = NA_character_, taxonomic_status = "synonym", source = "manual",
  accid = candidate_rows$resolved_accepted_id, id = next_id,
  kingdom = candidate_rows$kingdom, phylum = candidate_rows$phylum,
  class = candidate_rows$class, order = candidate_rows$order,
  family = candidate_rows$family, subfamily = candidate_rows$subfamily,
  tribe = candidate_rows$tribe, subtribe = candidate_rows$subtribe,
  validName = candidate_rows$bare_canonical, canonical = candidate_rows$bare_canonical,
  canonical_withFlags = candidate_rows$bare_canonical,
  genus = candidate_rows$genus, subgenus = candidate_rows$subgenus, species = candidate_rows$species,
  infraspecies = NA_character_, authorship = NA_character_, taxon_rank = "Species", valid = FALSE,
  notes = "Bare (no-subgenus) form, added for trait name matching",
  acc_name = taxo_raw[match(candidate_rows$resolved_accepted_id, id), canonical]
)
run_log$taxo_new_bare_name_rows <- nrow(new_synonym_rows)

manual_synonyms <- data.table(canonical = "Rhophitoides canus", valid_name = "Rophites canus")
acc_row_manual <- taxo_raw[taxonomic_status == "accepted"][match(manual_synonyms$valid_name, canonical)]
manual_row <- data.table(
  flags = NA_character_, taxonomic_status = "synonym", source = "manual",
  accid = acc_row_manual$id, id = max(taxo_raw$id, new_synonym_rows$id) + 1L,
  kingdom = acc_row_manual$kingdom, phylum = acc_row_manual$phylum,
  class = acc_row_manual$class, order = acc_row_manual$order,
  family = acc_row_manual$family, subfamily = acc_row_manual$subfamily,
  tribe = acc_row_manual$tribe, subtribe = acc_row_manual$subtribe,
  validName = manual_synonyms$canonical, canonical = manual_synonyms$canonical,
  canonical_withFlags = manual_synonyms$canonical,
  genus = "Rhophitoides", subgenus = NA_character_, species = "canus",
  infraspecies = NA_character_, authorship = NA_character_, taxon_rank = "Species", valid = FALSE,
  notes = "Junior genus synonym (Rhophitoides -> Rophites), added manually",
  acc_name = manual_synonyms$valid_name
)

all_new_rows  <- rbindlist(list(new_synonym_rows, manual_row), use.names = TRUE)
taxo_enriched <- rbindlist(list(taxo_raw, all_new_rows), use.names = TRUE, fill = TRUE)
cat(sprintf("  taxo_raw enriched: %d -> %d rows (+%d)\n", nrow(taxo_raw), nrow(taxo_enriched), nrow(all_new_rows)))
run_log$taxo_total_new_rows <- nrow(all_new_rows)


# ══════════════════════════════════════════════════════════════════════════════
# 4 — RESOLVE TRAIT-POOL NAMES AGAINST ENRICHED CHECKLIST, DEDUPLICATE
# ══════════════════════════════════════════════════════════════════════════════
log_step("4 - Resolve trait-pool names, deduplicate")

resolve_name <- function(x, taxo) {
  m <- taxo[match(x, canonical)]
  acc_lookup <- taxo[taxonomic_status == "accepted", .(id, canonical)]
  out <- x
  is_syn <- !is.na(m$taxonomic_status) & m$taxonomic_status == "synonym"
  out[is_syn] <- acc_lookup$canonical[match(m$accid[is_syn], acc_lookup$id)]
  out
}

fd_pool_raw[, resolved_name := resolve_name(Genus_and_species, taxo_enriched)]
fd_pool_raw[, is_anchor := Genus_and_species == resolved_name]
setorder(fd_pool_raw, resolved_name, -is_anchor)
dup_groups   <- fd_pool_raw[, .N, by = resolved_name][N > 1]
dropped_dups <- fd_pool_raw[resolved_name %in% dup_groups$resolved_name][
  , .SD[-1], by = resolved_name][, .(dropped_original = Genus_and_species, resolved_name)]

fd_pool_clean <- fd_pool_raw[, .SD[1], by = resolved_name]
fd_pool_clean[, Genus_and_species := resolved_name]
fd_pool_clean[, c("resolved_name", "is_anchor") := NULL]

run_log$fd_true_duplicates_dropped <- dropped_dups
run_log$n_fd_pool_final <- nrow(fd_pool_clean)
cat(sprintf("  fd_pool: %d -> %d species after deduplication\n", nrow(fd_pool_raw), nrow(fd_pool_clean)))

# ── 4b — Remove species unresolvable against the checklist ──────────────────
log_step("4b - Remove checklist-unresolvable species")

checklist_names <- taxo_enriched$canonical
unresolved_sp <- fd_pool_clean[!(Genus_and_species %in% checklist_names), Genus_and_species]
cat(sprintf("  Species unresolvable against the checklist (removed): %d\n", length(unresolved_sp)))
print(unresolved_sp)

fd_pool_clean <- fd_pool_clean[Genus_and_species %in% checklist_names]
run_log$fd_species_removed_unresolved <- unresolved_sp
run_log$n_fd_pool_after_unresolved_removal <- nrow(fd_pool_clean)


# ══════════════════════════════════════════════════════════════════════════════
# 5 — TRAIT RECODING (fuzzy blocks -> simple GLMM predictors)
# ══════════════════════════════════════════════════════════════════════════════
log_step("5 - Trait recoding")

fd_pool_clean$ITD_F_mm    <- as.numeric(trimws(fd_pool_clean$`ITD_.inter.tegular_distance._ITD_F_mm`))
fd_pool_clean$Tongue_F_mm <- as.numeric(trimws(fd_pool_clean$Tongue_length_TongueLength_F_mm))
fd_pool_clean[, c("ITD_.inter.tegular_distance._ITD_F_mm", "Tongue_length_TongueLength_F_mm") := NULL]

fuzzy_gen_cols <- c("Number_of_generations_<1", "Number_of_generations.1_1",
                    "Number_of_generations.2_2", "Number_of_generations.3_>2")
fuzzy_fp_cols  <- c("Flight_period_.season._early_spring_(March)",
                    "Flight_period_.season..1_spring_(April,_May)",
                    "Flight_period_.season..2_early_summer_(June)",
                    "Flight_period_.season..3_summer_(July,_August)",
                    "Flight_period_.season..4_autumn_(September,_October,_November)",
                    "Flight_period_.season..5_winter_(December,_January,_February)")
fuzzy_nb_cols  <- c("Nesting_behavior_excavator", "Nesting_behavior.1_mason", "Nesting_behavior.2_renter")
fuzzy_cols     <- c(fuzzy_gen_cols, fuzzy_fp_cols, fuzzy_nb_cols)

fd_pool_clean[, (fuzzy_cols) := lapply(.SD, function(x) as.numeric(x == "yes")), .SDcols = fuzzy_cols]
fd_pool_clean[, Sociality           := as.factor(Sociality)]
fd_pool_clean[, Larval_diet_breadth := as.factor(Larval_diet_breadth)]
fd_pool_clean[, Buzz_pollinator     := as.numeric(Buzz_pollinator == "yes")]

setnames(fd_pool_clean, old = fuzzy_cols,
         new = c("gen_lt1", "gen_1", "gen_2", "gen_gt2",
                 "fp_earlyspring", "fp_spring", "fp_earlysummer", "fp_summer", "fp_autumn", "fp_winter",
                 "nb_excavator", "nb_mason", "nb_renter"))
fd_pool_clean[, gen_lt1 := NULL]

glmm_traits <- copy(fd_pool_clean)
glmm_traits[, voltinism_max := fcase(gen_gt2 == 1, ">2", gen_2 == 1, "2", gen_1 == 1, "1", default = NA_character_)]
glmm_traits[, voltinism_max := factor(voltinism_max, levels = c("1", "2", ">2"))]
glmm_traits[, n_flight_seasons := fp_earlyspring + fp_spring + fp_earlysummer + fp_summer + fp_autumn + fp_winter]
glmm_traits[, n_nesting_active := nb_excavator + nb_mason + nb_renter]
glmm_traits[, nesting_dom := fcase(n_nesting_active > 1, "multiple", nb_excavator == 1, "excavator",
                                   nb_mason == 1, "mason", nb_renter == 1, "renter", default = NA_character_)]
glmm_traits[, nesting_dom := factor(nesting_dom)]
glmm_traits <- glmm_traits[, .(Genus_and_species, Sociality, Larval_diet_breadth, ITD_F_mm, Tongue_F_mm,
                               Buzz_pollinator, voltinism_max, n_flight_seasons, nesting_dom)]
setnames(glmm_traits, "Genus_and_species", "sp_name")
cat(sprintf("  Trait predictors ready: %d species\n", nrow(glmm_traits)))



# ══════════════════════════════════════════════════════════════════════════════
# 7 — EUROPEAN SAMPLING DOMINANCE RANKING (ALL species, full rank)
# ══════════════════════════════════════════════════════════════════════════════
log_step("7 - European sampling dominance ranking")

# Provinces of Europe (reference set): Russia and Turkey are split along their European / Asian provinces
adm1_iso3 <- as.data.table(readRDS(file.path(REF_DIR, "eu_lut.rds")))[, .(adm1_part_id, iso3, is_europe = is_eu)]
run_log$rus_adm1_europe_n <- sum(adm1_iso3$iso3 == "RUS" & adm1_iso3$is_europe)
run_log$tur_adm1_europe_n <- sum(adm1_iso3$iso3 == "TUR" & adm1_iso3$is_europe)

# The European records, the number of records per species and the covariates of every species
# (area of occupancy, convex hull, latitude, road distance, population density, years) need the
# 8 million records and a convex hull per species (slow). They are computed once and saved in the
# cache folder, and computed again only if the input file or the study years change (delete
# <CACHE_DIR>/europe_covariates.rds to force it). The choice of the species of the model is made after.
f_rec <- file.path(IN_DIR, "dominance_records.rds")
eu <- cached_rds("europe_covariates", function() {
  dt <- readRDS(f_rec)
  setDT(dt)
  dt_yr <- dt[year_clean >= YR_MIN & year_clean <= YR_MAX]
  dt_yr <- adm1_iso3[, .(adm1_part_id, is_europe)][dt_yr, on = "adm1_part_id"]

  # Road distance: the nearest of the road types
  RTP_COLS <- paste0("dist_rtp", 1:4)
  dt_yr[, dist_road := do.call(pmin, c(lapply(.SD, as.numeric), na.rm = TRUE)), .SDcols = RTP_COLS]

  # Names of all recorded species reduced to the binomial (used to check the trait names)
  rec_names <- unique(sub("^([A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+).*$", "\\1", unique(dt_yr$sp_name)))

  dt_pop_eu <- dt_yr[is_europe == TRUE]
  dt_pop_eu[, sp_binom := sub("^([A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+).*$", "\\1", sp_name)]
  n_eu <- nrow(dt_pop_eu); n_all <- nrow(dt_yr)
  sp_n <- dt_pop_eu[, .(n_rec_eu = .N), by = sp_binom]
  setnames(sp_n, "sp_binom", "sp_name")

  sp_time_eu <- dt_pop_eu[, .(yr_first = min(year_clean), yr_last = max(year_clean),
                              n_yrs = uniqueN(year_clean)), by = sp_binom]
  sp_time_eu[, yrs_in_data    := YR_MAX - yr_first]
  sp_time_eu[, yrs_since_last := YR_MAX - yr_last]
  sp_time_eu[, yr_span        := yr_last - yr_first + 1L]
  # Temporal regularity cannot be estimated from a single year: these species are
  # flagged (one_yr = 1) and their regularity is missing
  sp_time_eu[, one_yr         := as.integer(n_yrs == 1L)]
  sp_time_eu[, regularity     := fifelse(one_yr == 1L, NA_real_, n_yrs / yr_span)]

  sp_aoo_eu <- dt_pop_eu[!is.na(cell_id_10km), .(aoo_cells = uniqueN(cell_id_10km)), by = sp_binom]
  sp_lat_eu <- dt_pop_eu[!is.na(decimalLatitude), .(
    lat_median = median(decimalLatitude, na.rm = TRUE),
    lat_range  = max(decimalLatitude, na.rm = TRUE) - min(decimalLatitude, na.rm = TRUE)), by = sp_binom]

  calc_eoo <- function(lat, lon) {
    pts <- unique(data.frame(lon = lon, lat = lat)); n <- nrow(pts)
    if (n == 1L) return(0)
    if (n == 2L) return((geosphere::distHaversine(c(pts$lon[1], pts$lat[1]), c(pts$lon[2], pts$lat[2])) / 1000)^2)
    crs_ea <- sprintf("+proj=laea +lat_0=%.4f +lon_0=%.4f +datum=WGS84 +units=m", mean(pts$lat), mean(pts$lon))
    hull <- sf::st_convex_hull(sf::st_union(sf::st_transform(
      sf::st_as_sf(pts, coords = c("lon", "lat"), crs = 4326), crs = sf::st_crs(crs_ea))))
    as.numeric(sf::st_area(hull)) / 1e6
  }
  sp_eoo_eu <- dt_pop_eu[!is.na(decimalLatitude) & !is.na(decimalLongitude),
                         .(eoo_km2 = calc_eoo(decimalLatitude, decimalLongitude)), by = sp_binom]

  sp_road_eu    <- dt_pop_eu[!is.na(dist_road), .(
    dist_road_med = median(dist_road / 1000, na.rm = TRUE)), by = sp_binom]
  sp_popdens_eu <- dt_pop_eu[!is.na(pop_density), .(
    pop_dens_med = median(pop_density, na.rm = TRUE)), by = sp_binom]

  for (dtab in list(sp_time_eu, sp_aoo_eu, sp_lat_eu, sp_eoo_eu, sp_road_eu, sp_popdens_eu))
    setnames(dtab, "sp_binom", "sp_name")

  cov_eu <- sp_aoo_eu[sp_time_eu, on = "sp_name"]
  cov_eu <- sp_lat_eu[cov_eu, on = "sp_name"]
  cov_eu <- sp_eoo_eu[cov_eu, on = "sp_name"]
  cov_eu <- sp_road_eu[cov_eu, on = "sp_name"]
  cov_eu <- sp_popdens_eu[cov_eu, on = "sp_name"]

  list(cov_eu = cov_eu, sp_n = sp_n, rec_names = rec_names, n_eu = n_eu, n_all = n_all)
}, key = src_key(f_rec))
cov_eu    <- eu$cov_eu
run_log$pct_records_european <- round(100 * eu$n_eu / eu$n_all, 1)
cat(sprintf("European records retained: %s / %s (%.1f%%)\n",
            format(eu$n_eu, big.mark = ","), format(eu$n_all, big.mark = ","), run_log$pct_records_european))
cat(sprintf("  European covariates available for %d species\n", nrow(cov_eu)))

# Ranking pool: trait-complete species only (the model's species universe).
trait_species <- glmm_traits$sp_name
sp_nrec_eu <- eu$sp_n[sp_name %in% trait_species]

zero_rec_sp <- setdiff(trait_species, sp_nrec_eu$sp_name)
sp_nrec_eu  <- rbindlist(list(sp_nrec_eu, data.table(sp_name = zero_rec_sp, n_rec_eu = 0L)))
run_log$fd_species_zero_european_records <- zero_rec_sp
run_log$n_fd_species_zero_records <- length(zero_rec_sp)

setorder(sp_nrec_eu, -n_rec_eu)
sp_nrec_eu[, grank_eu := .I]
print(summary(sp_nrec_eu$n_rec_eu))
cat(sprintf("  Species ranked: %d\n", nrow(sp_nrec_eu)))

# Check: a trait species with no European record may have records elsewhere, or none at all.
# "None at all" can reveal a name that does not match between the traits and the records.
no_rec_anywhere <- setdiff(zero_rec_sp, eu$rec_names)
cat(sprintf("  No European record: %d species, of which no record anywhere: %d\n",
            length(zero_rec_sp), length(no_rec_anywhere)))
print(no_rec_anywhere)
run_log$fd_species_no_record_anywhere <- no_rec_anywhere

# ── 8b — Checklist country richness (world checklist) ─────────────────────
log_step("8b - Checklist country richness")

# Continent of each country code and country checklist (reference set)
iso_grp2 <- as.data.table(readRDS(file.path(REF_DIR, "cont_lut.rds")))[, .(iso3, continent = cont)]
chk <- as.data.table(readRDS(file.path(REF_DIR, "chk_main.rds")))     # columns sp, iso3
setnames(chk, "sp", "sp_name")
chk_cont <- iso_grp2[chk[, .(sp_name, iso3)], on = "iso3"]

sp_nat_eu <- chk_cont[!is.na(continent), .(n_nat_ctry = uniqueN(iso3)), by = sp_name]
# Reduce checklist names to the binomial, the form used in cov_eu, before joining.
sp_nat_eu[, sp_name := sub("^([A-Z][a-zA-Z-]+ [a-z][a-zA-Z-]+).*$", "\\1", sp_name)]
sp_nat_eu <- sp_nat_eu[, .(n_nat_ctry = max(n_nat_ctry)), by = sp_name]
cat(sprintf("  Checklist country richness computed: %d species\n", nrow(sp_nat_eu)))

cov_eu <- sp_nat_eu[cov_eu, on = "sp_name"]
run_log$n_nat_ctry_species_matched <- sum(!is.na(cov_eu$n_nat_ctry))


# ══════════════════════════════════════════════════════════════════════════════
# 9 — ASSEMBLE MODEL DATASET, COMPLETE-CASE FILTER
# ══════════════════════════════════════════════════════════════════════════════
log_step("9 - Assemble model dataset")

fam_lookup <- unique(taxo_enriched[taxonomic_status == "accepted",
                                   .(sp_name = canonical, family, subfamily, tribe, genus)])

mdat_fd <- sp_nrec_eu[, .(sp_name, n_rec_eu, grank_eu)]
mdat_fd <- glmm_traits[mdat_fd, on = "sp_name"]
mdat_fd <- cov_eu[mdat_fd, on = "sp_name"]
mdat_fd <- fam_lookup[mdat_fd, on = "sp_name"]

mdat_fd_cc <- mdat_fd[n_rec_eu >= 1 & !is.na(family) & !is.na(dist_road_med) & !is.na(lat_median) &
                        !is.na(aoo_cells) & !is.na(eoo_km2) & !is.na(pop_dens_med) &
                        !is.na(n_nat_ctry) & !is.na(Sociality) &
                        !is.na(Larval_diet_breadth) & !is.na(voltinism_max) & !is.na(nesting_dom)]
cat(sprintf("  GLMM dataset: %d / %d species (complete cases)\n", nrow(mdat_fd_cc), nrow(mdat_fd)))
run_log$n_species_model_input <- nrow(mdat_fd_cc)
run_log$n_species_full_pool   <- nrow(mdat_fd)


# ══════════════════════════════════════════════════════════════════════════════
# 9a — SKEWNESS CHECK AND LOG-TRANSFORMATION DECISIONS, ALL CONTINUOUS PREDICTORS
# Covers every continuous predictor used anywhere in either model (trait
# and geographic/temporal/accessibility), so the decision is made once,
# consistently, before any PCA construction.
# ══════════════════════════════════════════════════════════════════════════════
log_step("9a - Skewness check and log-transformation decisions")

skew <- function(x) {
  x <- x[!is.na(x)]
  m <- mean(x); s <- sd(x)
  mean((x - m)^3) / s^3
}

candidate_vars_eu <- c("ITD_F_mm", "Tongue_F_mm", "n_flight_seasons",
                       "aoo_cells", "eoo_km2", "lat_range", "lat_median", "n_nat_ctry",
                       "dist_road_med", "pop_dens_med", "yrs_in_data", "yrs_since_last", "regularity")

skew_check_eu <- data.table(
  variable = candidate_vars_eu,
  skew_raw = sapply(candidate_vars_eu, function(v) round(skew(mdat_fd_cc[[v]]), 2))
)
skew_check_eu[, log_transform := skew_raw > 1]
setorder(skew_check_eu, -skew_raw)
cat("\n-- Skewness of candidate continuous predictors (European subset) --\n")
print(skew_check_eu)
run_log$skewness_check_eu <- skew_check_eu

LOG_VARS_EU <- skew_check_eu[log_transform == TRUE, variable]
cat(sprintf("  Log1p-transformed before scaling: %s\n", paste(LOG_VARS_EU, collapse = ", ")))
run_log$log_vars_eu_used <- LOG_VARS_EU


# ══════════════════════════════════════════════════════════════════════════════
# 9b — STANDARDISATION
# ══════════════════════════════════════════════════════════════════════════════
log_step("9b - Standardisation")

scale_vars_fd <- candidate_vars_eu
scale_params_fd <- setNames(lapply(scale_vars_fd, function(v) {
  src <- if (v %in% LOG_VARS_EU) log1p(mdat_fd_cc[[v]]) else mdat_fd_cc[[v]]
  list(mn = mean(src, na.rm = TRUE), sd = sd(src, na.rm = TRUE), log = v %in% LOG_VARS_EU)
}), scale_vars_fd)
for (v in scale_vars_fd) {
  src <- if (v %in% LOG_VARS_EU) log1p(mdat_fd_cc[[v]]) else mdat_fd_cc[[v]]
  mdat_fd_cc[[paste0(v, "_z")]] <- (src - scale_params_fd[[v]]$mn) / scale_params_fd[[v]]$sd
}

# Single-year species take 0 for regularity. Their own term (one_yr) absorbs this
# value, so they do not inform the effect of regularity. The mean and SD used
# above come from species recorded in at least two years
mdat_fd_cc$regularity_z[mdat_fd_cc$one_yr == 1L] <- 0
cat(sprintf("  Species recorded in a single year: %d of %d\n", sum(mdat_fd_cc$one_yr), nrow(mdat_fd_cc)))
run_log$n_single_year_species <- sum(mdat_fd_cc$one_yr)


# ══════════════════════════════════════════════════════════════════════════════
# 9c — STAGED, THEME-CONSTRAINED COLLINEARITY RESOLUTION
#
# PCA merging is only ever applied WITHIN a single a priori concept group
# (body size: ITD + tongue length; geographic range: AOO + EOO + lat
# range) -- never across groups -- because a composite axis mixing
# unrelated concepts is not interpretable (Dormann et al. 2013). Each
# merge is justified in two steps: (i) a pairwise correlation check,
# printed before any PCA is built, confirming the group's variables are
# genuinely correlated and not just conceptually related; (ii) a VIF
# check on the resulting axis, in its full model context. A high VIF is then
# resolved in stage 3 by dropping the most correlated candidate term.
#
# Checklist country richness and the temporal sampling-history trio are
# resolved afterwards, tested against the now-fixed size/range axes.
# They may only merge with a same-theme partner (temporal-temporal);
# where a variable is collinear with the fixed context but has no
# same-theme partner, it is dropped (Zuur et al. 2010 sequential VIF
# elimination), never folded cross-theme into size_pc1 or rng_pc1.
# ══════════════════════════════════════════════════════════════════════════════
log_step("9c - Staged, theme-constrained collinearity resolution")

make_pca_axis <- function(data, vars, axis_name) {
  # Empirical justification for merging this group via PCA: report the
  # pairwise correlation structure before building the axis.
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

# Context shared by stages 1-2: independent standalones, n_nat_ctry_z
# included as neutral context here (not yet a merge candidate).
context_indep <- c("lat_median_z", "n_nat_ctry_z", "dist_road_med_z",
                   "pop_dens_med_z", "n_flight_seasons_z")

# ── Stage 1: body size (ITD + tongue length), within-theme only ─────────────
size_built <- make_pca_axis(mdat_fd_cc, c("ITD_F_mm_z", "Tongue_F_mm_z"), "size_pc1")
mdat_fd_cc <- size_built$data
size_pca   <- size_built$pca

vif_size <- car::vif(lm(as.formula(paste("log(n_rec_eu + 1) ~",
                                         paste(c(context_indep, "size_pc1"), collapse = " + "))), data = mdat_fd_cc))
cat("\n-- Stage 1: body size PCA, VIF check --\n"); print(round(vif_size, 2))
stopifnot(all(vif_size < 5))

# ── Stage 2: geographic range (AOO + EOO + lat range), within-theme only ────
rng_built <- make_pca_axis(mdat_fd_cc, c("aoo_cells_z", "eoo_km2_z", "lat_range_z"), "rng_pc1")
mdat_fd_cc <- rng_built$data
rng_pca    <- rng_built$pca

vif_rng <- car::vif(lm(as.formula(paste("log(n_rec_eu + 1) ~",
                                        paste(c(context_indep, "size_pc1", "rng_pc1"), collapse = " + "))), data = mdat_fd_cc))
cat("\n-- Stage 2: geographic-range PCA, VIF check --\n"); print(round(vif_rng, 2))
# A VIF of 5 or more here is not an error: stage 3 below removes the candidate that causes it.
if (any(vif_rng >= 5)) cat("  Some VIF >= 5: stage 3 resolves it by dropping the most correlated candidate.\n")

# ── Stage 3: sequential VIF elimination on all remaining candidates ────────
# n_nat_ctry_z, and the temporal trio, are tested for collinearity against
# the now-fixed size_pc1 + rng_pc1 context and dropped (never merged) if
# VIF >= 5 -- same treatment as the global model.
# ── Stage 3: sequential VIF elimination, candidates only (fixed terms
# -- the two PCA axes and the rest of the context -- are never dropped;
# if one of them inflates VIF, the most correlated candidate is dropped
# instead) ──────────────────────────────────────────────────────────────
fixed_context <- c("lat_median_z", "dist_road_med_z", "pop_dens_med_z",
                   "n_flight_seasons_z", "size_pc1", "rng_pc1")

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

candidates_eu <- c("n_nat_ctry_z", "yrs_in_data_z", "regularity_z", "yrs_since_last_z")
vif_resolved_eu <- drop_high_vif(mdat_fd_cc, fixed_context, candidates_eu, "log(n_rec_eu + 1)")
final_terms <- vif_resolved_eu$terms

# Indicator of single-year species: in the models whenever regularity is
reg_flag <- if ("regularity_z" %in% final_terms && any(mdat_fd_cc$one_yr == 1L)) "one_yr"

cat(sprintf("\n  Final resolved term set: %s\n", paste(final_terms, collapse = ", ")))
cat("\n-- Final VIF, resolved predictor set (Europe) --\n"); print(round(vif_resolved_eu$vif_final, 2))
if (length(vif_resolved_eu$dropped) > 0) {
  cat(sprintf("  Dropped for collinearity: %s\n", paste(vif_resolved_eu$dropped, collapse = ", ")))
}


run_log$collinearity_resolution_eu <- list(
  size_pc1_vars    = c("ITD_F_mm_z", "Tongue_F_mm_z"),
  size_pc1_pct_var = size_built$pct_var,
  rng_pc1_vars     = c("aoo_cells_z", "eoo_km2_z", "lat_range_z"),
  rng_pc1_pct_var  = rng_built$pct_var,
  dropped_vars     = vif_resolved_eu$dropped,
  final_terms      = final_terms,
  vif_final        = round(vif_resolved_eu$vif_final, 2)
)


# ══════════════════════════════════════════════════════════════════════════════
# 9d — DOMAIN CLASSIFICATION AND LABELLING OF FINAL TERMS (trait vs geo)
# Axes are named explicitly and deterministically in 9c, so domain
# assignment and figure labels are read directly off that naming
# convention rather than re-derived by auto-detection.
# ══════════════════════════════════════════════════════════════════════════════
log_step("9d - Domain classification and labelling of final terms")

trait_terms_set <- c("size_pc1", "n_flight_seasons_z")
trait_continuous_terms <- final_terms[final_terms %in% trait_terms_set]
geo_continuous_terms   <- setdiff(final_terms, trait_terms_set)

VAR_LABS["size_pc1"]    <- "Body Size (PC1)"
VAR_LABS["size_pc1_sq"] <- "Body Size (PC1)\u00b2"
VAR_LABS["rng_pc1"]     <- "Geographic Range (PC1)"
VAR_LABS["rng_pc1_sq"]  <- "Geographic Range (PC1)\u00b2"

cat(sprintf("  Trait-domain terms: %s\n", paste(trait_continuous_terms, collapse = ", ")))
cat(sprintf("  Geo-domain terms:   %s\n", paste(geo_continuous_terms, collapse = ", ")))
run_log$trait_continuous_terms_eu <- trait_continuous_terms
run_log$geo_continuous_terms_eu   <- geo_continuous_terms



# ══════════════════════════════════════════════════════════════════════════════
# 10 — COLLINEARITY DIAGNOSTICS, FULL PREDICTOR SET
# ══════════════════════════════════════════════════════════════════════════════
log_step("10 - Collinearity diagnostics, full predictor set")

cor_full_check <- cor(mdat_fd_cc[, ..final_terms], use = "complete.obs", method = "spearman")
cat("\n-- Spearman r, full model predictor set (Europe) --\n")
print(round(cor_full_check, 2))
run_log$collinearity_check_eu <- cor_full_check



# ══════════════════════════════════════════════════════════════════════════════
# 11 — SYSTEMATIC QUADRATIC TERM SCREENING (both models)
# ══════════════════════════════════════════════════════════════════════════════
log_step("11 - Systematic quadratic term screening")

# ERROR STRUCTURE
# Only species with at least one record are modelled, so the response can never be
# zero: a zero-truncated negative binomial is used. Its dispersion is estimated
# separately for each family, because the spread of record numbers differs among
# families. The same structure is used for every fit of this script.
stopifnot(min(mdat_fd_cc$n_rec_eu) >= 1)   # a truncated model is only valid without zeros

full_linear_terms <- paste(c("Sociality", "Larval_diet_breadth", "Buzz_pollinator",
                             "voltinism_max", "nesting_dom", final_terms, reg_flag),
                           collapse = " + ")
traits_linear_terms <- paste(c("Sociality", "Larval_diet_breadth", "Buzz_pollinator",
                               "voltinism_max", "nesting_dom", trait_continuous_terms),
                             collapse = " + ")

m_traits_base <- glmmTMB(
  as.formula(paste("n_rec_eu ~", traits_linear_terms, "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
m_full_base <- glmmTMB(
  as.formula(paste("n_rec_eu ~", full_linear_terms, "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)

continuous_traits <- trait_continuous_terms
continuous_full    <- final_terms
for (v in unique(c(continuous_traits, continuous_full))) mdat_fd_cc[[paste0(v, "_sq")]] <- mdat_fd_cc[[v]]^2

screen_quad <- function(base_model, preds) {
  rbindlist(lapply(preds, function(v) {
    sq_term <- paste0(v, "_sq")
    f_expanded <- update(formula(base_model), as.formula(paste(". ~ . +", sq_term)))
    m_expanded <- tryCatch(
      glmmTMB(f_expanded, data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE),
      error = function(e) NULL
    )
    if (is.null(m_expanded)) return(data.table(predictor = v, delta_aic = NA_real_))
    data.table(predictor = v, delta_aic = AIC(base_model) - AIC(m_expanded))
  }))
}

quad_screen_traits <- screen_quad(m_traits_base, continuous_traits)
setorder(quad_screen_traits, -delta_aic)
cat("\n-- Quadratic screening: traits-only model --\n"); print(quad_screen_traits)
QUAD_TERMS_TRAITS <- quad_screen_traits[delta_aic > 5, predictor]
cat(sprintf("  Retained (Delta AIC > 5): %s\n", paste(QUAD_TERMS_TRAITS, collapse = ", ")))

quad_screen_full <- screen_quad(m_full_base, continuous_full)
setorder(quad_screen_full, -delta_aic)
cat("\n-- Quadratic screening: full model --\n"); print(quad_screen_full)
QUAD_TERMS_FULL <- quad_screen_full[delta_aic > 5, predictor]
cat(sprintf("  Retained (Delta AIC > 5): %s\n", paste(QUAD_TERMS_FULL, collapse = ", ")))

run_log$quad_screen_traits <- quad_screen_traits
run_log$quad_screen_full   <- quad_screen_full
run_log$quad_terms_traits_retained <- QUAD_TERMS_TRAITS
run_log$quad_terms_full_retained   <- QUAD_TERMS_FULL


# ══════════════════════════════════════════════════════════════════════════════
# 12 — BASE FULL MODELS WITH QUADRATIC TERMS, VIF, drop1
# ══════════════════════════════════════════════════════════════════════════════
log_step("12 - Base models with quadratics, VIF, drop1")

quad_add_traits <- if (length(QUAD_TERMS_TRAITS) > 0) paste(paste0(QUAD_TERMS_TRAITS, "_sq"), collapse = " + ") else ""
quad_add_full   <- if (length(QUAD_TERMS_FULL) > 0)   paste(paste0(QUAD_TERMS_FULL, "_sq"), collapse = " + ")   else ""

m_traits_full <- glmmTMB(
  as.formula(paste("n_rec_eu ~", traits_linear_terms,
                   if (nzchar(quad_add_traits)) paste("+", quad_add_traits) else "",
                   "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
m_full_full <- glmmTMB(
  as.formula(paste("n_rec_eu ~", full_linear_terms,
                   if (nzchar(quad_add_full)) paste("+", quad_add_full) else "",
                   "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
cat(sprintf("  AIC traits: linear = %.1f | with quadratics = %.1f\n", AIC(m_traits_base), AIC(m_traits_full)))
cat(sprintf("  AIC full:   linear = %.1f | with quadratics = %.1f\n", AIC(m_full_base), AIC(m_full_full)))

lm_vif_traits <- lm(
  as.formula(paste("log(n_rec_eu + 1) ~", traits_linear_terms,
                   if (nzchar(quad_add_traits)) paste("+", quad_add_traits) else "")),
  data = mdat_fd_cc
)
lm_vif_full <- lm(
  as.formula(paste("log(n_rec_eu + 1) ~", full_linear_terms,
                   if (nzchar(quad_add_full)) paste("+", quad_add_full) else "")),
  data = mdat_fd_cc
)
cat("\n-- VIF: traits-only model --\n"); print(round(car::vif(lm_vif_traits), 2))
cat("\n-- VIF: full model --\n")
cat("  NOTE: elevated VIF between a quadratic term and its own linear\n",
    "  counterpart is structural polynomial collinearity, not a genuine\n",
    "  multicollinearity problem.\n")
print(round(car::vif(lm_vif_full), 2))
run_log$vif_traits <- round(car::vif(lm_vif_traits), 2)
run_log$vif_full    <- round(car::vif(lm_vif_full), 2)

drop1_traits <- drop1(m_traits_full, test = "Chisq")
drop1_full   <- drop1(m_full_full, test = "Chisq")
cat("\n-- drop1: traits-only model --\n"); print(drop1_traits)
cat("\n-- drop1: full model --\n"); print(drop1_full)
run_log$drop1_traits <- as.data.frame(drop1_traits)
run_log$drop1_full   <- as.data.frame(drop1_full)


# ══════════════════════════════════════════════════════════════════════════════
# 13 — FINAL MODELS
# Built from the drop1 output above (no dredge). The rule is the same for both models:
#   - a term is kept when its drop1 p-value is below 0.05;
#   - a linear term is also kept when its own squared term is kept.
# Both models use the same error structure and random effect, so that
# any difference between their diagnostics comes from the predictors and not from the fitting.
# ══════════════════════════════════════════════════════════════════════════════
log_step("13 - Final models (from drop1)")

keep_terms <- function(d1) {
  tt <- rownames(d1)[rownames(d1) != "<none>"]
  p  <- setNames(d1[tt, "Pr(>Chi)"], tt)
  ok <- tt[!is.na(p) & p < 0.05]
  ok <- union(ok, sub("_sq$", "", ok[grepl("_sq$", ok)]))
  # one_yr stays if, and only if, regularity stays
  ok <- setdiff(ok, "one_yr")
  if (any(c("regularity_z", "regularity_z_sq") %in% ok)) ok <- c(ok, "one_yr")
  tt[tt %in% ok]
}
dropped_txt <- function(d1, kept) {
  tt   <- rownames(d1)[rownames(d1) != "<none>"]
  gone <- setdiff(tt, kept)
  if (length(gone) == 0) "none" else paste(sprintf("%s (p = %.3f)", gone, d1[gone, "Pr(>Chi)"]), collapse = ", ")
}

final_terms_traits <- keep_terms(drop1_traits)
final_terms_full   <- keep_terms(drop1_full)
cat(sprintf("  Traits-only model, dropped terms: %s\n", dropped_txt(drop1_traits, final_terms_traits)))
cat(sprintf("  Full model, dropped terms: %s\n",        dropped_txt(drop1_full,   final_terms_full)))

m_traits_final <- glmmTMB(
  as.formula(paste("n_rec_eu ~", paste(final_terms_traits, collapse = " + "), "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
m_full_final <- glmmTMB(
  as.formula(paste("n_rec_eu ~", paste(final_terms_full, collapse = " + "), "+ (1 | family)")),
  data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE
)
print(summary(m_traits_final))
print(summary(m_full_final))

run_log$final_terms_traits <- final_terms_traits
run_log$final_terms_full   <- final_terms_full
run_log$model_selection_note <- paste0(
  "Terms with drop1 p >= 0.05 are dropped (a linear term stays when its squared term stays). ",
  "Traits-only model, dropped: ", dropped_txt(drop1_traits, final_terms_traits), ". ",
  "Full model, dropped: ", dropped_txt(drop1_full, final_terms_full), ".")


# ══════════════════════════════════════════════════════════════════════════════
# 14 — GLMM DIAGNOSTICS (DHARMa, Spearman rho)
# ══════════════════════════════════════════════════════════════════════════════
log_step("14 - GLMM diagnostics")

sim_traits <- simulateResiduals(m_traits_final, n = 1000, plot = FALSE)
sim_full   <- simulateResiduals(m_full_final,   n = 1000, plot = FALSE)
cat("\n-- DHARMa: traits-only model --\n")
print(testUniformity(sim_traits, plot = FALSE)); print(testDispersion(sim_traits, plot = FALSE))
cat("\n-- DHARMa: full model --\n")
print(testUniformity(sim_full, plot = FALSE)); print(testDispersion(sim_full, plot = FALSE))

# The traits-only model leaves out all geographic variables on purpose. The test below checks whether
# its residuals follow the geographic axis (rng_pc1), which would explain a poor uniformity fit.
resid_vs_rng_test <- cor.test(residuals(sim_traits),
                              mdat_fd_cc$rng_pc1, method = "spearman")
cat(sprintf("\n  Traits-only residuals vs omitted rng_pc1: rho=%.3f, p=%s\n",
            resid_vs_rng_test$estimate,
            ifelse(resid_vs_rng_test$p.value < 0.001, "<0.001", sprintf("%.3f", resid_vs_rng_test$p.value))))
ks_tr <- testUniformity(sim_traits, plot = FALSE)
run_log$dharma_traits_uniformity_note <- sprintf(
  paste("Traits-only model, DHARMa uniformity: KS D = %.3f, p = %.3g. Residuals versus the geographic axis",
        "left out by design (rng_pc1): Spearman rho = %.3f, p = %.3g."),
  unname(ks_tr$statistic), ks_tr$p.value, unname(resid_vs_rng_test$estimate), resid_vs_rng_test$p.value)
run_log$resid_vs_rng_rho <- unname(resid_vs_rng_test$estimate)

# Fit is described by the Spearman correlation between observed and predicted records
stopifnot(m_traits_final$sdr$pdHess, m_full_final$sdr$pdHess)   # both models must have converged
rho_traits <- cor(mdat_fd_cc$n_rec_eu, predict(m_traits_final, type = "response"), method = "spearman")
rho_full    <- cor(mdat_fd_cc$n_rec_eu, predict(m_full_final, type = "response"), method = "spearman")
cat(sprintf("  Spearman rho (traits-only): %.3f\n", rho_traits))
cat(sprintf("  Spearman rho (full): %.3f\n", rho_full))

lm_vif_traits_final <- lm(
  as.formula(paste("log(n_rec_eu + 1) ~", paste(final_terms_traits, collapse = " + "))),
  data = mdat_fd_cc
)
lm_vif_full_final <- lm(
  as.formula(paste("log(n_rec_eu + 1) ~", paste(final_terms_full, collapse = " + "))),
  data = mdat_fd_cc
)
cat("\n-- VIF: final traits-only model --\n"); print(round(car::vif(lm_vif_traits_final), 2))
cat("\n-- VIF: final full model --\n"); print(round(car::vif(lm_vif_full_final), 2))
run_log$vif_traits_final <- round(car::vif(lm_vif_traits_final), 2)
run_log$vif_full_final    <- round(car::vif(lm_vif_full_final), 2)

run_log$dharma_traits_ks     <- unname(testUniformity(sim_traits, plot = FALSE)$statistic)
run_log$dharma_traits_ks_p   <- testUniformity(sim_traits, plot = FALSE)$p.value
run_log$dharma_traits_disp   <- unname(testDispersion(sim_traits, plot = FALSE)$statistic)
run_log$dharma_traits_disp_p <- testDispersion(sim_traits, plot = FALSE)$p.value
run_log$dharma_full_ks       <- unname(testUniformity(sim_full, plot = FALSE)$statistic)
run_log$dharma_full_ks_p     <- testUniformity(sim_full, plot = FALSE)$p.value
run_log$dharma_full_disp     <- unname(testDispersion(sim_full, plot = FALSE)$statistic)
run_log$dharma_full_disp_p   <- testDispersion(sim_full, plot = FALSE)$p.value
run_log$rho_traits <- rho_traits
run_log$rho_full    <- rho_full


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

fam_eu   <- factor(mdat_fd_cc$family)
diag_tab <- rbind(diag_row("europe_traits", m_traits_final, sim_traits, fam_eu, rho_traits),
                  diag_row("europe_full",   m_full_final,   sim_full,   fam_eu, rho_full))
print(diag_tab)
run_log$diagnostics <- diag_tab
save_diag(sim_traits, fam_eu, "Europe_residual_diagnostics_traits")
save_diag(sim_full,   fam_eu, "Europe_residual_diagnostics_full")

disp_tab <- rbind(disp_by_family("europe_traits", m_traits_final, mdat_fd_cc),
                  disp_by_family("europe_full",   m_full_final,   mdat_fd_cc))
print(disp_tab)
run_log$dispersion_by_family <- disp_tab


# ══════════════════════════════════════════════════════════════════════════════
# 14b — SENSITIVITY ANALYSIS: EXCLUDING APIS MELLIFERA
# Applied to m_full_final only (the model comparable to the global one);
# not meaningful for the traits-only model, which excludes geography by
# design.
# ══════════════════════════════════════════════════════════════════════════════
log_step("14b - Sensitivity analysis (excluding Apis mellifera)")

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

sens_eu <- run_sensitivity_excl(m_full_final, mdat_fd_cc, APIS_MELL_PATTERN, sp_col = "sp_name")
cat("\n-- Sensitivity analysis: coefficient comparison, with vs without A. mellifera --\n")
print(sens_eu$comparison)
cat(sprintf("  Coefficient agreement (Pearson r): %.3f | sign flips: %d | significance flips: %d\n",
            sens_eu$r_agreement, sens_eu$n_sign_flip, sens_eu$n_sig_flip))


run_log$sensitivity_no_apis <- sens_eu


# ══════════════════════════════════════════════════════════════════════════════
# 14c — SENSITIVITY ANALYSIS: PREDICTORS BUILT FROM THE RECORDS THEMSELVES
# Geographic range and sampling history are computed from the same records that are counted in the
# response, so a better sampled species tends to look more widespread and older. The full model is
# refitted (1) without geographic range and (2) without geographic range and sampling history, to see
# how much of the fit, and of the other effects, depends on these predictors.
# ══════════════════════════════════════════════════════════════════════════════
log_step("14c - Sensitivity analysis (record-derived predictors)")

rng_t  <- c("rng_pc1", "rng_pc1_sq")
hist_t <- paste0(c("yrs_in_data_z", "yrs_since_last_z", "regularity_z"),
                 rep(c("", "_sq"), each = 3))
hist_t <- c(hist_t, "one_yr")

# The three sets of predictors compared (same species, same response, same random effect)
sets <- list(final         = final_terms_full,
             no_range      = setdiff(final_terms_full, rng_t),
             no_range_hist = setdiff(final_terms_full, c(rng_t, hist_t)))

mods <- lapply(sets, function(tt)
  glmmTMB(reformulate(c(tt, "(1 | family)"), response = "n_rec_eu"),
          data = mdat_fd_cc, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE))

# Fit of each model (converged = FALSE would mean the estimates cannot be trusted).
# rho = Spearman correlation between observed and predicted numbers of records.
rec_fit <- do.call(rbind, lapply(names(mods), function(nm) {
  m <- mods[[nm]]
  data.frame(model = nm, n_terms = length(sets[[nm]]), converged = m$sdr$pdHess, AIC = AIC(m),
             rho = cor(mdat_fd_cc$n_rec_eu, predict(m, type = "response"), method = "spearman"))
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
if ("one_yr" %in% final_terms_full) {
  d_2yr <- mdat_fd_cc[mdat_fd_cc$one_yr == 0L, ]
  m_2yr <- glmmTMB(reformulate(c(setdiff(final_terms_full, "one_yr"), "(1 | family)"), response = "n_rec_eu"),
                   data = d_2yr, family = truncated_nbinom2(link = "log"), dispformula = ~ family, REML = FALSE)
  stopifnot(m_2yr$sdr$pdHess)
  cf_all <- summary(m_full_final)$coefficients$cond
  cf_2yr <- summary(m_2yr)$coefficients$cond
  tm     <- rownames(cf_2yr)
  two_yr <- data.frame(term = tm,
                       est_final = cf_all[tm, 1], p_final = cf_all[tm, 4],
                       est_two_yrs = cf_2yr[, 1], p_two_yrs = cf_2yr[, 4],
                       sign_flip = sign(cf_all[tm, 1]) != sign(cf_2yr[, 1]),
                       sig_flip  = (cf_all[tm, 4] < 0.05) != (cf_2yr[, 4] < 0.05),
                       n_sp_final = nrow(mdat_fd_cc), n_sp_two_yrs = nrow(d_2yr), row.names = NULL)
  cat("\n-- Full European model: species recorded in at least two years --\n"); print(two_yr)
  run_log$sensitivity_two_years <- two_yr
}


# 15. Coefficient tables ---------------------------------------------------------
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

make_coef_table <- function(m) {
  cd <- setDT(broom.mixed::tidy(m, conf.int = TRUE, effects = "fixed", component = "cond"))
  cd[, term  := sub("^cond\\((.*)\\)$", "\\1", term)]
  cd[, sig   := fcase(p.value < 0.001, "***", p.value < 0.01, "**",
                      p.value < 0.05, "*", p.value < 0.1, ".", default = "ns")]
  cd[, label := lab_lookup(term)]
  cd
}
coef_traits <- make_coef_table(m_traits_final)
coef_full   <- make_coef_table(m_full_final)
run_log$coef_table_traits <- coef_traits
run_log$coef_table_full   <- coef_full

# ══════════════════════════════════════════════════════════════════════════════
# 16. Table of all species 
# All trait-complete species, with their predictors and traits.
# ══════════════════════════════════════════════════════════════════════════════
log_step("16 - Full species reference table (all European species)")

species_full <- copy(mdat_fd)   # all trait-complete species, before complete-case filtering
species_full <- fam_lookup[species_full, on = "sp_name"]
setorder(species_full, grank_eu)

species_out <- species_full[, .(
  grank_eu, sp_name, family, subfamily, tribe, genus,
  n_rec_eu, n_yrs, yr_first, yr_last, yrs_in_data, yrs_since_last, regularity,
  aoo_cells, eoo_km2, lat_median, lat_range,
  dist_road_med, pop_dens_med, n_nat_ctry,
  Sociality, Larval_diet_breadth, ITD_F_mm, Tongue_F_mm, Buzz_pollinator,
  voltinism_max, n_flight_seasons, nesting_dom
)]
setnames(species_out, c(
  "Rank (Europe)", "Species", "Family", "Subfamily", "Tribe", "Genus",
  "N European records", "N years observed", "First year", "Last year",
  "Years since first record", "Years since last record", "Temporal regularity",
  "AOO (N 10km cells)", "EOO (km2)", "Median latitude", "Latitudinal range (deg)",
  "Median distance to road (km)", "Median population density",
  "Checklist country richness",
  "Sociality", "Larval diet breadth", "Inter-tegular distance (mm)", "Tongue length (mm)",
  "Buzz pollinator", "Max voltinism", "N flight seasons", "Dominant nesting behaviour"
))

run_log$species_full_table_n <- nrow(species_out)


run_log$species_table <- species_out

# 17. Saving -----------------------------------------------------------------------
# Trait pool of all species with all traits (also used by the functional-space script)
fd_traits_full <- copy(mdat_fd)
saveRDS(
  list(m_traits_final = m_traits_final, m_full_final = m_full_final,
       coef_traits = coef_traits, coef_full = coef_full,
       rho_traits = rho_traits, rho_full = rho_full,
       mdat_fd_cc = mdat_fd_cc, scale_params_fd = scale_params_fd,
       pca_geo_fd = rng_pca, pca_size = size_pca,
       quad_screen_traits = quad_screen_traits, quad_screen_full = quad_screen_full,
       drop1_traits = drop1_traits, drop1_full = drop1_full,
       final_terms_traits = final_terms_traits, final_terms_full = final_terms_full,
       sens_eu = sens_eu, fd_traits_full = fd_traits_full, run_log = run_log),
  file.path(CACHE_DIR, "europe_model.rds")
)
log_step("Done: model saved in the cache folder")
