###############################################################################
# 20 - Do the most-recorded European bees occupy a smaller part of the trait space?
# Goal:    Build the trait space (Gower distance and PCoA, mFD), compare the Top 10 / 25 / 50
#          species with all species, and test each group against random sets of the same
#          number of species. The results are saved; the figure is drawn by script 28.
#          The number of axes is the one with the lowest mean absolute deviation (mad) from the
#          Gower distances (Maire et al. 2015). Gower distance is not Euclidean here, so
#          percentages of variance per axis are not reported. The groups are nested (Top 10
#          within Top 25 within Top 50). A small group always has a smaller hull than the whole
#          pool: only the comparison with random groups of the same size shows whether the
#          dominant species are functionally clustered.
# Input:   <CACHE_DIR>/europe_model.rds (script 19)
# Output:  <CACHE_DIR>/functional_space.rds
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({library(data.table); library(mFD)})

RANK_THRESH <- c(10, 25, 50)                              # nested dominance thresholds
TIER_LABELS <- c(paste0("Top ", RANK_THRESH), "All species")
N_NULL      <- 999L                                        # random sets per group size
SEED        <- 2026L
tier_col <- c("Top 10" = "#5F1415", "Top 25" = "#CB6F70", "Top 50" = "#D3897E", "All species" = "grey75")
run_log <- list()

# ══════════════════════════════════════════════════════════════════════════
# 1 — LOAD FULL TRAIT POOL, DEFINE NESTED RANK BANDS
# ══════════════════════════════════════════════════════════════════════════
log_step("1 - Load trait pool, define nested rank bands")

fd_pool <- readRDS(need(file.path(CACHE_DIR, "europe_model.rds"), "19_Europe_Trait_Model.R"))$fd_traits_full
setDT(fd_pool)

# Mutually exclusive band per species (drives point colour). Nested hulls
# (section 3) are built separately via cumulative grank_eu filters.
fd_pool[, rank_band := cut(grank_eu, breaks = c(-Inf, RANK_THRESH, Inf),
                           labels = TIER_LABELS, right = TRUE)]

cat("\n-- Species per exclusive rank band --\n")
print(fd_pool[, .N, by = rank_band][order(rank_band)])
cat("\n-- Cumulative species count per nested threshold (used by hulls) --\n")
for (th in RANK_THRESH) cat(sprintf("  Top %-3d : %d species\n", th, sum(fd_pool$grank_eu <= th)))
cat(sprintf("  All     : %d species\n", nrow(fd_pool)))

run_log$n_pool_total <- nrow(fd_pool)
run_log$n_by_band    <- fd_pool[, .N, by = rank_band][order(rank_band)]


# ══════════════════════════════════════════════════════════════════════════
# 2 — GOWER DISTANCE + PCoA QUALITY ASSESSMENT (mFD)
# ══════════════════════════════════════════════════════════════════════════
log_step("2 - Gower distance + PCoA quality (mFD)")

# The eight traits of the trait models. Row names = species names, as mFD requires.
tr_vars <- c("Sociality", "Larval_diet_breadth", "ITD_F_mm", "Tongue_F_mm",
             "Buzz_pollinator", "voltinism_max", "n_flight_seasons", "nesting_dom")

sp_tr <- as.data.frame(fd_pool[, ..tr_vars])
rownames(sp_tr) <- fd_pool$sp_name

sp_tr$Sociality           <- factor(sp_tr$Sociality)
sp_tr$Larval_diet_breadth <- factor(sp_tr$Larval_diet_breadth)
sp_tr$Buzz_pollinator     <- factor(sp_tr$Buzz_pollinator, levels = c(0, 1), labels = c("no", "yes"))
sp_tr$voltinism_max       <- factor(sp_tr$voltinism_max, levels = c("1", "2", ">2"), ordered = TRUE)
sp_tr$nesting_dom         <- factor(sp_tr$nesting_dom)

tr_cat <- data.frame(
  trait_name = tr_vars,
  trait_type = c("N", "N", "Q", "Q", "N", "O", "Q", "N"),   # N=nominal, O=ordinal, Q=quantitative
  stringsAsFactors = FALSE
)

gow_dist <- mFD::funct.dist(
  sp_tr = sp_tr, tr_cat = tr_cat, metric = "gower", scale_euclid = "scale_center"
)
# The warning "distance = 0 between some species" is expected: some species share
# the same trait profile. They are kept as separate species.

fspace_qual <- mFD::quality.fspaces(
  sp_dist = gow_dist, maxdim_pcoa = 10,
  deviation_weighting = "absolute", fdist_scaling = FALSE, fdendro = NULL
)

qual_tbl <- setDT(copy(fspace_qual$"quality_fspaces"), keep.rownames = "space")
setorder(qual_tbl, mad)
cat("\n-- PCoA space quality (mean absolute deviation, ranked) --\n")
print(qual_tbl)

BEST_SPACE <- qual_tbl$space[1]
N_DIM      <- as.integer(sub("^pcoa_([0-9]+)d$", "\\1", BEST_SPACE))
cat(sprintf("  Best-quality space: %s (mad = %.4f)\n", BEST_SPACE, qual_tbl$mad[1]))

sp_coord <- fspace_qual$"details_fspaces"$"sp_pc_coord"[, seq_len(N_DIM)]

# Eigenvalue diagnostics, kept for the record (Methods/reviewer response)
# but NOT used for axis-label %-variance: the Gower matrix is non-Euclidean
# here, so both Relative_eig and Cailliez-corrected Rel_corr_eig are
# uninformative as variance metrics (they don't sum sensibly across axes).
# Space selection relies on mad only (see above), per Maire et al. 2015.
eig_tbl <- setDT(copy(fspace_qual$"details_fspaces"$"pc_eigenvalues"), keep.rownames = "axis")
eig_tbl[, axis := paste0("PC", .I)]
cat("\n-- Eigenvalue diagnostics (kept for the record, not used for plotting) --\n")
print(eig_tbl[seq_len(N_DIM), .(axis, Eigenvalues, Relative_eig, Rel_corr_eig)])

run_log$fspace_quality  <- qual_tbl
run_log$best_space_used <- BEST_SPACE
run_log$n_dim_used      <- N_DIM
run_log$eig_tbl         <- eig_tbl



# 3. Coordinates of the species in the trait space ----------------------------------
log_step("3 - Coordinates")
coord_dt <- as.data.table(sp_coord, keep.rownames = "sp_name")
coord_dt <- fd_pool[, .(sp_name, grank_eu, n_rec_eu, family, rank_band)][coord_dt, on = "sp_name"]
coord_dt[, pt_col := tier_col[as.character(rank_band)]]   # resolved hex, via aes(color = I(pt_col))


# ══════════════════════════════════════════════════════════════════════════
# 4 — CONVEX HULL AREA PER TIER (quantitative complement to the figure)
# ══════════════════════════════════════════════════════════════════════════
log_step("4 - Convex hull area per tier")

# Shoelace formula on the convex hull vertices, factored into one helper
# instead of repeated inline per tier.
hull_area <- function(dt, ax_x, ax_y) {
  calc_area <- function(d) {
    h <- d[chull(get(ax_x), get(ax_y))]
    abs(sum(h[[ax_x]] * shift(h[[ax_y]], -1, type = "cyclic") -
              shift(h[[ax_x]], -1, type = "cyclic") * h[[ax_y]])) / 2
  }
  rbindlist(c(
    lapply(RANK_THRESH, function(th) data.table(tier = paste0("Top ", th), area = calc_area(dt[grank_eu <= th]))),
    list(data.table(tier = "All species", area = calc_area(dt)))
  ))
}

hull_area_12 <- hull_area(coord_dt, "PC1", "PC2")
hull_area_13 <- if (N_DIM >= 3) hull_area(coord_dt, "PC1", "PC3") else NULL

cat("\n-- Convex hull area per tier (PC1-PC2) --\n"); print(hull_area_12)
if (!is.null(hull_area_13)) { cat("\n-- Convex hull area per tier (PC1-PC3) --\n"); print(hull_area_13) }

run_log$hull_area_12 <- hull_area_12
run_log$hull_area_13 <- hull_area_13


# ══════════════════════════════════════════════════════════════════════════
# 5 — NULL MODEL: IS THE HULL OF THE TOP SPECIES SMALLER THAN EXPECTED?
# For each group size k, N_NULL sets of k species are drawn at random (without
# replacement) from all species. The observed hull is compared with these sets:
#   ses       (observed - mean of random) / standard deviation of random
#   p_narrow  share of random sets with a hull as small or smaller (with +1)
#   p_wide    share of random sets with a hull as large or larger (with +1)
#   p         two-sided p-value
# The hull is measured on PC1-PC2, PC1-PC3 (areas) and on all retained axes
# together (volume), which is the most complete measure.
# ══════════════════════════════════════════════════════════════════════════
log_step("5 - Null model for hull size")

xy <- as.matrix(coord_dt[, paste0("PC", seq_len(N_DIM)), with = FALSE])
axes <- list("PC1-PC2" = c(1, 2))
if (N_DIM >= 3) axes <- c(axes, list("PC1-PC3" = c(1, 3)))
if (N_DIM >= 3) axes <- c(axes, setNames(list(seq_len(N_DIM)), paste0("All ", N_DIM, " axes")))

# Size of the convex hull (area in 2D, volume in 3D or more). A flat set of points has size 0.
hull_size <- function(m) tryCatch(geometry::convhulln(m, options = "FA")$vol, error = function(e) 0)

set.seed(SEED)
null_tbl <- rbindlist(lapply(RANK_THRESH, function(k) {
  top <- which(coord_dt$grank_eu <= k)
  rnd <- replicate(N_NULL, sample(nrow(xy), length(top)), simplify = FALSE)   # same draws for every set of axes
  rbindlist(lapply(names(axes), function(a) {
    obs <- hull_size(xy[top, axes[[a]]])
    sim <- vapply(rnd, function(i) hull_size(xy[i, axes[[a]]]), numeric(1))
    p_narrow <- (1 + sum(sim <= obs)) / (N_NULL + 1)
    p_wide   <- (1 + sum(sim >= obs)) / (N_NULL + 1)
    data.table(tier = paste0("Top ", k), n_sp = length(top), axes = a,
               obs = obs, null_mean = mean(sim), null_sd = sd(sim),
               pct_of_pool = 100 * obs / hull_size(xy[, axes[[a]]]),
               ses = (obs - mean(sim)) / sd(sim),
               p_narrow = p_narrow, p_wide = p_wide, p = min(1, 2 * min(p_narrow, p_wide)))
  }))
}))
cat("\n-- Observed hull size against random species sets --\n"); print(null_tbl)
run_log$null_tbl <- null_tbl
run_log$n_null   <- N_NULL



# 6. Saving ---------------------------------------------------------------------------
saveRDS(list(fd_pool = fd_pool, coord_dt = coord_dt, N_DIM = N_DIM, qual_tbl = qual_tbl,
             eig_tbl = eig_tbl, hull_area_12 = hull_area_12, hull_area_13 = hull_area_13,
             null_tbl = null_tbl, run_log = run_log),
        file.path(CACHE_DIR, "functional_space.rds"))
log_step("Done: results saved in the cache folder")
