###############################################################################
# 23 - Taxonomic patterns of the sampling
# Goal:    Describe how the records are spread over the taxonomy and test whether the most-
#          recorded species cluster in the taxonomy. Questions, in order:
#            Q1  number of years with records, by family
#            Q2  species and records per year, by family
#            Q3  share of the records held by the top 1 to 500 species, year by year (a), and
#                year-to-year similarity of the 50 most-recorded species (b)
#            Q4  share of the species and of the records, by genus
#            Q5  taxonomic tree of all species, with the 50 most-recorded highlighted
#            Q6  standardised effect size of the mean taxonomic distance (SES.MPD) of the
#                most-recorded species (slow: saved in the cache folder, computed once)
#          Then descriptive statistics of the species of the model and the table of all species.
#          Figures are written to <FIG_DIR>; tables are kept in <CACHE_DIR>/taxonomy.rds for the
#          final tables and the values report.
# Input:   <IN_DIR>/dominance_records.rds (script 14), <CACHE_DIR>/global_model.rds (script 18),
#          taxonomy of the reference set
# Output:  <FIG_DIR>/Tax_*.png/.pdf, <CACHE_DIR>/taxonomy.rds, <CACHE_DIR>/ses_mpd.rds
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({
  library(data.table); library(patchwork); library(scales); library(ape); library(ggtree)
  library(ggrepel); library(ggtext)
})

TOP_HL <- 50L                           # number of dominant species highlighted
RES <- list(); run_log <- list()        # tables and values kept for the final tables and the values report

# 2. Data ----------------------------------------------------------------------
# Records of the article, taxonomy and species of the global model
dt_yr <- as.data.table(readRDS(need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R")))
mdat_sc <- readRDS(need(file.path(CACHE_DIR, "global_model.rds"), "18_Global_Model.R"))$mdat_sc

taxo_raw  <- as.data.table(readRDS(file.path(REF_DIR, "tax.rds")))
tax_ranks <- c("family", "subfamily", "tribe", "subtribe", "genus", "subgenus")
pool <- taxo_raw[taxonomic_status == "accepted", c("validName", tax_ranks), with = FALSE]
setnames(pool, "validName", "sp_name")
pool <- unique(pool, by = "sp_name")

# Records and years of each species
sp_nrec <- dt_yr[, .(n_rec = .N), by = sp_name]
sp_time <- dt_yr[, .(yr_first = min(year_clean), yr_last = max(year_clean),
                     n_yrs = uniqueN(year_clean)), by = sp_name]

# ══════════════════════════════════════════════════════════════════════════════
# 3. Q1 to Q6 -------------------------------------------------------------------
# ══════════════════════════════════════════════════════════════════════════════
log_step("Taxonomic patterns")

# ── Per-species summaries ────────────────────────────────────────────
log_step("Per-species summaries")

tax_pool <- copy(pool)
tax_pool <- sp_nrec[tax_pool, on = "sp_name"]
tax_pool <- sp_time[tax_pool, on = "sp_name"]
tax_pool[is.na(n_rec), n_rec := 0L]
tax_pool[is.na(n_yrs), n_yrs := 0L]
tax_pool[, observed := n_rec > 0L]

# Classes of the number of distinct years with at least one record
samp_levels <- c("Not observed", "1 year only", "2-3 years", "4-10 years", ">10 years")
samp_pal <- c(">10 years" = "#001A3D", "4-10 years" = "#2C6E96",
              "2-3 years" = "#6889D0", "1 year only" = "#D3DBF4", "Not observed" = "#E8E8E8")
tax_pool[, samp_cat := fcase(
  n_yrs == 0L,  "Not observed",
  n_yrs == 1L,  "1 year only",
  n_yrs <= 3L,  "2-3 years",
  n_yrs <= 10L, "4-10 years",
  default =     ">10 years"
)]
tax_pool[, samp_cat := factor(samp_cat, levels = samp_levels)]
tax_pool[, grank := frank(-n_rec, ties.method = "min")]

cat(sprintf("  Observed species: %d / %d (%.1f%%)\n",
            tax_pool[observed == TRUE, .N], nrow(tax_pool),
            100 * tax_pool[observed == TRUE, .N] / nrow(tax_pool)))
run_log$tax_pool_n_observed <- tax_pool[observed == TRUE, .N]
run_log$tax_pool_n_total    <- nrow(tax_pool)


# ── Q1 — Family-level sampling depth ──────────────────────────────────────
log_step("Q1 - Family-level sampling depth")

fam_cat <- tax_pool[, .(n = .N), by = .(family, samp_cat)]
fam_tot <- tax_pool[, .(n_pool = .N), by = family]
fam_cat <- fam_cat[fam_tot, on = "family"]
fam_cat[, pct := 100 * n / n_pool]
fam_cat[, family := factor(family, levels = fam_tot[order(n_pool), family])]
RES[["Tax_family_coverage"]] <- fam_cat

p_q1 <- ggplot(fam_cat, aes(y = family, x = pct, fill = samp_cat)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = samp_pal, breaks = samp_levels, name = NULL) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = NULL) + thm_nee
save_fig_nee(p_q1, "Tax_family_sampling_depth", width_mm = 183, height_mm = 80)


# ── Q2 — Temporal coverage per family (mirror plot) ───────────────────────
log_step("Q2 - Temporal coverage per family")

dt_yr_fam <- tax_pool[, .(sp_name, family)][dt_yr[!is.na(sp_name)], on = "sp_name"]
dt_yr_fam <- dt_yr_fam[!is.na(family)]
dt_yr_fam[, family := factor(family, levels = names(fam_pal))]

species_by_yr_fam <- dt_yr_fam[, .(value = uniqueN(sp_name)), by = .(year_clean, family)]
records_by_yr_fam <- dt_yr_fam[, .(value = .N), by = .(year_clean, family)]

# Bars touch each other (width = 1) and their outline has the colour of their fill, so that no
# white gap or seam shows between the years
p_q2_sp <- ggplot(species_by_yr_fam, aes(x = year_clean, y = value, fill = family, colour = family)) +
  geom_col(width = 1, linewidth = 0.15) +
  scale_fill_manual(values = fam_pal, name = "Family") +
  scale_colour_manual(values = fam_pal, guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(breaks = seq(YR_MIN, YR_MAX, 10)) +
  labs(x = NULL, y = "N species recorded", tag = "a") + guides(fill = "none") +
  thm_nee + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
                  plot.margin = margin(t = 5, r = 5, b = 0, l = 5),
                  plot.tag = element_text(size = 16, face = "bold"))

p_q2_rec <- ggplot(records_by_yr_fam, aes(x = year_clean, y = value, fill = family, colour = family)) +
  geom_col(width = 1, linewidth = 0.15) +
  scale_fill_manual(values = fam_pal, name = "Family", guide = guide_legend(reverse = TRUE)) +
  scale_colour_manual(values = fam_pal, guide = "none") +
  scale_y_reverse(labels = comma, expand = expansion(mult = c(0.05, 0))) +
  scale_x_continuous(breaks = seq(YR_MIN, YR_MAX, 10)) +
  labs(x = NULL, y = "N records") + thm_nee +
  theme(plot.margin = margin(t = 0, r = 5, b = 5, l = 5))

records_by_yr_fam_norm <- fam_tot[records_by_yr_fam, on = "family"]
records_by_yr_fam_norm[, value_norm := value / n_pool]

p_q2_ratio <- ggplot(records_by_yr_fam_norm, aes(x = year_clean, y = value_norm, color = family)) +
  geom_line(linewidth = 1.5) +
  scale_color_manual(values = fam_pal, name = "Family") +
  scale_y_continuous(labels = comma) +
  scale_x_continuous(breaks = seq(YR_MIN, YR_MAX, 10)) +
  labs(x = NULL, y = "Records per species\nin family pool", tag = "b") + guides(color = "none") +
  thm_nee + theme(plot.tag = element_text(size = 16, face = "bold"))

p_q2 <- (p_q2_sp / p_q2_rec / p_q2_ratio) +
  plot_layout(heights = c(1, 1, 1.2), guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_blank())
save_fig_wide(p_q2, "Tax_family_temporal_coverage", width_mm = 183, height_mm = 190)
RES[["Tax_family_species_by_year"]] <- species_by_yr_fam
RES[["Tax_family_records_by_year_norm"]] <- records_by_yr_fam_norm


# ── Q3a — Dominance of fixed top-N species over time ──────────────────────
log_step("Q3a - Dominance of fixed top-N over time")

sp_rank_all <- dt_yr[, .(n_tot = .N), by = sp_name]
setorder(sp_rank_all, -n_tot)
sp_rank_all[, grank := .I]

top_thresh <- c(1L, 5L, 10L, 50L, 100L, 500L)
dom_dt <- rbindlist(lapply(top_thresh, function(tn) {
  top_sp <- sp_rank_all[grank <= tn, sp_name]
  dt_yr[, .(pct = 100 * sum(sp_name %in% top_sp) / .N, top_n = tn), by = .(yr = year_clean)]
}))
dom_pal <- c("1" = "#001A3D", "5" = "#2C6E96", "10" = "#6889D0",
             "50" = "#D3DBF4", "100" = "#CB6F70", "500" = "#5F1415")

loess_ends <- rbindlist(lapply(top_thresh, function(tn) {
  sub <- dom_dt[top_n == tn]
  fit <- loess(pct ~ yr, data = sub, span = 0.4)
  yrs <- c(min(sub$yr), max(sub$yr))
  data.table(yr = yrs, pct = predict(fit, data.frame(yr = yrs)), top_n = tn, pos = c("start", "end"))
}))

p_q3a <- ggplot(dom_dt, aes(x = yr, y = pct, color = factor(top_n), group = factor(top_n))) +
  geom_line(linewidth = 0.8, alpha = 0.35) +
  geom_smooth(method = "loess", span = 0.4, se = FALSE, linewidth = 1.5) +
  geom_text_repel(data = loess_ends[pos == "end"],
                  aes(label = paste0("Top ", top_n, ": ", round(pct), "%")),
                  nudge_x = 3, hjust = 0, size = 5.2, fontface = "bold", direction = "y",
                  box.padding = 0.5, point.padding = 0.3, force = 1, force_pull = 1,
                  min.segment.length = 0, segment.size = 0.25, segment.color = "grey50", max.overlaps = Inf) +
  geom_text_repel(data = loess_ends[pos == "start"], aes(label = paste0(round(pct), "%")),
                  nudge_x = -3, hjust = 1, size = 5.2, fontface = "bold", direction = "y",
                  box.padding = 0.5, point.padding = 0.3, force = 1, force_pull = 1,
                  min.segment.length = 0, segment.size = 0.25, segment.color = "grey50", max.overlaps = Inf) +
  scale_color_manual(values = dom_pal, guide = "none") +
  scale_x_continuous(breaks = seq(1950, YR_MAX, 10), expand = expansion(mult = c(0.12, 0.30))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"), limits = c(-5, 100)) +
  labs(x = NULL, y = "% of annual records", tag = "c") + thm_nee +
  coord_cartesian(clip = "off") + theme(plot.tag = element_text(size = 16, face = "bold"))
save_fig_nee(p_q3a, "Tax_dominance_topN_time", width_mm = 183, height_mm = 120)
RES[["Tax_dominance_topN_time"]] <- dom_dt
RES[["Tax_dominance_topN_startend"]] <- loess_ends


# ── Q3b — Year-to-year Jaccard similarity of the top-50 species list ──────
log_step("Q3b - Jaccard similarity of top-50")

top50_yr <- dt_yr[, .N, by = .(yr = year_clean, sp_name)]
setorder(top50_yr, yr, -N)
top50_yr <- top50_yr[, head(.SD, 50L), by = yr]

yrs_seq  <- sort(unique(top50_yr$yr))
jacc_vec <- vapply(seq_along(yrs_seq)[-1], function(i) {
  a <- top50_yr[yr == yrs_seq[i - 1], sp_name]
  b <- top50_yr[yr == yrs_seq[i],     sp_name]
  length(intersect(a, b)) / length(union(a, b))
}, numeric(1))
jacc_dt <- data.table(yr = yrs_seq[-1], jaccard = jacc_vec)

jacc_fit  <- loess(jaccard ~ yr, data = jacc_dt, span = 0.5)
jacc_ends <- data.table(
  yr  = c(min(jacc_dt$yr), max(jacc_dt$yr)),
  pct = predict(jacc_fit, data.frame(yr = c(min(jacc_dt$yr), max(jacc_dt$yr)))),
  pos = c("start", "end")
)

p_q3b <- ggplot(jacc_dt, aes(x = yr, y = jaccard)) +
  geom_line(linewidth = 0.8, alpha = 0.35, color = "#2C6E96") +
  geom_smooth(method = "loess", span = 0.5, se = FALSE, color = "#001A3D", linewidth = 1.5) +
  geom_text_repel(data = jacc_ends[pos == "end"], aes(x = yr, y = pct, label = paste0(round(100 * pct), "%")),
                  nudge_x = 3, hjust = 0, size = 5.2, fontface = "bold", color = "#001A3D",
                  direction = "y", box.padding = 0.5, point.padding = 0.3, force = 1, force_pull = 1,
                  max.iter = 10000, min.segment.length = 0, segment.size = 0.25, segment.color = "grey50",
                  max.overlaps = Inf) +
  geom_text_repel(data = jacc_ends[pos == "start"], aes(x = yr, y = pct, label = paste0(round(100 * pct), "%")),
                  nudge_x = -3, hjust = 1, size = 5.2, fontface = "bold", color = "#001A3D",
                  direction = "y", box.padding = 0.5, point.padding = 0.3, force = 1, force_pull = 1,
                  max.iter = 10000, min.segment.length = 0, segment.size = 0.25, segment.color = "grey50",
                  max.overlaps = Inf) +
  scale_x_continuous(breaks = seq(1950, YR_MAX, 10), expand = expansion(mult = c(0.08, 0.08))) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  labs(x = "Year (vs. previous year)", y = "Jaccard similarity") +
  thm_nee + coord_cartesian(clip = "off")
save_fig_nee(p_q3b, "Tax_jaccard_top50", width_mm = 183, height_mm = 90)
RES[["Tax_jaccard_top50"]] <- jacc_dt
RES[["Tax_jaccard_top50_startend"]] <- jacc_ends


# ── Q4 — Genus-level sampling bias ─────────────────────────────────────────
log_step("Q4 - Genus-level sampling bias")

genus_pool <- tax_pool[, .(n_pool = .N), by = .(genus, family)]
genus_obs  <- tax_pool[, .(n_rec = sum(n_rec)), by = genus]
genus_dt   <- genus_pool[genus_obs, on = "genus", nomatch = 0]
genus_dt[, pct_pool := 100 * n_pool / sum(n_pool)]
genus_dt[, pct_rec  := 100 * n_rec  / sum(n_rec)]
genus_dt[, ratio    := pct_rec / pct_pool]
setorder(genus_dt, -ratio)
RES[["Tax_genus_bias"]] <- genus_dt

top_lab_g <- genus_dt[order(-n_rec)][1:20]
p_q4 <- ggplot(genus_dt, aes(x = pct_pool, y = pct_rec, color = family)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  geom_point(alpha = 1, size = 2.5) +
  geom_text_repel(data = top_lab_g, aes(label = genus), size = 6, fontface = "bold.italic",
                  max.overlaps = 10, segment.size = 0.2, show.legend = FALSE) +
  scale_color_manual(values = fam_pal, breaks = names(fam_pal), guide = guide_legend(reverse = TRUE)) +
  scale_x_continuous(labels = function(x) paste0(x, "%")) +
  scale_y_continuous(labels = function(x) paste0(x, "%")) +
  labs(x = "% of species pool", y = "% of records", color = "Family", tag = "d") +
  thm_nee + theme(legend.title = element_blank(), legend.position = "none",
                  plot.tag = element_text(size = 16, face = "bold"))
save_fig_nee(p_q4, "Tax_genus_bias_scatter", width_mm = 183, height_mm = 150)


# ── Q5 — Taxonomic tree ────────────────────────────────────────────────────
log_step("Q5 - Taxonomic tree")

taxo <- copy(tax_pool[, c("sp_name", "n_rec", "n_yrs", "grank", tax_ranks), with = FALSE])
for (col in tax_ranks) taxo[is.na(get(col)) | get(col) == "", (col) := paste0("Unknown_", col)]
taxo[, tip := gsub(" ", "_", sp_name)]            # full accepted name: one tip per species
stopifnot(!anyDuplicated(taxo$tip), nrow(taxo) == nrow(pool))
setorder(taxo, tip)
cat(sprintf("  Tips: %d | accepted names with more than two words: %d\n",
            nrow(taxo), sum(lengths(strsplit(taxo$sp_name, " ")) > 2)))
run_log$n_tree_tips <- nrow(taxo)

taxo_df <- as.data.frame(taxo)
for (col in c(tax_ranks, "tip")) taxo_df[[col]] <- as.factor(taxo_df[[col]])

tree_raw <- as.phylo(~ family / subfamily / tribe / subtribe / genus / subgenus / tip, data = taxo_df)
# The drawing needs a binary tree, so polytomies are resolved at random. The resulting
# layout is saved and reused, so that families and species keep the same position from one
# run to the next. A new layout is drawn only if the species or their classification change.
tree_file <- file.path(CACHE_DIR, "Tax_tree_layout.rds")
tree_key  <- data.frame(lapply(taxo_df[, c(tax_ranks, "tip")], as.character))
saved     <- if (file.exists(tree_file)) readRDS(tree_file) else NULL

if (!is.null(saved) && identical(saved$key, tree_key)) {
  tree_uniform <- saved$tree
  cat("  Tree layout: reused from a previous run\n")
} else {
  set.seed(2026)
  tree_uniform <- if (!is.binary(tree_raw)) multi2di(tree_raw) else tree_raw
  tree_uniform$edge.length <- rep(1, nrow(tree_uniform$edge))
  saveRDS(list(tree = tree_uniform, key = tree_key), tree_file)
  cat("  Tree layout: new layout drawn and saved\n")
}
n_tips <- length(tree_uniform$tip.label)
cat(sprintf("  Tree: %d tips | %d internal nodes\n", n_tips, tree_uniform$Nnode))

top50_tip <- intersect(taxo[grank <= TOP_HL, tip], tree_uniform$tip.label)
root_nd <- n_tips + 1L
edge_child2idx <- setNames(seq_len(nrow(tree_uniform$edge)), tree_uniform$edge[, 2])
hl_edge_idx <- integer(0)
for (tip_lbl in top50_tip) {
  tip_idx  <- which(tree_uniform$tip.label == tip_lbl)
  path_nds <- nodepath(tree_uniform, from = root_nd, to = tip_idx)
  hl_edge_idx <- c(hl_edge_idx, edge_child2idx[as.character(path_nds[-1])])
}
hl_edge_idx <- unique(hl_edge_idx[!is.na(hl_edge_idx)])

tip_rank  <- rep(NA_integer_, n_tips)
idx <- match(top50_tip, tree_uniform$tip.label)
tip_rank[idx] <- taxo[match(top50_tip, tip), frank(-n_rec, ties.method = "first")]
node_rank <- rep(NA_integer_, n_tips + tree_uniform$Nnode)
node_rank[seq_len(n_tips)] <- tip_rank
edge_mat   <- tree_uniform$edge
post_order <- rev(unique(edge_mat[, 1]))
for (nd in post_order) {
  children    <- edge_mat[edge_mat[, 1] == nd, 2]
  child_ranks <- node_rank[children]
  if (any(!is.na(child_ranks))) node_rank[nd] <- min(child_ranks, na.rm = TRUE)
}

fam_nodes_df <- rbindlist(lapply(names(fam_pal), function(fam) {
  tips_f <- intersect(taxo[family == fam, tip], tree_uniform$tip.label)
  if (length(tips_f) < 2L) return(NULL)
  data.table(node = ape::getMRCA(tree_uniform, tips_f), family = fam)
}))
fam_nodes_df[, family := factor(family, levels = names(fam_pal))]

p_tree <- ggtree(tree_uniform, layout = "circular", branch.length = "none") +
  geom_hilight(data = fam_nodes_df, mapping = aes(node = node, fill = family), alpha = 0.85, color = NA) +
  scale_fill_manual(values = fam_pal, name = NULL, breaks = names(fam_pal), guide = guide_legend(reverse = TRUE)) +
  geom_tree(color = "#CCCCCC", linewidth = 0.1, alpha = 0.25)
p_tree$data$node_rank <- node_rank[p_tree$data$node]
p_tree$data$hl <- !is.na(p_tree$data$node_rank)

p_tree_final <- p_tree +
  geom_tree(data = p_tree$data[p_tree$data$hl == TRUE, ], mapping = aes(color = node_rank),
            linewidth = 1.2, alpha = 0.95) +
  scale_color_gradientn(colours = c("#FFEA00", "#F2C230", "#D9A404", "#B8860B"),
                        values = rescale(c(1, 15, 35, TOP_HL)), limits = c(1, TOP_HL), na.value = NA,
                        name = "Dominance\nrank", breaks = c(1, 10, 20, 30, 40, 50),
                        guide = guide_colorbar(barwidth = 0.8, barheight = 6.0,
                                               title.position = "left", title.hjust = 0.5)) +
  labs(tag = "a") +
  theme(legend.position = c(1.05, .5), legend.text = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 14, face = "bold"),
        legend.background = element_blank(), legend.key = element_blank(),
        plot.margin = margin(t = 0, r = 4, b = 0, l = 0, unit = "cm"),
        plot.tag = element_text(size = 20, face = "bold"),
        plot.tag.position = c(0.02, 0.85))

save_fig_wide(p_tree_final, "Tax_tree_top50", width_mm = 220, height_mm = 220, dpi = 300)
RES[["Tax_top50_species"]] <- taxo[grank <= TOP_HL, .(sp_name, family, genus, n_rec, grank)]

# Guide figure: the same tree with the photographed species named, to help place the photographs.
# Species are numbered counter-clockwise, starting from the first one of the list.
photo_sp <- c("Xylocopa violacea", "Bombus pascuorum", "Bombus terrestris", "Bombus lapidarius",
              "Anthophora plumipes", "Apis mellifera", "Dasypoda hirtipes", "Hylaeus communis",
              "Heriades truncorum", "Osmia bicornis", "Osmia cornuta", "Andrena flavipes",
              "Andrena haemorrhoa", "Halictus rubicundus", "Halictus scabiosae",
              "Lasioglossum morio")
tips_dt <- as.data.table(p_tree$data)[isTip == TRUE, .(tip = label, x, y)]
ph <- rbindlist(lapply(photo_sp, function(sp) {
  hit <- taxo[startsWith(paste0(sp_name, " "), paste0(sp, " "))][order(-n_rec)]
  if (nrow(hit) == 0L) { cat("  Photo species not found:", sp, "\n"); return(NULL) }
  data.table(sp = sp, tip = hit$tip[1], grank = hit$grank[1])
}))
ph <- merge(ph, tips_dt, by = "tip")[order(y)]

# Number counter-clockwise (increasing y), starting from the first species of the list
first <- max(1L, match(photo_sp[1], ph$sp), na.rm = TRUE)
ph[, num := ((seq_len(.N) - first) %% .N) + 1L]

# Spread the labels so that neighbouring species do not overlap (at least 6 degrees apart)
n_y   <- diff(range(tips_dt$y)) + 1
y_min <- min(tips_dt$y); y_max <- max(tips_dt$y)
gap   <- n_y * 6 / 360
fwd <- ph$y; bwd <- ph$y
for (i in seq_len(nrow(ph))[-1])      fwd[i] <- max(ph$y[i], fwd[i - 1] + gap)
for (i in rev(seq_len(nrow(ph)))[-1]) bwd[i] <- min(ph$y[i], bwd[i + 1] - gap)
y_lab <- (fwd + bwd) / 2
for (i in seq_along(y_lab))      y_lab[i] <- max(y_lab[i], y_min + (i - 1) * gap)
for (i in rev(seq_along(y_lab))) y_lab[i] <- min(y_lab[i], y_max - (length(y_lab) - i) * gap)

r_tip <- max(tips_dt$x)
ph[, y_lab := y_lab]
ph[, ang := (360 * y_lab / n_y) %% 360]
ph[, flip := ang > 90 & ang < 270]
ph[, `:=`(txt_ang = ifelse(flip, ang + 180, ang), txt_hj = ifelse(flip, 1, 0))]
ph[, lbl := paste0(num, ". ", sp, ifelse(!is.na(grank) & grank <= TOP_HL,
                                         paste0(" (rank ", grank, ")"), ""))]

p_guide <- p_tree_final +
  geom_segment(data = ph, aes(x = x, y = y, xend = r_tip * 1.12, yend = y_lab),
               inherit.aes = FALSE, linewidth = 0.4, color = "black") +
  geom_point(data = ph, aes(x = x, y = y), inherit.aes = FALSE, size = 1.8, color = "black") +
  geom_text(data = ph, aes(x = r_tip * 1.14, y = y_lab, label = lbl, angle = txt_ang, hjust = txt_hj),
            inherit.aes = FALSE, size = 4, fontface = "italic") +
  geom_blank(data = data.frame(x = r_tip * 1.75, y = y_min), aes(x = x, y = y), inherit.aes = FALSE) +
  labs(tag = NULL) +
  theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
save_fig_wide(p_guide, "Tax_tree_top50_photo_guide", width_mm = 320, height_mm = 320, dpi = 300)
RES[["Tax_tree_photo_order"]] <- ph[order(num), .(num, sp, rank_in_dataset = grank)]

if (requireNamespace("magick", quietly = TRUE)) {
  img <- magick::image_trim(magick::image_read(file.path(FIG_DIR, "Tax_tree_top50.png")))
  img <- magick::image_border(img, color = "white", geometry = "40x40")
  magick::image_write(img, file.path(FIG_DIR, "Tax_tree_top50.png"))
}


# ── Q6 — SES of mean taxonomic distance (SES.MPD) for cumulative top-N ─────
log_step("Q6 - SES.MPD of cumulative top-N species")

RANK_THRESH <- c(10L, 25L, 50L, 100L, 500L, 1000L, 2500L)
cat(sprintf("  RANK_THRESH: %s\n", paste(RANK_THRESH, collapse = ", ")))

# The test is slow (distance matrix of all species, random draws). Its result is saved in the cache
# folder and read again at the next run; delete the file to compute it again.
pd_mpd <- cached_rds("ses_mpd", function() {
  tree_ses <- tree_raw
  tree_ses$edge.length <- rep(1, nrow(tree_ses$edge))
  phy_dist <- cophenetic.phylo(tree_ses)
  null_pool <- rownames(phy_dist)
  cat(sprintf("  Null pool (full checklist tips): %d\n", length(null_pool)))

  sp_rank_obs <- taxo[n_rec > 0, .(sp_name, tip, n_rec)]
  setorder(sp_rank_obs, -n_rec, sp_name)
  sp_rank_obs[, grank := .I]


  # Number of random draws: fewer for the largest group, whose distance matrix is slow to resample
  n_rand_for <- function(tn) if (tn <= 1000L) 999L else 499L

  pd_mpd <- rbindlist(lapply(RANK_THRESH, function(tn) {
    spp <- intersect(sp_rank_obs[grank <= tn, tip], rownames(phy_dist))
    n <- length(spp); n_rand_used <- n_rand_for(tn)
    if (n < 2L) return(data.table(top_n = tn, n_sp = n, n_rand_used = NA_integer_,
                                  mpd_obs = NA_real_, mpd_null = NA_real_, null_sd = NA_real_,
                                  ses_mpd = NA_real_, p_cluster = NA_real_, p_over = NA_real_, p_emp = NA_real_))
    sub_dist <- phy_dist[spp, spp, drop = FALSE]
    mpd_obs  <- mean(sub_dist[lower.tri(sub_dist)], na.rm = TRUE)
    set.seed(421L + as.integer(tn))
    t_start <- Sys.time()
    null_mpd <- replicate(n_rand_used, {
      rand_spp <- sample(null_pool, size = n, replace = FALSE)
      d <- phy_dist[rand_spp, rand_spp, drop = FALSE]
      mean(d[lower.tri(d)], na.rm = TRUE)
    })
    cat(sprintf("  Top %-6d n_sp=%-6d n_rand=%-4d  %.1fs\n", tn, n, n_rand_used,
                round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)))
    null_mean <- mean(null_mpd, na.rm = TRUE); null_sd <- sd(null_mpd, na.rm = TRUE)
    ses <- if (is.finite(null_sd) && null_sd > 0) (mpd_obs - null_mean) / null_sd else NA_real_
    p_cluster <- (1L + sum(null_mpd <= mpd_obs, na.rm = TRUE)) / (n_rand_used + 1L)
    p_over    <- (1L + sum(null_mpd >= mpd_obs, na.rm = TRUE)) / (n_rand_used + 1L)
    p_emp     <- min(1, 2 * min(p_cluster, p_over))
    data.table(top_n = tn, n_sp = n, n_rand_used = n_rand_used,
               mpd_obs = round(mpd_obs, 3), mpd_null = round(null_mean, 3), null_sd = round(null_sd, 3),
               ses_mpd = round(ses, 3), p_cluster = round(p_cluster, 4), p_over = round(p_over, 4), p_emp = round(p_emp, 4))
  }))

  pd_mpd[, pool_frac := round(100 * n_sp / length(null_pool), 1)]
  pd_mpd
})

print(pd_mpd)
RES[["Tax_SES_MPD"]] <- pd_mpd
run_log$ses_mpd_results <- pd_mpd

mpd_plot <- pd_mpd[!is.na(ses_mpd)]
mpd_plot[, top_n_lab := factor(paste0("Top ", top_n), levels = paste0("Top ", RANK_THRESH))]
mpd_plot[, sig := fcase(ses_mpd < 0 & p_emp < 0.05, "Significant (clustered)",
                        ses_mpd > 0 & p_emp < 0.05, "Significant (overdispersed)",
                        default = "Not significant")]
sig_levels <- c("Significant (clustered)", "Not significant", "Significant (overdispersed)")
sig_pal <- c("Significant (clustered)" = "#001A3D", "Not significant" = "grey75",
             "Significant (overdispersed)" = "#CB6F70")
mpd_plot[, sig := factor(sig, levels = sig_levels)]
mpd_plot[, lbl := paste0("*p* = ", sprintf("%.3f", p_emp))]
mpd_plot[, lbl_x := ses_mpd + ifelse(ses_mpd >= 0, 0.15, -0.15)]
mpd_plot[, lbl_hjust := ifelse(ses_mpd >= 0, 0, 1)]

p_q6 <- ggplot(mpd_plot, aes(x = ses_mpd, y = top_n_lab, fill = sig)) +
  geom_col(width = 0.65, color = "white") +
  geom_vline(xintercept = 0, linewidth = 0.4, linetype = "dashed", color = "grey40") +
  geom_richtext(aes(x = lbl_x, label = lbl, hjust = lbl_hjust), size = 5, color = "grey30",
                fill = NA, label.color = NA, label.padding = unit(c(0, 0, 0, 0), "pt")) +
  scale_fill_manual(values = sig_pal, name = "SES.MPD significance", guide = guide_legend(nrow = 3)) +
  scale_x_continuous(expand = expansion(mult = c(0.20, 0.20))) +
  labs(x = "Standardised Effect Size of mean taxonomic distance (SES.MPD)", y = NULL, tag = "b") +
  thm_nee + theme(legend.position = "bottom", plot.tag = element_text(size = 16, face = "bold"))
save_fig_nee(p_q6, "Tax_SES_MPD", width_mm = 183, height_mm = 100)


if (requireNamespace("magick", quietly = TRUE)) {
  img_tree <- magick::image_read(file.path(FIG_DIR, "Tax_tree_top50.png"))
  img_ses  <- magick::image_read(file.path(FIG_DIR, "Tax_SES_MPD.png"))
  w_target  <- magick::image_info(img_tree)$width
  img_ses_r <- magick::image_scale(img_ses, as.character(w_target))
  combo <- magick::image_append(c(img_tree, img_ses_r), stack = TRUE)
  magick::image_write(combo, file.path(FIG_DIR, "Tax_tree_SES_combined.png"))
  magick::image_write(combo, file.path(FIG_DIR, "Tax_tree_SES_combined.pdf"), format = "pdf")
}

p_q2_forcombo <- (p_q2_sp / p_q2_rec / p_q2_ratio) + plot_layout(heights = c(1, 1, 1.2))
p_q4_nolegend <- p_q4 + guides(color = "none")
p_right_combo <- (p_q3a / p_q4_nolegend) + plot_layout(heights = c(1.3, 1.5))

p_combo_summary <- (p_q2_forcombo | p_right_combo) / guide_area() +
  plot_layout(heights = c(1, 0.12), guides = "collect") &
  theme(legend.position = "bottom", legend.title = element_blank())

save_fig_in(p_combo_summary, "Tax_dominance_combo", 340, 200)

log_step("Q1 to Q6 done")


# ══════════════════════════════════════════════════════════════════════════════
# 4. DESCRIPTIVE STATISTICS
# ══════════════════════════════════════════════════════════════════════════════
log_step("Descriptive statistics")

nbee_world <- nrow(subset(taxo_raw, taxonomic_status == "accepted"))
pct_sp_covered <- round(100 * nrow(mdat_sc) / nbee_world, 1)

sp_ord  <- sort(mdat_sc$n_rec)
cum_pct <- cumsum(sp_ord) / sum(sp_ord)
top1_pct  <- 1 - cum_pct[floor(0.99 * nrow(mdat_sc))]
top10_pct <- 1 - cum_pct[floor(0.90 * nrow(mdat_sc))]

rec_realm <- mdat_sc[, .(n_rec_tot = sum(n_rec), n_sp = .N), by = bias_realm]
rec_realm[, pct_rec := 100 * n_rec_tot / sum(n_rec_tot)]
rec_realm[, pct_sp  := 100 * n_sp / sum(n_sp)]

top50_dt <- mdat_sc[order(-n_rec)][1:TOP_HL]
mean_rec_top50 <- mean(top50_dt$n_rec)
mean_rec_rest  <- mean(mdat_sc[!sp_name %in% top50_dt$sp_name, n_rec])

desc_stats <- data.table(
  metric = c("N species (world checklist)", "N species in model", "% world species covered",
             "Total records (all species)", "Total records (species in model)", "Top 1% species -> % records", "Top 10% species -> % records",
             "Top 50 mean n_rec", "Rest mean n_rec", "Top50/rest ratio",
             "% species listed in EUR/NAM", "% records from EUR/NAM species"),
  value = c(nbee_world, nrow(mdat_sc), pct_sp_covered, nrow(dt_yr), sum(mdat_sc$n_rec),
            round(top1_pct * 100, 1), round(top10_pct * 100, 1),
            round(mean_rec_top50), round(mean_rec_rest), round(mean_rec_top50 / mean_rec_rest, 1),
            round(rec_realm[bias_realm == "Yes", pct_sp], 1), round(rec_realm[bias_realm == "Yes", pct_rec], 1))
)
cat(sprintf("  Records of species left out of the model (no complete predictors): %s (%d species)\n",
            format(nrow(dt_yr) - sum(mdat_sc$n_rec), big.mark = ","), uniqueN(dt_yr$sp_name) - nrow(mdat_sc)))
print(desc_stats)
RES[["Global_descriptive_stats"]] <- desc_stats
run_log$desc_stats <- desc_stats


# ══════════════════════════════════════════════════════════════════════════════
# 5. ALL SPECIES: FULL REFERENCE TABLE
# ══════════════════════════════════════════════════════════════════════════════
log_step("All species full reference table")

tribe_lookup <- unique(taxo_raw[taxonomic_status == "accepted",
                                .(sp_name = validName, tribe, subfamily)])

topall_full <- mdat_sc[order(-n_rec)]
topall_full <- tribe_lookup[topall_full, on = "sp_name"]
topall_full[, rank := .I]

topall_out <- topall_full[, .(
  rank, sp_name, family, subfamily, tribe, genus,
  n_rec, n_yrs, yr_first, yr_last, yrs_in_data, yrs_since_last, regularity,
  aoo_cells, eoo_km2, lat_median, lat_range,
  dist_road_med, pop_dens_med, n_nat_ctry, rng_pc1,
  bias_realm, endemic
)]
setnames(topall_out, c(
  "Rank", "Species", "Family", "Subfamily", "Tribe", "Genus",
  "N records", "N years observed", "First year", "Last year",
  "Years since first record", "Years since last record", "Temporal regularity",
  "AOO (N 10km cells)", "EOO (km2)", "Median latitude", "Latitudinal range (deg)",
  "Median distance to road (km)", "Median population density",
  "Checklist country richness", "Geographic range (PC1)",
  "Listed in Europe/N.America", "Single-country endemic"
))

RES[["Global_topall_species_full_table"]] <- topall_out
run_log$topall_full_table <- topall_out


saveRDS(list(tables = RES, run_log = run_log), file.path(CACHE_DIR, "taxonomy.rds"))
cat("\nDone.\n")
