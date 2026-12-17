###############################################################################
# 28 - Figures of the models
# Goal:    Draw the figures of the models from the saved results (no model is fitted here).
#            Global_GLMM_coefficients   coefficients of the global model
#            Global_partial_effects     partial effect of each term of the global model
#            Europe_GLMM_*              coefficients of the two European models
#            Europe_*_partial_effects   partial effects of the two European models
#            Europe_functional_space_*  trait space with the nested Top 10 / 25 / 50 hulls
# Input:   <CACHE_DIR>/global_model.rds (script 18), <CACHE_DIR>/europe_model.rds (script 19),
#          <CACHE_DIR>/functional_space.rds (script 20)
# Output:  <FIG_DIR>/Global_*.png/.pdf and Europe_*.png/.pdf
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({library(data.table); library(glmmTMB); library(patchwork); library(scales)})

TOP_HL <- 50L                              # number of dominant species highlighted
g <- readRDS(need(file.path(CACHE_DIR, "global_model.rds"), "18_Global_Model.R"))
m_final <- g$m_final; coef_nb <- g$coef_nb; mdat_sc <- g$mdat_sc
scale_params <- g$scale_params; final_terms <- g$final_terms

# 2. Coefficients of the global model ---------------------------------------------
make_coef_plot <- function(coef_dt) {
  coef_dt <- copy(coef_dt)
  coef_dt[, abs_estimate := abs(estimate)]
  setorder(coef_dt, abs_estimate)
  coef_dt[, label := factor(label, levels = unique(label))]
  coef_dt[, sig_flag := p.value < 0.05]
  coef_dt[, stars := sig_stars(p.value)]
  coef_dt[, ann_lbl := sprintf("%.2f %s", estimate, stars)]
  coef_dt[, ann_x := fifelse(estimate >= 0, conf.high, conf.low)]
  coef_dt[, ann_hjust := fifelse(estimate >= 0, -0.15, 1.15)]
  ggplot(coef_dt, aes(x = estimate, y = label, color = sig_flag)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2, linewidth = 0.5, orientation = "y") +
    geom_point(size = 2.2) +
    geom_text(aes(x = ann_x, label = ann_lbl, hjust = ann_hjust), size = 4.2, color = "grey20") +
    scale_color_manual(values = c("TRUE" = "#001A3D", "FALSE" = "grey65"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.25, 0.35))) +
    labs(x = "Model estimate (log scale, +/- 95% CI)", y = NULL) +
    thm_nee +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(t = 5, r = 15, b = 5, l = 5),
          axis.text.y = element_text(margin = margin(r = 8)))
}

coef_plot_dt <- coef_nb[!term %in% c("(Intercept)", "one_yr")]   # one_yr: see the coefficient table
p_coef_global <- make_coef_plot(coef_plot_dt)
save_fig_wide(p_coef_global, "Global_GLMM_coefficients", width_mm = 230, height_mm = 150)


# 3. Partial effects of the global model --------------------------------------------
mdat_sc[, is_top50  := frank(-n_rec, ties.method = "min") <= TOP_HL]
mdat_sc[, log_n_rec := log(n_rec)]

# Reference rows: numeric predictors at 0 (mean of a z-score), factors at their first level
base_newdat <- function(n) {
  fr <- m_final$frame
  fr <- fr[, setdiff(names(fr), "n_rec"), drop = FALSE]
  as.data.frame(lapply(fr, function(x)
    if (is.factor(x)) factor(rep(levels(x)[1], n), levels = levels(x)) else rep(0, n)))
}
add_ci <- function(nd) {
  # The dispersion part of the model needs a family; it does not change the predicted mean
  nd$family <- factor(levels(mdat_sc$family)[1], levels = levels(mdat_sc$family))
  pr <- predict(m_final, newdata = nd, type = "link", se.fit = TRUE, re.form = NA)
  nd$fit <- pr$fit
  nd$lo  <- pr$fit - 1.96 * pr$se.fit
  nd$hi  <- pr$fit + 1.96 * pr$se.fit
  nd
}

# Continuous term: x axis on the original scale (the PCA axis stays on its own scale)
plot_cont <- function(z) {
  z_seq <- seq(min(mdat_sc[[z]]), max(mdat_sc[[z]]), length.out = 200)
  nd <- base_newdat(200)
  nd[[z]] <- z_seq
  sq <- paste0(z, "_sq")
  if (sq %in% final_terms) nd[[sq]] <- z_seq^2
  nd <- add_ci(nd)
  raw <- sub("_z$", "", z)
  if (z == "rng_pc1") {
    x_obs <- mdat_sc[[z]]; x_seq <- z_seq; lab <- lab_lookup(z)
  } else {
    sp    <- scale_params[[raw]]
    x_obs <- mdat_sc[[raw]]
    x_seq <- z_seq * sp$sd + sp$mn
    if (sp$log) x_seq <- expm1(x_seq)
    lab <- lab_lookup(raw)
  }
  pts <- data.table(x = x_obs, y = mdat_sc$log_n_rec, top = mdat_sc$is_top50)[!is.na(x)]
  crv <- data.table(x = x_seq, fit = nd$fit, lo = nd$lo, hi = nd$hi)
  ggplot() +
    geom_point(data = pts[top == FALSE], aes(x, y), color = "grey60", alpha = 0.15, size = 0.6) +
    geom_point(data = pts[top == TRUE], aes(x, y), color = "#CB6F70", alpha = 0.85, size = 1.4) +
    geom_ribbon(data = crv, aes(x = x, ymin = lo, ymax = hi), fill = "#6889D0", alpha = 0.35) +
    geom_line(data = crv, aes(x, fit), color = "#001A3D", linewidth = 1) +
    labs(x = lab, y = "log(N records)") + thm_nee
}

# Categorical term: one predicted mean and 95% CI per level
plot_cat <- function(v) {
  lv <- levels(mdat_sc[[v]])
  nd <- base_newdat(length(lv))
  nd[[v]] <- factor(lv, levels = lv)
  nd <- add_ci(nd)
  ggplot() +
    geom_jitter(data = mdat_sc[is_top50 == FALSE], aes(x = .data[[v]], y = log_n_rec),
                width = 0.15, color = "grey60", alpha = 0.15, size = 0.6) +
    geom_jitter(data = mdat_sc[is_top50 == TRUE], aes(x = .data[[v]], y = log_n_rec),
                width = 0.15, color = "#CB6F70", alpha = 0.85, size = 1.4) +
    geom_pointrange(data = nd, aes(x = .data[[v]], y = fit, ymin = lo, ymax = hi),
                    color = "#001A3D", linewidth = 1, size = 0.8) +
    labs(x = lab_lookup(v), y = "log(N records)") + thm_nee
}

main_terms <- setdiff(final_terms[!grepl("_sq$", final_terms)], "one_yr")
is_cat     <- vapply(main_terms, function(v) is.factor(mdat_sc[[v]]), logical(1))
p_partial  <- wrap_plots(c(lapply(main_terms[!is_cat], plot_cont),
                           lapply(main_terms[is_cat], plot_cat)), ncol = 2)
h_mm <- 100 * ceiling(length(main_terms) / 2)
save_fig_wide(p_partial, "Global_partial_effects", width_mm = 260, height_mm = h_mm)



# 4. Europe: data -----------------------------------------------------------------
eu <- readRDS(need(file.path(CACHE_DIR, "europe_model.rds"), "19_Europe_Trait_Model.R"))
m_traits_final <- eu$m_traits_final; m_full_final <- eu$m_full_final
coef_traits <- eu$coef_traits; coef_full <- eu$coef_full
mdat_fd_cc <- eu$mdat_fd_cc; scale_params_fd <- eu$scale_params_fd
final_terms_traits <- eu$final_terms_traits; final_terms_full <- eu$final_terms_full

# 5. Europe: coefficients and partial effects ------------------------------------------
make_coef_plot_eu <- function(coef_dt) {
  coef_dt <- copy(coef_dt)[!term %in% c("(Intercept)", "one_yr")]
  coef_dt[, abs_estimate := abs(estimate)]
  setorder(coef_dt, abs_estimate)
  coef_dt[, label := factor(label, levels = unique(label))]
  coef_dt[, sig_flag := p.value < 0.05]
  coef_dt[, stars := sig_stars(p.value)]
  coef_dt[, ann_lbl := sprintf("%.2f %s", estimate, stars)]
  coef_dt[, ann_x := fifelse(estimate >= 0, conf.high, conf.low)]
  coef_dt[, ann_hjust := fifelse(estimate >= 0, -0.15, 1.15)]
  ggplot(coef_dt, aes(x = estimate, y = label, color = sig_flag)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.4) +
    geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2, linewidth = 0.5, orientation = "y") +
    geom_point(size = 2.2) +
    geom_text(aes(x = ann_x, label = ann_lbl, hjust = ann_hjust), size = 4.2, color = "grey20") +
    scale_color_manual(values = c("TRUE" = "#001A3D", "FALSE" = "grey65"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0.25, 0.35))) +
    labs(x = "Model estimate (log scale, +/- 95% CI)", y = NULL) +
    thm_nee + coord_cartesian(clip = "off") +
    theme(plot.margin = margin(t = 5, r = 15, b = 5, l = 5),
          axis.text.y = element_text(margin = margin(r = 8)))
}
p_coef_traits <- make_coef_plot_eu(coef_traits)
p_coef_full    <- make_coef_plot_eu(coef_full)
save_fig_wide(p_coef_traits, "Europe_GLMM_traits_coefficients", width_mm = 200, height_mm = 110)
save_fig_wide(p_coef_full,    "Europe_GLMM_full_coefficients", width_mm = 230, height_mm = 150)

# Both models in one figure: (a) functional traits only, (b) full model
p_coef_both <- (p_coef_traits / p_coef_full) +
  plot_layout(heights = c(11, 15)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 16, face = "bold"))
save_fig_wide(p_coef_both, "Europe_GLMM_coefficients_combined", width_mm = 230, height_mm = 260)

# ══════════════════════════════════════════════════════════════════════════════
# 15b — PARTIAL EFFECT PLOTS, BOTH MODELS
# For each
# retained predictor, the model-predicted curve (or per-level mean, for
# categorical terms) is plotted across its own observed range, every
# other predictor held at reference/mean, for an average family
# (re.form = NA). The curve is the mean of the negative binomial before
# truncation, on the log scale, so it can lie below the points for rarely
# recorded species. Composite axes (size_pc1, rng_pc1) are plotted directly
# on the PCA-score scale, as for rng_pc1 in the world analysis.
# Continuous raw-scale predictors are back-transformed from their z-score
# via scale_params_fd (built in 9b), which already stores whether each
# variable was log1p-transformed -- no separate log flag needs restating
# here.
# ══════════════════════════════════════════════════════════════════════════════

mdat_fd_cc[, is_top50_eu  := frank(-n_rec_eu, ties.method = "min") <= 50]
mdat_fd_cc[, log_n_rec_eu := log(n_rec_eu)]   # every modelled species has at least one record

plot_continuous_eu <- function(x_raw_all, x_seq_raw, fit, lo, hi, disp_lab) {
  raw_dt   <- data.table(x_raw = x_raw_all, y_raw = mdat_fd_cc$log_n_rec_eu, is_top50 = mdat_fd_cc$is_top50_eu)[!is.na(x_raw)]
  curve_dt <- data.table(x_raw = x_seq_raw, fit = fit, lo = lo, hi = hi)
  ggplot() +
    geom_point(data = raw_dt[is_top50 == FALSE], aes(x = x_raw, y = y_raw),
               color = "grey60", alpha = 0.15, size = 0.6) +
    geom_point(data = raw_dt[is_top50 == TRUE], aes(x = x_raw, y = y_raw),
               color = "#CB6F70", alpha = 0.85, size = 1.4) +
    geom_ribbon(data = curve_dt, aes(x = x_raw, ymin = lo, ymax = hi), fill = "#6889D0", alpha = 0.35) +
    geom_line(data = curve_dt, aes(x = x_raw, y = fit), color = "#001A3D", linewidth = 1) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(x = disp_lab, y = "log(N European records)") +
    thm_nee +
    theme(plot.margin = margin(t = 5, r = 15, b = 5, l = 5))
}

plot_categorical_eu <- function(cat_var, nd_cat, x_lab) {
  ggplot() +
    geom_jitter(data = mdat_fd_cc[is_top50_eu == FALSE],
                aes(x = factor(.data[[cat_var]]), y = log_n_rec_eu),
                width = 0.15, color = "grey60", alpha = 0.15, size = 0.6) +
    geom_jitter(data = mdat_fd_cc[is_top50_eu == TRUE],
                aes(x = factor(.data[[cat_var]]), y = log_n_rec_eu),
                width = 0.15, color = "#CB6F70", alpha = 0.85, size = 1.4) +
    geom_pointrange(data = nd_cat, aes(x = factor(.data[[cat_var]]), y = fit, ymin = lo, ymax = hi),
                    color = "#001A3D", linewidth = 1, size = 0.8) +
    # Buzz pollination is coded 0/1; long level lists are written on two rows
    scale_x_discrete(labels = function(x) {
                       if (cat_var == "Buzz_pollinator") return(ifelse(x == "1", "Yes", "No"))
                       x <- sub("parasocial_(semisocial)", "semisocial", x, fixed = TRUE)
                       gsub("_", "\n", x)
                     },
                     guide = guide_axis(n.dodge = if (uniqueN(mdat_fd_cc[[cat_var]]) > 4) 2 else 1)) +
    labs(x = x_lab, y = "log(N European records)") +
    thm_nee +
    theme(axis.text.x = element_text(size = 10, lineheight = 0.85))
}

# raw_var = NA_character_ for a composite PCA axis (no back-transform).
back_transform_eu <- function(z_seq, raw_var) {
  sp <- scale_params_fd[[raw_var]]
  raw_seq <- z_seq * sp$sd + sp$mn
  if (sp$log) expm1(raw_seq) else raw_seq
}

# Reference row: every numeric predictor of the model at 0 (the mean of a z-score), every factor at its first level
base_newdat_eu <- function(model, n) {
  fr <- model$frame
  fr <- fr[, setdiff(names(fr), "n_rec_eu"), drop = FALSE]
  nd <- as.data.table(lapply(fr, function(x)
    if (is.factor(x)) factor(rep(levels(x)[1], n), levels = levels(x)) else rep(0, n)))
  # The dispersion part of the model needs a family; it does not change the predicted mean
  nd$family <- rep(mdat_fd_cc$family[1], n)
  nd
}

make_partial_continuous_eu <- function(model, z_var, sq_var, raw_var, disp_lab, n = 200) {
  z_seq <- seq(min(mdat_fd_cc[[z_var]]), max(mdat_fd_cc[[z_var]]), length.out = n)
  nd <- base_newdat_eu(model, n)
  nd[[z_var]] <- z_seq
  if (!is.na(sq_var)) nd[[sq_var]] <- z_seq^2
  
  pr <- predict(model, newdata = nd, type = "link", se.fit = TRUE, re.form = NA)
  
  if (is.na(raw_var)) {
    x_raw_all <- mdat_fd_cc[[z_var]]; x_seq_raw <- z_seq
  } else {
    x_raw_all <- mdat_fd_cc[[raw_var]]; x_seq_raw <- back_transform_eu(z_seq, raw_var)
  }
  
  plot_continuous_eu(x_raw_all, x_seq_raw, pr$fit, pr$fit - 1.96 * pr$se.fit, pr$fit + 1.96 * pr$se.fit, disp_lab)
}

make_partial_categorical_eu <- function(model, cat_var, x_lab) {
  x  <- mdat_fd_cc[[cat_var]]
  lv <- if (is.factor(x)) levels(x) else sort(unique(x))
  nd_cat <- base_newdat_eu(model, length(lv))
  nd_cat[[cat_var]] <- if (is.factor(x)) factor(lv, levels = lv) else lv
  pr_cat <- predict(model, newdata = nd_cat, type = "link", se.fit = TRUE, re.form = NA)
  nd_cat[, fit := pr_cat$fit]; nd_cat[, lo := fit - 1.96 * pr_cat$se.fit]; nd_cat[, hi := fit + 1.96 * pr_cat$se.fit]
  plot_categorical_eu(cat_var, nd_cat, x_lab)
}

# One panel per term of the final model; the panels follow the terms kept in section 13.
# Categorical terms: one point per level. Continuous terms: the fitted curve over the observed range.
CAT_VARS <- c("Sociality", "Larval_diet_breadth", "Buzz_pollinator", "voltinism_max", "nesting_dom")
plot_model_partials <- function(model, terms, file_stub) {
  cat_vars  <- intersect(terms, CAT_VARS)
  cont_vars <- setdiff(terms[!grepl("_sq$", terms)], c(cat_vars, "one_yr"))
  plots <- lapply(cont_vars, function(z) {
    sq  <- if (paste0(z, "_sq") %in% terms) paste0(z, "_sq") else NA_character_
    raw <- if (z %in% c("size_pc1", "rng_pc1")) NA_character_ else sub("_z$", "", z)
    make_partial_continuous_eu(model, z, sq, raw, lab_lookup(if (is.na(raw)) z else raw))
  })
  names(plots) <- cont_vars
  plots_cat <- lapply(cat_vars, function(v) make_partial_categorical_eu(model, v, lab_lookup(v)))
  names(plots_cat) <- cat_vars
  p_all <- wrap_plots(c(plots, plots_cat), ncol = 3)
  h_mm  <- 85 * ceiling((length(plots) + length(plots_cat)) / 3)
  save_fig_wide(p_all, file_stub, width_mm = 450, height_mm = h_mm)
  invisible(p_all)
}

plot_model_partials(m_traits_final, final_terms_traits, "Europe_traits_partial_effects")
plot_model_partials(m_full_final,   final_terms_full,   "Europe_full_partial_effects")



# 6. Europe: trait space -------------------------------------------------------------
fs <- readRDS(need(file.path(CACHE_DIR, "functional_space.rds"), "20_Functional_Space.R"))
coord_dt <- fs$coord_dt; N_DIM <- fs$N_DIM
RANK_THRESH <- c(10, 25, 50)
TIER_LABELS <- c(paste0("Top ", RANK_THRESH), "All species")
SIZE_BREAKS <- c(0, 100, 1000, 10000, 100000, 500000)      # legend breaks, number of records
tier_col <- c("Top 10" = "#5F1415", "Top 25" = "#CB6F70", "Top 50" = "#D3897E", "All species" = "grey75")

# Cumulative hull membership, largest first so smaller/darker hulls layer
# on top (All species -> Top 50 -> Top 25 -> Top 10).
build_hulls <- function(dt, ax_x, ax_y) {
  hull_src <- rbindlist(c(
    list(copy(dt)[, hull_grp := "All species"]),
    lapply(RANK_THRESH, function(th) dt[grank_eu <= th][, hull_grp := paste0("Top ", th)])
  ))
  hull_src[, hull_grp := factor(hull_grp, levels = rev(TIER_LABELS))]
  hull_src[, .SD[chull(get(ax_x), get(ax_y))], by = hull_grp]
}

plot_fspace_pair <- function(dt, ax_x, ax_y,lab) {
  hulls <- build_hulls(dt, ax_x, ax_y)
  ggplot(dt, aes(x = .data[[ax_x]], y = .data[[ax_y]])) +
    geom_polygon(data = hulls, aes(fill = hull_grp, group = hull_grp),
                 color = NA, alpha = 0.35) +
    geom_point(aes(color = I(pt_col), size = n_rec_eu), alpha = 0.7) +
    scale_fill_manual(
      values = tier_col, name = NULL, breaks = TIER_LABELS,
      guide = guide_legend(override.aes = list(alpha = 1), ncol = 2)
    ) +
    scale_size_area(name = NULL, max_size = 14,
                    breaks = SIZE_BREAKS, labels = comma(SIZE_BREAKS)) +
    labs(x = ax_x, y = ax_y, tag = lab) +
    thm_nee +
    theme(panel.grid.minor = element_blank(),
          plot.tag = element_text(size = 16, face = "bold"))
}

p_ax12 <- plot_fspace_pair(coord_dt, "PC1", "PC2", "a")
p_ax13 <- if (N_DIM >= 3) plot_fspace_pair(coord_dt, "PC1", "PC3", "b") else NULL

p_fspace <- if (!is.null(p_ax13)) {
  (p_ax12 | p_ax13) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
} else {
  p_ax12 + theme(legend.position = "bottom")
}
save_fig_wide(p_fspace, "Europe_functional_space_nested_top10_25_50", width_mm = 220, height_mm = 130)



cat("\nDone.\n")
