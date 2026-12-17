###############################################################################
# 21 - Choice of the error structure of the species models
# Goal:    Choose the error structure of the three species models (global, Europe traits only,
#          Europe full). Every species in these models has at least one record, so the response
#          can never be zero. Three versions are compared on the same species and predictors:
#            A  negative binomial (allows zeros)
#            B  zero-truncated negative binomial (no zeros)
#            C  B, with a dispersion that differs among families
#          Decision rule (set before looking at the results)
#            1  The model must have converged.
#            2  Lower AIC (a difference above 10 is clear; 5 or less is treated as equivalent).
#            3  Residuals closer to uniform (smaller Kolmogorov-Smirnov D).
#          Whether an effect becomes significant or not is NOT a criterion. Version C is the
#          structure used in scripts 18 and 19.
# Input:   <CACHE_DIR>/global_model.rds (script 18), europe_model.rds (script 19)
# Output:  <CACHE_DIR>/model_comparison.rds, <FIG_DIR>/Model_comparison_residuals_*.png
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
suppressPackageStartupMessages({library(glmmTMB); library(DHARMa); library(car)})

glob <- readRDS(need(file.path(CACHE_DIR, "global_model.rds"), "18_Global_Model.R"))
eur  <- readRDS(need(file.path(CACHE_DIR, "europe_model.rds"), "19_Europe_Trait_Model.R"))

# One entry per analysis: its data, the formula of its final model, its response
sets <- list(
  global    = list(d = as.data.frame(glob$mdat_sc),   f = formula(glob$m_final),       y = "n_rec"),
  eu_traits = list(d = as.data.frame(eur$mdat_fd_cc), f = formula(eur$m_traits_final), y = "n_rec_eu"),
  eu_full   = list(d = as.data.frame(eur$mdat_fd_cc), f = formula(eur$m_full_final),   y = "n_rec_eu")
)


# 2. Functions ------------------------------------------------------------------
# Fit one version (A, B or C)
fit_ver <- function(ver, f, d) {
  fam  <- if (ver == "A") nbinom2(link = "log") else truncated_nbinom2(link = "log")
  disp <- if (ver == "C") ~ family else ~ 1
  do.call(glmmTMB, list(f, data = d, family = fam, dispformula = disp, REML = FALSE))
}

# Fit values and residual tests of one model
check_mod <- function(m, sim, d, y, set, ver) {
  ks  <- testUniformity(sim, plot = FALSE)
  dsp <- testDispersion(sim, plot = FALSE)
  lv  <- car::leveneTest(residuals(sim) ~ factor(d$family))
  data.frame(set = set, version = ver, n_sp = nrow(d), min_y = min(d[[y]]),
             converged = m$sdr$pdHess, AIC = AIC(m),
             ks_D = unname(ks$statistic), ks_p = ks$p.value,
             disp = unname(dsp$statistic), disp_p = dsp$p.value,
             levene_p = lv$`Pr(>F)`[1],
             rho = cor(d[[y]], predict(m, type = "response"), method = "spearman"))
}

# Residual panels of one model: QQ plot, residuals vs predictions, residuals by family
draw_res <- function(sim, fam, ver) {
  plotQQunif(sim)
  mtext(paste("Version", ver), side = 3, adj = 0, line = 2, font = 2)
  plotResiduals(sim)
  boxplot(residuals(sim) ~ fam, las = 2, xlab = "", ylab = "Scaled residual",
          col = "grey85", main = "Residuals by family")
  abline(h = c(0.25, 0.5, 0.75), lty = 2)
}


# 3. Fit and check the nine models ---------------------------------------------
vers <- c("A", "B", "C")
fits <- list(); cfs <- list()

for (set in names(sets)) {
  d <- sets[[set]]$d; f <- sets[[set]]$f; y <- sets[[set]]$y
  stopifnot(min(d[[y]]) >= 1)     # a truncated model is only valid without zeros
  d$family <- droplevels(factor(d$family))

  png(file.path(FIG_DIR, paste0("Model_comparison_residuals_", set, ".png")),
      width = 3900, height = 4500, res = 300)
  par(mfrow = c(3, 3), mar = c(9, 4, 4, 1))

  for (ver in vers) {
    cat(sprintf("[%s] %s, version %s\n", format(Sys.time(), "%H:%M:%S"), set, ver))
    m   <- fit_ver(ver, f, d)
    sim <- simulateResiduals(m, n = 1000, plot = FALSE)
    draw_res(sim, d$family, ver)
    fits[[paste(set, ver)]] <- check_mod(m, sim, d, y, set, ver)

    cf <- summary(m)$coefficients$cond
    cfs[[paste(set, ver)]] <- data.frame(set = set, version = ver, term = rownames(cf),
                                         est = cf[, 1], p = cf[, 4], row.names = NULL)
  }
  dev.off()
}


# 4. Tables ---------------------------------------------------------------------
fit_tab <- do.call(rbind, fits)
fit_tab$dAIC <- ave(fit_tab$AIC, fit_tab$set, FUN = function(x) x - min(x))
row.names(fit_tab) <- NULL

# Coefficients of the three versions side by side
cf_all <- do.call(rbind, cfs)
wide <- function(v) {
  x <- cf_all[cf_all$version == v, c("set", "term", "est", "p")]
  names(x)[3:4] <- paste0(c("est_", "p_"), v)
  x
}
cf_tab <- merge(merge(wide("A"), wide("B")), wide("C"))
# TRUE when B or C changes the sign or the significance seen with A
cf_tab$sign_chg <- sign(cf_tab$est_B) != sign(cf_tab$est_A) |
                   sign(cf_tab$est_C) != sign(cf_tab$est_A)
cf_tab$sig_chg  <- (cf_tab$p_B < 0.05) != (cf_tab$p_A < 0.05) |
                   (cf_tab$p_C < 0.05) != (cf_tab$p_A < 0.05)

# Package versions, for the Methods
pkg_ver <- sapply(c("glmmTMB", "DHARMa"), function(p) as.character(packageVersion(p)))
options(width = 200)
cat("A = negative binomial | B = truncated | C = truncated + dispersion by family\n\n")
cat("-- Fit and residual tests --\n");  print(fit_tab, digits = 3, row.names = FALSE)
cat("\n-- Coefficients --\n");           print(cf_tab,  digits = 3, row.names = FALSE)
saveRDS(list(fit_tab = fit_tab, cf_tab = cf_tab, pkg_ver = pkg_ver), file.path(CACHE_DIR, "model_comparison.rds"))
cat("\nDone.\n")
