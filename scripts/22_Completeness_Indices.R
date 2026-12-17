###############################################################################
# 22 - Sample completeness and coverage of the cells
# Goal:    Estimate, for each 100 km cell with sufficient data, the sample completeness (q0, estimated share of
#          species detected) and the sample coverage (q1, estimated share of presences that belong to
#          detected species), for all species and without the elite, in each period, with and without
#          iNaturalist. This is the slow step (about one hour). The table is saved in the cache folder and
#          read again by the next scripts; delete it to compute it again.
#          A cell has sufficient data when it has at least 5 species, 5 occupied 10 km sub-cells and more
#          presences than species. A presence is a species in a sub-cell.
# Input:   <IN_DIR>/records.rds, cells.rds (script 16)
# Output:  <CACHE_DIR>/indices.csv
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(iNEXT.4steps)

rec <- load_records()
rp  <- filter(rec, !is.na(cell), !is.na(sub))
rm(rec)

# 2. Indices -------------------------------------------------------------------
# One row per cell with sufficient data, for each species set (all species, without the
# elite), period and data set. one_cell() gives q0 and q1 of one cell from its table of
# presences (species x sub-cells).
one_cell <- function(d) {
  m <- unclass(table(d$sp_name, d$sub))
  r <- iNEXT.4steps::Completeness(data = m, datatype = "incidence_raw", q = c(0, 1), nboot = 0)
  tibble(cell = d$cell[1],
         q0 = r$Estimate.SC[r$Order.q == 0], q1 = r$Estimate.SC[r$Order.q == 1])
}

idx <- cached("indices", function() {
  expand_grid(grp = GRP[c(1, 3)], pe = PER, dat = DAT) %>%
    pmap(function(grp, pe, dat) {
      d  <- pres(rp, pe, dat, grp)
      ok <- enough(d)
      cat(sprintf("\nIndices: %s, %s, %s: %d cells\n", grp, pe, dat, length(ok)))
      d %>% filter(cell %in% ok) %>% split(~ cell) %>% map(one_cell) %>% list_rbind() %>%
        mutate(grp = grp, pe = pe, dat = dat)
    }) %>% list_rbind()
}) %>% mutate(cell = as.character(cell))

show(count(idx, grp, pe, dat, name = "n_cells"), "Cells with sufficient data in each case")
cat("\nDone.\n")
