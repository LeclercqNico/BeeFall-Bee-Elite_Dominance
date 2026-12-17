###############################################################################
# 03c - Import additional datasets
# Goal:   additional datasets of Dorey et al. (2023) in the common format
# Author: Nicolas Leclercq
#
# Source: Dorey et al. (2023), InputData folder of the repository
#         https://doi.org/10.25451/flinders.21709757
# Input:  data/01_raw/BeeBDC_Additional_Datasets/jbd_<name>_*.csv
# Output: data/02_standardized/source=BeeBDC_Additional_Datasets/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Files --------------------------------------------------------------------
keep  <- get_cols()
rl    <- get_release("BeeBDC_Additional_Datasets", default = "v1")
files <- list.files(rl$dir, pattern = "^jbd_.*\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No file jbd_*.csv in ", rl$dir, call. = FALSE)
start_release("BeeBDC_Additional_Datasets", rl$rel)

# 2. Read and save each dataset -----------------------------------------------
for (f in files) {
  tag <- sub("^jbd_([^_]+)_.*$", "\\1", basename(f))
  if (tag == basename(f)) stop("Cannot find the dataset name (expected jbd_TAG_xxx.csv): ", basename(f), call. = FALSE)
  cat("\n---", tag, "---\n")
  raw <- read_text(f, keep)
  out <- to_std(raw, keep, source = "BeeBDC_Additional_Datasets") %>% mutate(dataSource = tag, rec_id = paste(tag, rec_id, sep = "|"))
  write_std(out, "BeeBDC_Additional_Datasets", rl$rel, part = sub("\\.csv$", "", basename(f)))
}

check_source("BeeBDC_Additional_Datasets", rl$rel)
