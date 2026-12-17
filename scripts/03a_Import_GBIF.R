###############################################################################
# 03a - Import GBIF
# Goal:   GBIF records in the common format
# Author: Nicolas Leclercq
#
# Source: GBIF.org (17 November 2026) GBIF Occurrence Download
#         https://doi.org/10.15468/dl.m7qvej
# Input:  data/01_raw/GBIF/<date>/<folder>/occurrence.txt (02a_Download_GBIF.R)
# Output: data/02_standardized/source=GBIF/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Files --------------------------------------------------------------------
keep  <- get_cols()
rl    <- get_release("GBIF")
files <- list.files(rl$dir, pattern = "^occurrence\\.txt$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("No occurrence.txt in ", rl$dir, call. = FALSE)
start_release("GBIF", rl$rel)

# 2. Read and save by blocks of one million rows ------------------------------
for (f in files) {
  fam <- sub("^dwca_", "", basename(dirname(f)))
  cat("\n---", fam, "---\n")
  save_block <- function(x, pos) {
    out <- to_std(select(x, any_of(keep)), keep, source = "GBIF") %>% mutate(dataSource = paste0("GBIF_", fam))
    write_std(out, "GBIF", rl$rel, part = sprintf("%s_row%09d", fam, as.integer(pos)))
  }
  read_chunks(f, save_block, delim = "\t", quote = "", size = 1e6)
}

check_source("GBIF", rl$rel)
