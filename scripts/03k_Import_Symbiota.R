###############################################################################
# 03k - Import Symbiota
# Goal:   Symbiota records in the common format
# Author: Nicolas Leclercq
#
# Source: Ecdysis portal (2026)
#         https://ecdysis.org/collections/search/index.php
# Input:  data/01_raw/Symbiota/<archive>/occurrences.csv
# Output: data/02_standardized/source=Symbiota/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Files --------------------------------------------------------------------
keep  <- get_cols()
rl    <- get_release("Symbiota", default = "v1")
files <- list.files(rl$dir, pattern = "^occurrences\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("No occurrences.csv in ", rl$dir, call. = FALSE)
start_release("Symbiota", rl$rel)

# 2. Read and save each archive -----------------------------------------------
for (f in files) {
  cat("\n---", basename(dirname(f)), "---\n")
  raw <- read_text(f, c(keep, "collectionCode"))
  out <- to_std(raw, keep, "collectionCode", "publisher", source = "Symbiota") %>%
    mutate(dataSource = "Symbiota")
  write_std(out, "Symbiota", rl$rel, part = paste0("Symbiota_", basename(dirname(f))))
}

check_source("Symbiota", rl$rel)
