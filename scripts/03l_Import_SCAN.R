###############################################################################
# 03l - Import SCAN
# Goal:   SCAN records in the common format
# Author: Nicolas Leclercq
#
# Source: SCAN, obtained from
#         Dorey et al. (2023), InputData folder of the repository
#         https://doi.org/10.25451/flinders.21709757
# Input:  data/01_raw/SCAN/<archive>/occurrences.csv
# Output: data/02_standardized/source=SCAN/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Files --------------------------------------------------------------------
keep  <- get_cols()
rl    <- get_release("SCAN", default = "v1")
files <- list.files(rl$dir, pattern = "^occurrences\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(files) == 0) stop("No occurrences.csv in ", rl$dir, call. = FALSE)
start_release("SCAN", rl$rel)

# 2. Family from the archive name ---------------------------------------------
get_family <- function(f) {
  x <- sub("^webreq_DwC-A(?:-[^_]+)?_", "", basename(dirname(f)))
  x <- sub("_[0-9]+(?:-[0-9]+)?\\+?$", "", x)
  x <- sub("([A-Za-z]+idae)[0-9]+$", "\\1", x)
  x <- gsub("[^A-Za-z]+", "", x)
  if (nchar(x) == 0) "UnknownFamily" else x
}

# 3. Read and save ------------------------------------------------------------
# Records repeated between archives are written once
z <- function(x) coalesce(x, "")
seen_id <- character()
seen_ct <- character()
n_copy  <- 0; n_same_id <- 0

for (f in files) {
  fam <- get_family(f)
  cat("\n---", fam, "---\n")
  raw <- read_text(f, c(keep, "collectionCode"))
  out <- to_std(raw, keep, "collectionCode", "publisher", source = "SCAN") %>%
    mutate(dataSource = paste0("SCAN_", fam))

  ct   <- paste(out$rec_id, z(out$scientificName), z(out$decimalLatitude), z(out$decimalLongitude),
                z(out$eventDate), z(out$year), z(out$month), z(out$day), z(out$recordedBy), z(out$locality), sep = "|")
  is_copy <- ct %in% seen_ct
  is_same <- out$rec_id %in% seen_id & !is_copy
  seen_id <- c(seen_id, out$rec_id)
  seen_ct <- c(seen_ct, ct)
  out$rec_id[is_same] <- ct[is_same]
  cat(sprintf("  copies of a record of an earlier archive (removed): %s | same identifier, other content (kept): %s\n",
              format(sum(is_copy), big.mark = ","), format(sum(is_same), big.mark = ",")))
  n_copy <- n_copy + sum(is_copy); n_same_id <- n_same_id + sum(is_same)
  out <- out[!is_copy, ]

  write_std(out, "SCAN", rl$rel, part = paste0("SCAN_", basename(dirname(f))))
}

cat(sprintf("\nTotal: %s copies removed, %s records with a reused identifier kept\n",
            format(n_copy, big.mark = ","), format(n_same_id, big.mark = ",")))
rm(seen_id, seen_ct)

check_source("SCAN", rl$rel)
