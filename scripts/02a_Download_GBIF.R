###############################################################################
# 02a - GBIF download
# Goal:   retrieve the GBIF archive used in the study
# Author: Nicolas Leclercq
#
# Data:   GBIF Occurrence Download, 17 November 2026
#         https://doi.org/10.15468/dl.m7qvej
#         15,729,580 records, Darwin Core Archive (5 GB), CC BY-NC 4.0
#         Occurrence status: detected
#         Families: Andrenidae, Apidae, Colletidae, Halictidae, Megachilidae,
#                   Melittidae, Stenotritidae (Catalogue of Life)
# Output: data/01_raw/GBIF/20261117/dwca_Anthophila/occurrence.txt and meta.xml
#
# No GBIF account is needed. The files take several tens of GB of disk space.
###############################################################################

source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
key <- "0012914-261110092616502"

raw_dir <- file.path(raw_root, "GBIF", "20261117")
out_dir <- file.path(raw_dir, "dwca_Anthophila")
zip     <- file.path(raw_dir, paste0(key, ".zip"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Download -----------------------------------------------------------------
if (!file.exists(zip)) {
  rgbif::occ_download_get(key, path = raw_dir)
}
ck(file.exists(zip), "GBIF archive present")

# 3. Extract ------------------------------------------------------------------
# archive handles zip files larger than 4 GB on all systems
archive::archive_extract(zip, dir = out_dir, files = c("occurrence.txt", "meta.xml"))
ck(all(file.exists(file.path(out_dir, c("occurrence.txt", "meta.xml")))),
   "occurrence and meta files extracted")
