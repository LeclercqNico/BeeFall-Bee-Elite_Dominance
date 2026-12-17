###############################################################################
# 02b - ALA download
# Goal:   bee occurrences from the Atlas of Living Australia
# Author: Nicolas Leclercq
#
# Input:  ALA_EMAIL in the file .Renviron
# Output: data/01_raw/ALA/<date_time>/ with data.csv and galah_DL_info.csv
#
# Data used in the study: downloaded on 17 November 2026, taxon Apiformes,
# all ALA quality filters disabled
# https://biocache.ala.org.au/occurrences/search?&q=*%3A*&fq=%28lsid%3A%22https%3A%2F%2Fbiodiversity.org.au%2Fafd%2Ftaxa%2Fe19ca1ff-f46f-4ff3-a38a-8ad250c466e0%22%29&disableAllQualityFilters=true
#
# Each run creates a new folder with the records available on that day, which
# may differ from those used in the study.
###############################################################################

source(here::here("scripts", "00_Config.R"))

# 1. Download -----------------------------------------------------------------
email <- Sys.getenv("ALA_EMAIL")
ck(nzchar(email), "ALA email found in .Renviron")

raw_dir <- file.path(raw_root, "ALA", format(Sys.time(), "%Y%m%d_%H%M%S"))
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
BeeBDC::atlasDownloader(path = raw_dir, userEmail = email, atlas = "ALA", ALA_taxon = "Apiformes")

# 2. Move the files to the download folder ------------------------------------
dl_dir <- file.path(raw_dir, "ALA_galah_path", "galah_download_folder")
ck(dir.exists(dl_dir), "download folder created")
invisible(file.copy(list.files(dl_dir, full.names = TRUE), raw_dir, overwrite = TRUE))
ck(all(file.exists(file.path(raw_dir, c("data.csv", "galah_DL_info.csv")))), "ALA files present")
