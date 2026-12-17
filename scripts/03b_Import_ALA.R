###############################################################################
# 03b - Import ALA
# Goal:   ALA records in the common format
# Author: Nicolas Leclercq
#
# Source: Atlas of Living Australia, taxon Apiformes, 17 November 2026
#         query given in 02b_Download_ALA.R
# Input:  data/01_raw/ALA/<date>/data.csv and galah_DL_info.csv (02b_Download_ALA.R)
# Output: data/02_standardized/source=ALA/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Citation -----------------------------------------------------------------
keep <- get_cols()
rl   <- get_release("ALA")
info <- read_csv(find_file(rl$dir, "galah_DL_info.csv"), show_col_types = FALSE, progress = FALSE)
cat("  Citation: Atlas of Living Australia occurrence download at", info$search_url[1],
    "accessed on", as.character(info$download_date[1]), "\n")

# 2. Read ---------------------------------------------------------------------
f   <- find_file(rl$dir, "data.csv")
hdr <- names(read_csv(f, n_max = 0, show_col_types = FALSE, progress = FALSE))
lic <- hdr[str_detect(hdr, "(?i)^(licen[cs]e|rights|dataResourceLicen[cs]e)$")][1]
iss <- hdr[str_detect(hdr, "(?i)^(assertions|issue|qualityAssertion)$")][1]
cat("  licence column:", ifelse(is.na(lic), "NOT FOUND", lic), "| quality warnings column:", ifelse(is.na(iss), "NOT FOUND", iss), "\n")
if (is.na(lic) || is.na(iss))
  cat("  columns of the file that may hold them:", paste(hdr[str_detect(hdr, "(?i)licen|right|assert|issue|quality|flag")], collapse = ", "), "\n")
raw <- read_text(f, c(keep, "recordID", na.omit(c(lic, iss))))

out <- to_std(raw, keep, c("recordID", lic, iss)[!is.na(c("recordID", lic, iss))],
              c("recordId", "license", "issue")[!is.na(c("recordID", lic, iss))], source = "ALA") %>%
  mutate(dataSource = "ALA", rec_id = paste("ALA", "id", recordId, sep = "|"))

# 3. Save ---------------------------------------------------------------------
start_release("ALA", rl$rel)
write_std(out, "ALA", rl$rel)

check_source("ALA", rl$rel)
