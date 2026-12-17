###############################################################################
# 03i - Import iDigBio
# Goal:   iDigBio records in the common format
# Author: Nicolas Leclercq
#
# Source: iDigBio occurrence download (2026), https://www.idigbio.org
# Input:  data/01_raw/iDigBio/occurrence_raw.csv
# Output: data/02_standardized/source=iDigBio/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Columns ------------------------------------------------------------------
# Priority between prefixes: dwc, idigbio, gbif
keep <- get_cols()
rl   <- get_release("iDigBio", default = "v1")
f_in <- find_file(rl$dir, "occurrence_raw.csv")

hdr <- names(read_delim(f_in, delim = ",", n_max = 0, col_types = cols(), progress = FALSE))
cols <- tibble(raw = hdr, clean = str_remove(hdr, "^(dwc:|idigbio:|gbif:)"),
               pri = case_when(str_starts(hdr, "dwc:") ~ 1, str_starts(hdr, "idigbio:") ~ 2,
                               str_starts(hdr, "gbif:") ~ 3, TRUE ~ 4)) %>%
  filter(clean %in% keep) %>%
  group_by(clean) %>% slice_min(pri, n = 1, with_ties = FALSE) %>% ungroup()
cat(sprintf("  common columns found in the file: %d of %d\n", nrow(cols), length(keep)))
cat("  common columns NOT in the file:", paste(setdiff(keep, cols$clean), collapse = ", "), "\n")

lic <- intersect(c("dcterms:license", "dc:rights", "dcterms:rights"), hdr)
cat("  licence columns found:", paste(lic, collapse = ", "), "\n")

# 2. Read ---------------------------------------------------------------------
raw <- read_text(f_in, c(cols$raw, lic))
names(raw) <- coalesce(cols$clean[match(names(raw), cols$raw)], names(raw))

lic_all <- c(intersect("license", names(raw)), lic)
raw$license <- do.call(coalesce, lapply(lic_all, function(x) blank(raw[[x]])))
raw <- raw %>% select(-any_of(lic))
out <- to_std(raw, keep, source = "iDigBio") %>% mutate(dataSource = "iDigBio")

# 3. Save ---------------------------------------------------------------------
start_release("iDigBio", rl$rel)
write_std(out, "iDigBio", rl$rel)

check_source("iDigBio", rl$rel)
