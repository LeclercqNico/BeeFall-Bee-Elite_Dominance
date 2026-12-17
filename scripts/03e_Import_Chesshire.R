###############################################################################
# 03e - Import Chesshire et al. (2023)
# Goal:   North American records in the common format
# Author: Nicolas Leclercq
#
# Source: Chesshire et al. (2023), obtained from
#         Dorey et al. (2023), InputData folder of the repository
#         https://doi.org/10.25451/flinders.21709757
# Input:  data/01_raw/Chesshire_et_al_2023/NorAmer_highQual_only_ALLfamilies.csv
# Output: data/02_standardized/source=Chesshire_et_al_2023/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep <- get_cols()
rl   <- get_release("Chesshire_et_al_2023", default = "v1")
raw  <- read_text(find_file(rl$dir, "NorAmer_highQual_only_ALLfamilies.csv"), c(keep, "Source"))

# 2. Country codes written in the country column ------------------------------
cty  <- blank(raw$country)
is_c <- !is.na(cty) & str_detect(cty, "^[A-Za-z]{2}$")
cc0  <- if ("countryCode" %in% names(raw)) blank(raw$countryCode) else rep(NA_character_, nrow(raw))
raw$countryCode <- if_else(is_c & is.na(cc0), str_to_upper(cty), cc0)
raw$country     <- if_else(is_c, NA_character_, cty)
cat(sprintf("  country written as a 2-letter code: %s records (%.1f %%)\n",
            format(sum(is_c), big.mark = ","), 100 * mean(is_c)))
cat("  most frequent countries left in the country column:\n")
print(count(tibble(country = raw$country), country, sort = TRUE) %>% head(10))

# 3. Save ---------------------------------------------------------------------
if ("Source" %in% names(raw) && !("dataSource" %in% names(raw))) {
  out <- to_std(raw, keep, "Source", "dataSource", source = "Chesshire_et_al_2023")
} else {
  out <- to_std(raw, keep, source = "Chesshire_et_al_2023")
}
start_release("Chesshire_et_al_2023", rl$rel)
write_std(out, "Chesshire_et_al_2023", rl$rel)

check_source("Chesshire_et_al_2023", rl$rel)
