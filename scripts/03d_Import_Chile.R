###############################################################################
# 03d - Import Chile
# Goal:   wild bees of Chile in the common format
# Author: Nicolas Leclercq
#
# Source: Lopez-Aliste et al. (2021) Ecology 102: e03377
# Input:  data/01_raw/Chile_Lopez-Aliste_2021/WildBeesChile.csv
# Output: data/02_standardized/source=Chile_Lopez-Aliste_2021/
###############################################################################

source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "03_Import_Functions.R"))

# 1. Read ---------------------------------------------------------------------
keep     <- get_cols()
map_from <- "coordinateUncertainty"
map_to   <- "coordinateUncertaintyInMeters"
rl  <- get_release("Chile_Lopez-Aliste_2021", default = "2021")
raw <- read_text(find_file(rl$dir, "WildBeesChile.csv"), c(keep, map_from))

out <- to_std(raw, keep, map_from, map_to, source = "Chile_Lopez-Aliste_2021") %>%
  mutate(dataSource = "Chile_Lopez-Aliste_2021")

# 2. Save ---------------------------------------------------------------------
start_release("Chile_Lopez-Aliste_2021", rl$rel)
write_std(out, "Chile_Lopez-Aliste_2021", rl$rel)

check_source("Chile_Lopez-Aliste_2021", rl$rel)
