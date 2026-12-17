###############################################################################
# 15 - Which records come from iNaturalist?
# Goal:    Records of iNaturalist (community photographs) reach the database through
#          several sources.
#          This script
#            A  searches every text column of the standardized data for
#               iNaturalist, and shows in which columns and sources they appear.
#               For GBIF, it also reads columns of the downloaded files that are
#               not kept in the standardized data (such as the dataset identifier)
#               and links them with the GBIF record number (gbifID)
#            B  finds, for each record of the article, whether ANY of its copies
#               comes from iNaturalist, including the copies removed as duplicates
#          This is the slowest script of the series (it reads the raw files): its
#          result is saved and the other scripts only read it.
# Input:   <DATA_ROOT>/02_standardized      one parquet file per source, release, part
#          <DATA_ROOT>/30_build/flat        every record with the first filter that removes it
#          <DATA_ROOT>/40_products/world_public and sources_in_products.csv
#          <IN_DIR>/dominance_records.rds   (script 14)
#          <DATA_ROOT>/01_raw               the files as downloaded (for GBIF: occurrence.txt
#                                           and the dataset descriptions in the folder dataset/)
# Output:  <CACHE_DIR>/platform_flags.rds   one row per record: from_/only_/kept_ for iNaturalist
# Author:   Nicolas Leclercq
###############################################################################

# 1. Setup ---------------------------------------------------------------------
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "13_Article_Setup.R"))
library(stringr)
library(arrow)

STD_DIR  <- file.path(DATA_ROOT, "02_standardized")
RAW_DIR  <- file.path(DATA_ROOT, "01_raw")
FLAT_DIR <- file.path(DATA_ROOT, "30_build", "flat")
F_FLAGS  <- file.path(CACHE_DIR, "platform_flags.rds")
invisible(need(file.path(IN_DIR, "dominance_records.rds"), "14_Dominance_Input.R"))
if (file.exists(F_FLAGS)) stop("platform_flags.rds already exists: delete it to scan the raw files again.", call. = FALSE)

# Text that points to iNaturalist: the full name with any capitals, the short name "iNat"
# with its exact capitals.
PAT <- c(inat = "(?i:inaturalist)|\\biNat\\b")

# Columns that say where a record comes from. A hit in another column (for
# example a sequence link on a museum specimen) is reported but does not define
# the origin. "raw:" marks the columns read from the downloaded GBIF files;
# raw:datasetTitle is the title of the dataset of the record.
ORIG <- c("institutionCode", "occurrenceID", "datasetName", "publisher",
          "raw:datasetTitle", "raw:collectionCode", "raw:publisher")
RAW_COLS <- c("gbifID", "datasetKey", "collectionCode", "publisher", "rightsHolder",
              "ownerInstitutionCode", "associatedSequences", "references")

has <- function(v, p) coalesce(str_detect(v, PAT[[p]]), FALSE)

# Rows of a table that mention a platform, in any of the columns given.
# id = one value per row, returned with the hits.
find_hits <- function(x, cols, id, prefix = "") {
  map(cols, function(col) {
    v <- as.character(x[[col]])
    u <- unique(v)                         # each distinct text is tested once
    map(names(PAT), function(p) {
      i <- which(v %in% u[has(u, p)])
      if (length(i) == 0) return(NULL)
      tibble(id = id[i], plat = p, col = paste0(prefix, col), val = str_trunc(v[i], 100))
    }) %>% list_rbind()
  }) %>% list_rbind()
}

# 2. Search every text column of the standardized data --------------------
# A record is identified by its file (part) and its row number (row_id), the
# same identifiers as in the table of all records (flat).
files <- list.files(STD_DIR, pattern = "\\.parquet$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)

scan_file <- function(f) {
  src  <- str_match(f, "source=([^/\\\\]+)")[, 2]
  rel  <- str_match(f, "release=([^/\\\\]+)")[, 2]
  part <- paste(src, rel, sub("\\.parquet$", "", basename(f)), sep = "|")
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M"), part))
  x    <- read_parquet(f)
  cols <- names(x)[map_lgl(x, ~ is.character(.x) || is.factor(.x))]
  hit  <- find_hits(x, cols, seq_len(nrow(x)))
  if (nrow(hit) > 0) hit <- hit %>% rename(row_id = id) %>% mutate(part = part)
  # the GBIF record number links these rows to the downloaded files
  gid  <- if (src == "GBIF") tibble(part = part, row_id = seq_len(nrow(x)), gbifID = as.character(x$gbifID))
  list(size = tibble(src = src, part = part, n_all = nrow(x), cols = paste(names(x), collapse = ", ")),
       hit  = hit, gid = gid)
}

scan <- map(files, scan_file)
size <- map(scan, "size") %>% list_rbind()
hit  <- map(scan, "hit") %>% list_rbind()
gid  <- map(scan, "gid") %>% list_rbind()
rm(scan); invisible(gc())

# 2b. The downloaded GBIF files ------------------------------------------------
# One folder per release and per download. The files are too large to be read in
# one go: they are read in blocks, keeping only the columns of RAW_COLS.
raw_f <- list.files(file.path(RAW_DIR, "GBIF"), pattern = "^occurrence\\.txt$", recursive = TRUE, full.names = TRUE)
rels  <- unique(str_split_i(gid$part, fixed("|"), 2))
raw_f <- raw_f[basename(dirname(dirname(raw_f))) %in% rels]      # releases used in the standardized data
stopifnot(length(raw_f) > 0)
CHUNK <- 500000      # rows per block

# Title of a dataset, from its description file in the download
ds_title <- function(f) {
  x <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
  str_squish(str_match(x, "<title[^>]*>(.*?)</title>")[, 2])
}

scan_raw <- function(f) {
  xml <- list.files(file.path(dirname(f), "dataset"), pattern = "\\.xml$", full.names = TRUE)
  ttl <- tibble(datasetKey = sub("\\.xml$", "", basename(xml)), datasetTitle = map_chr(xml, ds_title))
  hdr <- str_split_1(readLines(f, n = 1), "\t")
  use <- intersect(RAW_COLS, hdr)
  stopifnot(all(c("gbifID", "datasetKey") %in% use))
  one_block <- function(x, pos) {
    cat(sprintf("[%s] raw %s: row %s\n", format(Sys.time(), "%H:%M"), basename(dirname(f)),
                format(pos, big.mark = ",")))
    x <- x %>% left_join(ttl, by = "datasetKey")
    find_hits(x, setdiff(names(x), c("gbifID", "datasetKey")), x$gbifID, prefix = "raw:")
  }
  res <- read_delim_chunked(f, ListCallback$new(one_block), delim = "\t", quote = "",
                            chunk_size = CHUNK, progress = FALSE,
                            col_types = do.call(cols_only, setNames(map(use, ~ col_character()), use)))
  list_rbind(res)
}

raw_hit <- map(raw_f, scan_raw) %>% list_rbind()
invisible(gc())
if (nrow(raw_hit) > 0) {
  raw_hit <- raw_hit %>%
    rename(gbifID = id) %>%
    inner_join(gid, by = "gbifID", relationship = "many-to-many") %>%
    select(part, row_id, plat, col, val)
  hit <- bind_rows(hit, raw_hit)
}
rm(gid, raw_hit); invisible(gc())
stopifnot(nrow(hit) > 0)
hit <- hit %>% mutate(src = str_remove(part, "\\|.*$"))

# One row per record and platform: found in an origin column, or only elsewhere
rec_hit <- hit %>%
  group_by(part, row_id, src, plat) %>%
  summarise(orig = any(col %in% ORIG), cols = paste(sort(unique(col)), collapse = "+"), .groups = "drop")
rm(hit); invisible(gc())

fl <- open_dataset(FLAT_DIR, partitioning = hive_partition(source = utf8()))

# 3. Records of the article: does ANY copy come from iNaturalist? ---------------
# Duplicates are records with the same species, point (6 decimals) and date.
# Only one copy is kept. All copies are read again here.
KEY <- c("acc_id", "lat8", "lon8", "eventDate_clean")

dom   <- readRDS(file.path(IN_DIR, "dominance_records.rds"))
n_dom <- nrow(dom)
yrs   <- range(dom$year_clean)
rm(dom); invisible(gc())

rec <- open_dataset(file.path(PROD_DIR, "world_public")) %>%
  filter(date_ok, !is_pseudo, year_clean >= yrs[1], year_clean <= yrs[2]) %>%
  select(all_of(KEY), sp_name = bbc_accepted, year_clean, BeeFallSource) %>%
  collect() %>%
  mutate(lat8 = round(lat8, 6), lon8 = round(lon8, 6))
stopifnot(nrow(rec) == n_dom, !anyDuplicated(rec[KEY]))

# All the copies: records passing every filter except the date
src_tab <- read_csv(file.path(PROD_DIR, "sources_in_products.csv"), show_col_types = FALSE)
flags   <- rec_hit %>% filter(orig) %>%
  select(part, row_id, plat) %>%
  mutate(v = TRUE) %>%
  pivot_wider(names_from = plat, values_from = v, values_fill = FALSE)
for (p in setdiff(names(PAT), names(flags))) flags[[p]] <- FALSE    # platform never found

cop <- fl %>%
  filter(pass_nodate) %>%
  select(part, row_id, BeeFallSource, n_filled, all_of(KEY)) %>%
  collect() %>%
  mutate(lat8 = round(lat8, 6), lon8 = round(lon8, 6),
         prio = src_tab$prio[match(BeeFallSource, src_tab$src)]) %>%
  semi_join(rec, by = KEY) %>%
  left_join(flags, by = c("part", "row_id"), relationship = "one-to-one") %>%
  mutate(across(all_of(names(PAT)), ~ coalesce(.x, FALSE)))

# The copy that was kept, chosen with the same rule as in the data products:
# the most filled record, then the preferred source, then the first in the files
kept <- cop %>%
  arrange(desc(n_filled), prio, part, row_id) %>%
  distinct(across(all_of(KEY)), .keep_all = TRUE) %>%
  select(all_of(KEY), src_kept = BeeFallSource, all_of(names(PAT))) %>%
  rename_with(~ paste0("kept_", .x), all_of(names(PAT)))

rec <- rec %>% left_join(kept, by = KEY, relationship = "one-to-one")
stopifnot(!anyNA(rec$src_kept), all(rec$src_kept == rec$BeeFallSource))   # same copy as in the product
rec <- rec %>% select(-src_kept)
rm(kept); invisible(gc())

#   from_x   at least one copy comes from the platform
#   only_x   every copy comes from the platform (lost if the platform did not exist)
for (p in names(PAT)) {
  with_p <- cop %>% filter(.data[[p]])  %>% distinct(across(all_of(KEY))) %>% mutate(w = TRUE)
  other  <- cop %>% filter(!.data[[p]]) %>% distinct(across(all_of(KEY))) %>% mutate(o = TRUE)
  rec <- rec %>%
    left_join(with_p, by = KEY, relationship = "one-to-one") %>%
    left_join(other,  by = KEY, relationship = "one-to-one") %>%
    mutate("from_{p}" := coalesce(w, FALSE),
           "only_{p}" := coalesce(w, FALSE) & !coalesce(o, FALSE)) %>%
    select(-w, -o)
}
rm(cop, flags, rec_hit); invisible(gc())

# Summary printed in the log (the numbers of the article are computed in script 24)
show(rec %>% summarise(n = n(), pct_from = round(100 * mean(from_inat), 1),
                       pct_only = round(100 * mean(only_inat), 1)),
     "Records of the article: any copy (from) or every copy (only) comes from iNaturalist")

# One row per record of the article, to be joined by species, point and date
saveRDS(rec, F_FLAGS)

cat(sprintf("\nDone. Flags saved in %s\n", F_FLAGS))
