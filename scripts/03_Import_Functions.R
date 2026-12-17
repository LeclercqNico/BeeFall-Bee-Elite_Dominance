###############################################################################
# 03 - Import functions
# Goal:   common format for all occurrence sources
# Author: Nicolas Leclercq
#
# Input:  loaded by the scripts 03a to 03m
# Output: functions only
#
# Each source is saved with the same columns, as text, in
# data/02_standardized/source=<source>/release=<release>/<part>.parquet
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(arrow)
})

# 1. Common columns -----------------------------------------------------------
COLS_STD <- c(
  "gbifID", "occurrenceID", "recordId", "recordedBy", "id", "catalogNumber", "otherCatalogNumbers",
  "publisher", "institutionCode", "collectionID", "datasetName", "dataSource", "BeeFallSource",
  "scientificName", "genus", "specificEpithet", "species", "acceptedScientificName",
  "scientificNameAuthorship", "taxonRank",
  "decimalLatitude", "decimalLongitude", "verbatimLatitude", "verbatimLongitude",
  "country", "countryCode", "locality", "stateProvince",
  "eventDate", "verbatimEventDate", "year", "month", "day",
  "basisOfRecord", "recordNumber", "individualCount", "samplingProtocol", "sex", "occurrenceStatus",
  "coordinateUncertaintyInMeters", "issue", "rights", "license", "accessRights")

get_cols <- function() COLS_STD

# 2. Files and releases -------------------------------------------------------
# A dated sub-folder of data/01_raw/<source>/ is a release; the most recent is used
get_release <- function(name, default = "v1") {
  d0 <- file.path(raw_root, name)
  if (!dir.exists(d0)) stop("Folder not found: ", d0, call. = FALSE)
  sub <- list.dirs(d0, recursive = FALSE, full.names = FALSE)
  ok  <- str_detect(sub, "^[0-9]{4}-?[0-9]{2}-?[0-9]{2}")
  sub <- sub[ok]
  key <- str_sub(str_remove_all(sub, "[^0-9]"), 1, 14)
  rel <- if (length(sub) > 0) sub[order(key, sub)][length(sub)] else default
  d   <- if (length(sub) > 0) file.path(d0, rel) else d0
  cat(sprintf("  Source %s | release %s | folder %s\n", name, rel, d))
  list(rel = rel, dir = d)
}

find_file <- function(dir, name) {
  f <- list.files(dir, recursive = TRUE, full.names = TRUE)
  f <- f[basename(f) == name]
  if (length(f) == 0) stop("File not found: ", name, " (looked in ", dir, ")", call. = FALSE)
  if (length(f) > 1) cat(sprintf("  %d copies of %s found, the last one is used\n", length(f), name))
  f <- sort(f, decreasing = TRUE)[1]
  cat(sprintf("  Input file: %s\n", f))
  f
}

# 3. Reading ------------------------------------------------------------------
read_text <- function(file, wanted = NULL, delim = ",", quote = "\"", enc = "UTF-8") {
  loc <- locale(encoding = enc)
  hdr <- names(read_delim(file, delim = delim, quote = quote, n_max = 0, col_types = cols(),
                          locale = loc, progress = FALSE, show_col_types = FALSE))
  use <- if (is.null(wanted)) hdr else intersect(wanted, hdr)
  if (length(hdr) == 1 || length(use) == 0)
    stop("No wanted column found in ", basename(file), ". The file has ", length(hdr), " column(s); first one: ",
         str_trunc(hdr[1], 80), "\nThe separator is probably not the right one (delim = ", encodeString(delim), ").", call. = FALSE)
  cat(sprintf("  columns in the file: %d | read: %d\n", length(hdr), length(use)))
  skipped <- setdiff(hdr, use)
  if (length(skipped) > 0)
    cat("  not read:", paste(head(skipped, 25), collapse = ", "), if (length(skipped) > 25) paste0(", ... (", length(skipped), " in total)"), "\n")
  suppressWarnings(
    read_delim(file, delim = delim, quote = quote, col_select = all_of(use),
               col_types = cols(.default = col_character()), na = c("", "NA"),
               locale = loc, progress = FALSE, show_col_types = FALSE))
}

read_chunks <- function(file, fun, delim = ",", quote = "\"", enc = "UTF-8", size = 1e6) {
  read_delim_chunked(file, SideEffectChunkCallback$new(fun), chunk_size = size,
                     delim = delim, quote = quote, locale = locale(encoding = enc),
                     col_types = cols(.default = col_character()), na = c("", "NA"),
                     progress = FALSE)
  invisible(NULL)
}

blank <- function(x) {
  x <- str_squish(x)
  if_else(x %in% c("", "NA", "Na", "na"), NA_character_, x)
}

# 4. Common format and record identifier --------------------------------------
# Identifier: occurrenceID, else catalogue number, else record content
add_rec_id <- function(d) {
  ne <- function(x) !is.na(x) & str_squish(x) != ""
  z  <- function(x) coalesce(x, "")
  d$rec_id <- case_when(
    ne(d$occurrenceID)  ~ paste(d$BeeFallSource, "occ", z(d$institutionCode), z(d$collectionID), d$occurrenceID, sep = "|"),
    ne(d$catalogNumber) ~ paste(d$BeeFallSource, "cat", z(d$institutionCode), z(d$collectionID), d$catalogNumber, sep = "|"),
    TRUE ~ paste(d$BeeFallSource, "row", z(d$scientificName), z(d$species), z(d$decimalLatitude),
                 z(d$decimalLongitude), z(d$eventDate), z(d$year), z(d$month), z(d$day),
                 z(d$recordedBy), z(d$locality), sep = "|"))
  dup <- d$rec_id %in% d$rec_id[duplicated(d$rec_id)]
  d$rec_id[dup] <- paste(d$rec_id[dup], z(d$scientificName[dup]), z(d$decimalLatitude[dup]), z(d$decimalLongitude[dup]),
                         z(d$eventDate[dup]), z(d$year[dup]), z(d$month[dup]), z(d$day[dup]),
                         z(d$recordedBy[dup]), z(d$locality[dup]), sep = "|")
  d$rec_id <- paste0(d$rec_id, if_else(ave(seq_along(d$rec_id), d$rec_id, FUN = seq_along) > 1L,
                                       paste0("#", ave(seq_along(d$rec_id), d$rec_id, FUN = seq_along)), ""))
  d
}

to_std <- function(raw, keep, map_from = character(), map_to = character(), source) {
  stopifnot(length(map_from) == length(map_to))
  out <- raw %>% select(any_of(keep))
  lost <- map_from[!map_from %in% names(raw)]
  if (length(lost) > 0) cat("  WARNING: column(s) to copy not found in the data:", paste(lost, collapse = ", "), "\n")
  for (i in seq_along(map_from)) {
    if (map_from[i] %in% names(raw)) out[[map_to[i]]] <- raw[[map_from[i]]]
  }
  out$BeeFallSource <- source
  miss <- setdiff(keep, names(out))
  if (length(miss) > 0) out[miss] <- NA_character_
  out <- out %>%
    select(all_of(unique(c(keep, "BeeFallSource")))) %>%
    mutate(across(everything(), as.character)) %>%
    add_rec_id()
  out
}

# 5. Writing ------------------------------------------------------------------
start_release <- function(name, rel) {
  d <- file.path(std_root, paste0("source=", name), paste0("release=", rel))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  old <- list.files(d, pattern = "\\.parquet$", full.names = TRUE)
  if (length(old) > 0) {
    unlink(old)
    cat(sprintf("  removed %d file(s) of an earlier run of this release\n", length(old)))
  }
  d
}

write_std <- function(out, name, rel, part = name) {
  stopifnot(nrow(out) > 0)
  d <- file.path(std_root, paste0("source=", name), paste0("release=", rel))
  stopifnot(dir.exists(d))
  f <- file.path(d, paste0(str_replace_all(part, "[^A-Za-z0-9._-]+", "_"), ".parquet"))
  write_parquet(out, f)
  cat(sprintf("  Saved: %s\n  %s rows x %d columns | identifier shared by several rows: %.2f %%\n",
              f, format(nrow(out), big.mark = ","), ncol(out), 100 * mean(duplicated(out$rec_id))))
  invisible(f)
}

# 6. Summary of an imported source --------------------------------------------
check_source <- function(name, rel, also = NULL) {
  d  <- file.path(std_root, paste0("source=", name), paste0("release=", rel))
  fs <- list.files(d, pattern = "\\.parquet$", full.names = TRUE)
  stopifnot(length(fs) > 0)
  cat("\n", strrep("=", 78), "\nCHECK OF THE SOURCE ", name, " | release ", rel, " | ", length(fs), " file(s)\n",
      strrep("=", 78), "\n", sep = "")
  KEY <- c("scientificName", "genus", "species", "specificEpithet", "decimalLatitude", "decimalLongitude",
           "coordinateUncertaintyInMeters", "country", "countryCode", "stateProvince", "locality",
           "eventDate", "year", "month", "day", "basisOfRecord", "occurrenceStatus", "individualCount",
           "recordedBy", "institutionCode", "catalogNumber", "occurrenceID", "license", "issue")
  yr_max <- as.integer(format(Sys.Date(), "%Y"))
  mojibake <- "\\u00C3[\\u0080-\\u00BF]|\\uFFFD|\\u00E2\\u20AC"
  num <- function(x) suppressWarnings(as.numeric(x))
  one <- function(f) {
    x <- read_parquet(f)
    la <- num(x$decimalLatitude); lo <- num(x$decimalLongitude); yr <- num(x$year)
    list(n = nrow(x),
         fill = colSums(!is.na(x[KEY])),
         miss_cols = setdiff(c(COLS_STD, "rec_id"), names(x)),
         dup_id = sum(duplicated(x$rec_id)),
         bad = c(lat_not_number = sum(!is.na(x$decimalLatitude) & is.na(la)),
                 lon_not_number = sum(!is.na(x$decimalLongitude) & is.na(lo)),
                 lat_out_of_range = sum(abs(la) > 90, na.rm = TRUE),
                 lon_out_of_range = sum(abs(lo) > 180, na.rm = TRUE),
                 lat_lon_both_zero = sum(la == 0 & lo == 0, na.rm = TRUE),
                 year_not_valid = sum(!is.na(x$year) & (is.na(yr) | yr < 1500 | yr > yr_max)),
                 countryCode_not_2_letters = sum(!is.na(x$countryCode) & !str_detect(x$countryCode, "^[A-Za-z]{2}$")),
                 wrong_encoding_name = sum(str_detect(coalesce(x$scientificName, ""), mojibake)),
                 wrong_encoding_locality = sum(str_detect(coalesce(x$locality, ""), mojibake)),
                 wrong_encoding_collector = sum(str_detect(coalesce(x$recordedBy, ""), mojibake))),
         basis = count(x, basisOfRecord),
         src = count(x, BeeFallSource),
         ex = x[sample(nrow(x), min(nrow(x), 1000)), KEY])
  }
  res  <- lapply(fs, one)
  n    <- sum(vapply(res, function(r) r$n, numeric(1)))
  fill <- Reduce(`+`, lapply(res, function(r) r$fill))
  bad  <- Reduce(`+`, lapply(res, function(r) r$bad))
  ex   <- bind_rows(lapply(res, function(r) r$ex))
  stopifnot(n > 0)
  eg <- vapply(KEY, function(k) { v <- ex[[k]][!is.na(ex[[k]])]; if (length(v) == 0) "" else str_trunc(v[sample(length(v), 1)], 38) }, character(1))
  tb <- tibble(column = KEY, filled_pct = round(100 * fill / n, 1), example = unname(eg))
  cat(sprintf("Records: %s\n\n", format(n, big.mark = ",")))
  print(as.data.frame(tb), row.names = FALSE, right = FALSE)
  bs <- bind_rows(lapply(res, function(r) r$basis)) %>% group_by(basisOfRecord) %>% summarise(n = sum(n), .groups = "drop") %>% arrange(desc(n))
  cat("\nbasisOfRecord (the most frequent values):\n"); print(as.data.frame(head(bs, 8)), row.names = FALSE)
  sr <- bind_rows(lapply(res, function(r) r$src)) %>% group_by(BeeFallSource) %>% summarise(n = sum(n), .groups = "drop")
  cat("\nBeeFallSource:\n"); print(as.data.frame(sr), row.names = FALSE)
  grp <- function(...) max(fill[c(...)]) / n
  essential <- c(name = grp("scientificName", "species", "genus"),
                 latitude = grp("decimalLatitude"), longitude = grp("decimalLongitude"),
                 country = grp("country", "countryCode"), date = grp("eventDate", "year"),
                 basisOfRecord = grp("basisOfRecord"))
  cat("\nEssential information (share of records that have it):\n")
  print(round(100 * essential, 1))
  ok <- TRUE
  if (essential[["name"]] == 0) stop("This source has no name at all: ", name, call. = FALSE)
  for (k in names(essential)[essential == 0]) { cat("CHECK: nothing filled for", k, "- is it normal for this source?\n"); ok <- FALSE }
  for (k in names(essential)[essential > 0 & essential < 0.5]) { cat(sprintf("CHECK: only %.0f %% of the records have %s\n", 100 * essential[[k]], k)); ok <- FALSE }
  for (k in names(bad)[bad > 0]) { cat(sprintf("CHECK: %s = %s records (%.2f %%)\n", k, format(bad[[k]], big.mark = ","), 100 * bad[[k]] / n)); ok <- FALSE }
  miss <- unique(unlist(lapply(res, function(r) r$miss_cols)))
  if (length(miss) > 0) { cat("CHECK: columns missing in the files:", paste(miss, collapse = ", "), "\n"); ok <- FALSE }
  gl  <- tryCatch(open_dataset(d) %>% summarise(n = n(), n_id = n_distinct(rec_id)) %>% collect(), error = function(e) NULL)
  dup <- if (is.null(gl)) sum(vapply(res, function(r) r$dup_id, numeric(1))) else gl$n - gl$n_id
  if (dup > 0) { cat(sprintf("CHECK: %s records share their identifier with another record of the release\n", format(dup, big.mark = ","))); ok <- FALSE }
  unk <- setdiff(sr$BeeFallSource, c(name, also))
  if (length(unk) > 0) { cat("CHECK: unexpected values in BeeFallSource:", paste(unk, collapse = ", "), "\n"); ok <- FALSE }
  if (ok) cat("No problem found. Still look at the examples above.\n")
  invisible(tb)
}
