###############################################################################
# 11 - Record flags
# Goal:   absence, basis of record, licence and GBIF coordinate issues
# Author: Nicolas Leclercq
#
# Input:  data/02_standardized/ (fields used by the four checks)
# Output: data/10_registries/record_flags_registry.rds
#
# Each distinct value is judged once. TRUE = the record passes.
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(arrow)
})
source(here::here("scripts", "00_Config.R"))

# 1. Settings -----------------------------------------------------------------
F_RF   <- file.path(reg_dir, "record_flags_registry.rds")

NAMES_AS_BASIS <- c(
  "J. S. Ascher", "Silveira", "Camargo", "Friese", "Pedro and Camargo", "Snelling", "R. R. Snelling",
  "F. A. Silveira", "F. A. Sliveira", "D. Urban", "K. S. Ramos", "A. J. C. Aguiar", "M. A. Gaiani",
  "J. G. Rozen", "M. L. Oliveira", "F. F. Oliveira", "A. Roig-Alsina", "G. Chavarria", "P. D. Hurd",
  "J. S. Moure", "G. Stage", "S. R. M. Pedro", "H. Friese", "M. S. Engel", "M. L. Olveira",
  "M. Fritz", "A. J. C. Aguiar, G. A. R. Melo")

BASIS_KEEP <- c(
  "Event", "HUMAN_OBSERVATION", "HumanObservation", "LIVING_SPECIMEN", "LivingSpecimen",
  "MACHINE_OBSERVATION", "MachineObservation", "MATERIAL_SAMPLE", "O", "Occurrence", "MaterialSample",
  "OBSERVATION", "Preserved Specimen", "PRESERVED_SPECIMEN", "preservedspecimen Specimen",
  "Preservedspecimen", "PreservedSpecimen", "preservedspecimen", "S", "Specimen", "Taxon", "UNKNOWN",
  "", NA, "NA", "LITERATURE", "None", "Pinned Specimen", "Voucher reared", "Emerged specimen",
  "pinned", "Pinned", "Muestra preservada", "Ejemplar conservado", "Ejemplar preservado",
  "Ejemplo preservado", "Especimen preservado", "Slide", "carded/pointed")

BAD_ISSUES <- c("COORDINATE_INVALID", "ZERO_COORDINATE")
PSEUDO_ISSUE <- "PSEUDODATA"

# 2. Distinct values ----------------------------------------------------------
cat("\n── Distinct values in the occurrence data ──\n")
ds  <- open_dataset(F_PARQUET, partitioning = hive_partition(source = utf8(), release = utf8()))
distinct_n <- function(cols) ds %>% group_by(across(all_of(cols))) %>% summarise(n = n(), .groups = "drop") %>% collect()

ic <- distinct_n(c("occurrenceStatus", "individualCount")) %>%
  mutate(zero = !is.na(suppressWarnings(as.numeric(individualCount))) & suppressWarnings(as.numeric(individualCount)) == 0)

v <- list(
  basis   = distinct_n("basisOfRecord"),
  absent  = ic %>% group_by(occurrenceStatus, zero) %>% summarise(n = sum(n), .groups = "drop"),
  license = distinct_n(c("license", "rights", "accessRights")),
  issue   = distinct_n("issue"))
v$basis   <- v$basis   %>% mutate(key = make_key(basisOfRecord))
v$absent  <- v$absent  %>% mutate(key = make_key(occurrenceStatus, zero))
v$license <- v$license %>% mutate(key = make_key(license, rights, accessRights))
v$issue   <- v$issue   %>% mutate(key = make_key(issue))
v <- lapply(v, function(x) x %>% group_by(key) %>% summarise(n = sum(n), across(-n, first), .groups = "drop"))

# 3. Basis of record ----------------------------------------------------------
x <- v$basis %>%
  mutate(basis_fixed = case_when(basisOfRecord %in% NAMES_AS_BASIS ~ "PreservedSpecimen",
                                 basisOfRecord %in% c("Yes", "No", "#REF!") ~ "UNKNOWN",
                                 TRUE ~ basisOfRecord))
norm <- function(z) {
  z <- if_else(validUTF8(z), z, iconv(z, "latin1", "UTF-8"))
  str_remove_all(str_to_lower(stringi::stri_trans_general(z, "Latin-ASCII")), "[ _]")
}
keep_norm <- norm(BASIS_KEEP[!is.na(BASIS_KEEP)])
v$basis <- x %>% mutate(flag_basis = is.na(basis_fixed) | norm(basis_fixed) %in% keep_norm)

# 4. Absences -----------------------------------------------------------------
x <- v$absent %>% mutate(individualCount = if_else(zero, "0", "1"))
f <- BeeBDC::flagAbsent(data = as.data.frame(x), PresAbs = "occurrenceStatus")
not_det  <- str_to_lower(str_replace_all(coalesce(x$occurrenceStatus, ""), "[ _]", "")) == "notdetected"
v$absent <- x %>% select(-individualCount) %>% mutate(flag_absent = f$.occurrenceAbsent & !not_det)

# 5. Licence ------------------------------------------------------------------
f <- BeeBDC::flagLicense(data = as.data.frame(v$license), strings_to_restrict = "all", excludeDataSource = NULL)
v$license <- v$license %>% mutate(flag_license = f$.unLicensed)

# 6. GBIF issues --------------------------------------------------------------
v$issue <- v$issue %>% mutate(flag_issue = !str_detect(coalesce(issue, ""), str_c(BAD_ISSUES, collapse = "|")),
                              is_pseudo  = str_detect(coalesce(issue, ""), PSEUDO_ISSUE))

# 7. Checks and save ----------------------------------------------------------
reg <- v
cat("\n── Checks ──\n")
ck(all(vapply(reg, function(x) !anyDuplicated(x$key), logical(1))), "one row per key in every table")
ck(!anyNA(reg$basis$flag_basis) && !anyNA(reg$absent$flag_absent) && !anyNA(reg$license$flag_license) && !anyNA(reg$issue$flag_issue),
   "every value has a verdict")
cat("\n── Records removed by each check (FALSE = removed) ──\n")
for (nm in names(reg)) {
  fl <- grep("^flag_", names(reg[[nm]]), value = TRUE)
  cat(sprintf("  %-8s removed: %s of %s distinct-value records\n", nm,
              format(sum(reg[[nm]]$n[!reg[[nm]][[fl]]]), big.mark = ","), format(sum(reg[[nm]]$n), big.mark = ",")))
}
cat("\n  All occurrenceStatus values and their verdict (flag_absent FALSE = removed; zero = individual count is 0):\n")
print(reg$absent %>% arrange(desc(n)) %>% select(occurrenceStatus, zero, flag_absent, n), n = 20)
cat("\n  Biggest basisOfRecord values removed:\n")
print(reg$basis %>% filter(!flag_basis) %>% arrange(desc(n)) %>% select(basisOfRecord, n) %>% head(15))
cat("\n  Biggest licences removed:\n")
print(reg$license %>% filter(!flag_license) %>% arrange(desc(n)) %>% select(license, rights, accessRights, n) %>% head(15))
saveRDS(reg, F_RF)
cat(sprintf("\n  Saved: %s\n", F_RF))
