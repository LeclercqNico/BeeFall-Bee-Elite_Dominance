###############################################################################
# 06 - Names
# Goal:   accepted taxon for each written scientific name
# Author: Nicolas Leclercq
#
# Input:  data/02_standardized/ (name fields only)
#         data/00_ref/ (taxonomy and name lookup)
#         01a_Name_Corrections.R
# Output: data/10_registries/names_registry.rds
###############################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(arrow)
})
source(here::here("scripts", "00_Config.R"))
source(here::here("scripts", "01a_Name_Corrections.R"), encoding = "UTF-8")

# 1. Reference taxonomy -------------------------------------------------------
REG_FILE <- file.path(reg_dir, "names_registry.rds")

tax      <- ref("tax") %>% mutate(acc_id = if_else(accid == 0 | is.na(accid), id, accid))
name_lut <- ref("name_lut")
ck(all(c("raw", "acc_id", "how") %in% names(name_lut)), "name_lut has the columns raw, acc_id, how")
ck(!anyDuplicated(name_lut$raw), "name_lut: one row per written name")
cat(sprintf("  Reference version used: %s\n", REF_VER))

# 2. Distinct names -----------------------------------------------------------
ds   <- open_dataset(F_PARQUET, partitioning = hive_partition(source = utf8(), release = utf8()))
have <- intersect(NAME_COLS, names(ds))
nm   <- ds %>% select(all_of(have)) %>% distinct() %>% collect() %>% as_tibble()
for (cl in setdiff(NAME_COLS, names(nm))) nm[[cl]] <- NA_character_
nm <- nm %>%
  mutate(across(all_of(NAME_COLS), as.character),
         name_key = make_key(scientificName, species, genus, specificEpithet,
                             acceptedScientificName, scientificNameAuthorship)) %>%
  distinct(name_key, .keep_all = TRUE) %>%
  rename_with(~ paste0("former_", .x), all_of(NAME_COLS))
cat(sprintf("  distinct name combinations in the data: %d\n", nrow(nm)))

# 3. Candidate names ----------------------------------------------------------
# Several forms of each name, from the most to the least precise
todo <- nm

cap <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
tidy <- function(x) x %>% str_remove_all("[“”‘’\"]") %>% str_squish() %>% na_if("")
first_two <- function(x) {
  x  <- x %>% str_remove("\\|\\|.*$") %>% str_remove_all("[“”‘’\"]") %>%
    str_remove_all("\\([A-Za-z-]+\\)") %>%
    str_replace_all("[._]", " ") %>% str_squish() %>%
    str_remove("^[A-Z][a-z-]+(inae|idae|ini) (?=[A-Z])") %>%
    str_replace("^([A-Z][a-z-]+) [A-Z][a-z-]+ (?=[a-z])", "\\1 ")
  w1 <- word(x, 1); w2 <- word(x, 2)
  if_else(!is.na(w1) & !is.na(w2) & str_detect(w2, "^[a-z][a-z-]+$"), paste(cap(w1), w2), NA_character_)
}
re_sp   <- paste("(^|\\s)(sp|spp|ssp|spec|species|indet|undet|undetermined|unidentified|unknown|unk|nov|n)\\.?(\\s|$)",
                 "(^|\\s)sp[._0-9]",
                 "\\bn\\.\\s*sp|\\bs\\.[ls]\\.|\\bsubg\\.?\\b",
                 "(^|[\\s_])(group|complex|agg)\\.?(\\s|$)|identifica[cç][aã]o", sep = "|")
re_unc  <- "(^|[\\s,])(cf|aff|nr|near)([._,\\s]|$)|\\?"
re_mor  <- "\\bsp[A-Z0-9]\\b|\\bsp_[A-Z]|\\bspecies_?[A-Z0-9]|,?\\s*\\bMS\\b|\\s[a-z]\\d{1,4}(\\s|$)|undescribed|affiliated"
is_bad  <- function(x) coalesce(str_detect(x, regex(paste(re_sp, re_unc, re_mor, "/|\\sx\\s", sep = "|"), ignore_case = FALSE)), FALSE)
when_ok <- function(ok, x) if_else(coalesce(ok, FALSE), x, NA_character_)

CAND <- c("exact_name_author", "exact_name", "name_no_subgenus", "subgenus_epithet", "species_col", "genus_epithet",
          "genus_species_col", "name_two_words", "genus_fixed", "accepted_col", "accepted_col_two_words")

todo <- todo %>%
  mutate(sci0 = tidy(former_scientificName) %>% str_remove("\\s*\\([a-z-]+ group\\)(?=\\s+[a-z])"),
         au0 = tidy(former_scientificNameAuthorship),
         acc0 = tidy(former_acceptedScientificName),
         g0 = tidy(former_genus), s0 = tidy(former_species), e0 = tidy(former_specificEpithet),
         sci_ok = !is.na(sci0) & !is_bad(sci0), acc_ok = !is.na(acc0) & !is_bad(acc0),
         spe_ok = !is.na(s0) & !is_bad(s0),
         ge_ok  = !is.na(g0) & !is.na(e0) & !is_bad(paste(g0, e0)) & !str_detect(e0, "\\s")) %>%
  mutate(
    exact_name_author = when_ok(sci_ok & !is.na(au0), paste(sci0, au0)),
    exact_name        = when_ok(sci_ok, sci0),
    name_no_subgenus  = when_ok(sci_ok & str_detect(sci0, "\\([A-Za-z]+\\)"),
                                str_squish(str_remove_all(sci0, "\\([A-Za-z]+\\)"))),
    subgenus_epithet  = when_ok(sci_ok & str_detect(sci0, "^[A-Z][a-z-]+ \\([A-Z][a-z-]+\\) [a-z][a-z-]+"),
                                first_two(str_replace(sci0, "^[A-Z][a-z-]+ \\(([A-Z][a-z-]+)\\)", "\\1"))),
    species_col       = when_ok(spe_ok & str_detect(s0, "[ _]"), first_two(s0)),
    genus_epithet     = when_ok(ge_ok, paste(cap(g0), tolower(e0))),
    genus_species_col = when_ok(spe_ok & !is.na(g0) & !str_detect(s0, "[ _]"),
                                paste(cap(g0), tolower(s0))),
    name_two_words    = when_ok(sci_ok, first_two(sci0)),
    genus_fixed       = when_ok(sci_ok & word(sci0, 1) %in% GENUS_FIX$genus_orig,
                                first_two(paste(GENUS_FIX$genus_ok[match(word(sci0, 1), GENUS_FIX$genus_orig)],
                                                str_remove(sci0, "^\\S+\\s*")))),
    accepted_col           = when_ok(acc_ok, acc0),
    accepted_col_two_words = when_ok(acc_ok, first_two(acc0)))

# 4. Match with the lookup table ----------------------------------------------
# The first candidate found gives the accepted taxon
m1 <- todo %>%
  select(name_key, all_of(CAND)) %>%
  pivot_longer(all_of(CAND), names_to = "name_how", values_to = "raw", values_drop_na = TRUE) %>%
  inner_join(select(name_lut, raw, acc_id, lut_rule = how), by = "raw") %>%
  mutate(pri = match(name_how, CAND)) %>%
  arrange(name_key, pri) %>%
  distinct(name_key, .keep_all = TRUE) %>%
  transmute(name_key, acc_id, name_how, lut_rule, matched_as = raw)

# 5. Homonyms -----------------------------------------------------------------
# Chosen from the author; without author, the taxon without homonym flag
simp_au <- function(x) x %>% str_replace_all("[[:punct:]]", " ") %>% str_to_lower() %>% str_squish()
au_name <- function(x) x %>% simp_au() %>% str_remove_all("[0-9]") %>% str_squish()
amb_can <- tax %>% group_by(canonical) %>% summarise(n = n_distinct(acc_id), .groups = "drop") %>%
  filter(n > 1) %>% pull(canonical)

amb_by_au <- tax %>%
  filter(canonical %in% amb_can, !is.na(authorship)) %>%
  transmute(can_any = canonical, au = simp_au(authorship), acc_id) %>%
  distinct() %>%
  group_by(can_any, au) %>% filter(n_distinct(acc_id) == 1) %>% ungroup() %>% distinct()
amb_by_nm <- tax %>%
  filter(canonical %in% amb_can, !is.na(authorship)) %>%
  transmute(can_any = canonical, au = au_name(authorship), acc_id) %>%
  distinct() %>%
  group_by(can_any, au) %>% filter(n_distinct(acc_id) == 1) %>% ungroup() %>% distinct()
amb_dflt <- tax %>%
  filter(canonical %in% amb_can, canonical == canonical_withFlags) %>%
  distinct(canonical, .keep_all = TRUE) %>%
  select(can_any = canonical, acc_id)

rest <- todo %>%
  anti_join(m1, by = "name_key") %>%
  transmute(name_key, au = simp_au(au0),
            can_any = coalesce(species_col, genus_epithet, genus_species_col, name_two_words, accepted_col_two_words))
m2a <- rest %>% filter(!is.na(au)) %>% inner_join(amb_by_au, by = c("can_any", "au")) %>%
  transmute(name_key, acc_id, name_how = "ambiguous_by_author", lut_rule = NA_character_, matched_as = can_any)
m2c <- rest %>% filter(!is.na(au), !str_detect(au, "[0-9]")) %>% anti_join(m2a, by = "name_key") %>%
  inner_join(amb_by_nm, by = c("can_any", "au")) %>%
  transmute(name_key, acc_id, name_how = "ambiguous_by_author", lut_rule = NA_character_, matched_as = can_any)
m2b <- rest %>% filter(is.na(au), can_any %in% amb_can) %>% inner_join(amb_dflt, by = "can_any") %>%
  transmute(name_key, acc_id, name_how = "ambiguous_default", lut_rule = NA_character_, matched_as = can_any)

# 6. Species moved to another genus -------------------------------------------
# Same epithet, author and year, within the same family
tx_au <- tax %>%
  filter(!is.na(authorship), str_count(canonical, " ") == 1) %>%
  transmute(e = word(canonical, 2), au = simp_au(authorship), acc_id) %>%
  distinct() %>%
  group_by(e, au) %>% filter(n_distinct(acc_id) == 1) %>% ungroup()
m3 <- todo %>%
  anti_join(bind_rows(m1, m2a, m2b, m2c), by = "name_key") %>%
  transmute(name_key,
            can_any = coalesce(species_col, genus_epithet, genus_species_col, name_two_words),
            au = simp_au(coalesce(au0, str_remove(sci0, "^[A-Z][a-z-]+( \\([A-Z][a-z-]+\\))? [a-z][a-z-]+")))) %>%
  filter(!is.na(can_any), str_detect(au, "[0-9]{4}")) %>%
  mutate(g = word(can_any, 1), e = word(can_any, 2)) %>%
  inner_join(tx_au, by = c("e", "au")) %>%
  mutate(fam_w = tax$family[match(g, tax$genus)],
         fam_t = tax$family[match(acc_id, tax$id)]) %>%
  filter(!is.na(fam_w), fam_w == fam_t) %>%
  transmute(name_key, acc_id, name_how = "epithet_author", lut_rule = NA_character_, matched_as = can_any)

# 7. Reason for unmatched names -----------------------------------------------
gen_known <- unique(c(tax$genus, word(tax$canonical, 1)))
why <- function(sci0, gen, spe, epi) {
  s <- coalesce(sci0, "")
  case_when(
    is.na(sci0) & is.na(gen) & is.na(spe)                         ~ "empty",
    str_detect(s, "^BOLD:")                                       ~ "bold_code",
    str_detect(s, "/|\\sx\\s")                                    ~ "slash_two_names",
    str_detect(s, regex(re_sp))                                   ~ "sp_or_undetermined",
    str_detect(s, regex(re_unc))                                  ~ "uncertain_id_cf_aff",
    str_detect(s, regex(re_mor))                                  ~ "morphospecies_or_manuscript",
    str_detect(s, "\\([^)]*$")                                    ~ "malformed_parenthesis",
    str_count(s, "\\S+") == 1                                     ~ "genus_only",
    str_detect(s, "^[A-Z][a-z-]+(\\s+([(A-Z0-9][^\\s]*|&|et|and))*$") ~ "genus_only",
    is.na(sci0) & nzchar(coalesce(gen, "")) & !nzchar(coalesce(epi, "")) &
      !str_detect(coalesce(spe, ""), "[ _]")                      ~ "genus_only",
    str_detect(word(str_remove_all(s, "\\([^)]*\\)"), 1, 2), "[à-ÿ]") ~ "non_latin_characters",
    str_detect(s, "^[A-Z][a-z-]+( \\([A-Za-z]+\\))? [a-z][a-z-]+") &
      !word(s, 1) %in% gen_known                                  ~ "genus_not_in_taxonomy",
    str_detect(s, "^[A-Z][a-z-]+( \\([A-Za-z]+\\))? [a-z][a-z-]+") ~ "binomial_not_in_taxonomy",
    TRUE                                                          ~ "other_unresolved")
}

# 8. One row per written name -------------------------------------------------
acc_info <- tax %>%
  filter(taxonomic_status == "accepted") %>%
  transmute(acc_id = id, bbc_accepted = validName, scientificName = validName,
            species = canonical_withFlags, family, subfamily, tribe, subtribe, genus, subgenus,
            specificEpithet = species, infraspecificEpithet = infraspecies,
            scientificNameAuthorship = authorship)

new_reg <- todo %>%
  select(name_key, starts_with("former_"), sci0, g0, s0, e0) %>%
  left_join(bind_rows(m1, m2a, m2b, m2c, m3), by = "name_key") %>%
  left_join(acc_info, by = "acc_id") %>%
  mutate(name_ok  = !is.na(acc_id),
         rescue_cat = if_else(name_ok, "MATCHED",
                              why(sci0, g0, s0, e0)),
         bbc_synonym = if_else(name_ok, matched_as, NA_character_),
         final_genus = case_when(name_ok ~ genus,
                                 !is.na(g0) ~ g0,
                                 !is.na(sci0) ~ word(sci0, 1)),
         final_epithet = case_when(name_ok ~ specificEpithet,
                                   !is.na(e0) ~ e0,
                                   str_count(coalesce(sci0, ""), "\\S+") >= 2 ~ word(sci0, 2)),
         final_author = if_else(name_ok, scientificNameAuthorship, former_scientificNameAuthorship),
         ref_ver = REF_VER) %>%
  select(-sci0, -g0, -s0, -e0, -matched_as)

reg <- new_reg

# 9. Checks and summary -------------------------------------------------------
ck(!anyDuplicated(reg$name_key), "names_registry: one row per name combination")
ck(all(nm$name_key %in% reg$name_key), "names_registry: every name combination of the data is present")
ck(all(reg$acc_id[reg$name_ok] %in% tax$id[tax$taxonomic_status == "accepted"]),
   "every matched name points to an accepted taxon")
ck(!anyNA(reg$bbc_accepted[reg$name_ok]), "every matched name has an accepted name")

cat("\n-- Matched names by candidate type --\n")
print(count(filter(reg, name_ok), name_how, sort = TRUE))
cat("\n-- Names without accepted taxon, by reason --\n")
print(count(filter(reg, !name_ok), rescue_cat, sort = TRUE))
wn(sum(reg$name_how %in% "ambiguous_default"), "names matched by the default taxon of a homonym (less certain)")

n_rec <- ds %>% group_by(across(all_of(have))) %>% summarise(n = n()) %>% collect() %>% ungroup() %>%
  mutate(across(all_of(have), as.character)) %>%
  mutate(name_key = make_key(scientificName, species, genus, specificEpithet,
                             acceptedScientificName, scientificNameAuthorship)) %>%
  group_by(name_key) %>% summarise(n = sum(n), .groups = "drop")
reg <- reg %>% left_join(n_rec, by = "name_key") %>% rename(n_rec = n)

cat("\n-- Records by reason --\n")
print(reg %>% group_by(rescue_cat) %>% summarise(combinations = n(), records = sum(n_rec)) %>% arrange(desc(records)))

# 10. Save --------------------------------------------------------------------
saveRDS(select(reg, -n_rec), REG_FILE)
cat(sprintf("  Saved: %s\n", REG_FILE))
