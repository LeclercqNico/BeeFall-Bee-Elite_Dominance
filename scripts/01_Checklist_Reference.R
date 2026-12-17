###############################################################################
# 01 - Reference set
# Goal:   taxonomy, country and island checklists, continents
# Author: Nicolas Leclercq
#
# Input:  data/Checklist/FullIslandsChecklist_20260618.csv (provided)
#         data/Shapefiles/states_parts_final.gpkg (provided)
#         01a_Name_Corrections.R
#         Bee taxonomy and country checklist (BeeBDC, Dorey et al. 2023),
#         not included in this repository. Download both from https://doi.org/10.25451/flinders.21709757
#         into data/Checklist/:
#         beesTaxonomy_2026-07-09.Rda
#         beesChecklist_2026-01-12.Rda
# Output: data/00_ref/<version>/*.rds and data/00_ref/CURRENT.txt
###############################################################################

source(here::here("scripts", "00_Config.R"))
suppressPackageStartupMessages({
  library(tidyr)
  library(purrr)
  library(tibble)
})

# Settings --------------------------------------------------------------------
REF_VER <- "2026-11-24"
chk_dir <- file.path(DATA_ROOT, "Checklist")
ref_dir <- file.path(DATA_ROOT, "00_ref", REF_VER)
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)

# Most recent file of data/Checklist/ starting with the given name
get_rda <- function(x) {
  f <- sort(list.files(chk_dir, paste0("^", x, ".*\\.Rda$"), full.names = TRUE))
  ck(length(f) > 0, paste(x, "file found in data/Checklist"))
  tail(f, 1)
}
F_TAX  <- get_rda("beesTaxonomy")
F_MAIN <- get_rda("beesChecklist")
F_ISL  <- file.path(chk_dir, "FullIslandsChecklist_20260618.csv")
F_TYPO <- here::here("scripts", "01a_Name_Corrections.R")

cap <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))

# 1. Manual decisions ---------------------------------------------------------
# fx(decision, island name, accepted name): "checked", "new" or "remove"
fx <- function(dec, old, new = NA_character_, src = NA_character_, note = NA_character_) {
  tibble(Corrected = old, dec_new = dec, cor_new = new, src = src, note = note)
}

FIX <- bind_rows(
  # Synonym or variant of an existing name
  fx("checked", "Ammobates melectoides", "Ammobates oraniensis (Lepeletier, 1841)"),
  fx("checked", "Andrena graciliata", "Andrena graciliata Wood, 2023", src = "Wood 2023 New Old World Andrena species, with a focus on Turkey (Hymenoptera: Andrenidae)"),
  fx("checked", "Andrena laevicorpus", "Andrena laevicorpus Wood, 2023", src = "Wood 2023 New Old World Andrena species, with a focus on Turkey (Hymenoptera: Andrenidae)"),
  fx("checked", "Andrena notata", "Andrena maderensis Cockerell, 1922"),
  fx("checked", "Bombus xanthopus", "Bombus terrestris (Linnaeus, 1758)"),
  fx("checked", "Chelostoma stefanii", "Chelostoma siciliae Müller, 2012"),
  fx("checked", "Coelioxys quadridentatus", "Coelioxys conicus Linnaeus, 1758"),
  fx("checked", "Coelioxys rufipes", "Coelioxys rufipes Guérin-Méneville, 1845"),
  fx("checked", "Eucera caudata", "Tetralonia caudata Friese, 1905"),
  fx("checked", "Eucera gracilipes", "Eucera gracilipes Pérez, 1895"),
  fx("checked", "Eucera melectoides", "Eucera zeta Dalla Torre, 1896"),
  fx("checked", "Eucera obscura", "Eucera obscura (Brullé, 1832)", note = "island entry is E. lucasi Gribodo, a synonym of E. obscura (Brullé)"),
  fx("checked", "Eucera pollinosa", "Eucera pollinosa Smith, 1854"),
  fx("checked", "Euhesma maculifera", "Euryglossa maculifera Michener, 1965"),
  fx("checked", "Halictus cephalicus", "Halictus cephalicus Morawitz, 1874"),
  fx("checked", "Halictus quadricinctus", "Halictus quadricinctus (Fabricius, 1777)"),
  fx("checked", "Halictus subsenilis", "Halictus senilis (Eversmann, 1852)"),
  fx("checked", "Halictus vestita", "Halictus vestitus Lepeletier, 1841"),
  fx("checked", "Hoplitis perambigua", "Hoplitis anthocopoides (Schenck, 1853)"),
  fx("checked", "Hylaeus_sensu_lato niveicollis", "Hylaeus_sensu_lato niveicollis (Friese, 1924)"),
  fx("checked", "Lasioglossum alphenum", "Lasioglossum alphenus (Cameron, 1897)"),
  fx("checked", "Lasioglossum anellum", "Lasioglossum anellus (Vachal, 1905)"),
  fx("checked", "Lasioglossum cervicale", "Lasioglossum dissimulator (Cockerell, 1914)"),
  fx("checked", "Lasioglossum dolichocephalum", "Lasioglossum dolichocephalus (Blüthgen, 1923)"),
  fx("checked", "Lasioglossum fratellum", "Lasioglossum fratellus (Pérez, 1903)"),
  fx("checked", "Lasioglossum fultoni", "Lasioglossum sulthica (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum fumidicaudus", "Lasioglossum carbonarium (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum grande", "Lasioglossum altichus (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum insigne", "Lasioglossum altichus (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum latissimum", "Lasioglossum melbournense (Cockerell, 1904)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum limbellum", "Lasioglossum limbellus (Morawitz, 1876)"),
  fx("checked", "Lasioglossum niveatum", "Lasioglossum sulthica (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum pavonotum", "Lasioglossum pavonotus (Cockerell, 1925)"),
  fx("checked", "Lasioglossum perustum", "Lasioglossum taluchis (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum phoenicurum", "Lasioglossum phoenicurus (Warncke, 1975)"),
  fx("checked", "Lasioglossum recessum", "Lasioglossum melbournense (Cockerell, 1904)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum rhodopterum", "Lasioglossum sulthica (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum rufotegulare", "Lasioglossum melbournense (Cockerell, 1904)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum stuchila", "Lasioglossum lithusca (Smith, 1853)"),
  fx("checked", "Lasioglossum submoratum", "Lasioglossum taluchis (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum talchius", "Lasioglossum hilactus (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum tilachus", "Lasioglossum hilactus (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum warburtoni", "Lasioglossum hilactus (Smith, 1853)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum wellingtoni", "Lasioglossum lithusca (Smith, 1853)"),
  fx("checked", "Lasioglossum xystonotum", "Lasioglossum xystonotus (Vachal, 1895)"),
  fx("checked", "Lasioglossum zamelanum", "Lasioglossum dissimulator (Cockerell, 1914)", src = "Walker Sparks 2024"),
  fx("checked", "Lasioglossum zonulum", "Lasioglossum zonulus (Smith, 1848)"),
  fx("checked", "Leioproctus amabilis", "Calloproctus amabilis (Smith, 1879)"),
  fx("checked", "Leioproctus clarki", "Calloproctus clarki (Cockerell, 1929)"),
  fx("checked", "Leioproctus leai", "Exleycolletes leai (Cockerell, 1913)"),
  fx("checked", "Leioproctus platycephalus", "Aageocolletes platycephalus (Cockerell, 1912)"),
  fx("checked", "Leioproctus plumosus", "Calloproctus plumosus (Smith, 1853)"),
  fx("checked", "Leioproctus_sensu_lato chalybaeus", "Leioproctus_sensu_lato chalybaeus (Friese, 1909)"),
  fx("checked", "Leioproctus_sensu_lato lanhami", "Leioproctus_sensu_lato lanhami Michener, 1965"),
  fx("checked", "Lipotriches goniognatha", "Austronomia goniognatha (Cockerell, 1919)"),
  fx("checked", "Lipotriches orientalis", "Trinomia orientalis (Friese, 1909)"),
  fx("checked", "Lipotriches rufipes", "Macronomia rufipes (Smith, 1875)"),
  fx("checked", "Lipotriches sansibarica", "Macronomia sansibarica (Strand, 1911)"),
  fx("checked", "Megachile canescens", "Megachile canescens (Brullé, 1840)"),
  fx("checked", "Megachile oblonga", "Megachile oblonga Smith, 1879"),
  fx("checked", "Megachile rufiventris", "Megachile rufiventris Guérin-Méneville, 1834"),
  fx("checked", "Megachile semivestita", "Megachile opposita Smith, 1853"),
  fx("checked", "Meliponula beccarii", "Meliplebeia beccarii (Gribodo, 1879)"),
  fx("checked", "Meliponula ferruginea", "Axestotrigona togoensis (Stadelmann, 1895)"),
  fx("checked", "Meliponula togoensis", "Axestotrigona togoensis (Stadelmann, 1895)"),
  fx("checked", "Metadioxys graecus", "Metadioxys graeca (Mavromoustakis, 1963)"),
  fx("checked", "Nomada babyi", "Nomada babiyi Schwarz and Standfuss, 2007"),
  fx("checked", "Nomada yermasoyiae", "Nomada yermasoyinae Schwarz, Smit and Gusenleitner, 2018"),
  fx("checked", "Nomia apicalis", "Nomia apicalis Smith, 1857"),
  fx("checked", "Nomia_sensu_lato angustata", "Nomia_sensu_lato angustata Vachal, 1897"),
  fx("checked", "Nomiapis rufiventris", "Pseudapis bispinosa (Brullé, 1832)"),
  fx("checked", "Patellapis murbana", "Patellapis murbanus (Blüthgen, 1931)"),
  fx("checked", "Rhodanthidium rufocinctum", "Rhodanthidium septemdentatum (Latreille, 1809)"),
  fx("checked", "Saucrochile heriadiformis", "Megachile heriadiformis Smith, 1853"),
  fx("checked", "Sphecodes gomerensis", "Sphecodes ruficrus (Erichson, 1835)"),
  fx("checked", "Sphecodes larochei", "Sphecodes marginatus von Hagens, 1882"),
  fx("checked", "Sphecodes piceohirtus", "Sphecodes ruficrus (Erichson, 1835)"),
  fx("checked", "Systropha anatolica", "Systropha planidens Giraud, 1861"),
  fx("checked", "Tetralonia dentata", "Tetraloniella dentata (Germar, 1839)"),
  fx("checked", "Tetralonia hohmanni", "Tetraloniella hohmanni (Tkalců, 1993)"),
  fx("checked", "Tetralonia lanzarotensis", "Tetraloniella lanzarotensis (Tkalců, 1993)"),
  fx("checked", "Xylocopa caffra", "Xylocopa caffra (Linné, 1767)"),
  # Species missing from the taxonomy
  fx("new", "Aglaoapis sparsepunctata", "Aglaoapis sparsepunctata Le Divelec, 2024", src = "(Le Divelec 2024)"),
  fx("new", "Amegilla teneriffensis", "Amegilla teneriffensis (Cockerell, 1930)", src = "Lugo et al. 2026"),
  fx("new", "Andrena incustodita", "Andrena incustodita Wood, 2024", src = "Wood TJ (2024) Further revisions to the Palaearctic Andrena fauna (Hymenoptera: Andrenidae). Zootaxa"),
  fx("new", "Andrena lediveleci", "Andrena lediveleci Wood, 2024", src = "Wood TJ (2024) Further revisions to the Palaearctic Andrena fauna (Hymenoptera: Andrenidae). Zootaxa"),
  fx("new", "Andrena pelagica", "Andrena pelagica Warncke, 1975"),
  fx("new", "Andrena waschulzi", "Andrena waschulzi Strand, 1921", src = "T.J.Wood Collection"),
  fx("new", "Austronomia socotrana", "Austronomia socotrana Pauly & Straka, 2017", src = "Straka, J., Batelka, J. and Pauly, A., 2017. Bees of the Socotra Archipelago (Hymenoptera: Anthophila), their biogeography and association with parasites. Acta Entomologica Musei Nationalis Pragae, 57(3), pp.183-219."),
  fx("new", "Bombus bisiculus", "Bombus bisiculus Lecocq, Biella, Martinet & Rasmont, 2019", src = "Lecocq et al. 2019 Too strict or too loose? Integrative taxonomic assessment"),
  fx("new", "Chelostoma incisa", "Chelostoma incisa Le Divelec, 2024", src = "Le Divelec (2024), Ann. Soc. Ent. Fr. 60:6, 601-624"),
  fx("new", "Eucera wfkirbyi", "Eucera wfkirbyi Kohl, 1906", src = "Straka, J., Batelka, J. and Pauly, A., 2017. Bees of the Socotra Archipelago (Hymenoptera: Anthophila), their biogeography and association with parasites. Acta Entomologica Musei Nationalis Pragae, 57(3), pp.183-219."),
  fx("new", "Hoplitis agnielae", "Hoplitis agnielae Le Divelec, 2024", src = "Le Divelec (2024), Ann. Soc. Ent. Fr. 60:6, 601-624"),
  fx("new", "Hoplitis legoffi", "Hoplitis legoffi Le Divelec, 2024", src = "Le Divelec (2024), Ann. Soc. Ent. Fr. 60:6, 601-624"),
  fx("new", "Hylaeus gomerensis", "Hylaeus gomerensis Haeseler, 2026", src = "Lugo et al. 2026"),
  fx("new", "Hylaeus hierro", "Hylaeus hierro Haeseler, 2026", src = "Lugo et al. 2026"),
  fx("new", "Hylaeus moniae", "Hylaeus moniae Nobile & Tomarchio, 1998"),
  fx("new", "Hylaeus palmensis", "Hylaeus palmensis Haeseler, 2026", src = "Lugo et al. 2026"),
  fx("new", "Hylaeus paumako", "Hylaeus paumako Magnacca, 2025", src = "Magnacca (2025), PHES 57:1-5"),
  fx("new", "Lasioglossum boswelliae", "Lasioglossum boswelliae Pauly & Straka, 2017", src = "Straka, J., Batelka, J. and Pauly, A., 2017. Bees of the Socotra Archipelago (Hymenoptera: Anthophila), their biogeography and association with parasites. Acta Entomologica Musei Nationalis Pragae, 57(3), pp.183-219."),
  fx("new", "Lasioglossum dioscoridis", "Lasioglossum dioscoridis Pauly & Straka, 2017", src = "Straka, J., Batelka, J. and Pauly, A., 2017. Bees of the Socotra Archipelago (Hymenoptera: Anthophila), their biogeography and association with parasites. Acta Entomologica Musei Nationalis Pragae, 57(3), pp.183-219."),
  fx("new", "Lasioglossum dracaenae", "Lasioglossum dracaenae Pauly & Straka, 2017", src = "Straka, J., Batelka, J. and Pauly, A., 2017. Bees of the Socotra Archipelago (Hymenoptera: Anthophila), their biogeography and association with parasites. Acta Entomologica Musei Nationalis Pragae, 57(3), pp.183-219."),
  fx("new", "Melissodes scotti", "Melissodes scotti Cockerell, 1939"),
  fx("new", "Mesoplia bahamensis", "Mesoplia bahamensis Genaro and Breto, 2022", src = "Genaro and Breto, 2022"),
  fx("new", "Mesoplia cubensis", "Mesoplia cubensis Genaro and Breto, 2022", src = "Genaro and Breto, 2022"),
  fx("new", "Nomada legoffi", "Nomada legoffi Dufrêne, 2021", src = "Dufrêne 2021 Description d'une nouvelle espèce de Nomada Scopoli, 1770, de France (Corse) (Hymenoptera, Apidae)"),
  fx("new", "Nomiapis paulyi", "Pseudapis paulyi Wood & Le Divelec, 2022", src = "Wood & Le Divelec, 2022 Cryptic Diversity Revealed in A Revision of West Palaearctic Nomiapis and Systropha (Hymenoptera: Halictidae)"),
  fx("new", "Osmia canaria", "Osmia submicans Morawitz, 1870", src = "Lugo et al. 2026"),
  fx("new", "Osmia columbina", "Osmia columbina Zanden, 1996", src = "Lugo et al. 2026"),
  fx("new", "Osmia lanzarotae", "Osmia lanzarotae Warncke, 1992", src = "Lugo et al. 2026"),
  fx("new", "Pseudoanthidium jacobii", "Pseudoanthidium jacobii Vereecken & Litman, 2023", src = "Vereecken et al. 2023 A new small carder bee species from the eastern Canary Islands (Hymenoptera, Megachilidae, Anthidiini)"),
  fx("new", "Stelis canaria", "Stelis canaria Warncke, 1992", src = "Lugo et al. 2026"),
  fx("new", "Tetralonia gennargentui", "Tetralonia gennargentui Nobile, Catania & Bella, 2021", src = "Nobile, Catania & Bella, 2021 The species of Eucera Scopoli, subgenus Tetralonia"),
  # Unusable names
  fx("remove", "Ceratina sp."),
  fx("remove", "Exomalopsis cubensis", note = "Exomalopsis cubensis Spinola, is omitted, being practically a nomen nudum. https://www.jstor.org/stable/pdf/25076805.pdf"),
  fx("remove", "Exomalopsis cyclura"),
  fx("remove", "Lasioglossum sp."),
  fx("remove", "Megachile sp.")
)

# 1b. Country records to add --------------------------------------------------
MAIN_ADD <- tibble(
  sp   = c("Bombus bisiculus Lecocq, Biella, Martinet & Rasmont, 2019",
           rep("Pseudapis paulyi Wood & Le Divelec, 2022", 2)),
  iso3 = c("ITA", "PRT", "ESP"))

# 1c. Synonyms to move or add -------------------------------------------------
RESYN <- tibble(syn = "Andrena rugothorace pelagica Warncke, 1975",
                acc = "Andrena pelagica Warncke, 1975")

SYN_MAN <- tibble(syn = c("Rhophitoides canus", "Scaptotrigona guimaraesensis"),
                  acc = c("Rophites canus",     "Scaptotrigona guiamaraesensis"))

# 2. Taxonomy -----------------------------------------------------------------
tax <- as_tibble(readRDS(F_TAX))

ck(!anyDuplicated(tax$id), "raw: ids unique")
acc_ids <- tax %>% filter(taxonomic_status == "accepted") %>% pull(id)
ck(all(tax$accid[tax$taxonomic_status == "accepted"] %in% 0), "raw: accepted rows have accid = 0")
ck(all(tax$accid[tax$taxonomic_status != "accepted"] %in% acc_ids),
   "raw: every synonym points to an accepted id (no broken link, no chain)")
n_raw <- nrow(tax)

# 3. Match the island names to the taxonomy -----------------------------------
# Name with author first, then "Genus species" when it points to one species
tax_m <- tax %>%
  mutate(acc_name = if_else(accid == 0 | is.na(accid), validName, validName[match(accid, id)])) %>%
  arrange(desc(valid))

lut_val <- tax_m %>%
  distinct(validName, .keep_all = TRUE) %>%
  select(cand_val = validName, acc_val = acc_name)

can_n <- tax_m %>% group_by(canonical) %>% summarise(n = n_distinct(acc_name), .groups = "drop")
amb_can <- can_n %>% filter(n > 1) %>% pull(canonical)
lut_can <- tax_m %>%
  filter(canonical %in% can_n$canonical[can_n$n == 1]) %>%
  distinct(canonical, .keep_all = TRUE) %>%
  select(cand_can = canonical, acc_can = acc_name)

isl <- readr::read_csv(F_ISL, col_types = readr::cols(OBJECTID_1 = "i", .default = "c"),
                       na = c("", "NA"))
ck(all(c("OBJECTID_1", "Corrected", "Author.Date", "Species") %in% names(isl)),
   "island checklist columns")

clean_corr <- function(x) {
  x <- gsub("\\[[^]]*\\]", "", trimws(x))
  x <- gsub("\\s*\\([^)0-9]*\\)", " ", x)
  trimws(gsub("\\s+", " ", gsub("\\?", "", x)))
}
nth_word <- function(x, n) {
  parts <- strsplit(x, " ", fixed = TRUE)
  vapply(parts, function(p) if (length(p) >= n) p[n] else NA_character_, "")
}
auth_sp <- function(sp, g, e) {
  if (is.na(sp) || is.na(g) || is.na(e) || g == "" || e == "") return(NA_character_)
  sc   <- gsub("\\[[^]]*\\]", "", trimws(sp))
  rest <- trimws(sub(paste0("^", g, "(\\s*\\([^)]*\\))?\\s+", e, "\\s*"), "", sc, ignore.case = TRUE))
  if (rest == "" || rest == sc || (!grepl("[0-9]{4}", rest) && !grepl(",", rest))) return(NA_character_)
  rest
}
norm_txt <- function(x) {
  x <- gsub("\\[[^]]*\\]", "", trimws(x))
  x <- gsub("_sensu_(lato|stricto)", "", x)
  x <- gsub("\\+[A-Za-z0-9]+", "", gsub("\\?", "", x))
  trimws(gsub("\\s+", " ", x))
}

isl <- isl %>%
  mutate(cc  = clean_corr(Corrected),
         gen = nth_word(cc, 1),
         epi = nth_word(cc, 2))

no_author <- is.na(isl$Author.Date) | trimws(isl$Author.Date) == ""
isl <- isl %>%
  mutate(Author.Date = if_else(no_author, pmap_chr(list(Species, gen, epi), auth_sp), Author.Date),
         cand_can = if_else(is.na(gen) | gen == "" | is.na(epi) | epi == "",
                            NA_character_, paste(cap(gen), tolower(epi))),
         cand_val = if_else(!is.na(Author.Date) & trimws(Author.Date) != "",
                            norm_txt(paste(Corrected, Author.Date)), NA_character_),
         junk = is.na(Corrected) | trimws(Corrected) == "" | is.na(epi) | epi == "" |
                grepl("^sp\\.?$", epi, ignore.case = TRUE) | is.na(gen) | gen == "")

isl <- isl %>%
  left_join(lut_val, by = "cand_val", na_matches = "never") %>%
  left_join(lut_can, by = "cand_can", na_matches = "never") %>%
  mutate(acc_name = case_when(junk ~ NA_character_,
                              !is.na(acc_val) ~ acc_val,
                              TRUE ~ acc_can),
         mtype = case_when(junk ~ NA_character_,
                           !is.na(acc_val) ~ "exact_name_author",
                           !is.na(acc_can) ~ "unique_canonical",
                           TRUE ~ NA_character_))

isr <- isl %>%
  distinct(Corrected, junk, acc_name, mtype, amb = cand_can %in% amb_can) %>%
  mutate(status = case_when(junk ~ "junk_remove",
                            !is.na(acc_name) ~ "matched",
                            amb ~ "ambiguous_to_check",
                            TRUE ~ "unmatched_to_check"),
         decision = case_when(status == "junk_remove" ~ "remove",
                              status == "matched" ~ "keep",
                              TRUE ~ ""),
         correct_name = if_else(status == "matched", acc_name, ""))

wn(sum(duplicated(FIX$Corrected)), "duplicated names in FIX (only the first is kept)")
fix <- FIX %>% distinct(Corrected, .keep_all = TRUE)
wn(length(setdiff(fix$Corrected, isr$Corrected)),
   "manual fixes whose old name is absent from the island checklist")

isr <- isr %>%
  left_join(select(fix, Corrected, dec_new, cor_new, notes = note), by = "Corrected") %>%
  mutate(decision     = coalesce(dec_new, decision),
         correct_name = if_else(!is.na(dec_new), coalesce(cor_new, ""), correct_name)) %>%
  select(-dec_new, -cor_new)

todo <- isr %>% filter(decision == "")
wn(nrow(todo), "island names unresolved (no automatic match, no manual decision) -> left out of the island key")
readr::write_csv(select(todo, Corrected, status), file.path(ref_dir, "island_to_review.csv"))

# 4. Add the island decisions to the taxonomy ---------------------------------
fr <- isr %>%
  filter(decision %in% c("checked", "new"), correct_name != "") %>%
  left_join(isl %>% distinct(Corrected, .keep_all = TRUE) %>% select(Corrected, Author.Date, gen, epi),
            by = "Corrected") %>%
  extract(correct_name, into = c("g", "s", "a"), regex = "^(\\S+)\\s+(\\S+)\\s*(.*)$", remove = FALSE) %>%
  mutate(a = str_trim(a), can = paste(g, s))

tg <- fr %>% distinct(correct_name, g, s, a, can)

id_by_name <- tax %>%
  distinct(validName, .keep_all = TRUE) %>%
  transmute(correct_name = validName, rid_vn = if_else(accid == 0 | is.na(accid), id, accid))
id_by_can <- tax %>%
  filter(accid == 0 | is.na(accid)) %>%
  group_by(canonical) %>% filter(n_distinct(id) == 1) %>% slice(1) %>% ungroup() %>%
  select(can = canonical, rid_can = id)

tg <- tg %>%
  left_join(id_by_name, by = "correct_name") %>%
  left_join(id_by_can, by = "can", na_matches = "never") %>%
  mutate(rid = coalesce(rid_vn, rid_can)) %>%
  select(-rid_vn, -rid_can)

nw <- tg %>% filter(is.na(rid))
ranks_of_genus <- tax %>%
  distinct(genus, .keep_all = TRUE) %>%
  select(genus, kingdom, phylum, class, order, family, subfamily, tribe, subtribe)

acc_new <- nw %>%
  left_join(ranks_of_genus, by = c("g" = "genus"), na_matches = "never") %>%
  mutate(id = max(tax$id) + row_number()) %>%
  transmute(flags = NA_character_, taxonomic_status = "accepted", source = "manual_island_review",
            accid = 0, id, kingdom, phylum, class, order, family, subfamily, tribe, subtribe,
            validName = correct_name, canonical = can, canonical_withFlags = can,
            genus = g, subgenus = NA_character_, species = s, infraspecies = NA_character_,
            authorship = a, taxon_rank = "Species", valid = TRUE,
            notes = "added manually from island checklist review")
wn(sum(is.na(acc_new$family)), "new island taxa whose genus is absent from the taxonomy (higher ranks left empty)")

tg <- tg %>%
  left_join(select(acc_new, correct_name = validName, rid_new = id), by = "correct_name") %>%
  mutate(rid = coalesce(rid, rid_new)) %>%
  select(-rid_new)

ranks_of_id <- bind_rows(tax, acc_new) %>%
  select(id, kingdom, phylum, class, order, family, subfamily, tribe, subtribe)

fr <- fr %>%
  left_join(select(tg, correct_name, rid), by = "correct_name") %>%
  mutate(oa = if_else(!is.na(Author.Date) & trimws(Author.Date) != "", Author.Date, NA_character_),
         ov = if_else(!is.na(oa), paste(Corrected, oa), Corrected),
         og = if_else(!is.na(gen), cap(gen), NA_character_),
         oc = if_else(!is.na(og) & !is.na(epi), paste(og, tolower(epi)), NA_character_)) %>%
  filter(!ov %in% tax$validName)

syn_isl <- fr %>%
  left_join(ranks_of_id, by = c("rid" = "id")) %>%
  transmute(flags = NA_character_, taxonomic_status = "synonym", source = "manual_island_review",
            accid = rid, id = max(bind_rows(tax, acc_new)$id) + row_number(),
            kingdom, phylum, class, order, family, subfamily, tribe, subtribe,
            validName = ov, canonical = oc, canonical_withFlags = oc,
            genus = og, subgenus = NA_character_, species = epi, infraspecies = NA_character_,
            authorship = oa, taxon_rank = "Species", valid = FALSE, notes = notes)
ck(nrow(syn_isl) == nrow(fr), "island synonym rows match the decisions")

tax <- bind_rows(tax, acc_new, syn_isl)
cat(sprintf("  island rows added: +%d accepted, +%d synonyms\n", nrow(acc_new), nrow(syn_isl)))

# 4b. Re-assigned synonyms ----------------------------------------------------
for (i in seq_len(nrow(RESYN))) {
  new_acc_id <- tax %>%
    filter(validName == RESYN$acc[i], taxonomic_status == "accepted") %>% pull(id)
  ck(length(new_acc_id) == 1, paste("re-synonymy: the accepted name exists:", RESYN$acc[i]))
  wn(as.integer(!RESYN$syn[i] %in% tax$validName),
     paste("re-synonymy: old name absent from this taxonomy, nothing to change:", RESYN$syn[i]))
  tax <- tax %>% mutate(accid = if_else(validName %in% RESYN$syn[i], new_acc_id, accid))
}

# 5. Names without subgenus and manual synonyms -------------------------------
make_syn <- function(src, new_name, first_id, note) {
  src %>% transmute(
    flags = NA_character_, taxonomic_status = "synonym", source = "added_synonym",
    accid = rid, id = first_id + row_number(),
    kingdom, phylum, class, order, family, subfamily, tribe, subtribe,
    validName = new_name, canonical = new_name, canonical_withFlags = new_name,
    genus, subgenus, species, infraspecies = NA_character_, authorship = NA_character_,
    taxon_rank = "Species", valid = FALSE, notes = note)
}

sg <- tax %>%
  filter(str_detect(canonical, "^[A-Z][a-z]+ \\([A-Za-z]+\\) [a-z-]+$")) %>%
  mutate(bare = str_trim(str_remove_all(canonical, " \\([^)]+\\)")),
         rid  = if_else(taxonomic_status == "accepted", id, accid)) %>%
  filter(!(bare == "Seladonia kessleri" & accid != 29727))
amb_bare <- sg %>% group_by(bare) %>% summarise(n = n_distinct(rid), .groups = "drop") %>%
  filter(n > 1) %>% pull(bare)
cand <- sg %>%
  filter(!bare %in% amb_bare, !bare %in% tax$canonical) %>%
  distinct(bare, .keep_all = TRUE)
new1 <- make_syn(cand, cand$bare, max(tax$id), "Bare (no-subgenus) form")

acc_first <- tax %>% filter(taxonomic_status == "accepted") %>% distinct(canonical, .keep_all = TRUE)
acc <- SYN_MAN %>%
  left_join(acc_first, by = c("acc" = "canonical"), na_matches = "never") %>%
  mutate(rid = id)
new2 <- make_syn(acc, acc$syn, max(tax$id, new1$id), "Manual junior synonym") %>%
  mutate(genus = word(validName, 1), subgenus = NA_character_, species = word(validName, 2))

tax <- bind_rows(tax, new1, new2)

tax <- tax %>%
  mutate(acc_name = validName[match(if_else(accid == 0 | is.na(accid), id, accid), id)])
cat(sprintf("  tax: +%d bare-name, +%d manual synonyms\n", nrow(new1), nrow(new2)))

ck(nrow(acc) == nrow(SYN_MAN) && all(!is.na(acc$id)), "manual synonyms: every target exists as an accepted name")
ck(nrow(tax) == n_raw + nrow(acc_new) + nrow(syn_isl) + nrow(new1) + nrow(new2),
   "row count = downloaded + island + bare + manual")
ck(!anyDuplicated(tax$id), "final: ids unique")
ck(all(tax$accid[tax$taxonomic_status != "accepted"] %in% tax$id[tax$taxonomic_status == "accepted"]),
   "final: every synonym points to an accepted id")
ck(!anyNA(tax$acc_name), "final: acc_name filled for every row")
ck(!any(new1$canonical %in% tax$canonical[!tax$source %in% "added_synonym"]),
   "bare-name synonyms do not duplicate existing canonical names")
ck(!any(new1$canonical %in% amb_bare), "ambiguous bare names were excluded")
ck(n_distinct(tax$accid[tax$canonical %in% "Rhophitoides canus"]) == 1, "Rhophitoides canus -> a single accepted name")
chk_resyn <- inner_join(tax, RESYN, by = c("validName" = "syn"))
ck(all(chk_resyn$acc_name == chk_resyn$acc), "re-synonymy applied: each listed name points to its new accepted name")
amb_tx <- tax %>% group_by(canonical) %>% summarise(n = n_distinct(acc_name), .groups = "drop") %>% filter(n > 1)
wn(nrow(amb_tx), "canonical names that point to more than one accepted taxon (homonyms)")
cat(sprintf("  counts: island accepted %d | island synonyms %d | bare %d | manual %d\n",
            nrow(acc_new), nrow(syn_isl), nrow(new1), nrow(new2)))

# 6. Written name -> accepted taxon -------------------------------------------
# Priority: exact, canonical, typo, subgenus, subgenus table,
# nominotypical, gender ending
source(F_TYPO, encoding = "UTF-8")
typo <- TYPO
subg <- SUBG

tax <- tax %>% mutate(acc_id = if_else(accid == 0 | is.na(accid), id, accid))

one_acc <- function(col) {
  tax %>%
    filter(!is.na(.data[[col]])) %>%
    group_by(raw = .data[[col]]) %>%
    summarise(n = n_distinct(acc_id), acc_id = first(acc_id), .groups = "drop") %>%
    filter(n == 1) %>%
    select(raw, acc_id)
}
base <- bind_rows(mutate(one_acc("validName"),  how = "exact"),
                  mutate(one_acc("canonical"),  how = "canonical")) %>%
  distinct(raw, .keep_all = TRUE)
find_id <- function(x) base$acc_id[match(x, base$raw)]

acc_only <- tax %>%
  filter(taxonomic_status == "accepted", !is.na(canonical)) %>%
  group_by(raw = canonical) %>%
  summarise(n = n(), acc_id = first(id), .groups = "drop") %>%
  filter(n == 1)
find_acc <- function(x) acc_only$acc_id[match(x, acc_only$raw)]

from_table <- function(tb, how_label) {
  d <- tb %>%
    transmute(raw = scientificName_orig, new = best_validName) %>%
    distinct(raw, .keep_all = TRUE) %>%
    mutate(gs     = str_extract(new, "^\\S+\\s+\\S+"),
           acc_id = coalesce(find_id(new), find_id(gs), find_acc(gs)),
           how = how_label)
  wn(sum(is.na(d$acc_id)), paste0(how_label, ": corrections whose target is not in the taxonomy (skipped)"))
  d %>% filter(!is.na(acc_id)) %>% select(raw, acc_id, how)
}
lut_ty <- from_table(typo, "typo")
lut_sb <- from_table(subg, "subg_table")

lut_sg <- tax %>%
  filter(taxonomic_status == "accepted", !is.na(subgenus), !is.na(species)) %>%
  transmute(raw = paste(subgenus, species), acc_id = id) %>%
  group_by(raw) %>%
  summarise(n = n_distinct(acc_id), acc_id = first(acc_id), .groups = "drop") %>%
  filter(n == 1) %>%
  transmute(raw, acc_id, how = "subgenus")

# 6b. Gender endings of the epithet -------------------------------------------
swap_end <- function(e) {
  s <- str_replace(e, "(us|a|um)$", "");  if (s != e) return(setdiff(paste0(s, c("us", "a", "um")), e))
  s <- str_replace(e, "(is|e)$", "");     if (s != e) return(setdiff(paste0(s, c("is", "e")), e))
  s <- str_replace(e, "(ior|ius)$", "");  if (s != e) return(setdiff(paste0(s, c("ior", "ius")), e))
  character(0)
}
gd  <- tax %>%
  filter(!is.na(canonical), str_count(canonical, " ") == 1) %>%
  distinct(canonical, acc_id) %>%
  mutate(g = word(canonical, 1), e = word(canonical, 2))
alt <- lapply(gd$e, swap_end)
lut_gd <- gd[rep(seq_len(nrow(gd)), lengths(alt)), ] %>%
  mutate(raw = paste(g, unlist(alt))) %>%
  filter(!raw %in% tax$canonical) %>%
  group_by(raw) %>%
  summarise(n = n_distinct(acc_id), acc_id = first(acc_id), .groups = "drop") %>%
  filter(n == 1) %>%
  transmute(raw, acc_id, how = "gender")

# 6c. Nominotypical subspecies ------------------------------------------------
lut_nm <- tax %>%
  filter(!is.na(canonical)) %>%
  mutate(cn = str_squish(str_remove(canonical, "\\s*\\([^)]*\\)"))) %>%
  filter(str_count(cn, " ") == 2, word(cn, 2) == word(cn, 3)) %>%
  transmute(raw = word(cn, 1, 2), acc_id) %>%
  group_by(raw) %>%
  summarise(n = n_distinct(acc_id), acc_id = first(acc_id), .groups = "drop") %>%
  filter(n == 1) %>%
  transmute(raw, acc_id, how = "nominotypical")

name_lut <- bind_rows(base, lut_ty, lut_sg, lut_sb, lut_nm, lut_gd) %>%
  distinct(raw, .keep_all = TRUE) %>%
  mutate(acc_name = tax$validName[match(acc_id, tax$id)])

ck(!anyDuplicated(name_lut$raw), "name_lut: one row per written name")
ck(all(name_lut$acc_id %in% tax$id[tax$taxonomic_status == "accepted"]), "name_lut: every target is an accepted taxon")
ck(!anyNA(name_lut$acc_name), "name_lut: accepted name filled for every row")
print(count(name_lut, how, sort = TRUE))

# 7. Country and island keys --------------------------------------------------
# main_key: species + country code ; isl_key: species + island id
chk_main <- as_tibble(readRDS(F_MAIN)) %>%
  rename(iso3 = `Alpha-3`, sp = validName) %>%
  mutate(iso3 = if_else(iso3 %in% "PSE", "PSX", iso3)) %>%
  select(sp, iso3) %>%
  bind_rows(MAIN_ADD) %>%
  mutate(sp = str_squish(sp))

v2acc <- tax %>% distinct(validName, .keep_all = TRUE) %>% select(sp = validName, sp_acc = acc_name)
to_acc <- function(x) v2acc$sp_acc[match(x, v2acc$sp)]

can_acc <- tax %>%
  group_by(can = canonical) %>%
  summarise(n = n_distinct(acc_name), sp_can = first(acc_name), .groups = "drop") %>%
  filter(n == 1) %>% select(can, sp_can)

chk_main <- chk_main %>%
  mutate(can = str_extract(sp, "^\\S+\\s+\\S+"), sp_acc = to_acc(sp)) %>%
  left_join(can_acc, by = "can", na_matches = "never") %>%
  mutate(sp_new = coalesce(sp_acc, sp_can))

wn(sum(is.na(chk_main$sp_acc) & !is.na(chk_main$sp_can)),
   "checklist rows matched through 'Genus species' only (author spelling differs)")
wn(sum(is.na(chk_main$sp_new)),
   "checklist rows whose name is absent from the taxonomy (dropped, see checklist_unmatched.csv)")
readr::write_csv(chk_main %>% filter(is.na(sp_new)) %>% distinct(sp), file.path(ref_dir, "checklist_unmatched.csv"))
wn(sum(!is.na(chk_main$sp_new) & chk_main$sp_new != chk_main$sp), "checklist rows re-mapped to a new accepted name")

chk_main <- chk_main %>%
  filter(!is.na(sp_new)) %>%
  transmute(sp = sp_new, iso3)
n0 <- nrow(chk_main)
chk_main <- distinct(chk_main, sp, iso3)
wn(n0 - nrow(chk_main), "duplicated species x country rows removed")
main_key <- paste(chk_main$sp, chk_main$iso3)

isl_res <- isr %>%
  filter(decision %in% c("checked", "new", "keep")) %>%
  transmute(Corrected, res = if_else(decision %in% c("checked", "new"), correct_name, acc_name))
isl_k <- isl %>%
  distinct(Corrected, OBJECTID_1) %>%
  inner_join(isl_res, by = "Corrected", relationship = "many-to-many") %>%
  filter(!is.na(res), trimws(res) != "", !is.na(OBJECTID_1)) %>%
  mutate(res = coalesce(to_acc(res), res))
isl_key <- unique(paste(isl_k$res, isl_k$OBJECTID_1))
cat(sprintf("  main_key: %d | isl_key: %d\n", length(main_key), length(isl_key)))

# 8. Continents and Europe ----------------------------------------------------
EU    <- c("ALB","AND","AUT","BAL","BEL","BIH","BLR","BGR","CHE","COR","CYP","CZE","DEU","DNK",
           "ESP","EST","FIN","FRA","FRO","GBR","GGY","GIB","GRC","HRV","HUN","IMN","IRL","ISL",
           "ITA","JEY","KOS","LIE","LTU","LUX","LVA","MCO","MDA","MKD","MLT","MNE","NLD","NOR",
           "POL","PRT","ROU","SMR","SRB","SVK","SVN","SWE","UKR","VAT","ALA","SJM","TUR","RUS")
AS    <- c("GEO","ARM","AZE","ARE","BHR","IRN","IRQ","ISR","JOR","KWT","LBN","OMN","PSX","QAT",
           "SAU","SYR","YEM","KAZ","KGZ","TJK","TKM","UZB","AFG","BGD","BTN","IND","KAS","LKA",
           "MDV","NPL","PAK","CHN","HKG","JPN","KOR","MAC","MNG","PRK","TWN","BRN","IDN","KHM",
           "LAO","MMR","MYS","PHL","SGP","THA","TLS","VNM","PFA","PGA")
AF    <- c("DZA","EGY","ESH","LBY","MAR","TUN","CNY","AGO","BDI","BEN","BFA","BWA","CAF","CIV",
           "CMR","COM","CPV","DJI","ERI","ETH","GAB","GHA","GIN","GMB","GNB","GNQ","KEN","LBR",
           "LSO","MDG","MLI","MOZ","MRT","MUS","MWI","MYT","NAM","NER","NGA","REU","RWA","SDN",
           "SEN","SLE","SOM","SSD","STP","SWZ","SYC","TCD","TGO","TZA","TZZ","UGA","ZAF","ZMB",
           "ZWE","COD","COG")
NAM   <- c("BMU","CAN","GRL","SPM","USA","BLZ","CRI","GTM","HND","MEX","NIC","PAN","SLV","ABW",
           "AIA","ATG","BES","BHS","BLM","BRB","CUB","CUW","CYM","DMA","DOM","GLP","GRD","HTI",
           "JAM","KNA","LCA","MAF","MSR","MTQ","PRI","SXM","TCA","TTO","VCT","VGB","VIR")
SAM   <- c("ARG","BOL","BRA","CHL","COL","ECU","GUF","GUY","PER","PRY","SUR","URY","VEN")
OC    <- c("ASM","AUS","COK","FJI","FSM","GUM","KIR","MHL","MNP","NRU","NCL","NFK","NIU","NZL",
           "PCN","PLW","PNG","PYF","SLB","TON","TUV","VUT","WLF","WSM","TKL","CSI","ATC")
OTHER <- c(ATA="Antarctica", ATF="Antarctica", BVT="Antarctica", HMD="Antarctica", SGS="Antarctica",
           PAZ="N. Atlantic", PMD="N. Atlantic", FLK="S. Atlantic", SHN="S. Atlantic",
           CLP="N. Pacific", UMI="N. Pacific", IOT="Indian Ocean", CXR="Indian Ocean", CCK="Indian Ocean")

cont_lut <- bind_rows(
  tibble(iso3 = EU,  cont = "Europe"),        tibble(iso3 = AS,  cont = "Asia"),
  tibble(iso3 = AF,  cont = "Africa"),        tibble(iso3 = NAM, cont = "North America"),
  tibble(iso3 = SAM, cont = "South America"), tibble(iso3 = OC,  cont = "Oceania"),
  tibble(iso3 = names(OTHER), cont = unname(OTHER)))
stopifnot(!anyDuplicated(cont_lut$iso3))

rus_x <- c("Tomsk","Chukchi Autonomous Okrug","Khanty-Mansiy","Omsk","Tyumen'","Altay","Gorno-Altay",
           "Kemerovo","Khakass","Novosibirsk","Irkutsk","Krasnoyarsk","Tuva","Buryat","Amur","Chita",
           "Primor'ye","Sakha (Yakutia)","Yevrey","Khabarovsk","Maga Buryatdan","Sakhalin","Kamchatka",
           "Sverdlovsk","Kurgan","Chelyabinsk","Yamal-Nenets","Adygey","Karachay-Cherkess","Ingush",
           "Kabardin-Balkar","North Ossetia","Chechnya","Dagestan","Krasnodar","Stavropol'")
tur_eu <- c("TUR-2240_p1","TUR-2241_p1","TUR-2242_p1","TUR-2265_p1","TUR-2265_p2", paste0("TUR-2239_p", 1:4))

a1 <- sf::st_read(file.path(shp_dir, "states_parts_final.gpkg"), quiet = TRUE) %>%
  sf::st_drop_geometry() %>% as_tibble()
eu_lut <- a1 %>%
  distinct(adm1_part_id, iso3, adm1_name_fixed) %>%
  mutate(is_eu = case_when(iso3 == "RUS" ~ !(adm1_name_fixed %in% rus_x),
                           iso3 == "TUR" ~ adm1_part_id %in% tur_eu,
                           TRUE ~ iso3 %in% setdiff(EU, c("TUR", "RUS")))) %>%
  left_join(cont_lut, by = "iso3")

# 9. Checks and export --------------------------------------------------------
stopifnot(!anyDuplicated(tax$id))
ck(!anyNA(chk_main$iso3) && !"PSE" %in% chk_main$iso3, "checklist: no missing country code, PSE fully converted to PSX")
ck(all(chk_main$sp %in% tax$validName[tax$taxonomic_status == "accepted"]),
   "checklist: every species is an accepted name of the final taxonomy")
ck(all(isl_k$res %in% tax$validName[tax$taxonomic_status == "accepted"]),
   "island key: every resolved name is an accepted name of the final taxonomy")
wn(length(setdiff(chk_main$iso3, cont_lut$iso3)), "checklist country codes absent from the continent table")
wn(length(setdiff(eu_lut$iso3, cont_lut$iso3)),   "shapefile country codes absent from the continent table")
ck(!anyDuplicated(eu_lut$adm1_part_id), "eu_lut: province ids unique")
ck(all(tur_eu %in% eu_lut$adm1_part_id), "Turkish provinces of Europe all exist in the shapefile")
wn(length(setdiff(rus_x, eu_lut$adm1_name_fixed)), "Russian province names absent from the shapefile")
rus_eu <- eu_lut$is_eu[eu_lut$iso3 %in% "RUS"]
ck(any(rus_eu) && any(!rus_eu), "Russia is split into Europe / non-Europe")

for (nm in c("tax", "chk_main", "main_key", "isl_key", "isr", "cont_lut", "eu_lut", "name_lut"))
  saveRDS(get(nm), file.path(ref_dir, paste0(nm, ".rds")))
saveRDS(list(ver = REF_VER, date = Sys.time(),
             md5 = tools::md5sum(c(F_TAX, F_MAIN, F_ISL, F_TYPO))),
        file.path(ref_dir, "manifest.rds"))
writeLines(REF_VER, file.path(DATA_ROOT, "00_ref", "CURRENT.txt"))
cat(sprintf("  Reference set saved: %s\n", ref_dir))
