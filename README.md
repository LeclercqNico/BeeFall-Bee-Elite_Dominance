# Dominance in global bee occurrence data

Code for the analyses of the article, from the raw occurrence files to the figures, tables and numbers of the text.
Author: Nicolas Leclercq.

Citation: Leclercq, N., Marshall, L., Ascher, J. S. & Vereecken, N. J. Code for: Global bee occurrence records are
increasingly concentrated on a small elite of species. Zenodo https://doi.org/10.5281/zenodo.25377620 (2026).

Data: Leclercq, N., Marshall, L., Ascher, J. S. & Vereecken, N. J. Data for: Global bee occurrence records are
increasingly concentrated on a small elite of species. Zenodo https://doi.org/10.5281/zenodo.25334607 (2026).

Run the scripts from the repository root (the folder with the empty file `.here`). Every script reads its paths and
settings from `scripts/00_Config.R`; nothing has to be edited. The whole series runs with `scripts/Run_All.R`
(see "Run the scripts").

## Data provided

In this repository (`data/`):

| File | Content |
|---|---|
| `data/Checklist/FullIslandsChecklist_20260618.csv` | Island checklist of bees (differs slightly from the version published by Marshall et al.) |
| `data/04_date_review/review_unusable_exact.csv` | Raw dates read by hand and judged unusable. Do not open and save it again: matching is done on the exact characters |

On Zenodo, https://doi.org/10.5281/zenodo.25334607 (large files, each zipped except the last two lines):

| File | Content | Where to put it |
|---|---|---|
| `states_parts_final` | Countries, provinces and islands, split into mainland and island parts (gpkg) | unzip in `data/Shapefiles/` |
| `grid_world_10km`, `grid_world_100km` | Equal-area grids of 10 and 100 km over the land, each cell assigned to a province (gpkg) | unzip in `data/Shapefiles/` |
| `world_public.zip` | The occurrence dataset: records after the ten filters and duplicate removal (output of script 12) | unzip in `data/40_products/` |
| `30_build.zip` | All records with the step that removed them (`flat/`, output of script 12) | unzip in `data/` |
| `funnel.csv`, `products_summary.csv`, `sources_in_products.csv`, `dup_sensitivity.csv` | Summaries written by script 12 | `data/40_products/` |
| `Tax_tree_layout.rds` | Saved layout of the taxonomic tree of Fig. 3 (see Notes) | `data/Article1_Dominance/06_cache/` |

After unzipping, the folders `data/40_products/world_public/` and `data/30_build/flat/` must exist.

## Data to download

| Data | Source | Where to put it |
|---|---|---|
| Bee taxonomy `beesTaxonomy_2026-07-09.Rda` and country checklist `beesChecklist_2026-01-12.Rda` (BeeBDC; Dorey et al. 2023) | Files of the Flinders figshare record https://doi.org/10.25451/flinders.21709757 | `data/Checklist/` |
| European trait data (EuPollTrait v1.0; Milicic et al. 2026) | https://doi.org/10.5281/zenodo.18032357 | unzip in `data/Traits/` |
| Roads, regions 1 to 7 (GRIP4; Meijer et al. 2018) | https://www.globio.info/download-grip-dataset | `data/Shapefiles/Roads/` |

### Spatial layers

Built once from public layers and provided as they were used (the scripts that built them are not part of the series).

- `states_parts_final.gpkg`: the geometries are the Natural Earth map units and first-level provinces (large scale,
  public domain), obtained with the R package rnaturalearth (Massicotte & South 2026, R package version 1.2.0.9000,
  https://docs.ropensci.org/rnaturalearth/). Each province is split into its polygons, every part is flagged as
  mainland or island, and every part is assigned to a country (ISO 3 code and name). Parts that intersect an island of
  the island checklist carry the identifiers of these islands. The identifiers refer to the island polygons of the
  global islands database of Sayre et al. (2019, https://doi.org/10.1080/1755876X.2018.1529714), as used by Marshall
  et al. (2026, Nature, https://doi.org/10.1038/s41586-026-11325-6); the polygons of that database are not
  redistributed here.
- `grid_world_10km.gpkg`, `grid_world_100km.gpkg`: equal-area grids (EPSG:6933) covering the land. Each cell is
  assigned to the province part that contains its centre; cells shared by several parts go to the part holding most
  of 25 regular points of the cell.

## Data availability and reproducibility

The records come from downloads dated 17 November 2026 or from published datasets. The dataset analysed in the article (the output of script 12,
public sources only) is deposited on Zenodo (https://doi.org/10.5281/zenodo.25334607), so the analyses can be reproduced
exactly without the raw files (see "Reproduce the analyses without the raw data"). If a link to a source has expired or a
source is no longer available, we recommend making a new extraction from each platform to work with the latest data.
The counts will then differ slightly from the article. The raw downloads themselves can be requested from the author.

## Occurrence data

Files go in `data/01_raw/`.

| Source | Reference | File |
|---|---|---|
| GBIF | GBIF.org (17 November 2026), https://doi.org/10.15468/dl.m7qvej | downloaded by `02a_Download_GBIF.R` |
| ALA | Atlas of Living Australia, Apiformes, 17 November 2026 | `02b_Download_ALA.R` |
| iDigBio | https://www.idigbio.org (2026) | `iDigBio/occurrence_raw.csv` |
| speciesLink | Downloads of 17 November 2026: https://specieslink.net/search/download/20261117124014-4459578-1, https://specieslink.net/search/download/20261117123959-1961161-1, https://specieslink.net/search/download/20261117123945-9332981-1, https://specieslink.net/search/download/20261117123927-6807637-1, https://specieslink.net/search/download/20261117123909-7938209-1, https://specieslink.net/search/download/20261117123845-0695394-1 | `speciesLink/*.xlsx` |
| Ecdysis (Symbiota) | https://ecdysis.org (2026) | `Symbiota/<archive>/occurrences.csv` |
| Europe | Sentil et al. (2026), https://doi.org/10.1038/s41597-026-06644-2 | `European_data/Bee_DB_2025-12-17.csv` |
| France | Meunier et al. (2023), Biodiversity Data Journal 11: e99650 | `France/Apoidea_data_SE_France.csv` |
| Iberia | Bartomeus et al. (2022), Ecosistemas 31: 2380 | `Iberian_data/iberian_bees.csv` |
| Chile | López-Aliste et al. (2021), Ecology 102: e03377 | `Chile_Lopez-Aliste_2021/WildBeesChile.csv` |
| Chesshire et al. (2023) | Dorey et al. (2023), InputData folder, https://doi.org/10.25451/flinders.21709757 | `Chesshire_et_al_2023/NorAmer_highQual_only_ALLfamilies.csv` |
| SCAN | Dorey et al. (2023), InputData folder, https://doi.org/10.25451/flinders.21709757 | `SCAN/<archive>/occurrences.csv` |
| USGS | Dorey et al. (2023), InputData folder, https://doi.org/10.25451/flinders.21709757 | `USGS/USGS_DRO_flat.txt` |
| Additional datasets | Dorey et al. (2023), InputData folder, https://doi.org/10.25451/flinders.21709757 | `BeeBDC_Additional_Datasets/jbd_*.csv` |

## Requirements

R 4.1 or later. The GBIF archive alone takes several tens of GB of disk space, and the model scripts work on about
8 million records. All the scripts were run on a Windows 64-bit computer with an AMD Ryzen AI 9 365 processor and
32 GB of memory. Install the packages once:

```r
install.packages(c(
  "here", "dplyr", "tidyr", "purrr", "readr", "stringr", "stringi", "tibble", "rlang",   # data handling
  "data.table", "arrow", "readxl", "openxlsx", "archive",                                 # files
  "sf", "terra", "geodata", "geosphere", "geometry",                                      # space
  "rgbif", "BeeBDC", "CoordinateCleaner",                                                 # download and cleaning
  "glmmTMB", "broom.mixed", "car", "DHARMa", "mFD", "ape", "iNEXT.4steps",               # analyses
  "ggplot2", "patchwork", "scales", "scico", "ggnewscale", "ggrepel", "ggtext", "png"    # figures and tables
))
install.packages("BiocManager"); BiocManager::install("ggtree")
install.packages("magick")   # optional: only to assemble the photographs of the taxonomic figure
```

Credentials, if the downloads are run, are read from the file `.Renviron` (never written in a script):
`ALA_EMAIL` for the ALA download (`02b_Download_ALA.R`). The GBIF download needs no account.

## Run the scripts

```r
source("scripts/Run_All.R")     # or, in a terminal: Rscript scripts/Run_All.R
```

`Run_All.R` runs the scripts below in order, each in a clean R session, and stops at the first error. Four settings at
the top of the file: `FROM` and `TO` (first and last script, by number, to resume after a stop), `DOWNLOAD` (also run
the two long downloads, `FALSE` by default) and `SKIP` (scripts to leave out, for a source you do not have).
The scripts can also be run one by one, in the same order. The files with a letter (`01a`, `04a`, `05a`, `07a`) and
`00_Config.R`, `03_Import_Functions.R` and `13_Article_Setup.R` are read by the other scripts and are not run alone.

### Reproduce the analyses without the raw data

The scripts 14 to 30 can be run from the deposited dataset, without the occurrence files and without scripts 02 to 12.

1. Download the files of the Zenodo record (https://doi.org/10.5281/zenodo.25334607) and place them as described in
   "Data provided".
2. Download the taxonomy and checklist, and the European trait data (see "Data to download"). The roads and the
   occurrence files are not needed.
3. Run `scripts/01_Checklist_Reference.R` once (it builds the reference set read by the analyses), then run the
   scripts 14 to 30: in `scripts/Run_All.R`, set `FROM <- 14L` and run it.

### 1. Occurrence dataset (scripts 01 to 12)

| Script | What it does |
|---|---|
| `01_Checklist_Reference.R` | Taxonomy, country and island checklists, continents (the reference set, `data/00_ref/`) |
| `02a_Download_GBIF.R`, `02b_Download_ALA.R` | Downloads (optional, see `DOWNLOAD`) |
| `03a` to `03m` | One import script per source: all records in the same format (Darwin Core, parquet) |
| `04_Dates.R`, `05_Coordinates.R`, `06_Names.R`, `07_Spatial.R` | One registry per type of information: dates, coordinates, names, country and province |
| `08_Point_Layers.R`, `09_Population.R`, `10_Roads.R`, `11_Record_Flags.R` | Grid cells, population density, distance to roads, flags of the records |
| `12_Build_Dataset.R` | Joins the registries, applies the ten filters and removes duplicates (`data/30_build/`, `data/40_products/`) |

### 2. Analyses of the article (scripts 14 to 30)

The scripts source `13_Article_Setup.R` (paths, periods, colours, themes, helper functions). Calculation scripts save
their results in the cache folder; the figure and table scripts only read them, so a figure can be changed and drawn
again in seconds.

| Script | What it does | Slow (result saved) |
|---|---|---|
| `14_Dominance_Input.R` | Records with a usable date: the input of the models | |
| `15_Platform_Origin.R` | Records that exist only through iNaturalist | yes |
| `16_Records_Table.R` | One table of records, read by the descriptive scripts | |
| `17_Cleaning_Impact.R` | Effect of the ten filters, duplicates and islands without checklist | yes |
| `18_Global_Model.R` | Model of the number of records per species, world | yes |
| `19_Europe_Trait_Model.R` | Same question in Europe, with functional traits | yes |
| `20_Functional_Space.R` | Trait space of the most-recorded European species | |
| `21_Model_Comparison.R` | Choice of the error structure of the three models | |
| `22_Completeness_Indices.R` | Sample completeness and coverage by cell | yes, about 1 hour |
| `23_Taxonomic_Patterns.R` | Taxonomic and phylogenetic clustering of the most-recorded species | yes |
| `24_iNaturalist_Results.R`, `25_Record_Types.R` | Results with and without iNaturalist; specimens and observations through time | |
| `26_Figures_Main.R`, `27_Figures_ExtendedData.R`, `28_Figures_Models.R` | Figures | |
| `29_Final_Tables.R` | One xlsx file per table (Extended Data Table 1 and Supplementary Tables) | |
| `30_Manuscript_Values.R` | Every number quoted in the text, in one text file | |

Slow results are saved and read again at the next run. To compute one again, delete its file in
`data/Article1_Dominance/06_cache/`.

## Outputs

| Folder | Content |
|---|---|
| `data/Article1_Dominance/08_dominance/figures/` | Figures (png and pdf) |
| `data/Article1_Dominance/Final_Tables/` | Tables of the article (xlsx) |
| `data/Article1_Dominance/07_audit/` | Tables (csv) and `Manuscript_values_report.txt` |
| `data/Article1_Dominance/06_cache/` | Saved results of the calculation scripts |

## Notes

- `data/Article1_Dominance/06_cache/Tax_tree_layout.rds` (provided) fixes the layout of the taxonomic tree of Fig. 3. The tree is drawn with random choices (seed 2026), and the saved file keeps the positions of families and species identical to the article. Without it the script draws a new layout from the same seed.
- The records come from downloads dated 17 November 2026 and the taxonomy of 2026-07-09. Records published or
  corrected after these dates, or another taxonomy version, change the counts slightly.
- The study period ends in 2025 (`YR_MAX` in `scripts/00_Config.R`).
