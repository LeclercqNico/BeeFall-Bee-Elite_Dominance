###############################################################################
# Run_All - Run the whole series of scripts
# Goal:   run the scripts one after the other, each in its own R session, and
#         stop at the first script that fails. Open the repository (the folder
#         with the empty file .here) and run this script from there:
#             source("scripts/Run_All.R")
#         or, from a terminal, in the repository folder:
#             Rscript scripts/Run_All.R
# Input:  the files described in README.md
# Output: everything the scripts write (data/ and the article folder)
# Author: Nicolas Leclercq
###############################################################################

library(here)

# 1. Settings ------------------------------------------------------------------
FROM     <- 1L      # first script to run (its number, e.g. 12 to start at 12_Build_Dataset.R)
TO       <- 30L     # last script to run
DOWNLOAD <- FALSE   # TRUE: also run the two downloads (02a GBIF, 02b ALA); they are long
SKIP     <- character()   # scripts not to run, e.g. c("03i_Import_iDigBio.R") for a source you do not have

# 2. Scripts to run -------------------------------------------------------------
# Not run alone: they are read by the scripts that need them (configuration, import
# functions, lists of corrections and decisions, setup of the analysis scripts)
HELP <- c("00_Config.R", "01a_Name_Corrections.R", "03_Import_Functions.R", "04a_Date_Decisions.R",
          "05a_Coordinate_Decisions.R", "07a_Country_Fixes.R", "13_Article_Setup.R")
DL   <- c("02a_Download_GBIF.R", "02b_Download_ALA.R")

f <- sort(list.files(here("scripts"), "^[0-9]{2}[a-z]?_.*\\.R$"))
f <- setdiff(f, c(HELP, if (!DOWNLOAD) DL, SKIP))
n <- as.integer(substr(f, 1, 2))
f <- f[n >= FROM & n <= TO]
if (length(f) == 0) stop("No script to run: check FROM, TO, DOWNLOAD and SKIP.", call. = FALSE)
cat(sprintf("%d scripts to run:\n  %s\n\n", length(f), paste(f, collapse = "\n  ")))

# 3. Run ------------------------------------------------------------------------
# Each script starts in a clean R session, from the repository folder, and reads
# its own settings (00_Config.R). A script that stops makes the whole run stop.
setwd(here())
rs  <- file.path(R.home("bin"), "Rscript")
res <- data.frame(script = f, minutes = NA_real_)
for (i in seq_along(f)) {
  cat(sprintf("\n===== %s (%d of %d) =====\n", f[i], i, length(f)))
  t0 <- Sys.time()
  st <- system2(rs, shQuote(file.path("scripts", f[i])))
  res$minutes[i] <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  if (st != 0) stop(sprintf("%s failed (exit status %d). Correct it, then set FROM to %d and run again.",
                            f[i], st, as.integer(substr(f[i], 1, 2))), call. = FALSE)
}

# 4. Summary --------------------------------------------------------------------
cat("\nAll scripts ran. Time per script (minutes):\n")
print(res, row.names = FALSE)
