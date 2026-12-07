# =============================================================================
# MFIT 5008 Group Project - reproduce every number, table and figure
# Momentum (Jegadeesh & Titman, 1993) on Hong Kong stock futures
#
# How to run
#   RStudio : open code/run_all.R and click "Source"
#   Terminal: cd <project folder>; Rscript code/run_all.R
# Packages  : dplyr, tidyr, readr, ggplot2, sandwich, EMD (installed below if missing)
# Runtime   : about 15-30 minutes the first time (EMD step); the EMD signal is
#             cached in signals/emd_J6.rds, so later runs take a few minutes.
# =============================================================================

if (!exists("PROJECT_ROOT")) {
  this_file <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NA_character_)
  cands <- c(if (!is.na(this_file)) dirname(dirname(this_file)), getwd(), normalizePath(".."))
  PROJECT_ROOT <- cands[file.exists(file.path(cands, "data", "stock_futures_all.csv"))][1]
  if (is.na(PROJECT_ROOT)) stop("Cannot find the project folder (the one with data/stock_futures_all.csv).")
}

need <- c("dplyr", "tidyr", "readr", "ggplot2", "sandwich", "EMD")
miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")

steps <- c(
  "01_clean_data.R",       # Section 2: common data step (front contracts, monthly matrices, liquidation)
  "02_data_summary.R",     # Section 2: sample construction and summary statistics
  "10_replication_jt.R",   # Section 3: Jegadeesh-Titman replication, full sample
  "20_signal_emd.R",       # Section 4.2: EMD momentum signal
  "21_signal_residual.R",  # Section 4.3: residual momentum signals (HK, FF3, FF5)
  "22_signal_va.R",        # Section 4.4: volatility-adjusted momentum signal
  "23_signal_quality.R",   # Section 4.5: quality (information continuity) momentum signal
  "30_compare.R",          # Sections 5-6: performance, rank IC, deciles, paired HAC tests
  "31_diagnostics.R"       # Section 6: annual IC and attribution, VA decay, ID groups, market beta
)
t_start <- Sys.time()
for (s in steps) {
  cat("\n>>> Running code/", s, "\n", sep = "")
  source(file.path(PROJECT_ROOT, "code", s), echo = FALSE, local = new.env())
}
cat("\nAll steps finished in", format(round(Sys.time() - t_start, 1)), "\n")
writeLines(capture.output(sessionInfo()), file.path(PROJECT_ROOT, "output", "sessionInfo.txt"))
