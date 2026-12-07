# =============================================================================
# MFIT 5008 Group Project - shared configuration
# Momentum (Jegadeesh & Titman, 1993) on Hong Kong stock futures
#
# Every script sources this file first. Paths are relative to the project
# folder (the one that contains code/ and data/), so the project runs on any
# computer: open code/run_all.R in RStudio and click "Source".
# =============================================================================

if (!exists("PROJECT_ROOT")) {
  PROJECT_ROOT <- if (file.exists(file.path(getwd(), "data", "stock_futures_all.csv"))) getwd() else normalizePath("..")
}
if (!file.exists(file.path(PROJECT_ROOT, "data", "stock_futures_all.csv"))) {
  stop("PROJECT_ROOT must be the project folder that contains data/stock_futures_all.csv. ",
       "Current value: ", PROJECT_ROOT)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(sandwich)
})

CFG <- list(
  # ---- files ----
  data_file   = file.path(PROJECT_ROOT, "data", "stock_futures_all.csv"),
  hk_file     = file.path(PROJECT_ROOT, "data", "hk_market_return.csv"),
  apac_file   = file.path(PROJECT_ROOT, "data", "Asia_Pacific_ex_Japan_5_Factors_Daily.csv"),
  clean_dir   = file.path(PROJECT_ROOT, "data_clean"),
  signal_dir  = file.path(PROJECT_ROOT, "signals"),
  out_dir     = file.path(PROJECT_ROOT, "output"),

  # ---- common data rules (all strategies) ----
  min_month_coverage = 0.70,   # a name-month needs returns on >= 70% of its trading days
  drop_last_month    = TRUE,   # May 2026 is incomplete (data end 29 May): evaluation ends April 2026
  etf_codes = c("A50", "CSA", "HCF", "TRF"),

  # ---- Section 3: Jegadeesh-Titman replication (original paper conventions) ----
  J_values  = c(3L, 6L, 9L, 12L),
  K_values  = c(3L, 6L, 9L, 12L),
  main_J    = 6L,
  main_K    = 6L,
  jt_min_names = 20L,          # minimum cross-section to form deciles
  skip_days = 5L,              # Panel B: skip the first week of the holding period
  cost_bps  = c(0, 10, 25, 50),

  # ---- Sections 4-6: variant comparison (fixed J = 6, K = 6, full sample) ----
  J = 6L,
  K = 6L,
  min_universe   = 10L,        # minimum eligible names to form a cohort
  one_way_cost   = 0.005,      # 50 bp per unit of one-way turnover
  borrow_cost    = 0.0,        # monthly short borrowing cost (not charged)
  min_paired_months = 12L,

  # EMD momentum
  emd_window_months = 18L,
  emd_min_obs       = 200L,
  emd_min_coverage  = 0.70,
  emd_max_imf       = 10L,
  emd_max_sift      = 50L,
  emd_stoprule      = "type1",
  emd_boundary      = "symmetric",
  emd_recompute     = FALSE,   # TRUE forces the slow EMD step to run again

  # Residual momentum
  res_models          = c("HK_MKT", "APAC_FF3", "APAC_FF5"),
  res_est_days        = 252L,  # estimation window BEFORE the formation window
  res_min_est_days    = 150L,
  res_min_est_cov     = 0.75,
  res_min_form_cov    = 0.70,

  # Volatility-adjusted momentum
  va_lookback_days = 126L,
  va_min_obs       = 75L,
  va_min_coverage  = 0.70,
  va_vol_floor     = 0.05,

  # Market-beta attribution (Section 6.3)
  beta_window_days = 126L,
  beta_min_obs     = 90L,
  bear_lookback    = 24L,

  seed = 5008L
)

for (d in c(CFG$clean_dir, CFG$signal_dir, CFG$out_dir,
            file.path(CFG$out_dir, c("data", "replication", "variants", "compare", "diagnostics", "tables", "figures")))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

set.seed(CFG$seed)
options(dplyr.summarise.inform = FALSE, width = 140, readr.show_progress = FALSE)

# Write a CSV under output/<sub>/ and return its path
save_csv <- function(df, sub, name) {
  path <- file.path(CFG$out_dir, sub, name)
  readr::write_csv(df, path, na = "")
  invisible(path)
}

# Write a LaTeX table body under output/tables/ (booktabs, ready for \input{})
save_tex <- function(lines, name) {
  writeLines(lines, file.path(CFG$out_dir, "tables", name))
  invisible(name)
}

load_panel <- function() readRDS(file.path(CFG$clean_dir, "panel.rds"))
