# =============================================================================
# 21_signal_residual.R - Section 4.3: residual (factor-adjusted) momentum
#
# For each product and formation month t, estimate on up to 252 market sessions
# strictly BEFORE the J-month formation window
#       y_d = alpha + beta' f_d + e_d
# with (i) the Hong Kong market return (HK_MKT, y = r), (ii) Asia-Pacific ex
# Japan Fama-French 3 factors and (iii) 5 factors (y = r - Rf). Requirements:
# >= 150 joint observations, 75% estimation coverage, 70% formation coverage.
# Score = sum over the formation window of (y_d - beta_hat' f_d): the fitted
# intercept is retained and residuals are not standardised.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 21_signal_residual.R ================\n")

P <- load_panel(); J <- CFG$J
raw <- past_return(P$signal, J)
days <- P$days; months <- P$months; ids <- P$ids

# ---- factor files ----
hk <- read_csv(CFG$hk_file, show_col_types = FALSE)
names(hk) <- trimws(names(hk))
hk <- hk %>% transmute(date = as.Date(substr(as.character(Date), 1, 10)), HK_MKT = suppressWarnings(as.numeric(HK_MKT))) %>%
  filter(!is.na(date)) %>% distinct(date, .keep_all = TRUE)
# Kenneth French export: header on line 7, dates YYYYMMDD, percent, -99.99 = missing
apac_lines <- readLines(CFG$apac_file, warn = FALSE)
hdr <- grep("Mkt-RF", apac_lines)[1]
apac <- read.csv(text = apac_lines[hdr:length(apac_lines)], colClasses = "character", check.names = FALSE, strip.white = TRUE)
names(apac) <- trimws(names(apac)); names(apac)[1] <- "date"
apac <- as_tibble(apac)
fcols <- c("Mkt-RF", "SMB", "HML", "RMW", "CMA", "RF")
apac <- apac %>% mutate(date = as.Date(trimws(date), format = "%Y%m%d")) %>% filter(!is.na(date)) %>% distinct(date, .keep_all = TRUE)
for (cc in fcols) { v <- suppressWarnings(as.numeric(trimws(apac[[cc]]))); v[v == -99.99] <- NA_real_; apac[[cc]] <- v / 100 }
fac <- tibble(date = days) %>% left_join(hk, by = "date") %>% left_join(apac %>% select(date, all_of(fcols)), by = "date")
cat("HK factor:", format(min(hk$date)), "to", format(max(hk$date)), "| APAC factors:", format(min(apac$date)), "to", format(max(apac$date)), "\n")
model_factors <- list(HK_MKT = "HK_MKT", APAC_FF3 = c("Mkt-RF", "SMB", "HML"), APAC_FF5 = c("Mkt-RF", "SMB", "HML", "RMW", "CMA"))

D <- P$daily; rf <- fac$RF
diag_rows <- list(); signals <- list()
for (mode in CFG$res_models) {
  Fm <- as.matrix(fac[, model_factors[[mode]]]); kf <- ncol(Fm)
  Y <- if (mode == "HK_MKT") D else D - rf
  f_ok <- rowSums(!is.finite(Fm)) == 0
  out <- raw; out[] <- NA_real_
  for (idx in seq_along(months)) {
    if (idx < J) next
    form <- which(P$ym >= months[idx - J + 1L] & P$ym <= months[idx])
    if (!length(form)) next
    hist <- seq.int(max(1L, form[1] - CFG$res_est_days), form[1] - 1L)
    if (form[1] <= 1L || length(hist) < CFG$res_min_est_days) next
    for (a in which(is.finite(raw[idx, ]))) {
      h <- hist[is.finite(Y[hist, a]) & f_ok[hist]]
      if (length(h) < CFG$res_min_est_days || length(h) / length(hist) < CFG$res_min_est_cov || length(h) <= kf + 2) next
      g <- form[is.finite(Y[form, a]) & f_ok[form]]
      if (length(g) / length(form) < CFG$res_min_form_cov) next
      X <- cbind(1, Fm[h, , drop = FALSE])
      fit <- lm.fit(X, Y[h, a])
      if (fit$rank < ncol(X)) next
      b <- fit$coefficients
      score <- sum(Y[g, a] - Fm[g, , drop = FALSE] %*% b[-1])
      out[idx, a] <- score
      diag_rows[[length(diag_rows) + 1L]] <- tibble(model = mode, formation_month = months[idx], commodity = ids[a],
                                                    n_estimation = length(h), n_formation = length(g), alpha = b[1], score = score)
    }
  }
  signals[[mode]] <- out
  saveRDS(out, file.path(CFG$signal_dir, sprintf("residual_%s_J%d.rds", mode, J)))
  write_csv(bind_cols(tibble(month = months), as_tibble(out)), file.path(CFG$signal_dir, sprintf("residual_%s_J%d.csv", mode, J)), na = "")
  cat(mode, "valid signals:", sum(is.finite(out)), "\n")
}
save_csv(bind_rows(diag_rows), "variants", "residual_regression_diagnostics.csv")
cat("21_signal_residual.R done\n")
