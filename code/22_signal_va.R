# =============================================================================
# 22_signal_va.R - Section 4.4: volatility-adjusted (VA) momentum
#
# Score = J-month return / max(annualised daily volatility, 5%).
# Volatility: standard deviation of the daily front-contract returns over the
# previous 126 market sessions, at least 75 valid returns and 70% coverage;
# the last available estimate in the formation month is used.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 22_signal_va.R ================\n")

P <- load_panel(); J <- CFG$J
raw <- past_return(P$signal, J)
D <- P$daily; nd <- nrow(D); L <- CFG$va_lookback_days

# Rolling standard deviation over the last L sessions using only observed returns
roll_sum <- function(M) { C <- apply(M, 2, cumsum); C - rbind(matrix(0, L, ncol(M)), C[seq_len(nd - L), , drop = FALSE]) }
ok <- !is.na(D) * 1; X <- replace(D, is.na(D), 0)
n_ <- roll_sum(ok); s1 <- roll_sum(X); s2 <- roll_sum(X^2)
sd_d <- sqrt(pmax(s2 - s1^2 / n_, 0) / (n_ - 1))
sd_d[n_ < CFG$va_min_obs] <- NA_real_
cov_d <- n_ / L; cov_d[seq_len(L - 1L), ] <- NA_real_                  # full window needed for the coverage test
sd_d[is.na(cov_d) | cov_d < CFG$va_min_coverage] <- NA_real_
dimnames(sd_d) <- dimnames(D)

# Last available estimate within each formation month
month_sd <- matrix(NA_real_, length(P$months), ncol(D), dimnames = list(P$months, colnames(D)))
for (i in seq_along(P$months)) {
  rows <- P$month_first[i]:P$month_last[i]
  month_sd[i, ] <- apply(sd_d[rows, , drop = FALSE], 2, function(v) { v <- v[is.finite(v)]; if (length(v)) v[length(v)] else NA_real_ })
}
ann_vol <- month_sd * sqrt(252); ann_vol[which(!(ann_vol > 0))] <- NA_real_
va <- raw / pmax(ann_vol, CFG$va_vol_floor)
saveRDS(va, file.path(CFG$signal_dir, sprintf("va_J%d.rds", J)))
write_csv(bind_cols(tibble(month = P$months), as_tibble(va)), file.path(CFG$signal_dir, sprintf("va_J%d.csv", J)), na = "")
write_csv(bind_cols(tibble(month = P$months), as_tibble(ann_vol)), file.path(CFG$signal_dir, "va_annual_vol_at_formation.csv"), na = "")
cat(sprintf("J=%d: raw valid %d | VA valid %d\n", J, sum(is.finite(raw)), sum(is.finite(va))))
cat("22_signal_va.R done\n")
