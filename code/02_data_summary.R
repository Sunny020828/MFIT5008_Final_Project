# =============================================================================
# 02_data_summary.R - Section 2: sample construction and summary statistics
# Reads data_clean/panel.rds written by 01_clean_data.R.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
cat("\n================ 02_data_summary.R ================\n")
P <- load_panel()
R <- P$holding; months <- P$months
keep <- rowSums(is.finite(R)) > 0                 # months with returns (Feb 2019 - Apr 2026)
R <- R[keep, , drop = FALSE]; mkt <- P$mkt_monthly[keep]; mo <- months[keep]

describe <- function(x, label) {
  x <- x[is.finite(x)]; m <- mean(x); s <- sd(x)
  tibble(series = label, n = length(x), mean = m, sd = s,
         skewness = mean((x - m)^3) / s^3, excess_kurtosis = mean((x - m)^4) / s^4 - 3,
         min = min(x), median = median(x), max = max(x))
}
xs_sd <- apply(R, 1, sd, na.rm = TRUE)
desc <- bind_rows(
  describe(as.vector(R), "Name-month returns (pooled)"),
  describe(mkt, "Equal-weight market"),
  describe(colMeans(R, na.rm = TRUE), "Mean return of each name"),
  describe(apply(R, 2, sd, na.rm = TRUE), "Volatility of each name"),
  describe(xs_sd, "Cross-sectional dispersion"))
save_csv(desc, "data", "descriptive_statistics.csv")
print(desc, width = Inf)

by_year <- tibble(year = substr(mo, 1, 4), n_names = rowSums(is.finite(R)), mkt = mkt, disp = xs_sd) %>%
  group_by(year) %>%
  summarise(months = n(), avg_names = mean(n_names), ew_market_return = prod(1 + mkt, na.rm = TRUE) - 1,
            avg_dispersion = mean(disp, na.rm = TRUE))
save_csv(by_year, "data", "by_year.csv")
print(by_year)

# Lo-MacKinlay heteroskedasticity-robust variance ratio test: do futures trend on their own?
vr_test <- function(x, q) {
  x <- x[is.finite(x)]; n <- length(x); mu <- mean(x)
  s1 <- sum((x - mu)^2) / (n - 1)
  xq <- as.numeric(stats::filter(x, rep(1, q), sides = 1))[q:n]
  m <- q * (n - q + 1) * (1 - q / n)
  vr <- (sum((xq - q * mu)^2) / m) / s1
  e2 <- (x - mu)^2
  delta <- vapply(1:(q - 1), function(j) n * sum(e2[(j + 1):n] * e2[1:(n - j)]) / sum(e2)^2, numeric(1))
  theta <- sum((2 * (q - (1:(q - 1))) / q)^2 * delta)
  z <- sqrt(n) * (vr - 1) / sqrt(theta)
  c(VR = vr, z = z, p = 2 * pnorm(-abs(z)))
}
vr <- bind_rows(lapply(c(2L, 3L, 6L, 12L), function(qq) {
  mk <- vr_test(mkt, qq)
  nm <- apply(R, 2, function(col) if (sum(is.finite(col)) >= 36) vr_test(col, qq)[["VR"]] else NA_real_)
  tibble(q = qq, market_VR = mk[["VR"]], market_z = mk[["z"]], market_p = mk[["p"]],
         median_name_VR = median(nm, na.rm = TRUE))
}))
ac1 <- apply(R, 2, function(col) { col <- col[is.finite(col)]; if (length(col) >= 36) cor(col[-1], col[-length(col)]) else NA_real_ })
vr$median_name_AR1 <- median(ac1, na.rm = TRUE)
save_csv(vr, "data", "variance_ratio.csv")
print(vr)

# ---- LaTeX tables ----
fl <- P$flow
num <- function(x) formatC(x, format = "d", big.mark = ",")
rows <- c(
  sprintf("Raw contract-day rows & %s \\\\", num(fl[["Raw contract-day rows"]])),
  sprintf("Rows with valid price and previous price & %s \\\\", num(fl[["Rows with a valid price and previous price"]])),
  sprintf("Underlying codes & %s \\\\", num(fl[["Underlying codes before screening"]])),
  sprintf("\\quad less capital-adjusted codes (%s quotes) & %s \\\\", num(fl[["Capital-adjusted quotes dropped"]]), num(fl[["Capital-adjusted codes dropped"]])),
  sprintf("Underlyings in the sample (incl.\\ %d ETF futures) & %s \\\\", fl[["  of which ETF futures"]], num(fl[["Underlyings kept (single stocks + ETF futures)"]])),
  sprintf("Front-contract daily observations & %s \\\\", num(fl[["Front-contract daily observations"]])),
  sprintf("\\quad no quote for the held contract & %s \\\\", num(fl[["  with no quote for the held contract (left missing)"]])),
  sprintf("Quote interruptions (liquidation events) & %s \\\\", num(fl[["Quote interruptions (liquidation events)"]])),
  sprintf("Months (Jan 2019--May 2026) & %s \\\\", num(fl[["Months in the data (Jan 2019 - May 2026)"]])),
  sprintf("Valid name-month returns (through Apr 2026) & %s \\\\", num(fl[["Valid name-month holding returns (through Apr 2026)"]])))
save_tex(c("\\begin{tabular}{lr}", "\\toprule", "Step & Count \\\\", "\\midrule", rows, "\\bottomrule", "\\end{tabular}"), "data_sample.tex")
pc <- function(x, d = 2) formatC(100 * x, format = "f", digits = d)
f2 <- function(x) formatC(x, format = "f", digits = 2)
drow <- with(desc, sprintf("%s & %s & %s & %s & %s & %s & %s & %s \\\\", series, num(n), pc(mean), pc(sd),
                           f2(skewness), f2(excess_kurtosis), pc(min, 1), pc(max, 1)))
save_tex(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
           "Series & $N$ & Mean & SD & Skew. & Ex.\\ kurt. & Min & Max \\\\", "\\midrule", drow,
           "\\bottomrule", "\\end{tabular}"), "data_desc.tex")

# Market by year and variance-ratio tests (Section 2.2)
tm <- c("\\begin{tabular}{lrrrr}", "\\toprule",
  "\\multicolumn{5}{l}{\\textit{Panel A: equal-weight futures market by calendar year}} \\\\",
  "Year & Months & Avg.\\ underlyings & Market return (\\%) & Dispersion (\\%) \\\\", "\\midrule",
  with(by_year, sprintf("%s & %d & %.0f & %s & %s \\\\", year, months, avg_names, pc(ew_market_return, 1), pc(avg_dispersion, 1))),
  "\\midrule", "\\multicolumn{5}{l}{\\textit{Panel B: Lo--MacKinlay variance ratios of the market}} \\\\",
  "Horizon $q$ (months) & VR & $z^*$ & $p$-value & Median VR of names \\\\", "\\midrule",
  with(vr, sprintf("%d & %s & %s & %s & %s \\\\", q, f2(market_VR), f2(market_z), f2(market_p), f2(median_name_VR))),
  "\\bottomrule", "\\end{tabular}")
save_tex(tm, "data_market.tex")

p1 <- ggplot(tibble(month = as.Date(paste0(mo, "-01")), n = rowSums(is.finite(R))), aes(month, n)) +
  geom_line(colour = "#2c7fb8", linewidth = 0.8) +
  labs(x = NULL, y = "Underlyings with a monthly return", title = "Cross-section of Hong Kong stock futures") +
  theme_minimal(base_size = 11)
ggsave(file.path(CFG$out_dir, "figures", "data_names_per_month.png"), p1, width = 7, height = 3.5, dpi = 200)
cat("02_data_summary.R done\n")
