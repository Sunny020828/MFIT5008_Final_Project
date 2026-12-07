# =============================================================================
# 10_replication_jt.R - Section 3: replication of Jegadeesh & Titman (1993)
#
# Full sample (no train / validation / test split). Signal: past J-month
# compounded return. Deciles ceiling(10 rank / N), equal weight, K overlapping
# cohorts, gross P10 - P1. Panel A trades at the start of the month, Panel B
# skips the first week. Data: the common panel of 01_clean_data.R.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 10_replication_jt.R ================\n")

P <- load_panel()
S <- P$signal; R <- P$holding; mkt <- P$mkt_monthly; months <- P$months
J0 <- CFG$main_J; K0 <- CFG$main_K
out <- function(df, name) save_csv(df, "replication", name)

# -----------------------------------------------------------------------------
# 1. Table: 16 J/K strategies, Panel A (no skip) and Panel B (skip a week)
# -----------------------------------------------------------------------------
sig <- setNames(lapply(CFG$J_values, function(J) past_return(S, J)), paste0("J", CFG$J_values))
books <- list(); rows <- list()
for (skip in c(FALSE, TRUE)) for (J in CFG$J_values) for (K in CFG$K_values) {
  b <- run_jt(sig[[paste0("J", J)]], K, P, ret_first = if (skip) P$holding_skip else R)
  key <- sprintf("J%d_K%d_%s", J, K, if (skip) "B" else "A")
  books[[key]] <- b
  rows[[key]] <- bind_cols(tibble(panel = if (skip) "B: skip a week" else "A: no skip", J = J, K = K), jt_summary(b, K))
}
table_jk <- bind_rows(rows)
out(table_jk, "jt_strategies.csv")
cat("\nWinner-minus-loser, gross, monthly:\n")
print(table_jk %>% select(panel, J, K, n, P1, P10, mean, t_nw, sharpe_ann, max_drawdown), n = Inf)
b66 <- books[[sprintf("J%d_K%d_A", J0, K0)]]
write_csv(b66, file.path(CFG$out_dir, "replication", "book_jt_6_6.csv"), na = "")
f66 <- b66 %>% filter(full)

# -----------------------------------------------------------------------------
# 2. Deciles and market model (equal-weight futures market; futures returns are
#    already excess returns, so no risk-free rate is subtracted)
# -----------------------------------------------------------------------------
mk <- mkt[match(f66$month, months)]
mm <- function(y) {
  fit <- lm(y ~ mk); V <- sandwich::NeweyWest(fit, lag = K0 - 1L, prewhite = FALSE, adjust = FALSE)
  tibble(mean = mean(y), t_nw = nw_t(y, K0 - 1L), alpha = unname(coef(fit)[1]), t_alpha_nw = unname(coef(fit)[1] / sqrt(V[1, 1])),
         beta = unname(coef(fit)[2]), t_beta_nw = unname(coef(fit)[2] / sqrt(V[2, 2])))
}
table_dec <- bind_rows(c(lapply(1:10, function(d) bind_cols(tibble(portfolio = paste0("P", d)), mm(f66[[paste0("P", d)]]))),
                         list(bind_cols(tibble(portfolio = "P10 - P1"), mm(f66$WL)))))
out(table_dec, "jt_deciles_market_model.csv")
print(table_dec)

# -----------------------------------------------------------------------------
# 3. Robustness: costs, ETF futures, suspended developers, skip a week,
#    subperiods, beta terciles, calendar months
# -----------------------------------------------------------------------------
table_cost <- bind_rows(lapply(CFG$cost_bps, function(c) bind_cols(tibble(cost_bps = c), jt_summary(b66, K0, c))))
table_cost$breakeven_bps <- 1e4 * mean(f66$WL) / mean(f66$turnover)
out(table_cost, "jt_costs.csv")
drop_names <- function(codes) { s <- sig[[paste0("J", J0)]]; s[, colnames(s) %in% codes] <- NA_real_; run_jt(s, K0, P) }
robust <- bind_rows(
  bind_cols(tibble(check = "Baseline (gross)"), jt_summary(b66, K0)),
  bind_cols(tibble(check = "Net of 25 bp one-way cost"), jt_summary(b66, K0, 25)),
  bind_cols(tibble(check = "Net of 50 bp one-way cost"), jt_summary(b66, K0, 50)),
  bind_cols(tibble(check = "Skip one week"), jt_summary(books[[sprintf("J%d_K%d_B", J0, K0)]], K0)),
  bind_cols(tibble(check = "Excluding ETF futures"), jt_summary(drop_names(CFG$etf_codes), K0)),
  bind_cols(tibble(check = "Excluding Evergrande"), jt_summary(drop_names("EVG"), K0)),
  bind_cols(tibble(check = "Excluding Evergrande, Sunac, Country Garden"), jt_summary(drop_names(c("EVG", "SUN", "COG")), K0)),
  bind_cols(tibble(check = "Jan 2019--Dec 2022"), jt_summary(b66, K0, keep = b66$month <= "2022-12")),
  bind_cols(tibble(check = "Jan 2023--Apr 2026"), jt_summary(b66, K0, keep = b66$month >= "2023-01")))

# Scholes-Williams beta of each future on the equal-weight market, previous calendar year
daily <- P$daily; md <- P$mkt_daily; dyear <- substr(rownames(daily), 1, 4)
sw_beta <- function(y, x) {
  ok <- is.finite(y) & is.finite(x); if (sum(ok) < 120) return(NA_real_)
  n <- length(y); i <- 2:(n - 1)
  sl <- function(yy, xx) { k <- is.finite(yy) & is.finite(xx); if (sum(k) < 100) NA_real_ else unname(coef(lm(yy[k] ~ xx[k]))[2]) }
  rho <- cor(x[-1], x[-n], use = "complete.obs")
  (sl(y[i], x[i - 1]) + sl(y[i], x[i]) + sl(y[i], x[i + 1])) / (1 + 2 * rho)
}
beta_tbl <- expand.grid(year = sort(unique(dyear)), id = colnames(daily), stringsAsFactors = FALSE)
beta_tbl$beta <- mapply(function(yr, id) { k <- dyear == yr; sw_beta(daily[k, id], md[k]) }, beta_tbl$year, beta_tbl$id)
beta_tbl <- beta_tbl %>% filter(is.finite(beta)) %>% group_by(year) %>%
  mutate(tercile = pmin(3L, as.integer(ceiling(rank(beta, ties.method = "first") * 3 / n())))) %>% ungroup()
terc <- bind_rows(lapply(1:3, function(g) {
  s <- sig[[paste0("J", J0)]]
  for (t in seq_len(nrow(s) - 1L)) {
    use_year <- as.character(as.integer(substr(months[t + 1L], 1, 4)) - 1L)
    s[t, !colnames(s) %in% beta_tbl$id[beta_tbl$year == use_year & beta_tbl$tercile == g]] <- NA_real_
  }
  s[nrow(s), ] <- NA_real_
  bind_cols(tibble(check = c("Low beta tercile", "Medium beta tercile", "High beta tercile")[g]), jt_summary(run_jt(s, K0, P, min_names = 15L), K0))
}))
robust <- bind_rows(robust, terc)
out(robust, "jt_robustness.csv")
cat("\nRobustness (6/6):\n"); print(robust %>% select(check, n, mean, t_nw, sharpe_ann))

cal <- f66 %>% mutate(cal = as.integer(substr(month, 6, 7))) %>% group_by(cal) %>%
  summarise(n = n(), mean = mean(WL), hit_rate = mean(WL > 0)) %>% mutate(month = month.abb[cal])
out(cal, "jt_calendar_month.csv")

# -----------------------------------------------------------------------------
# 4. Event time: one 6-month cohort followed for 36 months (JT Section VI)
# -----------------------------------------------------------------------------
dec6 <- decile_matrix(sig[[paste0("J", J0)]])
forms <- which(rowSums(!is.na(dec6)) > 0)
leg <- function(h, f, d) {
  x <- R[h, which(dec6[f, ] == d & P$start_episode[h, ] == P$formation_episode[f, ])]
  x <- x[is.finite(x)]; if (length(x)) mean(x) else NA_real_
}
ev <- matrix(NA_real_, length(forms), 36)
for (i in seq_along(forms)) for (tau in 1:36) {
  h <- forms[i] + tau; if (h > nrow(R)) break
  ev[i, tau] <- leg(h, forms[i], 10L) - leg(h, forms[i], 1L)
}
avg_tau <- colMeans(ev, na.rm = TRUE)
table_ev <- tibble(tau = 1:36, monthly = avg_tau, n = colSums(is.finite(ev)), cumulative = cumsum(avg_tau),
                   t_cum_nw = vapply(1:36, function(tau) nw_t(rowSums(ev[, 1:tau, drop = FALSE]), min(tau, 12L)), numeric(1)))
out(table_ev, "jt_event_time.csv")

# -----------------------------------------------------------------------------
# 5. LaTeX tables and figures for the report
# -----------------------------------------------------------------------------
pc <- function(x, d = 2) formatC(100 * x, format = "f", digits = d)
f2 <- function(x) formatC(x, format = "f", digits = 2)
tx <- c("\\begin{tabular}{lrrrr}", "\\toprule", " & $K=3$ & $K=6$ & $K=9$ & $K=12$ \\\\", "\\midrule")
for (pn in c("A", "B")) {
  tx <- c(tx, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", if (pn == "A") "Panel A: no skip" else "Panel B: skip one week"))
  for (J in CFG$J_values) {
    cells <- vapply(CFG$K_values, function(K) { r <- table_jk[substr(table_jk$panel, 1, 1) == pn & table_jk$J == J & table_jk$K == K, ]
      sprintf("%s (%s)", pc(r$mean), f2(r$t_nw)) }, "")
    tx <- c(tx, sprintf("$J=%d$ & %s \\\\", J, paste(cells, collapse = " & ")))
  }
  if (pn == "A") tx <- c(tx, "\\addlinespace")
}
save_tex(c(tx, "\\bottomrule", "\\end{tabular}"), "jt_strategies.tex")

tx <- c("\\begin{tabular}{lrrrrr}", "\\toprule", "Portfolio & Mean & Alpha & $t$(alpha) & Beta & $t$(beta) \\\\", "\\midrule")
for (i in seq_len(nrow(table_dec))) {
  r <- table_dec[i, ]; nmr <- if (r$portfolio == "P10 - P1") "P10$-$P1" else r$portfolio
  if (r$portfolio == "P10 - P1") tx <- c(tx, "\\midrule")
  tx <- c(tx, sprintf("%s & %s & %s & %s & %s & %s \\\\", nmr, pc(r$mean), pc(r$alpha), f2(r$t_alpha_nw), f2(r$beta), f2(r$t_beta_nw)))
}
save_tex(c(tx, "\\bottomrule", "\\end{tabular}"), "jt_deciles.tex")

rr <- function(lbl, r, sh = TRUE) sprintf("%s & %d & %s & %s & %s \\\\", lbl, r$n, pc(r$mean), f2(r$t_nw), if (sh) f2(r$sharpe_ann) else "--")
g <- function(k) robust[robust$check == k, ]
tx <- c("\\begin{tabular}{lrrrr}", "\\toprule", "Specification & Months & Mean & NW $t$ & Sharpe \\\\", "\\midrule",
        rr("Baseline (gross)", g("Baseline (gross)")), rr("Net of 25 bp one-way cost", g("Net of 25 bp one-way cost")),
        rr("Net of 50 bp one-way cost", g("Net of 50 bp one-way cost")), "\\addlinespace",
        rr("Skip one week", g("Skip one week")), rr("Excluding ETF futures", g("Excluding ETF futures")),
        rr("Excluding Evergrande", g("Excluding Evergrande")),
        rr("Excluding Evergrande, Sunac, Country Garden", g("Excluding Evergrande, Sunac, Country Garden")), "\\addlinespace",
        rr("Jan 2019--Dec 2022", g("Jan 2019--Dec 2022")), rr("Jan 2023--Apr 2026", g("Jan 2023--Apr 2026")), "\\addlinespace",
        rr("Low beta tercile", g("Low beta tercile"), FALSE), rr("Medium beta tercile", g("Medium beta tercile"), FALSE),
        rr("High beta tercile", g("High beta tercile"), FALSE), "\\bottomrule", "\\end{tabular}")
save_tex(tx, "jt_robust.tex")

# pgfplots figures (vector, compile directly in LaTeX)
yrfrac <- function(m) as.integer(substr(m, 1, 4)) + (as.integer(substr(m, 6, 7)) - 1) / 12
m0 <- months[match(f66$month[1], months) - 1L]
x <- yrfrac(c(m0, f66$month)); wl <- c(1, cumprod(1 + f66$WL)); mi <- c(1, cumprod(1 + replace(mk, is.na(mk), 0)))
coords <- function(x, y) paste(sprintf("(%.3f,%.4f)", x, y), collapse = " ")
ylim <- range(c(wl, mi))
writeLines(c("\\begin{tikzpicture}",
  sprintf("\\begin{axis}[width=\\linewidth,height=0.68\\linewidth,xmin=%.1f,xmax=%.1f,ymin=%.1f,ymax=%.1f,", min(x) - 0.05, max(x) + 0.1, floor(10 * ylim[1]) / 10 - 0.1, ceiling(10 * ylim[2]) / 10 + 0.1),
  "  xtick={2020,2021,2022,2023,2024,2025,2026},xticklabel style={/pgf/number format/1000 sep={}},",
  "  ylabel={Growth of 1},tick label style={font=\\scriptsize},label style={font=\\scriptsize},",
  "  legend style={font=\\scriptsize,draw=none,at={(0.02,0.98)},anchor=north west},grid=major,grid style={gray!20}]",
  sprintf("\\addplot[black,thick] coordinates {%s};", coords(x, wl)),
  sprintf("\\addplot[gray,thick,dashed] coordinates {%s};", coords(x, mi)),
  sprintf("\\addplot[gray!60,thin] coordinates {(%.1f,1) (%.1f,1)};", min(x) - 0.05, max(x) + 0.1),
  "\\legend{Winner $-$ loser (6/6),Equal-weight market}", "\\end{axis}", "\\end{tikzpicture}"),
  file.path(CFG$out_dir, "figures", "jt_cumulative.tex"))
ev_lo <- 5 * floor((min(0, 100 * table_ev$cumulative) - 2) / 5); ev_hi <- 5 * ceiling((100 * max(table_ev$cumulative) + 2) / 5)
writeLines(c("\\begin{tikzpicture}",
  sprintf("\\begin{axis}[width=\\linewidth,height=0.68\\linewidth,xmin=0,xmax=36,ymin=%d,ymax=%d,xtick={0,6,12,18,24,30,36},", ev_lo, ev_hi),
  "  xlabel={Months after formation},ylabel={Cumulative return (\\%)},tick label style={font=\\scriptsize},label style={font=\\scriptsize},grid=major,grid style={gray!20}]",
  sprintf("\\addplot[black,thick] coordinates {(0,0) %s};", paste(sprintf("(%d,%.2f)", table_ev$tau, 100 * table_ev$cumulative), collapse = " ")),
  "\\addplot[gray!60,thin] coordinates {(0,0) (36,0)};", sprintf("\\addplot[gray,dashed] coordinates {(12,%d) (12,%d)};", ev_lo, ev_hi),
  "\\end{axis}", "\\end{tikzpicture}"), file.path(CFG$out_dir, "figures", "jt_event_time.tex"))

hm <- table_jk %>% mutate(lab = sprintf("%.2f\n(%.2f)", 100 * mean, t_nw))
p_hm <- ggplot(hm, aes(factor(K), factor(J), fill = 100 * mean)) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 3) + facet_wrap(~panel) + scale_y_discrete(limits = rev) +
  scale_fill_gradient2(low = "#d73027", mid = "#ffffbf", high = "#1a9850", midpoint = 0, name = "% / month") +
  labs(x = "Holding period K", y = "Formation period J", title = "Winner-minus-loser return (NW t in brackets)") +
  theme_minimal(base_size = 11)
ggsave(file.path(CFG$out_dir, "figures", "jt_heatmap.png"), p_hm, width = 9, height = 4.2, dpi = 200)

r66 <- table_jk %>% filter(panel == "A: no skip", J == J0, K == K0)
key <- c(sprintf("Main 6/6: mean %.4f, NW t %.2f, Sharpe %.2f, n %d, %s to %s", r66$mean, r66$t_nw, r66$sharpe_ann, r66$n, r66$start, r66$end),
         sprintf("Panel A cells positive: %d of 16", sum(table_jk$mean[table_jk$panel == "A: no skip"] > 0)),
         sprintf("P10-P1 alpha %.4f (NW t %.2f), beta %.2f", table_dec$alpha[11], table_dec$t_alpha_nw[11], table_dec$beta[11]),
         sprintf("Event time: cum at 6 = %.4f (t %.2f), at 12 = %.4f, at 36 = %.4f (t %.2f)",
                 table_ev$cumulative[6], table_ev$t_cum_nw[6], table_ev$cumulative[12], table_ev$cumulative[36], table_ev$t_cum_nw[36]),
         sprintf("January mean %.4f (n %d)", cal$mean[cal$cal == 1], cal$n[cal$cal == 1]))
writeLines(key, file.path(CFG$out_dir, "replication", "key_results.txt"))
cat(key, sep = "\n")
cat("10_replication_jt.R done\n")
