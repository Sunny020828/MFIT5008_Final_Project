# =============================================================================
# 31_diagnostics.R - Section 5-6 diagnostics
#   1. annual rank IC of every signal (Figure: annual_ic.pdf)
#   2. annual long / short / cost bridge of unrestricted vanilla (annual_attribution.pdf)
#   3. VA point-horizon IC, months t+1..t+6, paired HAC (mechanisms.pdf, panel a)
#   4. conditional ID groups inside the raw winner/loser tails (mechanisms.pdf, panel b)
#   5. market-beta attribution of 6/6 vanilla in 2024 and 2025 (Daniel-Moskowitz)
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 31_diagnostics.R ================\n")

P <- load_panel(); J <- CFG$J; K <- CFG$K
months <- P$months; ids <- P$ids; nm <- length(months)
B <- readRDS(file.path(CFG$out_dir, "compare", "books.rds"))
raw <- B$raw; labels <- B$labels; standalone <- B$standalone
rd <- function(f) read_csv(file.path(CFG$out_dir, "compare", f), show_col_types = FALSE, col_types = cols(month = col_character(), .default = col_guess()))
van_ic <- rd("vanilla_rank_ic_monthly.csv"); van_dec <- rd("vanilla_decile_monthly.csv"); ic_m <- rd("rank_ic_monthly.csv")
out <- function(df, name) save_csv(df, "diagnostics", name)
f <- function(x, d) formatC(x, format = "f", digits = d)

# -----------------------------------------------------------------------------
# 1. Annual rank IC (by realisation year)
# -----------------------------------------------------------------------------
annual_ic <- bind_rows(van_ic %>% mutate(signal = "Vanilla"),
                       ic_m %>% filter(method == "Variant") %>% mutate(signal = labels[comparison]) %>% select(month, ic, signal)) %>%
  mutate(year = substr(month, 1, 4)) %>% group_by(signal, year) %>% summarise(mean = mean(ic, na.rm = TRUE), count = sum(is.finite(ic)))
out(annual_ic, "annual_ic.csv")
annual_ic$signal <- factor(annual_ic$signal, levels = unname(labels))
p1 <- ggplot(annual_ic, aes(year, mean, colour = signal, group = signal)) + geom_line(linewidth = 0.7) + geom_point(size = 1.5) +
  geom_hline(yintercept = 0, colour = "grey60") +
  scale_colour_manual(values = c("black", "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628")) +
  labs(x = "Realisation year", y = "Mean monthly rank IC", colour = NULL) + theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(CFG$out_dir, "figures", "annual_ic.pdf"), p1, width = 8, height = 4)
ggsave(file.path(CFG$out_dir, "figures", "annual_ic.png"), p1, width = 8, height = 4, dpi = 150)
styles <- c("black,very thick", "red!80!black", "blue!70", "green!55!black", "violet", "orange", "brown")
pl <- vapply(seq_along(levels(annual_ic$signal)), function(k) { z <- annual_ic[annual_ic$signal == levels(annual_ic$signal)[k], ] %>% arrange(year)
  sprintf("\\addplot[%s,mark=*,mark size=1.2pt] coordinates {%s};", styles[k], paste(sprintf("(%s,%.4f)", z$year, z$mean), collapse = " ")) }, "")
writeLines(c("\\begin{tikzpicture}",
  "\\begin{axis}[width=\\linewidth,height=0.42\\linewidth,xmin=2018.8,xmax=2026.2,xtick={2019,2020,2021,2022,2023,2024,2025,2026},",
  "  xticklabel style={/pgf/number format/1000 sep={}},xlabel={Realization year},ylabel={Mean monthly rank IC},tick label style={font=\\scriptsize},label style={font=\\scriptsize},",
  "  legend style={font=\\scriptsize,draw=none,at={(0.5,-0.22)},anchor=north,legend columns=7},grid=major,grid style={gray!20}]",
  pl, "\\addplot[gray!60,thin,forget plot] coordinates {(2018.8,0) (2026.2,0)};",
  sprintf("\\legend{%s}", paste(levels(annual_ic$signal), collapse = ",")), "\\end{axis}", "\\end{tikzpicture}"),
  file.path(CFG$out_dir, "figures", "annual_ic.tex"))

# -----------------------------------------------------------------------------
# 2. Annual bridge of unrestricted 6/6 vanilla
# -----------------------------------------------------------------------------
sp <- van_dec %>% filter(decile %in% c(1, 10)) %>% pivot_wider(names_from = decile, values_from = ret, names_prefix = "D") %>%
  mutate(spread = D10 - D1, year = substr(month, 1, 4)) %>% group_by(year) %>% summarise(spread = mean(spread, na.rm = TRUE))
bridge <- standalone %>% filter(is.finite(net)) %>% mutate(year = substr(month, 1, 4)) %>% group_by(year) %>%
  summarise(n = n(), long = mean(long), short = mean(short), cost = mean(cost + borrow), gross = mean(gross), net = mean(net)) %>%
  left_join(van_ic %>% mutate(year = substr(month, 1, 4)) %>% group_by(year) %>% summarise(ic = mean(ic, na.rm = TRUE)), by = "year") %>%
  left_join(sp, by = "year")
out(bridge, "annual_vanilla_bridge.csv")
print(bridge)
bl <- bridge %>% select(year, `Long contribution` = long, `Short contribution` = short, `Net spread` = net) %>%
  pivot_longer(-year, names_to = "component", values_to = "value")
p2 <- ggplot(bl, aes(year, 100 * value, fill = component)) + geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_hline(yintercept = 0) + scale_fill_manual(values = c("#4daf4a", "#252525", "#e41a1c")) +
  labs(x = NULL, y = "Mean monthly return (%)", fill = NULL) + theme_minimal(base_size = 10) + theme(legend.position = "top")
ggsave(file.path(CFG$out_dir, "figures", "annual_attribution.pdf"), p2, width = 8, height = 3.6)
ggsave(file.path(CFG$out_dir, "figures", "annual_attribution.png"), p2, width = 8, height = 3.6, dpi = 150)

# -----------------------------------------------------------------------------
# 3. VA point-horizon IC (common complete-path products)
# -----------------------------------------------------------------------------
va <- B$variants$VA_Signal
elig <- is.finite(raw) & is.finite(va) & P$formation_available
dec_rows <- list()
for (i in seq_len(nm)) {
  if (i + 6L > nm) break
  fut <- P$holding[(i + 1L):(i + 6L), , drop = FALSE]
  common <- which(elig[i, ] & colSums(is.finite(fut)) == 6L)
  if (length(common) < CFG$min_universe) next
  for (h in 1:6) {
    base <- spearman(raw[i, common], fut[h, common]); adj <- spearman(va[i, common], fut[h, common])
    dec_rows[[length(dec_rows) + 1L]] <- tibble(formation = months[i], h = h, n = length(common), base = base, va = adj, delta = adj - base)
  }
}
ic_decay <- bind_rows(dec_rows)
out(ic_decay, "va_ic_decay_monthly.csv")
ic_decay_s <- ic_decay %>% group_by(h) %>% group_modify(function(d, k) {
  hh <- hac_test(d$delta, d$formation, K - 1L)
  tibble(n = sum(is.finite(d$delta)), base = mean(d$base, na.rm = TRUE), va = mean(d$va, na.rm = TRUE),
         delta = mean(d$delta, na.rm = TRUE), hac_t = hh[["t"]], p = hh[["p"]]) }) %>% ungroup()
out(ic_decay_s, "va_ic_decay_summary.csv")
cat("\nVA point-horizon IC:\n"); print(ic_decay_s)

# -----------------------------------------------------------------------------
# 4. Conditional ID groups (Quality notebook diagnostic, next-month gross spread)
# -----------------------------------------------------------------------------
qs <- readRDS(file.path(CFG$signal_dir, sprintf("quality_J%d.rds", J))); ID <- qs$ID; quality <- qs$quality
cid <- list(); qrank <- list()
for (i in seq_len(nm - 1L)) {
  if (CFG$drop_last_month && i + 1L == nm) next
  ok <- which(is.finite(raw[i, ]) & is.finite(ID[i, ]))
  o <- ok[order(raw[i, ok], ids[ok], method = "radix")]
  N <- length(o); n <- N %/% 10L
  if (N < CFG$min_universe || n == 0) next
  fut <- P$holding[i + 1L, ]
  qa <- which(is.finite(quality[i, ])); qa <- qa[order(quality[i, qa])]
  w_ov <- length(intersect(tail(qa, n), tail(o, n))) / n; l_ov <- length(intersect(head(qa, n), head(o, n))) / n
  if (length(qa)) qrank[[length(qrank) + 1L]] <- tibble(month = months[i + 1L], n_names = N,
      winner_overlap = w_ov, loser_overlap = l_ov,
      vanilla_rank_ic = spearman(raw[i, o], fut[o]), quality_rank_ic = spearman(quality[i, qa], fut[qa]))
  if (2L * n < 5L) next
  lo <- o[seq_len(2L * n)]; hi <- o[(N - 2L * n + 1L):N]
  lo <- lo[order(ID[i, lo], raw[i, lo])]; hi <- hi[order(ID[i, hi], raw[i, hi])]
  lg <- split_even(lo, 5L); hg <- split_even(hi, 5L)
  for (g in 1:5) {
    wr <- mean_strict(fut[hg[[g]]]); lr <- mean_strict(fut[lg[[g]]])
    cid[[length(cid) + 1L]] <- tibble(month = months[i + 1L], ID_group = g, winner = wr, loser = lr, spread = wr - lr,
                                      winner_ID = mean(ID[i, hg[[g]]]), loser_ID = mean(ID[i, lg[[g]]]), n_winner = length(hg[[g]]), n_loser = length(lg[[g]]))
  }
}
cid <- bind_rows(cid); out(cid, "conditional_ID_monthly.csv")
out(bind_rows(qrank), "quality_rank_overlap_ic.csv")
pw <- cid %>% select(month, ID_group, spread) %>% pivot_wider(names_from = ID_group, values_from = spread) %>% filter(if_all(-month, is.finite))
cid_s <- tibble(ID_group = 1:5, mean_spread = colMeans(pw[, as.character(1:5)]), n = nrow(pw))
hh <- hac_test(pw[["1"]] - pw[["5"]], pw$month, K - 1L)
cid_s$continuous_minus_discrete_t <- hh[["t"]]; cid_s$continuous_minus_discrete_p <- hh[["p"]]
out(cid_s, "conditional_ID_summary.csv")
cat("\nConditional ID groups:\n"); print(cid_s)

pa <- ic_decay_s %>% select(h, `Matched raw momentum` = base, VA = va) %>% pivot_longer(-h, names_to = "signal", values_to = "ic")
ga <- ggplot(pa, aes(h, ic, colour = signal, linetype = signal)) + geom_line(linewidth = 0.8) + geom_point() +
  scale_colour_manual(values = c("black", "#377eb8")) + scale_linetype_manual(values = c("dashed", "solid")) +
  scale_x_continuous(breaks = 1:6) + labs(title = "(a) VA: predictive decay", x = "Forward month", y = "Mean rank IC", colour = NULL, linetype = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "top")
gb <- ggplot(cid_s, aes(factor(ID_group), 100 * mean_spread, fill = mean_spread > 0)) + geom_col(width = 0.7) + geom_hline(yintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#4daf4a", `FALSE` = "#bdbdbd"), guide = "none") +
  labs(title = "(b) Quality: conditional ID sorts", x = "ID group (1 = continuous)", y = "Mean next-month W-L spread (%)") + theme_minimal(base_size = 10)
draw_mech <- function() {
  grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
  print(ga, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)); print(gb, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
}
pdf(file.path(CFG$out_dir, "figures", "mechanisms.pdf"), width = 9, height = 3.6); draw_mech(); invisible(dev.off())
png(file.path(CFG$out_dir, "figures", "mechanisms.png"), width = 9, height = 3.6, units = "in", res = 150); draw_mech(); invisible(dev.off())

# -----------------------------------------------------------------------------
# 5. Market-beta attribution of unrestricted 6/6 vanilla
# -----------------------------------------------------------------------------
hk <- read_csv(CFG$hk_file, show_col_types = FALSE); names(hk) <- trimws(names(hk))
hk <- hk %>% transmute(date = as.Date(substr(as.character(Date), 1, 10)), HK_MKT = suppressWarnings(as.numeric(HK_MKT))) %>% distinct(date, .keep_all = TRUE) %>%
  filter(!is.na(date)) %>% arrange(date)
hk_m <- hk %>% filter(is.finite(HK_MKT)) %>% mutate(month = format(date, "%Y-%m")) %>% group_by(month) %>%
  summarise(market = prod(1 + HK_MKT) - 1)
mkt_m <- hk_m$market[match(months, hk_m$month)]
Wt <- attr(standalone, "weights")
sec_rows <- list(); mon_rows <- list()
for (m in which(is.finite(standalone$net) & months >= "2024-01" & months <= "2025-12")) {
  w <- Wt[m, ]; pos <- which(abs(w) > 1e-12)
  # the 126 Hong Kong market sessions before the holding month
  hk_win <- tail(which(hk$date < as.Date(paste0(months[m], "-01"))), CFG$beta_window_days)
  x <- hk$HK_MKT[hk_win]; rows <- match(hk$date[hk_win], P$days)
  Y <- P$daily[rows, pos, drop = FALSE]
  beta <- vapply(seq_along(pos), function(k) {
    y <- Y[, k]; ok <- is.finite(y) & is.finite(x)
    if (sum(ok) < CFG$beta_min_obs) NA_real_ else unname(coef(lm(y[ok] ~ x[ok]))[2]) }, numeric(1))
  nobs <- colSums(is.finite(Y) & is.finite(x))
  sec_rows[[length(sec_rows) + 1L]] <- tibble(month = months[m], commodity = ids[pos], weight = w[pos], beta = beta, n = nobs)
  okb <- is.finite(beta); wp <- pmax(w[pos], 0); wn <- pmax(-w[pos], 0)
  bw <- sum(wp[okb] * beta[okb]); bl <- sum(wn[okb] * beta[okb])      # weight-times-beta per unit of book notional
  past <- mkt_m[pmax(1, m - CFG$bear_lookback):(m - 1L)]
  mon_rows[[length(mon_rows) + 1L]] <- tibble(month = months[m], year = substr(months[m], 1, 4), market = mkt_m[m],
    winner_beta = bw, loser_beta = bl, wml_beta = bw - bl, beta_coverage = sum(abs(w[pos])[okb]) / sum(abs(w[pos])),
    market_component = (bw - bl) * mkt_m[m], market_adjusted_gross = standalone$gross[m] - (bw - bl) * mkt_m[m],
    cost = standalone$cost[m], gross = standalone$gross[m], net = standalone$net[m],
    bear = length(past) == CFG$bear_lookback && prod(1 + past) - 1 < 0)
}
out(bind_rows(sec_rows), "security_beta.csv")
mon <- bind_rows(mon_rows); out(mon, "monthly_beta_attribution.csv")
ann <- mon %>% group_by(year) %>% summarise(across(c(market, winner_beta, loser_beta, wml_beta, beta_coverage, market_component,
                                                     market_adjusted_gross, cost, gross, net), mean), bear_months = sum(bear), months = n())
out(ann, "annual_beta_attribution.csv")
cat("\nMarket-beta attribution:\n"); print(ann)
a24 <- ann[ann$year == "2024", ]; a25 <- ann[ann$year == "2025", ]
row3 <- function(lab, x, y, d = 3, pct = FALSE) { k <- if (pct) 100 else 1
  sprintf("%s & %s & %s & %s%s \\\\", lab, f(k * x, d), f(k * y, d), ifelse(k * (y - x) >= 0, "+", ""), f(k * (y - x), d)) }
save_tex(c("\\begin{tabular}{lrrr}", "\\toprule", "Metric & 2024 & 2025 & Change \\\\", "\\midrule",
  sprintf("Bear-market months & %d/%d & %d/%d & -- \\\\", a24$bear_months, a24$months, a25$bear_months, a25$months),
  row3("Winner beta", a24$winner_beta, a25$winner_beta), row3("Loser beta", a24$loser_beta, a25$loser_beta),
  row3("WML beta", a24$wml_beta, a25$wml_beta), "\\midrule",
  row3("Market-driven return", a24$market_component, a25$market_component, pct = TRUE),
  row3("Market-adjusted return", a24$market_adjusted_gross, a25$market_adjusted_gross, pct = TRUE),
  row3("Gross momentum return", a24$gross, a25$gross, pct = TRUE), "\\bottomrule", "\\end{tabular}"), "market_beta_attribution.tex")
cat("31_diagnostics.R done\n")
