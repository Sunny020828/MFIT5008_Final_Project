# =============================================================================
# 30_compare.R - Sections 5-6: every variant against momentum, J = 6, K = 6
#
# Full sample through April 2026 (no train / validation / test split).
# For each variant the matched vanilla ranks exactly the same eligible products
# at each formation (raw and variant score both valid, quote at the formation
# close) and is evaluated on the same realised months. Unrestricted vanilla is
# reported separately. Inference: paired calendar-aware HAC test of the monthly
# net-return difference with K-1 = 5 lags, Holm adjustment across six variants.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 30_compare.R ================\n")

P <- load_panel(); J <- CFG$J; K <- CFG$K
months <- P$months; ids <- P$ids; nm <- length(months)
raw <- past_return(P$signal, J)
sv <- function(f) readRDS(file.path(CFG$signal_dir, f))
variants <- list(
  EMD                = sv(sprintf("emd_J%d.rds", J)),
  HK_MKT             = sv(sprintf("residual_HK_MKT_J%d.rds", J)),
  APAC_FF3           = sv(sprintf("residual_APAC_FF3_J%d.rds", J)),
  APAC_FF5           = sv(sprintf("residual_APAC_FF5_J%d.rds", J)),
  VA_Signal          = sv(sprintf("va_J%d.rds", J)),
  Quality_Continuous = sv(sprintf("quality_J%d.rds", J))$quality)
labels <- c(Vanilla = "Vanilla", EMD = "EMD", HK_MKT = "Residual HK", APAC_FF3 = "Residual FF3",
            APAC_FF5 = "Residual FF5", VA_Signal = "VA", Quality_Continuous = "Quality")
out <- function(df, name) save_csv(df, "compare", name)

# -----------------------------------------------------------------------------
# 1. Portfolios
# -----------------------------------------------------------------------------
standalone <- run_backtest(raw, K, P)
out(standalone, "vanilla_unrestricted.csv")
books <- list(); summary_rows <- list(); details <- list()
dec_rows <- list(); ic_rows <- list(); rank_rows <- list()
for (name in names(variants)) {
  enh <- variants[[name]]
  stopifnot(identical(dimnames(enh), dimnames(raw)))
  eligible <- is.finite(raw) & is.finite(enh) & P$formation_available
  a <- raw; a[!eligible] <- NA_real_
  b <- enh; b[!eligible] <- NA_real_
  v <- run_backtest(a, K, P); e <- run_backtest(b, K, P)
  books[[name]] <- list(vanilla = v, variant = e)
  out(v, sprintf("%s_vanilla.csv", name)); out(e, sprintf("%s_variant.csv", name))
  x <- tibble(month = v$month, van_net = v$net, var_net = e$net, van_long = v$long, var_long = e$long,
              van_short = v$short, var_short = e$short, van_cost = v$cost + v$borrow, var_cost = e$cost + e$borrow) %>%
    filter(is.finite(van_net), is.finite(var_net)) %>%
    mutate(delta_long = var_long - van_long, delta_short = var_short - van_short,
           delta_cost = -(var_cost - van_cost), delta_net = var_net - van_net, comparison = name)
  stopifnot(isTRUE(all.equal(x$delta_net, x$delta_long + x$delta_short + x$delta_cost)))
  details[[name]] <- x
  h <- hac_test(x$delta_net, x$month, K - 1L)
  summary_rows[[name]] <- tibble(comparison = name, signal = labels[[name]], J = J, K = K, paired_n = nrow(x),
    first_month = min(x$month), last_month = max(x$month), vanilla_mean = mean(x$van_net), variant_mean = mean(x$var_net),
    delta_net = mean(x$delta_net), delta_long = mean(x$delta_long), delta_short = mean(x$delta_short), delta_cost = mean(x$delta_cost),
    vanilla_sharpe = metrics(x$van_net, x$month)$sharpe, variant_sharpe = metrics(x$var_net, x$month)$sharpe,
    hac_t = h[["t"]], hac_p = h[["p"]])

  # One-month diagnostics on the matched eligible universe
  for (i in seq_len(nm - 1L)) {
    common <- which(is.finite(a[i, ]) & is.finite(b[i, ]))
    if (length(common) < CFG$min_universe) next
    if (CFG$drop_last_month && i + 1L == nm) next
    fut <- P$holding[i + 1L, ]; n <- length(common) %/% 10L
    ord <- list()
    for (method in c("Vanilla", "Variant")) {
      sc <- if (method == "Vanilla") a[i, ] else b[i, ]
      sc[-common] <- NA_real_
      o <- tail_order(sc, ids); ord[[method]] <- o
      gr <- ten_groups(o)
      dec_rows[[length(dec_rows) + 1L]] <- tibble(comparison = name, method = method, month = months[i + 1L], decile = 1:10,
                                                  ret = vapply(gr, function(g) mean_strict(fut[g]), numeric(1)), n = lengths(gr))
      ic_rows[[length(ic_rows) + 1L]] <- tibble(comparison = name, method = method, month = months[i + 1L], ic = spearman(sc[common], fut[common]))
    }
    w_ov <- length(intersect(tail(ord$Vanilla, n), tail(ord$Variant, n))) / n
    l_ov <- length(intersect(head(ord$Vanilla, n), head(ord$Variant, n))) / n
    rank_rows[[length(rank_rows) + 1L]] <- tibble(comparison = name, formation = months[i], n_names = length(common),
      rank_corr = spearman(a[i, common], b[i, common]), winner_overlap = w_ov, loser_overlap = l_ov)
  }
}
paired <- bind_rows(summary_rows) %>% mutate(holm_p = p.adjust(hac_p, method = "holm"))
out(paired, "paired_summary.csv")
out(bind_rows(details), "paired_monthly_attribution.csv")
rank_overlap <- bind_rows(rank_rows); out(rank_overlap, "rank_overlap.csv")
dec_m <- bind_rows(dec_rows); out(dec_m, "decile_monthly.csv")
ic_m <- bind_rows(ic_rows); out(ic_m, "rank_ic_monthly.csv")
dec_s <- dec_m %>% group_by(comparison, method, decile) %>% summarise(mean = mean(ret, na.rm = TRUE), count = sum(is.finite(ret)))
ic_s <- ic_m %>% group_by(comparison, method) %>% summarise(mean = mean(ic, na.rm = TRUE), count = sum(is.finite(ic)))
out(dec_s, "decile_summary.csv"); out(ic_s, "rank_ic_summary.csv")
cat("\nPaired comparisons (monthly net returns):\n")
print(paired %>% select(signal, paired_n, vanilla_mean, variant_mean, delta_net, hac_t, hac_p, holm_p))
cat("\nRank overlap with raw momentum:\n")
print(rank_overlap %>% group_by(comparison) %>% summarise(months = n(), rank_corr = mean(rank_corr, na.rm = TRUE),
                                                           winner_overlap = mean(winner_overlap), loser_overlap = mean(loser_overlap)))

# Unrestricted vanilla one-month diagnostics
van_ic <- list(); van_dec <- list()
for (i in seq_len(nm - 1L)) {
  if (CFG$drop_last_month && i + 1L == nm) next
  o <- tail_order(raw[i, ], ids); if (length(o) < CFG$min_universe) next
  fut <- P$holding[i + 1L, ]
  van_ic[[length(van_ic) + 1L]] <- tibble(month = months[i + 1L], ic = spearman(raw[i, o], fut[o]))
  van_dec[[length(van_dec) + 1L]] <- tibble(month = months[i + 1L], decile = 1:10,
                                            ret = vapply(ten_groups(o), function(g) mean_strict(fut[g]), numeric(1)))
}
van_ic <- bind_rows(van_ic); van_dec <- bind_rows(van_dec)
out(van_ic, "vanilla_rank_ic_monthly.csv"); out(van_dec, "vanilla_decile_monthly.csv")

# -----------------------------------------------------------------------------
# 2. Full-sample performance of each portfolio (own valid months)
# -----------------------------------------------------------------------------
perf <- bind_rows(
  bind_cols(tibble(strategy = "Vanilla", signal = "Vanilla"), full_metrics(standalone$net, standalone$month)),
  bind_rows(lapply(names(variants), function(nme) { e <- books[[nme]]$variant
    bind_cols(tibble(strategy = nme, signal = labels[[nme]]), full_metrics(e$net, e$month)) })))
out(perf, "full_sample_performance.csv")
cat("\nFull-sample net performance:\n"); print(perf %>% select(signal, n, first_month, annual_return, annual_vol, sharpe, mdd))

# Report-level summaries
tail_spread <- function(d) d %>% filter(decile %in% c(1, 10)) %>% select(month, decile, ret) %>%
  pivot_wider(names_from = decile, values_from = ret, names_prefix = "D") %>% mutate(spread = D10 - D1)
ics <- bind_rows(tibble(signal = "Vanilla", n = sum(is.finite(van_ic$ic)), base = mean(van_ic$ic, na.rm = TRUE), variant = mean(van_ic$ic, na.rm = TRUE)),
  bind_rows(lapply(names(variants), function(nme) {
    z <- ic_m %>% filter(comparison == nme) %>% select(month, method, ic) %>% pivot_wider(names_from = method, values_from = ic)
    tibble(signal = labels[[nme]], n = sum(is.finite(z$Variant)), base = mean(z$Vanilla, na.rm = TRUE), variant = mean(z$Variant, na.rm = TRUE)) }))) %>%
  mutate(delta = variant - base)
out(ics, "report_rank_ic.csv")
deciles <- bind_rows(
  van_dec %>% group_by(decile) %>% summarise(mean = mean(ret, na.rm = TRUE)) %>% mutate(signal = "Vanilla") %>%
    bind_rows(tibble(signal = "Vanilla", decile = 11, mean = mean(tail_spread(van_dec)$spread, na.rm = TRUE))),
  bind_rows(lapply(names(variants), function(nme) {
    d <- dec_m %>% filter(comparison == nme, method == "Variant")
    d %>% group_by(decile) %>% summarise(mean = mean(ret, na.rm = TRUE)) %>% mutate(signal = labels[[nme]]) %>%
      bind_rows(tibble(signal = labels[[nme]], decile = 11, mean = mean(tail_spread(d)$spread, na.rm = TRUE))) })))
out(deciles %>% pivot_wider(names_from = decile, values_from = mean, names_prefix = "D") %>% rename(spread = D11), "report_deciles.csv")
spreads <- bind_rows(lapply(names(variants), function(nme) {
  d <- dec_m %>% filter(comparison == nme)
  tibble(signal = labels[[nme]], base = mean(tail_spread(d %>% filter(method == "Vanilla"))$spread, na.rm = TRUE),
         variant = mean(tail_spread(d %>% filter(method == "Variant"))$spread, na.rm = TRUE)) })) %>% mutate(delta = variant - base)
out(spreads, "report_tail_spreads.csv")

# -----------------------------------------------------------------------------
# 3. LaTeX tables for the report
# -----------------------------------------------------------------------------
f <- function(x, d) formatC(x, format = "f", digits = d)
pc <- function(x, d = 2) f(100 * x, d)
save_tex(c("\\begin{tabular}{lrrrrrr}", "\\toprule",
  "Signal & $N$ & First month & Ann. return (\\%) & Ann. vol. (\\%) & Sharpe & MDD (\\%) \\\\", "\\midrule",
  with(perf, sprintf("%s & %d & %s & %s & %s & %s & %s \\\\", signal, n, first_month, pc(annual_return), pc(annual_vol), f(sharpe, 3), pc(mdd))),
  "\\bottomrule", "\\end{tabular}"), "full_sample.tex")
save_tex(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
  "Signal & $N$ & Base & Variant & $\\Delta$ & $t_{HAC}$ & $p$ & Holm $p$ \\\\", "\\midrule",
  with(paired, sprintf("%s & %d & %s & %s & %s & %s & %s & %s \\\\", signal, paired_n, pc(vanilla_mean, 3), pc(variant_mean, 3),
                       pc(delta_net, 3), f(hac_t, 3), f(hac_p, 4), f(holm_p, 4))),
  "\\bottomrule", "\\end{tabular}"), "paired.tex")
save_tex(c("\\begin{tabular}{lrrrr}", "\\toprule", "Signal & $N$ & Matched vanilla & Signal & $\\Delta$ IC \\\\", "\\midrule",
  with(ics, sprintf("%s & %d & %s & %s & %s \\\\", signal, n, f(base, 4), f(variant, 4), f(delta, 4))),
  "\\bottomrule", "\\end{tabular}"), "ic.tex")
dw <- deciles %>% pivot_wider(names_from = decile, values_from = mean, names_prefix = "D")
save_tex(c("\\begin{tabular}{lrrrrrrrrrrr}", "\\toprule", "Signal & D1 & D2 & D3 & D4 & D5 & D6 & D7 & D8 & D9 & D10 & W--L \\\\", "\\midrule",
  apply(dw, 1, function(r) paste0(r[["signal"]], " & ", paste(pc(as.numeric(r[paste0("D", 1:11)])), collapse = " & "), " \\\\")),
  "\\bottomrule", "\\end{tabular}"), "deciles.tex")
save_tex(c("\\begin{tabular}{lrrrr}", "\\toprule", "Signal & $\\Delta$ long & $\\Delta$ short & Cost saving & $\\Delta$ net \\\\", "\\midrule",
  with(paired, sprintf("%s & %s & %s & %s & %s \\\\", signal, pc(delta_long, 3), pc(delta_short, 3), pc(delta_cost, 3), pc(delta_net, 3))),
  "\\bottomrule", "\\end{tabular}"), "attribution.tex")
ro <- rank_overlap %>% group_by(comparison) %>% summarise(months = n(), first = min(formation), last = max(formation),
  rank_corr = mean(rank_corr, na.rm = TRUE), winner_overlap = mean(winner_overlap), loser_overlap = mean(loser_overlap)) %>%
  mutate(signal = labels[comparison]) %>% arrange(match(comparison, names(variants)))
out(ro, "rank_overlap_summary.csv")
save_tex(c("\\begin{tabular}{lrrrr}", "\\toprule", "Signal & Months & Mean Spearman & Winner overlap & Loser overlap \\\\", "\\midrule",
  with(ro, sprintf("%s & %d & %s & %s\\%% & %s\\%% \\\\", signal, months, f(rank_corr, 3), pc(winner_overlap, 1), pc(loser_overlap, 1))),
  "\\bottomrule", "\\end{tabular}"), "rank_overlap.tex")

# -----------------------------------------------------------------------------
# 4. Figure: cumulative net returns (each portfolio from its own first month)
# -----------------------------------------------------------------------------
cum_one <- function(df, lab) {
  df <- df %>% filter(is.finite(net)); if (!nrow(df)) return(NULL)
  d0 <- months[match(df$month[1], months) - 1L]
  tibble(signal = lab, month = as.Date(paste0(c(d0, df$month), "-01")), cum = c(0, cumprod(1 + df$net) - 1))
}
cum <- bind_rows(cum_one(standalone, "Vanilla"), bind_rows(lapply(names(variants), function(nme) cum_one(books[[nme]]$variant, labels[[nme]]))))
cum$signal <- factor(cum$signal, levels = unname(labels))
p <- ggplot(cum, aes(month, 100 * cum, colour = signal, linetype = signal == "Vanilla")) + geom_line(linewidth = 0.7) +
  geom_hline(yintercept = 0, colour = "grey60") + scale_linetype_manual(values = c(`TRUE` = "solid", `FALSE` = "solid"), guide = "none") +
  scale_colour_manual(values = c("black", "#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628")) +
  labs(x = NULL, y = "Cumulative net return (%)", colour = NULL) + theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(CFG$out_dir, "figures", "cumulative.pdf"), p, width = 8, height = 4)
ggsave(file.path(CFG$out_dir, "figures", "cumulative.png"), p, width = 8, height = 4, dpi = 150)

# Same figure as pgfplots code for the LaTeX report
styles <- c("black,very thick", "red!80!black", "blue!70", "green!55!black", "violet", "orange", "brown")
yfrac <- function(d) as.integer(format(d, "%Y")) + (as.integer(format(d, "%m")) - 1) / 12
pl <- vapply(seq_along(levels(cum$signal)), function(k) { z <- cum[cum$signal == levels(cum$signal)[k], ]
  sprintf("\\addplot[%s] coordinates {%s};", styles[k], paste(sprintf("(%.3f,%.1f)", yfrac(z$month), 100 * z$cum), collapse = " ")) }, "")
writeLines(c("\\begin{tikzpicture}",
  "\\begin{axis}[width=\\linewidth,height=0.45\\linewidth,xmin=2019.8,xmax=2026.4,xtick={2020,2021,2022,2023,2024,2025,2026},",
  "  xticklabel style={/pgf/number format/1000 sep={}},ylabel={Cumulative net return (\\%)},tick label style={font=\\scriptsize},label style={font=\\scriptsize},",
  "  legend style={font=\\scriptsize,draw=none,at={(0.5,-0.12)},anchor=north,legend columns=7},grid=major,grid style={gray!20}]",
  pl, "\\addplot[gray!60,thin,forget plot] coordinates {(2019.8,0) (2026.4,0)};",
  sprintf("\\legend{%s}", paste(levels(cum$signal), collapse = ",")), "\\end{axis}", "\\end{tikzpicture}"),
  file.path(CFG$out_dir, "figures", "cumulative.tex"))

saveRDS(list(standalone = standalone, books = books, labels = labels, raw = raw, variants = variants),
        file.path(CFG$out_dir, "compare", "books.rds"))
cat("30_compare.R done\n")
