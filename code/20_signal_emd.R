# =============================================================================
# 20_signal_emd.R - Section 4.2: EMD momentum signal
#
# At each formation month-end t and for every underlying:
#   1. build a synthetic log-price path from daily front-contract returns
#      (missing daily returns count as zero increments, for the signal only),
#   2. take the trailing 18-month window ending at t (data up to t only),
#   3. decompose it with empirical mode decomposition (EMD::emd) and keep the
#      residue (trend), dropping the intrinsic mode functions,
#   4. signal = exp(residue[t] - residue[end of month t-J]) - 1.
# Requires >= 200 daily returns, 70% window coverage and a valid raw J-month
# return. The slow step is cached in signals/emd_J6.rds.
# Note: the R package EMD and Python's PyEMD use different sifting/stopping
# defaults, so EMD scores are close but not identical to a PyEMD run.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
suppressPackageStartupMessages(library(EMD))
cat("\n================ 20_signal_emd.R ================\n")

P <- load_panel(); J <- CFG$J
raw <- past_return(P$signal, J)
daily <- P$daily; months <- P$months; ids <- P$ids
log_level <- apply(log1p(replace(daily, is.na(daily), 0)), 2, cumsum)

emd_residue <- function(x) {
  if (!all(is.finite(x)) || diff(range(x)) < 1e-12) return(x)
  fit <- EMD::emd(xt = x, tt = seq_along(x), tol = sd(x) * 0.1^2, max.sift = CFG$emd_max_sift,
                  stoprule = CFG$emd_stoprule, boundary = CFG$emd_boundary, max.imf = CFG$emd_max_imf)
  if (is.null(fit$residue) || length(fit$residue) != length(x)) return(x)
  as.numeric(fit$residue)
}

cache <- file.path(CFG$signal_dir, sprintf("emd_J%d.rds", J))
cache_ok <- file.exists(cache) && identical(dimnames(readRDS(cache)), dimnames(raw))
if (CFG$emd_recompute || !cache_ok) {
  W <- CFG$emd_window_months
  emd <- raw; emd[] <- NA_real_
  n_cores <- if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores() - 1L)
  t0 <- Sys.time()
  for (i in seq_along(months)) {
    if (i - 1L < W || i - 1L < J) next                       # same warm-up as the Python notebook
    rows <- P$month_first[i - W + 1L]:P$month_last[i]
    k0 <- match(P$month_last[i - J], rows)
    cover <- colMeans(!is.na(daily[rows, , drop = FALSE]))
    nobs <- colSums(!is.na(daily[rows, , drop = FALSE]))
    elig <- ids[cover >= CFG$emd_min_coverage & nobs >= CFG$emd_min_obs & is.finite(raw[i, ])]
    res <- parallel::mclapply(elig, function(id) {
      r <- tryCatch(emd_residue(log_level[rows, id]), error = function(e) NULL)
      if (is.null(r)) NA_real_ else expm1(r[length(r)] - r[k0])
    }, mc.cores = n_cores)
    if (length(elig)) emd[i, elig] <- as.numeric(unlist(res))
    if (i %% 6 == 0) cat("EMD formation month", months[i], "| elapsed", format(round(Sys.time() - t0, 1)), "\n")
  }
  saveRDS(emd, cache)
}
emd <- readRDS(cache)
write_csv(bind_cols(tibble(month = months), as_tibble(emd)), file.path(CFG$signal_dir, sprintf("emd_J%d.csv", J)), na = "")
cat(sprintf("Raw J=%d signals: %d | EMD signals: %d\n", J, sum(is.finite(raw)), sum(is.finite(emd))))

# Illustration: one product, one window, raw log price vs EMD residue
ex_id <- if ("TCH" %in% ids) "TCH" else ids[1]
i_ex <- max(which(rowSums(is.finite(emd)) > 0))
rows <- P$month_first[i_ex - CFG$emd_window_months + 1L]:P$month_last[i_ex]
x <- log_level[rows, ex_id]
ill <- tibble(date = as.Date(rownames(daily)[rows]), `Log price level` = x - x[1], `EMD residue (trend)` = emd_residue(x) - x[1]) %>%
  pivot_longer(-date, names_to = "series", values_to = "value")
p_ill <- ggplot(ill, aes(date, value, colour = series)) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c("#d95f02", "#9e9e9e")) +
  labs(x = NULL, y = "Log level (start = 0)", colour = NULL, title = sprintf("EMD on one formation window: %s, ending %s", ex_id, months[i_ex])) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(CFG$out_dir, "figures", "emd_illustration.png"), p_ill, width = 7, height = 3.8, dpi = 200)
cat("20_signal_emd.R done\n")
