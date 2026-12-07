# =============================================================================
# 23_signal_quality.R - Section 4.5: quality momentum (information continuity)
#
# Information discreteness (Da, Gurun and Warachka, 2014) over the same J
# calendar months as the raw momentum return:
#     ID = sign(PRET) * (share of negative days - share of positive days)
# Observed zero returns count in the denominator only. Lower ID = more
# continuous information.
# Selection: sort on raw momentum; within the top and bottom 2*floor(N/10)
# products keep the lowest-ID half. The selection is encoded as an ordinal
# score (losers first, middle in raw order, winners last) so the common engine
# trades exactly the selected tails.
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
source(file.path(PROJECT_ROOT, "code", "03_engine.R"))
cat("\n================ 23_signal_quality.R ================\n")

P <- load_panel(); J <- CFG$J
raw <- past_return(P$signal, J)
D <- P$daily; gm <- factor(P$ym, levels = P$months)
roll_J <- function(M) { out <- M; out[] <- NA_real_; for (t in seq_len(nrow(M))) if (t >= J) out[t, ] <- colSums(M[(t - J + 1L):t, , drop = FALSE]); out }
pos <- roll_J(rowsum((D > 0 & !is.na(D)) * 1, gm, reorder = TRUE))
neg <- roll_J(rowsum((D < 0 & !is.na(D)) * 1, gm, reorder = TRUE))
obs <- roll_J(P$month_obs)
p_pos <- pos / ifelse(obs > 0, obs, NA); p_neg <- neg / ifelse(obs > 0, obs, NA)
ID <- sign(raw) * (p_neg - p_pos)
ID[!(is.finite(raw) & obs > 0)] <- NA_real_
dimnames(ID) <- dimnames(raw)
stopifnot(all(abs(ID[is.finite(ID)]) <= 1))

# Ordinal score encoding the quality selection
ids <- colnames(raw)
quality <- raw; quality[] <- NA_real_
audit <- list()
for (i in seq_len(nrow(raw))) {
  ok <- which(is.finite(raw[i, ]) & is.finite(ID[i, ]))
  o <- ok[order(raw[i, ok], ids[ok], method = "radix")]          # ascending momentum
  N <- length(o); n <- N %/% 10L
  if (N < CFG$min_universe || n == 0) next
  lo <- o[seq_len(2L * n)]; hi <- o[(N - 2L * n + 1L):N]
  losers  <- lo[order(ID[i, lo], raw[i, lo], seq_along(lo))][seq_len(n)]     # lowest ID, then weakest return
  winners <- hi[order(ID[i, hi], -raw[i, hi], seq_along(hi))][seq_len(n)]    # lowest ID, then strongest return
  middle <- o[!o %in% c(losers, winners)]
  quality[i, c(losers, middle, winners)] <- seq_len(N) - 1
  audit[[length(audit) + 1L]] <- tibble(formation = P$months[i], commodity = ids[c(winners, losers)],
                                        side = rep(c("long", "short"), each = n), PRET = raw[i, c(winners, losers)],
                                        ID = ID[i, c(winners, losers)], n_universe = N, n_leg = n)
}
saveRDS(list(quality = quality, ID = ID), file.path(CFG$signal_dir, sprintf("quality_J%d.rds", J)))
write_csv(bind_cols(tibble(month = P$months), as_tibble(ID)), file.path(CFG$signal_dir, sprintf("quality_ID_J%d.csv", J)), na = "")
save_csv(bind_rows(audit), "variants", "quality_formation_selections.csv")
cat(sprintf("Quality score months: %d | ID valid: %d\n", sum(rowSums(is.finite(quality)) > 0), sum(is.finite(ID))))
cat("23_signal_quality.R done\n")
