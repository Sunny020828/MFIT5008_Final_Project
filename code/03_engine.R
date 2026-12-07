# =============================================================================
# 03_engine.R - portfolio engines and statistics shared by every strategy
#
# Signal interface: a matrix with the same dimnames as panel$signal
# (rows = months "YYYY-MM", columns = underlyings). Row t uses only information
# available at the end of month t; the cohort formed on row t is first held in
# month t + 1. Higher score = winner.
#
# Two engines
#   run_jt()       Section 3, Jegadeesh-Titman (1993) conventions: deciles
#                  ceiling(10 rank / N) with N >= 20, gross returns, a held name
#                  without a return that month is dropped from the leg average.
#   run_backtest() Sections 4-6, implementation design shared by all variants:
#                  floor(N/10) names per tail (N >= 10), K overlapping cohorts,
#                  netted weights, CSV-only liquidation, 50 bp one-way cost, a
#                  month counts only if all K cohorts are active and every held
#                  position has a return.
# =============================================================================

# ---- helpers -----------------------------------------------------------------
month_index <- function(m) as.integer(substr(m, 1, 4)) * 12L + as.integer(substr(m, 6, 7))
month_end <- function(m) { d <- as.Date(paste0(m, "-01")); as.Date(format(d + 31, "%Y-%m-01")) - 1 }

# Past J-month compounded return (months t-J+1..t); all J months must be valid.
past_return <- function(monthly, J) {
  out <- monthly; out[] <- NA_real_
  lm <- log1p(monthly)
  for (t in seq_len(nrow(monthly))) if (t >= J) out[t, ] <- expm1(colSums(lm[(t - J + 1L):t, , drop = FALSE]))
  out
}

# Rank order used by the implementation engine: ascending score, ties broken by
# product code (the same as a stable sort of alphabetically ordered codes).
tail_order <- function(s, ids) { ok <- which(is.finite(s)); ok[order(s[ok], ids[ok], method = "radix")] }

# ---- Section 3: Jegadeesh-Titman engine --------------------------------------
assign_decile <- function(x, min_names = CFG$jt_min_names) {
  out <- rep(NA_integer_, length(x)); ok <- is.finite(x); n <- sum(ok)
  if (n < min_names) return(out)
  d <- as.integer(ceiling(rank(x[ok], ties.method = "first") * 10 / n)); d[d > 10L] <- 10L
  out[ok] <- d
  out
}
decile_matrix <- function(signal, min_names = CFG$jt_min_names) {
  D <- matrix(NA_integer_, nrow(signal), ncol(signal), dimnames = dimnames(signal))
  for (i in seq_len(nrow(signal))) D[i, ] <- assign_decile(signal[i, ], min_names)
  D
}

# ret: holding returns; ret_first replaces ret in the first holding month (Panel B).
# A name is held by a cohort only while it stays in the quote episode in which the
# cohort was formed (P$start_episode / P$formation_episode).
run_jt <- function(signal, K, P, ret = P$holding, ret_first = ret, min_names = CFG$jt_min_names) {
  stopifnot(identical(dimnames(signal), dimnames(ret)))
  dec <- decile_matrix(signal, min_names)
  nm <- nrow(ret); nc <- ncol(ret)
  has_dec <- rowSums(!is.na(dec)) > 0
  Pm <- matrix(NA_real_, nm, 10, dimnames = list(rownames(ret), paste0("P", 1:10)))
  n_coh <- integer(nm); turnover <- rep(NA_real_, nm)
  w_prev <- rep(0, nc); r_prev <- rep(0, nc)
  for (h in seq_len(nm)) {
    forms <- h - seq_len(K); forms <- forms[forms >= 1]; forms <- forms[has_dec[forms]]
    if (!length(forms)) next
    acc <- matrix(NA_real_, length(forms), 10); w <- rep(0, nc)
    for (a in seq_along(forms)) {
      f <- forms[a]
      rv <- if (h - f == 1L) ret_first[h, ] else ret[h, ]
      rv[P$start_episode[h, ] != P$formation_episode[f, ]] <- NA_real_
      df <- dec[f, ]
      for (d in 1:10) { x <- rv[which(df == d)]; x <- x[is.finite(x)]; if (length(x)) acc[a, d] <- mean(x) }
      win <- which(df == 10L & is.finite(rv)); los <- which(df == 1L & is.finite(rv))
      if (length(win)) w[win] <- w[win] + 1 / length(forms) / length(win)
      if (length(los)) w[los] <- w[los] - 1 / length(forms) / length(los)
    }
    Pm[h, ] <- suppressWarnings(colMeans(acc, na.rm = TRUE))
    n_coh[h] <- length(forms)
    turnover[h] <- sum(abs(w - w_prev * (1 + ifelse(is.finite(r_prev), r_prev, 0))))
    w_prev <- w; r_prev <- ret[h, ]
  }
  Pm[!is.finite(Pm)] <- NA_real_
  out <- bind_cols(tibble(month = rownames(ret), n_cohorts = n_coh, turnover = turnover), as_tibble(Pm))
  out$WL <- out$P10 - out$P1
  out$full <- out$n_cohorts == K & is.finite(out$WL)
  attr(out, "deciles") <- dec
  out
}

# Newey-West t-statistic of a mean (sandwich package), used in Section 3
nw_t <- function(x, lag) {
  x <- x[is.finite(x)]
  if (length(x) < lag + 5) return(NA_real_)
  fit <- lm(x ~ 1)
  V <- sandwich::NeweyWest(fit, lag = lag, prewhite = FALSE, adjust = FALSE)
  unname(coef(fit)[1] / sqrt(V[1, 1]))
}
perf_stats <- function(r, lag = 0L, turnover = NULL) {
  ok <- is.finite(r); r <- r[ok]; n <- length(r)
  if (n < 6) return(tibble(n = n))
  m <- mean(r); s <- sd(r); cum <- cumprod(1 + r)
  tibble(n = n, mean = m, sd = s, t = m / (s / sqrt(n)), t_nw = nw_t(r, max(lag, 1L)),
         sharpe_ann = sqrt(12) * m / s, max_drawdown = min(cum / cummax(cum) - 1), hit_rate = mean(r > 0),
         avg_turnover = if (is.null(turnover)) NA_real_ else mean(turnover[ok], na.rm = TRUE))
}
jt_summary <- function(book, K, cost_bps = 0, keep = rep(TRUE, nrow(book))) {
  b <- book[book$full & keep, ]
  net <- b$WL - cost_bps / 1e4 * b$turnover
  s <- perf_stats(net, K - 1L, b$turnover)
  s$P1 <- mean(b$P1, na.rm = TRUE); s$P10 <- mean(b$P10, na.rm = TRUE)
  s$start <- if (nrow(b)) min(b$month) else NA_character_
  s$end <- if (nrow(b)) max(b$month) else NA_character_
  s
}

# ---- Sections 4-6: implementation engine --------------------------------------
# Returns one row per month (gross, net, legs, cost, turnover, ...) and, as an
# attribute, the matrix of netted portfolio weights.
run_backtest <- function(score, K, P, cost = CFG$one_way_cost, borrow = CFG$borrow_cost) {
  stopifnot(identical(dimnames(score), dimnames(P$holding)))
  score[!P$formation_available] <- NA_real_
  ids <- colnames(score); nm <- nrow(score); nc <- ncol(score)
  winners <- losers <- vector("list", nm)
  for (i in seq_len(nm)) {
    o <- tail_order(score[i, ], ids); N <- length(o); n <- N %/% 10L
    if (N >= CFG$min_universe && n > 0) { losers[[i]] <- o[seq_len(n)]; winners[[i]] <- o[(N - n + 1L):N] }
  }
  has <- !vapply(winners, is.null, logical(1))
  Wmat <- matrix(0, nm, nc, dimnames = dimnames(score))
  prev <- rep(0, nc); prior <- rep(0, nc)
  rec <- vector("list", nm)
  last <- nm
  for (m in seq_len(nm)) {
    r <- P$holding[m, ]
    act <- m - seq_len(K); act <- act[act >= 1]; act <- act[has[act]]
    w <- rep(0, nc)
    for (f in act) {
      live <- P$can_hold[m, ] & P$start_episode[m, ] == P$formation_episode[f, ]
      wi <- winners[[f]][live[winners[[f]]]]; li <- losers[[f]][live[losers[[f]]]]
      w[wi] <- w[wi] + 1 / length(act) / length(winners[[f]])
      w[li] <- w[li] - 1 / length(act) / length(losers[[f]])
    }
    held <- abs(w) > 1e-12
    missing <- sum(is.na(r[held]))
    ok <- length(act) == K && missing == 0 && !(CFG$drop_last_month && m == last)
    long  <- if (ok) sum(pmax(w, 0)[held] * r[held]) else NA_real_
    short <- if (ok) sum(pmin(w, 0)[held] * r[held]) else NA_real_
    turnover <- sum(abs(w - prev * (1 + ifelse(is.na(prior), 0, prior))))
    closing <- which(held & P$exit_month[m, ] & !is.na(r))
    unresolved <- which(held & P$exit_month[m, ] & is.na(r))
    close_to <- sum(abs(w[closing] * (1 + r[closing])))
    turnover <- turnover + close_to
    c_m <- cost * turnover; b_m <- borrow * (-sum(pmin(w, 0)))
    rec[[m]] <- tibble(month = rownames(score)[m], gross = long + short, net = long + short - c_m - b_m,
                       long = long, short = short, cost = c_m, borrow = b_m, turnover = turnover,
                       cohorts = length(act), n_missing = missing, n_liquidations = length(closing),
                       liquidated = paste(ids[closing], collapse = ";"), unresolved = paste(ids[unresolved], collapse = ";"),
                       missing_assets = paste(ids[held & is.na(r)], collapse = ";"))
    Wmat[m, ] <- w
    prev <- w; prior <- r; prev[c(closing, unresolved)] <- 0
  }
  out <- bind_rows(rec)
  attr(out, "weights") <- Wmat
  out
}

# Calendar-aware Bartlett HAC test of a mean: months missing inside the span
# contribute a zero score (not a zero return); finite-sample scaling n/(n-1).
hac_test <- function(x, month, lag) {
  ok <- is.finite(x); x <- x[ok]; month <- month[ok]; n <- length(x)
  if (n < CFG$min_paired_months) return(c(t = NA_real_, p = NA_real_))
  mi <- month_index(month); z <- numeric(max(mi) - min(mi) + 1L); z[mi - min(mi) + 1L] <- x - mean(x)
  TT <- length(z); L <- min(lag, TT - 1L); v <- sum(z^2)
  if (L >= 1) for (l in 1:L) v <- v + 2 * (1 - l / (L + 1)) * sum(z[(l + 1):TT] * z[1:(TT - l)])
  se <- sqrt(max(v, 0) * n / (n - 1)) / n
  t <- if (se > 0) mean(x) / se else NA_real_
  c(t = t, p = 2 * pnorm(-abs(t)))
}
metrics <- function(x, month, K = CFG$K) {
  ok <- is.finite(x); x <- x[ok]; month <- month[ok]; s <- sd(x); h <- hac_test(x, month, K - 1L)
  tibble(n = length(x), mean_net = mean(x), annual_vol = s * sqrt(12),
         sharpe = if (isTRUE(s > 0)) sqrt(12) * mean(x) / s else NA_real_, hac_t = h[["t"]], hac_p = h[["p"]])
}
full_metrics <- function(x, month, K = CFG$K) {
  ok <- is.finite(x); x <- x[ok]; month <- month[ok]
  wealth <- cumprod(1 + x); path <- c(1, wealth)
  bind_cols(metrics(x, month, K),
            tibble(annual_return = 12 * mean(x), mdd = min(path / cummax(path) - 1),
                   cumulative_return = if (length(x)) wealth[length(wealth)] - 1 else NA_real_,
                   first_month = if (length(x)) min(month) else NA_character_,
                   last_month = if (length(x)) max(month) else NA_character_))
}

# ---- one-month ranking diagnostics -------------------------------------------
# np.array_split: n items into k nearly equal consecutive groups (larger first)
split_even <- function(x, k) {
  n <- length(x); q <- n %/% k; r <- n %% k
  sizes <- c(rep(q + 1L, r), rep(q, k - r)); ends <- cumsum(sizes)
  lapply(seq_len(k), function(i) if (sizes[i]) x[(ends[i] - sizes[i] + 1L):ends[i]] else x[0])
}
# Ten groups whose extreme groups are exactly the traded tails floor(N/10);
# the middle names are split evenly into eight groups.
ten_groups <- function(o) { N <- length(o); n <- N %/% 10L; c(list(o[seq_len(n)]), split_even(o[seq_len(N - 2L * n) + n], 8L), list(o[(N - n + 1L):N])) }
spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(rank(x[ok]), rank(y[ok]))
}
mean_strict <- function(x) if (length(x) && all(is.finite(x))) mean(x) else NA_real_
