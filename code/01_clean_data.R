# =============================================================================
# 01_clean_data.R - THE SHARED DATA STEP (every strategy uses only its output)
#
# Turns data/stock_futures_all.csv into continuous front-contract returns and
# the monthly matrices used by every strategy in the report (Section 2).
#
# Rules
#   1. keep market == STOCK rows with a positive price and previous price
#   2. drop capital-adjusted products ("CAP. ADJ." in the product name)
#   3. at each close pick the nearest unexpired contract of every underlying;
#      on the next trading session earn that SAME contract's return
#      price / priceprev - 1 (no roll jumps, no look-ahead). Expiry is the
#      calendar month-end of the delivery month.
#   4. monthly return = compounded daily return, valid if returns are observed
#      on >= 70% of the month's trading days
#   5. quote episodes: an underlying's uninterrupted run of daily quotes. If the
#      next market session has no quote, open positions are closed at the last
#      quote (retrospective CSV-only liquidation). A later quote starts a new
#      episode; an old cohort can never re-open.
#   6. ranking requires a quote at the formation month-end close
#   7. May 2026 (incomplete month) is excluded from evaluation
#
# Output: data_clean/panel.rds and CSV copies of the main matrices
#   signal  : monthly return used for RANKING (rules 4, 6, 7)
#   holding : monthly return actually EARNED by a position opened at the start
#             of the month (rule 5: exit months use returns through the exit)
# =============================================================================

if (!exists("PROJECT_ROOT")) PROJECT_ROOT <- if (file.exists("data/stock_futures_all.csv")) getwd() else normalizePath("..")
source(file.path(PROJECT_ROOT, "code", "00_config.R"))
cat("\n================ 01_clean_data.R ================\n")

# -----------------------------------------------------------------------------
# 1. Load and screen
# -----------------------------------------------------------------------------
raw <- read_csv(CFG$data_file, col_types = cols(.default = col_character()), progress = FALSE)
names(raw) <- tolower(trimws(names(raw)))
stopifnot(all(c("date", "series", "commodity", "commodityname", "price", "priceprev") %in% names(raw)))
raw <- raw %>% mutate(
  date = as.Date(substr(trimws(date), 1, 10)),
  series = toupper(trimws(series)), commodity = toupper(trimws(commodity)),
  commodityname = trimws(commodityname),
  price = suppressWarnings(as.numeric(price)), priceprev = suppressWarnings(as.numeric(priceprev)))
flow <- list()
flow[["Raw contract-day rows"]] <- nrow(raw)

q0 <- raw %>% filter(toupper(market) == "STOCK")
is_adj <- function(x) grepl("CAP\\.?\\s*ADJ", x, ignore.case = TRUE)

# Quote presence (any positive price) defines quote episodes, independently of
# whether a return can be computed on that day.
quote_presence <- q0 %>%
  filter(!is_adj(commodityname), !is.na(price), price > 0,
         !is.na(date), !is.na(commodity), !is.na(series)) %>%
  distinct(date, commodity)

q <- q0 %>% filter(!is.na(date), !is.na(series), !is.na(commodity),
                   is.finite(price), is.finite(priceprev), price > 0, priceprev > 0)
if (any(is.na(q$commodityname) | q$commodityname == "")) stop("Missing commodityname: cannot classify products.")
flow[["Rows with a valid price and previous price"]] <- nrow(q)
flow[["Underlying codes before screening"]] <- n_distinct(q$commodity)

adj <- is_adj(q$commodityname)
excluded <- q[adj, ] %>% group_by(commodity, commodityname) %>%
  summarise(removed_rows = n(), first_date = min(date), last_date = max(date), n_series = n_distinct(series)) %>%
  ungroup()
save_csv(excluded, "data", "excluded_capital_adjusted_contracts.csv")
flow[["Capital-adjusted codes dropped"]] <- n_distinct(q$commodity[adj])
flow[["Capital-adjusted quotes dropped"]] <- sum(adj)
q <- q[!adj, ]
flow[["Underlyings kept (single stocks + ETF futures)"]] <- n_distinct(q$commodity)
flow[["  of which ETF futures"]] <- sum(unique(q$commodity) %in% CFG$etf_codes)
if (anyDuplicated(q[c("date", "series")])) stop("Duplicate (date, series) rows: resolve the source aggregation first.")
q$ret <- q$price / q$priceprev - 1

# -----------------------------------------------------------------------------
# 2. Contract expiry and the ex-ante front contract
# -----------------------------------------------------------------------------
# Series = commodity + month letter + year digit(s), e.g. BOCM9 = BOC June 2019.
# A one-digit year is anchored on the first date the contract is quoted.
month_codes <- setNames(1:12, strsplit("FGHJKMNQUVXZ", "")[[1]])
month_end_date <- function(y, m) as.Date(sprintf("%04d-%02d-01", ifelse(m == 12, y + 1, y), ifelse(m == 12, 1, m + 1))) - 1
parse_expiry <- function(series, commodity, first_seen) {
  if (!startsWith(series, commodity)) return(NA_real_)
  suffix <- substr(series, nchar(commodity) + 1L, nchar(series))
  m <- regmatches(suffix, regexec("^([FGHJKMNQUVXZ])([0-9]{1,2})$", suffix))[[1]]
  if (length(m) == 0) return(NA_real_)
  em <- month_codes[[m[2]]]; code <- m[3]
  if (nchar(code) == 2) {
    yy <- as.integer(code); yy <- if (yy < 80) 2000L + yy else 1900L + yy
  } else {
    years <- (2000:2049)[(2000:2049) %% 10 == as.integer(code)]
    fy <- as.integer(format(first_seen, "%Y")); fm <- as.integer(format(first_seen, "%m"))
    gap <- (years - fy) * 12L + em - fm
    yy <- years[order(ifelse(gap >= -1 & gap <= 24, 0L, 1L), abs(gap))[1]]
  }
  as.numeric(month_end_date(yy, em))
}
contracts <- q %>% group_by(series, commodity) %>% summarise(first_seen = min(date)) %>% ungroup()
contracts$expiry <- as.Date(mapply(parse_expiry, contracts$series, contracts$commodity, contracts$first_seen),
                            origin = "1970-01-01")
save_csv(contracts %>% filter(is.na(expiry)), "data", "unparsed_contracts.csv")
flow[["Contracts with an unparsed expiry code (dropped)"]] <- sum(is.na(contracts$expiry))

q <- q %>% left_join(select(contracts, series, commodity, expiry), by = c("series", "commodity"))
days <- sort(unique(q$date))                       # market trading sessions
valid <- q %>% filter(!is.na(expiry), expiry >= date)
valid <- valid[order(valid$commodity, valid$date, valid$expiry, valid$series, method = "radix"), ]

# At the close of day d pick the nearest unexpired contract; hold it on the next
# market session d+1 only if the underlying is quoted again on d+1.
chosen <- valid[!duplicated(valid[c("commodity", "date")]), c("commodity", "date", "series", "expiry")]
chosen <- chosen %>% group_by(commodity) %>% mutate(next_session = lead(date)) %>% ungroup() %>%
  mutate(expected_next = days[match(date, days) + 1L]) %>%
  filter(!is.na(next_session), !is.na(expected_next), next_session == expected_next)
held <- chosen %>% transmute(commodity, date = next_session, series, expiry) %>%
  left_join(select(valid, commodity, date, series, price, priceprev, ret), by = c("commodity", "date", "series"))
held <- held[order(held$commodity, held$date, method = "radix"), ]
held <- held %>% group_by(commodity) %>% mutate(roll_event = series != lag(series)) %>% ungroup()
flow[["Front-contract daily observations"]] <- nrow(held)
flow[["  with no quote for the held contract (left missing)"]] <- sum(is.na(held$ret))
flow[["  contract changes (rolls)"]] <- sum(held$roll_event, na.rm = TRUE)

# -----------------------------------------------------------------------------
# 3. Daily and monthly matrices
# -----------------------------------------------------------------------------
ids <- sort(unique(q$commodity), method = "radix")
nd <- length(days); nc <- length(ids)
daily <- matrix(NA_real_, nd, nc, dimnames = list(as.character(days), ids))
daily[cbind(match(held$date, days), match(held$commodity, ids))] <- held$ret

ym <- format(days, "%Y-%m")
months <- sort(unique(ym)); nm <- length(months)
gm <- factor(ym, levels = months)
month_days <- as.numeric(table(gm))
month_first <- match(months, ym)
month_last  <- nd + 1L - match(months, rev(ym))

month_obs <- rowsum((!is.na(daily)) * 1, gm, reorder = TRUE)            # observed returns per month
lsum <- rowsum(log1p(replace(daily, is.na(daily), 0)), gm, reorder = TRUE)
monthly_all <- expm1(lsum)
monthly_all[month_obs == 0] <- NA_real_
monthly_all[month_obs / month_days < CFG$min_month_coverage] <- NA_real_
dimnames(monthly_all) <- dimnames(month_obs) <- list(months, ids)
if (CFG$drop_last_month) monthly_all[nm, ] <- NA_real_

# -----------------------------------------------------------------------------
# 4. Quote episodes and CSV-only liquidation
# -----------------------------------------------------------------------------
quote_available <- matrix(FALSE, nd, nc, dimnames = dimnames(daily))
qp <- quote_presence %>% filter(commodity %in% ids, date %in% days)
quote_available[cbind(match(qp$date, days), match(qp$commodity, ids))] <- TRUE
prev_avail <- rbind(FALSE, quote_available[-nd, , drop = FALSE])
next_avail <- rbind(quote_available[-1, , drop = FALSE], TRUE)       # last sample day is censored, not an exit
episode <- apply(quote_available & !prev_avail, 2, cumsum) * quote_available
dimnames(episode) <- dimnames(daily)
exit_flag <- quote_available & !next_avail

formation_episode <- episode[month_last, , drop = FALSE]; rownames(formation_episode) <- months
formation_available <- formation_episode > 0
signal <- monthly_all
signal[!formation_available] <- NA_real_                            # rank only names quoted at the formation close
start_episode <- rbind(0, formation_episode[-nm, , drop = FALSE]); rownames(start_episode) <- months

holding <- matrix(NA_real_, nm, nc, dimnames = list(months, ids))
can_hold <- matrix(FALSE, nm, nc, dimnames = list(months, ids))
exit_month <- can_hold
for (m in 2:nm) {
  rows <- month_first[m]:month_last[m]
  ep0 <- start_episode[m, ]
  live <- ep0 > 0 & episode[rows[1], ] == ep0          # a cohort cannot start after a terminal quote
  can_hold[m, ] <- live
  same <- sweep(episode[rows, , drop = FALSE], 2, ep0, "==") & matrix(live, length(rows), nc, byrow = TRUE)
  obs <- daily[rows, , drop = FALSE]; obs[!same] <- NA_real_
  ends <- exit_flag[rows, , drop = FALSE] & same
  closing <- colSums(ends) > 0
  exit_month[m, ] <- closing
  nobs <- colSums(!is.na(obs))
  r <- expm1(colSums(log1p(replace(obs, is.na(obs), 0)))); r[nobs == 0] <- NA_real_
  normal_ok <- nobs >= CFG$min_month_coverage * length(rows)
  terminal_ok <- colSums(ends & !is.na(obs)) > 0
  keep <- live & ((!closing & normal_ok) | (closing & terminal_ok))
  holding[m, keep] <- r[keep]
}
if (CFG$drop_last_month) holding[nm, ] <- NA_real_

# Skip-a-week version of the holding return (JT Panel B): the first five trading
# days of the month are not earned.
day_rank <- ave(seq_len(nd), ym, FUN = seq_along)
holding_skip <- holding; holding_skip[] <- NA_real_
for (m in 2:nm) {
  rows <- month_first[m]:month_last[m]; rows <- rows[day_rank[rows] > CFG$skip_days]
  if (!length(rows)) next
  ep0 <- start_episode[m, ]; live <- can_hold[m, ]
  same <- sweep(episode[rows, , drop = FALSE], 2, ep0, "==") & matrix(live, length(rows), nc, byrow = TRUE)
  obs <- daily[rows, , drop = FALSE]; obs[!same] <- NA_real_
  ends <- exit_flag[rows, , drop = FALSE] & same
  closing <- colSums(ends) > 0
  nobs <- colSums(!is.na(obs))
  r <- expm1(colSums(log1p(replace(obs, is.na(obs), 0)))); r[nobs == 0] <- NA_real_
  keep <- live & ((!closing & nobs >= CFG$min_month_coverage * length(rows)) | (closing & colSums(ends & !is.na(obs)) > 0))
  holding_skip[m, keep] <- r[keep]
}
if (CFG$drop_last_month) holding_skip[nm, ] <- NA_real_

# Liquidation events (audit)
ev <- which(exit_flag, arr.ind = TRUE)
exit_events <- tibble(commodity = ids[ev[, 2]], last_quote_date = days[ev[, 1]],
                      first_missing_session = days[ev[, 1] + 1L], episode = episode[ev]) %>%
  left_join(held %>% select(commodity, last_quote_date = date, held_series = series, exit_price = price, exit_daily_return = ret),
            by = c("commodity", "last_quote_date")) %>% arrange(last_quote_date, commodity)
save_csv(exit_events, "data", "csv_liquidation_events.csv")
flow[["Quote interruptions (liquidation events)"]] <- nrow(exit_events)
flow[["Months in the data (Jan 2019 - May 2026)"]] <- nm
flow[["Valid name-month signal returns (through Apr 2026)"]] <- sum(is.finite(signal))
flow[["Valid name-month holding returns (through Apr 2026)"]] <- sum(is.finite(holding))

# Equal-weight futures market (all names with a holding return), monthly and daily
mkt_monthly <- rowMeans(holding, na.rm = TRUE); mkt_monthly[!is.finite(mkt_monthly)] <- NA_real_
mkt_daily <- rowMeans(daily, na.rm = TRUE); mkt_daily[!is.finite(mkt_daily)] <- NA_real_

# -----------------------------------------------------------------------------
# 5. Save
# -----------------------------------------------------------------------------
panel <- list(days = days, months = months, ids = ids, ym = ym,
              month_first = month_first, month_last = month_last, month_days = month_days,
              daily = daily, month_obs = month_obs, signal = signal, holding = holding,
              holding_skip = holding_skip, formation_available = formation_available,
              formation_episode = formation_episode, start_episode = start_episode,
              can_hold = can_hold, exit_month = exit_month,
              mkt_monthly = mkt_monthly, mkt_daily = mkt_daily,
              held = held %>% select(date, commodity, series, price, priceprev, ret, roll_event),
              flow = flow)
saveRDS(panel, file.path(CFG$clean_dir, "panel.rds"))

wide <- function(M) bind_cols(tibble(month = rownames(M)), as_tibble(M))
write_csv(wide(signal), file.path(CFG$clean_dir, "signal_monthly_returns.csv"), na = "")
write_csv(wide(holding), file.path(CFG$clean_dir, "holding_monthly_returns.csv"), na = "")
write_csv(held %>% transmute(date, commodity, series, ret, roll_event), file.path(CFG$clean_dir, "daily_selected_contracts.csv"), na = "")
write_csv(tibble(month = months, ew_market = mkt_monthly, n_names = rowSums(is.finite(holding))),
          file.path(CFG$clean_dir, "market_monthly.csv"), na = "")

table_flow <- tibble(step = names(flow), value = unlist(flow))
save_csv(table_flow, "data", "sample_construction.csv")
print(table_flow, n = Inf)
cat("01_clean_data.R done:", nc, "underlyings,", nm, "months, data through", format(max(days)), "\n")
