# MFIT 5008 Group Project — Momentum in Hong Kong Stock Futures

All empirical results in the report are produced by the R code in `code/` from the data placed in `data/`. The public code-only release does not include raw inputs or generated results.

## How to run

Before running, obtain all three input files listed in `data/README.md` and place them in `data/`. Exact replication requires the original course-supplied futures dataset and matching factor/market-return data vintages.

1. Open RStudio and open `code/run_all.R`.
2. Click **Source**. Alternatively, run from a terminal in this folder: `Rscript code/run_all.R`.

Missing packages are installed automatically. The code uses dplyr, tidyr, readr, ggplot2, sandwich and EMD.

The first run takes about 15–30 minutes, mostly for the EMD step. The EMD signal is then cached in `signals/emd_J6.rds`, so later runs take a few minutes. Set `emd_recompute = TRUE` in `code/00_config.R` to rebuild it.

## Folder layout

| Folder | Contents |
|---|---|
| `data/` | Raw inputs: `stock_futures_all.csv` (given), `hk_market_return.csv` (Hong Kong market daily return), `Asia_Pacific_ex_Japan_5_Factors_Daily.csv` (Kenneth French data library) |
| `code/` | All code (see below) |
| `data_clean/` | Cleaned data written by `01_clean_data.R` (`panel.rds` plus CSV copies) |
| `signals/` | Ranking signals of every strategy |
| `Rmd/` | `MFIT5008_Project_Code_and_Results.Rmd` (course template) (the generated HTML is not distributed): every script with its printed output, tables and figures |
| `output/` | Results: `tables/` (LaTeX tables used in the report), `figures/` (pgfplots `.tex` figures used in the report, plus PDF/PNG versions), and CSV results by section |

## Code

| Script | Report section | What it does |
|---|---|---|
| `00_config.R` | — | Paths and every parameter in one place |
| `01_clean_data.R` | 2 | Common data step for all strategies: CAP. ADJ. exclusion, front contract chosen at the previous close, same-contract daily returns, 70% monthly coverage, quote episodes and CSV-only liquidation, May 2026 excluded |
| `02_data_summary.R` | 2 | Sample construction table, descriptive statistics, variance-ratio tests |
| `03_engine.R` | 3–6 | Portfolio engines, HAC tests, rank IC and decile helpers |
| `10_replication_jt.R` | 3 | Jegadeesh–Titman (1993) replication on the full sample: 16 J/K strategies, deciles and market model, robustness, event time |
| `20_signal_emd.R` | 4.2 | EMD momentum signal |
| `21_signal_residual.R` | 4.3 | Residual momentum signals (HK market, APAC FF3, APAC FF5) |
| `22_signal_va.R` | 4.4 | Volatility-adjusted momentum signal |
| `23_signal_quality.R` | 4.5 | Quality momentum (information discreteness) signal |
| `30_compare.R` | 5–6 | J=6/K=6 full-sample performance, rank IC, deciles, paired HAC tests with Holm adjustment, long/short attribution |
| `31_diagnostics.R` | 6 | Annual IC and attribution, VA point-horizon IC, conditional ID groups, market-beta attribution 2024–25 |
| `run_all.R` | — | Runs everything in order |

## Design summary

- **Sample.** Daily settlement prices from 4 January 2019 to 29 May 2026. May 2026 is incomplete, so every evaluation ends in April 2026. There is no train/validation/test split.
- **Section 3 (replication).** This section follows the original paper:
  - deciles are formed as ⌈10·rank/N⌉, with at least 20 names;
  - returns are gross;
  - a held name with no return that month is dropped from that month's average.
- **Sections 4–6 (variants).** All signals use J=6 and K=6. The portfolio rules are:
  - each tail holds ⌊N/10⌋ names, with at least 10 names in total;
  - weights are netted across the K overlapping cohorts;
  - positions in a future whose quotes stop are liquidated at the last quote;
  - costs are 50 bp per unit of one-way turnover.

  Each variant is compared with a matched vanilla portfolio. The matched vanilla ranks the same eligible names and is evaluated on the same months.
- **EMD.** The R package `EMD` and Python's `PyEMD` use different sifting defaults. EMD scores, and therefore the EMD results, differ slightly from a PyEMD run. All other results match the group's earlier Python notebooks.
