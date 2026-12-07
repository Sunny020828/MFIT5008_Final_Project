# Required input data

Place these files here before running `Rscript code/run_all.R` from the repository root.

- `stock_futures_all.csv`: original course-supplied Hong Kong stock futures data. Obtain an authorized copy; redistribution rights have not been verified.
- `hk_market_return.csv`: Yahoo Finance-derived daily Hong Kong market returns; expected columns `Date` and `HK_MKT` (decimal returns). Confirm the original index and date range before rebuilding.
- `Asia_Pacific_ex_Japan_5_Factors_Daily.csv`: [Kenneth French Data Library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html#Developed), daily Asia Pacific ex Japan five factors. Use the original data vintage for exact replication.

Raw inputs and generated data/results are not included in this release.
