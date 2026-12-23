# Recovered E.5.3 adjusted regressions

All ten files from the author-supplied `SIR_neighborhood_results.zip` are preserved byte-for-byte. The ZIP is the archived experiment, not a new run. Its `archived_simulate.py` matches the included reconstructed Figure 9 update file exactly. `source_trials.csv` contains 37,800 paired synthetic source records, not Weibo users, posts or identifiers. Each record stores all three condition outcomes in separate columns.

## Rows cited in E.5.3

Read the **complete 72-row** `occupancy_slopes.csv`. Filter `neighborhood=occupied_neighbors`, `controls=same_run`, then the outcome below. CSV line numbers count the header as line 1. The adjacent `E5_3_slope_row_map.csv` is a lookup index, not a new fit.

| CSV line | beta_R | Outcome | Change per 10 percentage points [95% CI] | Cited in E.5.3 |
|---:|---:|---|---|---|
| 11 | .15 | shared_minus_independent | +2.14 [-3.26, 7.53] | No; interval crosses zero |
| 12 | .15 | frozen_minus_independent | -8.89 [-12.56, -5.22] | Yes |
| 35 | .30 | shared_minus_independent | -6.41 [-16.95, 4.13] | No; interval crosses zero |
| 36 | .30 | frozen_minus_independent | -22.13 [-29.98, -14.27] | Yes |
| 59 | .50 | shared_minus_independent | -18.52 [-26.89, -10.15] | Yes |
| 60 | .50 | frozen_minus_independent | -25.78 [-32.31, -19.25] | Yes |

## Executed-method provenance, read from analyze.py

The occupancy covariate is `10 * occupied_neighbors / degree`, so the coefficient is in nodes per source per 10 percentage points. The other regressors are seed degree, Manhattan distance to the original seed, and distance to the nearest other repost seed. For `same_run`, both outcome and regressors are demeaned within `21 * replicate + beta_O_index`, separately for each beta_R. Inference clusters scores over the whole simulation replicate (200 clusters), applies the finite-sample adjustment counting absorbed fixed effects, and uses a Student-t critical value with 199 degrees of freedom. These slope intervals are pointwise, not simultaneous. Individual neighbours' occupancy was not randomized.

The recovered `occupancy_bins.csv` and `parameter_sweep.csv` instead use 5,000 whole-replicate bootstrap draws, seed 909. Their means match the retained legacy all-occupancy paired means at all 126 beta/contrast combinations, while their interval algorithm differs from the normal intervals retained in Tables E7-E8. Those tables and their existing CSVs are unchanged. Likewise, the earlier `../occupancy_slope_summary.csv` is a different exploratory statistic and must not replace this adjusted table.

## Optional future replay from existing synthetic inputs

Use Python 3.12 with NumPy, SciPy and Matplotlib (recorded versions are in README_zh.md). In a working copy, enter this folder, create a fresh output directory and run:

```sh
mkdir rerun_output
python analyze.py --input source_trials.csv --output rerun_output --archived ../../figure9/mechanism_trials.csv
```

This re-analysis needs no private Weibo shards and no fresh network simulation. Running `run.py` would generate new simulation output and is unnecessary for analyzing the archived input. **Neither command was run during packaging.** The original README_zh.md is retained as historical run documentation.
