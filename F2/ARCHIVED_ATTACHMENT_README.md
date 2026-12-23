# F.2 PPML reproducibility attachment

Historical attachment filename: `F2_PPML_Reproducibility.zip`. This is the earlier submission attachment name; the current repository entry point is the [root README](../README.md).

These instructions document the earlier attachment accompanying the revised manuscript. It reuses archived outputs and scripts; no model, cluster inference or simulation was rerun to assemble it. It contains no original Weibo observations, post/user ID lists, private prepared analysis shards or large intermediate arrays. It is separate from the historical GitHub revision 451c7bfa8bf52e52a2e78cc2eb49f366365d183e, which retains the legacy identity-link results.

## Reference outputs and interpretation

Under `F2/aggregates/`:

- `r_zhuan_positive_standardized_curve.csv`: positive original-repost-count bins only. Each record's delay and age are retained, heat is set to the bin lower boundary, predictions are exponentiated before averaging, and all records in the 319,243,117-record h2 model sample receive equal weight. These are full-model-time standardized predictions, not averages over the actual heat values within each bin.
- `r_zhuan_zero_own_time.csv`: 15,034 actual zero-bin reposts from 11,012 originals, using each record's own delay and age with equal repost weights. Observed and fitted means are 1.770055; the original-post-clustered pointwise 95% interval is [0.766304,4.088578]. This separate own-time result must not be joined to the positive-bin standardized curve. Its in-sample calibration is not independent predictive validation.
- `table_F2_review.csv`: updated Table F2 and retained historical comparisons. Read `ppml_difference` and `ppml_simultaneous95_*` for the adopted estimates; `old_*` and `previous_ppml_*` columns are historical comparators. The original-repost-count low-to-middle difference is +1.488315 [1.420934,1.555695]; the higher-range contrast has insufficient support and is not extrapolated to k=20.
- `r_zhan_ppml_curve_unchanged.csv` and `r_zhan_ppml_effects_unchanged.csv`: unchanged original-like-count PPML results (315,992,251 reposts).
- The two reference plots correspond to the standardized curves and the separate own-time zero-bin result. `r_zhuan_zero_standardized_diagnostic_only.csv` uses a different population and is explicitly diagnostic, not the reliable actual-zero-bin estimate.

These outputs can be checked against Supplementary Figures S18-S19 and Tables F2, F4-F6. Aggregate CSVs alone cannot reproduce original-post cluster scores or re-estimate the clustered confidence intervals.

## Main PPML scripts and private inputs

`F2/code/previous_ppml/` retains the smooth-only comparison and the unchanged original-like-count model. `F2/code/zero_indicator_ppml/` contains the updated original-repost-count model with an added I(r_zhuan=0) term. Each directory contains:

- `model_basis.py`: the anchored natural-spline basis;
- `fit_ppml.py`: coefficient fitting;
- `cluster_worker.py`: one original-post score shard and prediction-average terms;
- `finalize_clusters.py`: original-post cluster covariance, standardized curves and interval contrasts.

Required software: Python, NumPy, SciPy and PyArrow; Matplotlib for archived plot/export code; DuckDB for archived zero-bin diagnostics. Input paths are configurable in the supplied main fitting copies, without changes to statistical operations.

Set `WEIBO_F2_DATA` to 128 prepared files, `000.parquet` through `127.parquet`, containing `oid` (original ID), `y` (current repost cumulative zhuan), `h` (r_zhan), `h2` (r_zhuan), `delay` and `age` (seconds). Whole original-post clusters must be assigned to a single shard and rows sorted by original ID within each shard. Prepared inputs must reproduce the archived eligibility screens; missing or invalid counts must not be filled with zero. The private files are not included.

`WEIBO_F2_LEGACY` optionally selects legacy aggregate support/initialization files; the default is the included `F2/legacy_input/`. Files named `reposts_vs_h2_curve.csv` under that legacy folder are historical identity-link inputs, including the invalid negative zero prediction. They are NOT the new PPML curve and must not be used as the adopted results.

Use a fresh working copy because executed scripts write outputs beside their code. For the zero-indicator model, the two stages are:

```powershell
$env:WEIBO_F2_DATA = 'X:\prepared_counts'
python F2/code/zero_indicator_ppml/fit_ppml.py
python F2/code/zero_indicator_ppml/finalize_clusters.py
```

The coefficient stage deliberately returns after saving its solution. The finalization stage then builds 128 original-post score shards and produces clustered inference and standardized curves. Do not start finalization without completed coefficients. Apply the same two-stage order under `previous_ppml` for the unchanged model and smooth-only comparison.

The full-time h2=0 point produced by main-model finalization is diagnostic; it is not `r_zhuan_zero_own_time.csv`.

## Archived own-time diagnostic and export provenance

`F2/code/zero_bin_diagnostics/` contains the original `audit.py`, `support.py`, and `finish.py`, plus the aggregate `zero_comparison.csv`. `finish.py` computes own-time means and clustered delta intervals using fitted coefficients and original-post score aggregates. These original helper scripts retain historical local paths and directory assumptions (including a `sensitivity` folder); map those paths to the corresponding prepared input and fitted-output locations before a full replay. No post-level arrays are distributed. The archived `export_review_archived.py` records how the reference review CSVs and plots were exported and similarly retains its historical BASE/AUDIT paths. It is supplied as provenance, not as a path-independent one-command pipeline.

The aggregate CSVs are retained byte-for-byte from archived results. The distributed script copies include documented input-path adaptations, and `code/previous_ppml/finalize_clusters.py` treats the historical `deliver.py` export as optional after inference outputs are complete. Its cluster aggregation and inference operations are unchanged. [CHECK_RESULTS.csv](../CHECK_RESULTS.csv) records the verification checks, including the F.2 value reconciliation and release adaptations; the current entry point is the [root README](../README.md). Original observations remain obtainable through the corresponding author's existing email-request process.
