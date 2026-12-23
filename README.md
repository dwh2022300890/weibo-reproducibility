# Weibo analysis reproduction files

Companion files for *Nonlinear reposting benefit and attention competition on Weibo* and the Supplementary Materials. See FILE_LIST.csv for the complete inventory.

## Revised Figure 1 and Supplementary Figure S2

With Python 3.12 and Matplotlib installed, run from the package root:

```sh
python figure1/plot_figure1.py
```

The script reads positive_like_bins.csv and sample_summary.csv and writes S15_figure1_april_distribution.png at 600 dpi. The output retains its legacy filename and corresponds to Supplementary Figure S2 in the current manuscript. For a positive-like bin with count n and width w, the two panels show n / N_positive and n / (N_positive × w), respectively. The 14,716,932 positive-like reposts are the denominator for both panels. The 301,275,319 zero-like reposts are reported separately out of 315,992,251 reposts. No power-law fit is performed.

figure1/recalculate.py is the upstream calculation. Running it requires DuckDB, Matplotlib, 128 ordered April Parquet shards, and the Figure 2 model_plan.json and model_totals.csv. Those inputs are not included. The aggregate CSVs are sufficient for the standalone plotting command above.

## Other included analyses

- **Main Figure 2(a)**: density_cells.csv contains the aggregated positive-positive cells and reconciliation.csv records the full and plotted denominators. The reference PNG is included. plot_figure2a.py is the original upstream script and needs the ordered shards, a model plan, and the earlier reconciliation reference passed through its command-line arguments. Use a working copy when rerunning it.
- **Appendix B.5**: snapshot_match_coverage_by_last_capture_heat.csv reports the 1- and 6-hour snapshot match counts and rates by last-capture original-post like bin. These rates use all eligible reposts in each bin, including unmatched reposts. Appendix B.6 uses separately defined joint support for formal contrasts.
- **Appendix E.6**: sir_d6 contains the simulation and summary scripts, locked schedules, synthetic trial outputs and plots for fixed and increasing M. Use Python 3.12, NumPy and Matplotlib. To regenerate summaries from the included trial CSVs, work in a copy of sir_d6 and run summarize.py for fixed_rate and common_rate. The trial CSVs are simulated node counts. For a fresh simulation, see run.py --help and the locked schedules.
- **Legacy F.2 and retained F.3**: `empirical_f/03_repost_counts/` retains the earlier identity-link repost-count outputs byte-for-byte, including the invalid negative zero-bin prediction. They are historical comparisons, not the revised PPML release. `empirical_f/02_age24/` retains the F.3 age-coverage analysis. Use the new `F2/` files below for the adopted F.2 results. Upstream re-estimation still requires prepared private inputs.

This distribution contains selected reproduction materials. The raw Weibo observations, private prepared shards, the historical pre-reconstruction Figure 3(a) input ledger, and the original legacy-network program/run records are not distributed. The new April Figure 3(a) reconstruction and reconstructed Figure 9/E.5 workflows are described below; the reconstructed model must not be labelled as a verified recovery of the unavailable old program.

The historical release is retained at fixed repository revision `451c7bfa8bf52e52a2e78cc2eb49f366365d183e`. That revision does not contain the revised PPML results. This release includes the revised F.2 PPML outputs, reconstructed April activity summaries and reconstructed-model controls documented below. The underlying Weibo observations are not distributed and may be requested by emailing the corresponding author.

## Revised F.2: log-link PPML, separate zero-bin result

[F2/aggregates/](F2/aggregates/) contains the four primary reference CSVs named by current Supplementary F.2.3:

| File | Current figure/table and interpretation |
|---|---|
| `table_F2_review.csv` | Table F2. Use `ppml_difference` and `ppml_simultaneous95_*` for the adopted estimates; `old_*` and `previous_ppml_*` are historical comparisons. Original-repost-count low-to-middle difference: **+1.488315 [1.420934,1.555695]**, simultaneous 95% CI. The higher range lacks support. |
| `r_zhan_ppml_curve_unchanged.csv` | Figure S18 left / Table F4. Unchanged original-like-count PPML model, N=315,992,251. |
| `r_zhuan_positive_standardized_curve.csv` | Figure S18 right / Table F5. Positive bins only, from the zero-indicator PPML model, with equal-repost standardization over the full h2-model timing distribution, N=319,243,117. Heat is evaluated at each bin lower boundary. |
| `r_zhuan_zero_own_time.csv` | Figure S19 / Table F6. Actual zero-bin timing distribution, 15,034 reposts from 11,012 originals. Fitted mean **1.770055 [0.766304,4.088578]**, pointwise original-post-clustered 95% CI; observed mean uses the same records and weights. |

The own-time zero estimate must remain separate from the positive standardized curve. The `r_zhuan_zero_standardized_diagnostic_only.csv` file is a different population and is not the reliable actual-zero-bin estimate. The additional effects CSVs and archived plots support cross-checks. No bins beyond supported data are added. The zero-indicator calibration is in-sample, not independent predictive validation.

### What is and is not reproducible from the public files

The aggregate files verify reported means, intervals, sample counts, Tables F2/F4-F6 and Figures S18-S19. They do not reconstruct original-post cluster scores. Refitting coefficients or re-estimating clustered confidence intervals requires the **private prepared analysis shards**, not just the aggregate CSVs.

`F2/code/previous_ppml/` contains the retained smooth-only models, including the unchanged original-like-count PPML fit. `F2/code/zero_indicator_ppml/` contains the adopted original-repost-count model with I(r_zhuan=0). Each includes `model_basis.py`, `fit_ppml.py`, `cluster_worker.py`, and `finalize_clusters.py`. Dependencies are Python, NumPy, SciPy and PyArrow; Matplotlib for plotting and DuckDB for the archived zero-bin diagnostics.

For a full replay, set `WEIBO_F2_DATA` to 128 prepared files `000.parquet` through `127.parquet`, with `oid`, `y` (current repost zhuan), `h` (r_zhan), `h2` (r_zhuan), `delay` and `age` in seconds. A whole original-post cluster must lie within one shard; rows are sorted by original ID within each shard. Preparation must retain the archived eligibility rules, zeros and missing-value treatment. These identifier-bearing inputs are not included. `WEIBO_F2_LEGACY` optionally configures the included legacy support/initialization directory, defaulting to `F2/legacy_input/`.

In a fresh working copy with those private inputs:

```powershell
$env:WEIBO_F2_DATA = 'X:\prepared_counts'
python F2/code/zero_indicator_ppml/fit_ppml.py
python F2/code/zero_indicator_ppml/finalize_clusters.py
```

The first stage intentionally stops after coefficients. The second collects 128 original-post cluster-score shards and produces covariance, standardized means and contrasts. Apply the same two-stage order under `previous_ppml` for the unchanged model/comparison. The `previous_ppml` workflow is complete after the cluster summaries, curves and confidence intervals have been generated. A colocated `deliver.py`, when supplied, is used only for an optional historical export. If it is absent, finalization prints a completion message and ends normally; if it is present but fails, the error is propagated. This optional export is not required for the inference outputs.

Archived own-time diagnostics under `F2/code/zero_bin_diagnostics/` and `export_review_archived.py` retain historical local-path assumptions. They document the actual zero-bin calculation/export, but require path mapping plus private inputs and fitted/cluster outputs for a complete replay. `F2/ARCHIVED_ATTACHMENT_README.md` preserves the earlier attachment instructions; use this root README for repository-relative paths. Legacy files named `reposts_vs_h2_curve.csv` are never substitutes for the new positive/own-time outputs.

## Reconstructed April Figure 3(a) and activity reconciliation

`figure3a/figure3a_bins.csv` and `plot_fig3a.py` reproduce the new panel from aggregates alone (Matplotlib required):

```sh
python figure3a/plot_fig3a.py --directory figure3a
```

Reference PNG/PDF files are already included. This corresponds to main Figure 3(a), Supplementary C.1/Figure S5A and Tables C3-C4. The full denominator is 28,632,884 users; the 8192+ bin has only three users and is descriptive. Group thresholds are <4, 4-63 and >=64 distinct posts observed in the April capture window. User originality is original posts / distinct posts, averaged equally across users. The panels share activity definitions but not their user denominators. The common-support repost sample contains 14,482,490 users; the posting-count and group mismatch totals are zero.

`figure3a_audit.csv`, `group_reconciliation.csv`, `checks.json` and `reference/` aggregate references support these reconciliations. `recalculate_fig3a.py` is an upstream audit; `reference/prepare_groups.py` and `estimate_groups.py` are archived upstream sources. A full rerun needs the nonpublic full-post/activity input ledger, grouped outcome partitions and the referenced Appendix C/group tables, using the archived schemas; their old default local paths must be configured. No activity ledger, post rows or user identifiers are included. The audit is not a reconstruction of the unavailable historical panel-a sample. Rebuilding panel (a) does not alter the existing panel-(b) estimates.

## Reconstructed E.5: diffusion and activation controls

All entries below are **reconstructed-model** sources/results. They do not verify recovery of the unavailable original simulation program and do not validate a causal mechanism for Weibo likes. Simulation replicate numbers and seed/node positions in trial files refer only to the synthetic lattice, not to Weibo users/posts.

| Directory | Current location | Design / public inputs |
|---|---|---|
| `E5/figure9/` | Main Figure 9 / Figure S14 / Table E1 | Open 30x30 lattice; gamma=.10; beta_R=.15,.30,.50; beta_O=0:.05:1; M=3; 100 paired repeats; shared/separate pools; tau=0/10; step-40 readout. Baseline common-rate files with random M=1-5 are separate references. |
| `E5/equal_duration/` | Figure S15 / Table E2 | 100 paired repeats; synchronous read at 40, delayed at 50, both 40 repost updates. Includes per-readout synthetic trials, active-node summaries and new-minus-old paired effects. |
| `E5/neighborhood/` | E.5.3 / Figure S14A / Tables E7-E8 | M=3, tau=10, step 50, 200 paired repeats, same activated source positions across shared, independent and frozen-original conditions. The independent repost layer still contains competition among repost sources. |
| `E5/r0/` | E.5.1-E.5.2 / Tables E5-E6 | T=beta/(beta+gamma-beta*gamma), nonbacktracking radius 2.970984342293, formal 200,000 isolated-edge histories and 2,000 actual-code histories per checked beta. These are distinct checks, not smoke-test outputs. |

`E5/figure9/plot_figure9.py` reads the included aggregate and writes a plot beside it. Only its input/output paths were adapted. The simulation and summarization sources are included with existing synthetic trials; a working-copy invocation of `summarize.py` can reconstruct their summaries without private Weibo data. The supplied `pool_timing_verified.png` is the unchanged manuscript image.

Equal-duration replay uses `equal_duration.py` with three arguments: the Figure 9 source-result directory, the closeout directory containing `paired_async_minus_sync.csv`, and a precreated fresh output directory. Both public inputs are supplied as `E5/figure9` and `E5/equal_duration`. It uses the separate `simulate.py` copy that permits step-50 readout and active-node reporting. It preserves the original 40-step random arrays and then draws the extra 10 steps; expanding the initial arrays instead changes the pairing.

The neighborhood model/summary program is `neighborhood_simulation.py`; `run_zip.py` is the archived packaged-run wrapper. Two presentation/packaging issues were corrected in the distributed script copies: doubled backslashes in the standalone plot's beta labels, and a source-member filename-copy bug in the wrapper. RNG, model and summary operations are unchanged. Existing aggregate CSVs and PNG/PDF are supplied unchanged. The earlier long-form trial table is not distributed separately. The recovered `adjusted_regression/source_trials.csv` supplies 37,800 paired synthetic source records in wide form, with all three condition outcomes, for the adjusted regressions described below. The schemas and interval algorithms are documented separately. Pointwise replicate-level intervals are not simultaneous bands.

The E.5.3 adjusted within-realization regression source and full result table have been recovered from `SIR_neighborhood_results.zip` and are included under [E5/neighborhood/adjusted_regression/](E5/neighborhood/adjusted_regression/). All ten archived files, including `analyze.py`, `occupancy_slopes.csv`, `source_trials.csv` and `README_zh.md`, are preserved unchanged. The full CSV retains all 72 rows. The earlier `occupancy_slope_summary.csv` is a different exploratory statistic; both are retained with distinct labels.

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

The four rows marked Yes agree with the current Supplementary E.5.3 text. The other two comparison rows cross zero and remain in the full table and lookup index. See `E5/neighborhood/adjusted_regression/INTEGRATION_README.md` for the exact regression, input schema and optional replay from archived synthetic inputs. These are archived regression estimates. Recovered grouped/sweep intervals use whole-replicate bootstrap; existing Tables E7-E8 retain their original normal paired intervals and have not been replaced.

`E5/r0/calculate_verify.py` uses included reconstructed Figure 9 references; only their directory location was adapted. Formal archived CSVs are included. If independently rerunning later, the recorded settings are `--edge-trials 200000 --code-trials 2000 --seed 20261218`. The supplied validation tables contain the archived formal results. R0_NB is a fully susceptible early-branching approximation, not a finite-time diffusion size, curve turning point or Weibo heat threshold.

## File inventory, provenance and boundaries

`FILE_LIST.csv` lists paths, sizes and SHA256; `SOURCE_MAP.csv` records source hashes, distributed-file hashes and documented adaptations. `CHECK_RESULTS.csv` and `REPRODUCIBILITY_STATUS.csv` describe verification coverage and input availability. The historical distribution files other than README/inventory, all F.2 result CSVs and the recovered E.5.3 result tables are retained byte-for-byte. The public `figure3a/figure3a_bins.csv` omits only `actual_posts_min` and `actual_posts_max`; all remaining columns, rows and values are unchanged. The optional-export guard in `F2/code/previous_ppml/finalize_clusters.py` is a release adaptation, not a change to cluster aggregation or inference. Release checks cover file hashes, Python syntax, README relative links and isolated export-guard behavior; they do not refit models or regenerate simulations or figures. Original records, identifier-bearing CSVs, Parquet shards, private NPZ arrays, large temporary files and draft manuscripts are excluded.
