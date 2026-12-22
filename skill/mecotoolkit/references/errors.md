# Error Code Index

> Compiled from `fail("code", ...)` calls in `scripts/*.R` and the runtime checks in `scripts/mec.py`.
> Purpose: callers decide whether to "retry / change parameters / skip / stop" from the `error` field, without parsing `message` text.

## Response shape

```json
{"ok": false, "tool": "alpha", "executed": false, "provenance": "mec.R",
 "error": "dataset_not_found", "message": "dataset not found: ...",
 "hint": "Run the import tool first, ..."}
```

- `ok` is always present; on failure `error` is always present and `hint` may be `null`
- `executed` indicates whether the request really ran and produced results; with `executed:false`, numbers must not be cited
- The process exit code is always 0 — **do not use the exit code to judge success**
- `error` is a stable machine-readable identifier; `message` may change between versions

### Reasons for `decision_required`

| reason | Meaning | Typical trigger |
|---|---|---|
| `not_in_gui` | value not present in the MecoToolkit GUI | `network_method=gcoda`, `cor_method=bicor` |
| `not_implemented` | present in the GUI but not yet implemented in the skill | rcBray, env diff, network module comparison |
| `too_few_samples` | the method requires more observations | FlashWeave needs >= 20 samples |
| `julia_unavailable` | Julia required but not detected | explicit `network_backend=julia` / FlashWeave |
| `julia_network_failed` | Julia failed to compute a network (SparCC / Spearman / Pearson / SpiecEasi / beemStatic) | includes `julia_log`; no automatic fallback to R |
| `julia_metric_failed` | Julia errored on a null-model metric | no automatic fallback to R either |
| `cscore_needs_julia` | `Cscore` was requested but Julia / the built-in kernel is unavailable | `engine=r`, or the runtime lacks `NullModel`; no R fallback |
| `id_required` | `feast` has `different_sources_flag=1` but no `id_col` | same interception as the GUI; switch to flag=0 or add an ID column |
| `batch_ref_required` | `batch_correct` uses `run_mode=standard` but no `batch_ref` is given | same interception as the GUI (it does not pick the first level); options are the batch levels |
| `pNST_needs_tree` | phylogenetic tree missing | `nst_method=pNST` |
| `no_tree` | a metric/distance requiring a tree was requested | `alpha(pd=true)`, `beta(unifrac=true)` |
| `formula_required` | the method requires a model formula | `lm` / `lme` / `multi-anova` / `scheirerRayHare` |
| `group_required` | several candidate grouping columns exist; guessing is not allowed | no `group` given and several `group_cols` |
| `contrast_required` | reference/treatment must be specified for multi-group data | `trans_de` with > 2 groups and no ref/treat |
| `test_failed` | the requested beta test failed | permanova / anosim / betadisper errors |
| `pair_failed` | the specified pair failed | `pair` of `diff` / `metab_diff` |
| `feature_selection_failed` | Boruta selected no features | `ml` with small samples / weak signal |
| `datapack_required` | reference database not ready and download not authorized | Tax4Fun2 / MetOrigin |
| `unsupported_option` | the GUI has no such parameter/capability, or the combination cannot be realized | `rarefy(pd=true)`, `network_backend="r"` + FlashWeave, `network_backend="julia"` + bicor |
| `bad_param` | numeric value outside the GUI control's range | `sparcc_iter=0`, `cor_cut=1.5`, `p_adjust=foo` |
| `nst_test_needs_group` | NST significance test missing `group` | `nst_test_method` without `group` |
| `bad_engine` | invalid engine value | only auto/julia/r are allowed |

Uniform handling: read `options[].label` and present it to the user → user chooses → merge the `patch` back into the request and resend.

## Naming conventions

| Prefix / suffix | Meaning | Caller action |
|---|---|---|
| `bad_*` / `no_*` | input or dependency unsatisfied | fix the parameter and retry; normally do not rerun unchanged |
| `*_not_found` / `*_unreadable` | dataset missing or corrupt | go back to `import` / `load_session` |
| `*_empty` | computation succeeded but the result is empty | relax thresholds or skip; not a crash |
| `*_failed` | an error occurred during computation | inspect `message`; usually a data or package problem |
| `baseline_mismatch` | dimensions differ from expectations | check the sample table; do not rerun with the same parameters |
| `unhandled` | uncaught exception | record `message`; this is a bug to fix |

## Runtime errors (produced by `scripts/mec.py`)

| error | Meaning | Handling |
|---|---|---|
| `runtime_not_found` | no usable `Rscript` found | install the MecoToolkit desktop app or a system R per `install`, then rerun `doctor` |
| `runtime_incompatible` | R found, but `jsonlite` / `microecoshiny` / `microeco` missing or too old | install the missing packages per `attempted[].missing` / `too_old`; prefer the MecoToolkit desktop app |
| `runtime_probe_failed` | Rscript starts but `mec.R probe` fails | inspect `probe.stderr` / `stderr`; common causes are broken packages, `.Rprofile` interference, special characters in paths |
| `pkg_not_found` | a package is not visible when an analysis tool starts | run `doctor` first and check `runtime.rscript` and `packages`; do not assume a fixed path |

Runtime errors always have `executed:false`; the response also carries `attempted`, `install` and `next_actions`.
Do not switch to Python or hand-written R recomputation and claim equivalence.

## Common error codes and handling

| error | Where it occurs | Handling |
|---|---|---|
| `file_not_found` | `import` / `metagenome_import` | file does not exist; for non-ASCII paths try `dir` |
| `is_directory` | `import` | a directory was passed; use `dir` instead or list the specific files |
| `dir_not_found` | `import` | the `dir` path does not exist |
| `bad_domain` | `import` | only `microbiome`/`metabolome`/`transcriptome` are accepted |
| `dataset_not_found` | most analysis tools | run `import` first, or pass the correct `dataset` |
| `dataset_unreadable` | most analysis tools | the rds is corrupt or is not a microtable |
| `metab_dataset_not_found` | `metab_*` | run `import(domain=metabolome)` first |
| `trans_dataset_not_found` | `trans_*` | run `import(domain=transcriptome)` first |
| `baseline_mismatch` | `import` | `validation.status:"failed"`; compare `validation.summary` with `expect` and check whether the sample table was attached |
| `bad_expect_key` | `import` | unrecognized `expect` key; only `samples` + `taxa` (aliases `asvs`/`features`/`otus`/`genes`/`metabolites`) or `n_samples`/`n_features` are accepted |
| `bad_group` | tools that analyze by group | column name not in sample_table; use `info`'s `group_cols` |
| `bad_taxa_level` | tools that analyze by taxonomic rank | rank not in tax_table; `OTU` means ASV level |
| `no_tree` | `alpha`/`beta`/`phylo`/`nullmodel` | no phylogenetic tree; returns `decision_required` so the user can choose "skip this metric" or "add a tree" |
| `no_shared_samples` | joint analyses | too few shared sample IDs (correlation >= 3, DIABLO >= 6) |
| `no_julia` | `network`(FlashWeave) | Julia unavailable; switch to `COR` or install Julia |
| `julia_not_found` | `network`(FlashWeave) | Julia process cannot find the julia executable: most likely `mec.py` was bypassed (PATH not injected) |
| `flashweave_not_installed` | `network`(FlashWeave) | FlashWeave.jl missing from the app's julia_depot; reinstall MecoToolkit or change method |
| `flashweave_too_few_samples` | `network`(FlashWeave) | valid observations < `n_obs_min` (default 20); FlashWeave wrote no GML; switch to `COR`/`SpiecEasi` or adjust `flashweave_other_para` |
| `network_no_edge` | `network` | **not a crash**: zero edges. Report as-is and relax thresholds per `hint`; do not switch engines and recompute |
| `nullmodel_degenerate` | `nullmodel` | almost all metrics are NA; typically every taxon occurs in every sample (no variation) — adjust `preprocess(filter_thres)` or change data |
| `decision_required` | any tool | **not a failure; waiting for the user to decide**. Check `decision_required:true` and `reason`, hand `options` to the user, never pick one yourself |
| `bad_null_model` | `nullmodel` | `null_model` not among the seven allowed values |
| `no_netcomi` | `network`(sparcc / gcoda, **R fallback only**) | NetCoMi not installed. The GUI's primary path is Julia's `SparCC` package; first verify `doctor.julia.packages.SparCC=true` and that `network_backend` is not `r`. If the R fallback is missing, use `cor_method=spearman/pearson` or FlashWeave |
| `beemstatic_cluster_failed` | `network`(beemStatic) | internal `makeCluster` cannot start (restricted environment / firewall); change method or run on a normal desktop |
| `beemstatic_internal_error` | `network`(beemStatic) | incompatible package version (internal `infer()` not visible), not a parameter problem |
| `bad_norm_method` | `preprocess` | `norm` value not in microeco's allowed list |
| `bad_method` | `diff` / `alpha_diff` / `metab_diff` | unrecognized method name; use the `allowed` values from `decision_required` (`LEfSe`/`maaslin3`/`ALDEx2_*` have mappings; `VIP` is non-GUI) |
| `diff_no_significant` | `diff`(LEfSe / ancombc2) | computation finished with no significant feature; usually too few replicates — switch to `wilcox`/`t.test`/`anova` or add samples |
| `env_ord_empty` | `env_ord` | ordination produced no table/plot; hint carries the specific warnings (non-numeric environmental columns, sample count <= variable count, etc.) |
| `autocor_empty` | `env_autocor` | `cal_autocor` returned an empty table; usually group/block has no repeated observations |
| `no_metorigin_db` | MetOrigin trio | missing 398 MB database; by default returns `decision_required(reason:"datapack_required")`; download only after user confirmation |
| `no_orgdb` | `trans_enrich` | missing `org.*.eg.db` package |
| `no_deseq2 / no_edger / no_limma / no_wgcna / no_mixomics / no_plspm` | corresponding tools | package missing at runtime |
| `bad_max_runs` | `ml` | Boruta `maxRuns` must be > 10 |
| `bad_plot_key / bad_table_key` | `export` | use `alpha_box`/`beta_pcoa` and `otu`/`tax`/`sample`/`alpha` |
| `no_steps` | `preprocess` | at least one of the three parameters is required |
| `nothing_to_split` | `split` | grouping column has fewer than two levels |
| `blast_not_runnable` | `blast` | BLAST+ not executable; point `blast_bin` at a working directory |
| `no_sourcetrack` | `feast` | the source-tracking engine (built-in SourceTrack) cannot be detected at runtime; no R fallback — reinstall / update the app |
| `bad_id` | `feast` | `id_col` is not numeric / one sink has several IDs / with flag=1 a sink ID is absent from the sources |
| `no_conqur` | `batch_correct` | the batch-correction kernel (built-in ConQuR) cannot be detected; no R fallback — reinstall / update the app |
| `bad_batch_col` | `batch_correct` | `batch_col` missing or not a sample-table column (hint lists the available columns) |
| `batch_missing` | `batch_correct` | the batch column contains NA; remove or fill those samples first |
| `few_batch_levels` | `batch_correct` | the batch column has fewer than two levels |
| `bad_batch_ref` | `batch_correct` | `batch_ref` / `ref_pool` value is not one of the batch levels |
| `bad_covariates` | `batch_correct` | a covariate column does not exist (or has the same name as the batch column and was dropped) |
| `bad_run_mode` / `bad_delta` / `bad_nthreads` | `batch_correct` | `run_mode` must be standard/tune; `delta` ∈ (0,0.5); threads ≥ 1 |
| `conqur_failed` | `batch_correct` | the kernel errored (typically: input is not raw counts, a sample has zero total abundance, or the Tune method pool is empty) |
| `conqur_empty` / `conqur_apply_failed` | `batch_correct` | the kernel returned an empty matrix / the corrected result cannot be placed back into the microtable |
| `unhandled` | any tool | uncaught exception; inspect `message` and stderr |

## Full index (grouped by owning function)

The same error code may appear in several places; the table below lists its primary owner.

### `abund`

`abund_empty` `abund_failed` `no_taxa_level`

### `alpha`

`alpha_failed`

### `alpha_diff`

`alpha_diff_failed` `alpha_object_failed` `no_alpha`

### `beta`

`beta_failed` `beta_object_failed` `ordination_failed`

### `blast`

`blast_empty` `blast_failed` `blast_not_runnable` `no_biostrings` `no_query` `no_ref`

### `batch_correct`

`bad_batch_col` `batch_missing` `few_batch_levels` `bad_batch_ref` `bad_covariates`
`bad_run_mode` `bad_delta` `bad_nthreads` `no_conqur` `conqur_failed` `conqur_empty`
`conqur_apply_failed`

`decision_required` also has `batch_ref_required`: `run_mode=standard` but no `batch_ref` (the same interception as the GUI, which does not pick the first level); the options are the batch levels.

### `composition`

`composition_failed`

### `core`

`core_failed`

### `datapack`

`bad_action` `datapack_download_failed` `datapack_probe_failed` `no_pack_name` `unknown_pack`

### `diff`

`diff_failed`

### `env_autocor`

`autocor_empty` `autocor_failed` `env_failed`

### `env_cor`

`bad_use_data` `env_cor_failed` `env_failed`

### `env_mantel`

`env_failed` `mantel_failed`

### `env_ord`

`env_failed` `env_ord_empty` `env_ord_failed`

### `env_vpa`

`env_failed` `no_env_group` `vpa_failed`

### `export`

`bad_plot_key` `bad_table_key` `nothing_written`

### `feast`

`bad_group` `bad_id` `bad_source_sink` `feast_empty` `feast_failed` `feast_id_mismatch` `no_sourcetrack` `no_source_sink`

`decision_required` also has `id_required`: `different_sources_flag=1` but no `id_col` (the same interception as the GUI); the options are "switch to flag=0" or "add the ID column first".

### `func`

`func_cal_failed` `func_empty` `func_object_failed` `func_perc_failed` `func_no_match`

`func_no_match`: the taxonomic names in `tax_table` have no matching entry in the selected database (FAPROTAX / NJC19), and the function table is empty (0 rows / 0 columns). This is not a crash: check the genus/species name spelling, or switch to `func_faprotax2` (reference-tree inference). This case used to surface as `unhandled` (`undefined columns selected`) and is now fixed.

### `func_fr`

`func_cal_failed` `func_fr_empty` `func_fr_failed` `func_object_failed`

### `func_spe`

`func_cal_failed` `func_object_failed` `func_spe_empty`

### `func_tax4fun2`

`bad_param` `bad_reference_data` `datapack_download_failed` `func_object_failed` `no_reference` `tax4fun2_empty` `tax4fun2_failed` `tax4fun2_fri_empty` `tax4fun2_fri_failed`

### `func_faprotax2`

`bad_param` `datapack_download_failed` `faprotax2_empty` `faprotax2_failed` `faprotax2_input_failed` `no_reference` `unsupported_option`

### `genome_annot`

`gbff_parse_failed` `no_gbff` `no_genomes_dir`

### `genome_download`

`ncbi_query_failed` `no_accession_col` `no_assembly` `no_taxon`

### `import`

`bad_domain` `bad_expect_key` `baseline_mismatch` `build_failed` `dir_not_found` `file_not_found` `is_directory` `no_feature_table` `no_file2meco` `no_files` `stage_failed`

### `load_session`

`bad_request` `session_no_microtable` `session_not_found` `unhandled` `unknown_tool`

### `merge`

`bad_mode` `merge_failed`

### `metab_cor`

`env_failed` `metab_cor_failed` `no_shared_samples`

### `metab_diff`

`metab_diff_failed`

### `metab_match`

`match_empty` `match_failed` `metab_object_failed`

### `metab_mva`

`mva_distance_failed` `mva_failed` `mva_object_failed`

### `metab_network`

`metab_object_failed` `origin_failed` `origin_network_empty` `origin_network_failed`

### `metab_origin`

`bad_bac_level` `metab_object_failed` `origin_empty` `origin_failed`

### `metab_pathway`

`bad_id_type` `metab_object_failed` `no_bundled_kegg` `no_db_path` `pathway_enrich_failed` `pathway_failed`

### `metagenome_cor`

`genus_not_found` `metagenome_cor_failed` `metagenome_unreadable` `no_genus` `no_genus_column` `no_metagenome` `no_shared_samples`

### `metagenome_import`

`bad_db` `file_not_found` `humann_failed` `no_file2meco` `no_files` `stage_failed`

### `ml`

`bad_max_runs` `ml_empty` `ml_object_failed` `ml_split_failed` `ml_train_failed`

### `multiomics_integrate`

`diablo_failed` `multiomics_empty` `multiomics_object_failed` `no_microeco` `no_mixomics` `no_shared_samples` `preprocess_failed`

### `multiomics_plspm`

`bad_path` `missing_indicators` `no_blocks` `no_dataset` `no_path` `no_plspm` `non_numeric_indicators` `plspm_empty` `plspm_failed`

### `network`

`bad_cor_method` `bad_network_method` `bad_param` `bad_network_backend` `flashweave_not_installed` `flashweave_too_few_samples` `julia_not_found` `julia_network_failed` `network_build_failed` `network_empty` `network_no_edge` `network_object_failed` `no_julia`

Extra fields in failure responses:

| Field | Meaning |
|---|---|
| `original_error` | raw text thrown by microeco / Julia; use this as the source of truth for troubleshooting |
| `n_samples` | actual sample count, to judge whether `n_obs_min` was hit |
| `flashweave_other_para` | parameter string actually passed to `learn_network()` this time |
| `julia_log` / `julia_log_tail` | full/tail output of FlashWeave (on failure, rerun Julia once to retrieve it, about 1–2 minutes) |

In success responses, `degraded:true` + `degraded_from:"FlashWeave"` means "FlashWeave was requested, COR was actually run" and must be stated explicitly in your reply.

### `niche`

`bad_taxa_level` `niche_object_failed`

### `nullmodel`

`bad_metric` `bad_null_model` `bad_select_group` `no_tree` `nullmodel_degenerate` `nullmodel_empty` `nullmodel_object_failed`

`Cscore` has two more: `decision_required(reason:"cscore_needs_julia")` (Julia unavailable or engine=r; no R fallback) and `julia_metric_failed` (the kernel errored; the metric may optionally be skipped).

### `phylo`

`no_tree` `phylo_save_failed`

### `preprocess`

`no_steps`

### `probe`

`pkg_not_found`

### `rarefy`

`rarefy_failed`

### `split`

`nothing_to_split`

### `summary_tables`

`no_otu` `nothing_written`

### `trans_de`

`bad_contrast` `bad_covariates` `bad_group` `bad_method` `de_empty` `no_deseq2` `no_edger` `no_limma`

`bad_covariates`: a column in `covariates` is not in sample_table, or that column contains missing values (covariates must have no NA).

### `trans_enrich`

`bad_organism` `bad_param` `bitr_failed` `enrich_empty` `gsea_rank_failed` `no_clusterprofiler` `no_de_file` `no_gene_column` `no_genes` `no_orgdb`

`no_de_file` / `gsea_rank_failed`: `analysis="gsea"` without `de_file`, or the table has no usable statistic column (`stat` / `t` / `F` / `LR` / `log2FoldChange`).

### `trans_qc`

`no_deseq2` `vst_failed`

### `trans_wgcna`

`bad_param` `filter_too_strict` `no_deseq2` `no_wgcna` `soft_threshold_failed` `wgcna_failed`

### `venn`

`venn_empty` `venn_failed` `venn_prep_failed`

### Shared (`lib.R` and the loader)

`bad_group` `bad_taxa_level` `datapack_download_failed` `dataset_not_found` `dataset_unreadable` `filter_too_strict` `metab_dataset_not_found` `metab_dataset_unreadable` `no_count_matrix` `no_env_cols` `no_group` `no_metorigin_db` `no_sample_table` `not_counts` `trans_dataset_not_found` `trans_dataset_unreadable`
