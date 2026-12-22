# Microbiome / Network / Null-model / Functional / ML Tool Table

> Defaults are in `gui-parity.md`; value validity is in `params.md`. All calls go through `mec.py` (see SKILL.md §0).

## Environment and data

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `probe` | Environment self-check | `skip_julia` | versions / paths / available data packages / tool list |
| `datapack` | Check or download reference databases | `name`, `action`(check/download), `force` | extracted directory path |
| `import` | Build a microtable | `files` or `dir`, `names`, `domain`, `expect` | `dataset.rds`, `roles.json`, `import_code.R` |
| `info` | Dataset summary | `dataset` | dimensions / grouping columns / numeric columns |
| `detect` | Determine which omics domain a dataset belongs to | `dataset`, `metab_dataset` | `domains` / `joint` / `available` / `note` |
| `preprocess` | Filtering / rarefaction / normalization / transformation / imputation | `filter_thres`, `rarefy_depth`, `norm`, `transform`(alias `trans_method`), `impute` + `impute_method` | the first four write `dataset.rds` in place; `impute=true` writes `<stem>_imputed.rds` and returns it as `dataset` |
| `batch_correct` | Batch correction (ConQuR conditional quantile regression) | `batch_col`(required), `batch_ref`(required for standard), `covariates`, `run_mode`(standard/tune), `mode`(conqur/conqur_libsize), `simple_match`, `quantile_type`, `lambda_quantile`, `interplt`, `delta`, `taus`, `seed`, `nthreads`; tune additionally takes `ref_pool` / `*_pool` / `frequency_l` / `frequency_u` / `cutoff` | **new dataset** `*_conqur.rds` (the original is untouched) + `batchcorr_diagnostics.csv` / `batchcorr_run_stats.csv` / `batchcorr_batch_r2.csv` |
| `split` | Split into multiple datasets by group | `group` | `split/split_<level>.rds` + summary |
| `merge` | Aggregate samples or taxa | `mode`(samples/taxa), `group` / `taxa_level` | `merged_*.rds` (**new dataset; the original file is not overwritten**) |
| `export` | Export tables and basic plots | `tables`(`otu/tax/sample/alpha`), `plots`(`alpha_box/beta_pcoa`), `group` | CSV / PNG |
| `load_session` | Load a GUI session | `workdir` | overwrites `outdir/dataset.rds` |

**The four hard constraints of `batch_correct` (Batch correction tab, ConQuR)**

1. **Raw counts only**: the OTU table must contain non-negative integer counts (CLR / relative abundance raises `conqur_failed` with a hint to convert back to raw counts); samples with zero total abundance must first go through `preprocess(filter_thres)`.
2. **Batch column**: `batch_col` is required, needs ≥ 2 levels and no NA; `batch_ref` is required when `run_mode=standard` (omitting it returns `decision_required / batch_ref_required`, with the levels as options — the GUI also never picks one automatically). Leaving `covariates` empty corrects for batch only; when `simple_match=true` covariates are ignored (the GUI hides them too).
3. **The artifact is a new dataset**: `*_conqur.rds` is written next to the input rds and the response's `dataset` points to it; the original dataset is unchanged. Subsequent tools (`beta` / `diff` / `alpha` ...) take it as `dataset` to compare before and after correction.
4. **Julia kernel only**: `backend:"julia"`, with no R fallback; if the kernel is missing it returns `no_conqur` (not `decision_required`) and the app should be reinstalled / updated. `run_mode=tune` fits several times across prevalence bins and takes from minutes to tens of minutes; start with `taus:"fast"` and a small method pool.

## Diversity and composition

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `alpha` | Alpha diversity | `measures`, `pd`, `group` | `alpha_diversity.csv` |
| `alpha_diff` | Between-group tests on alpha diversity | `measure`, `method`, `group` | `alpha_diff.csv` |
| `beta` | Beta diversity + ordination + tests | `methods`, `unifrac`, `ordination`, `group`, `tests` | coordinate table + one CSV per test |
| `core` | Core microbiome | `taxa_level`, `freq`, `rel_abund`, `group` | `core_<rank>.csv` |
| `venn` | Shared / unique taxa across groups | `group`, `taxa_level`, `ratio` | `venn_summary.csv`, `venn.png` |
| `rarefy` | Rarefaction curves | `depth`, `method`(rarefy/SRS), `measures`, `seed` | `rarefy_curve.csv/png` |
| `abund` | Abundance tables at each taxonomic level | `levels` | `abund_<rank>.csv` |
| `summary_tables` | Sample / taxa summary tables | `tables`(sample/taxa) | `summary_samples.csv` / `summary_taxa.csv` |
| `composition` | Composition visualization | `taxa_level`, `ntaxa`, `group`, `plots` | composition table + bar / heatmap / pie charts |

The `tests` option of `beta` accepts `permanova` / `anosim` / `betadisper` / `group_distance`, and several can be supplied at once. Each test is written to its own file because the column structures differ.

## Differential abundance and environment

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `diff` | Differential abundance | `method`, `group`, `taxa_level`, `pair`, `plots` | `diff_<method>.csv` |
| `env_cor` | Correlations between environmental factors and taxa | `use_data`(taxonomic level), `method`, `env_cols` | `env_cor_<rank>.csv` |
| `env_ord` | RDA / CCA ordination | `method`, `taxa_level`, `env_cols` | ordination plot + anova + envfit |
| `env_mantel` | Mantel test | `use_measure`, `env_cols` | `env_mantel.csv` |
| `env_vpa` | Variance partitioning | `env_group`(object), `env_cols` | `env_vpa.csv/png` |
| `env_autocor` | Spatial / temporal autocorrelation | `group`, `block`, `env_cols` | `env_autocor.csv` |

The `use_data` option of `env_cor` takes a **taxonomic level name** (e.g. `Genus`) or `all` / `other`, not `env` or `taxa`.

## Network and null models

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `network` | Co-occurrence network | `network_method`, `cor_method`, `network_backend`, `taxa_level`, `filter_thres`, `p_thres`, `cor_cut`, `p_adjust`, `sparcc_*`, `add_taxa_name`, `delete_unlinked_nodes`, `flashweave_other_para` | node / edge / attribute / module CSVs + network plot |
| `nullmodel` | Community assembly | `group`, `select_group`, `filter_thres`, `runs`, `metrics`, `nst_method` | one CSV per metric |

GUI values for `network_method`: `FlashWeave` / `SpiecEasi` / `sparcc` / `spearman` / `pearson` / `beemStatic`; the three correlation methods map internally to `COR`. The default is `FlashWeave`. `gcoda` is not in the GUI and requires `allow_non_gui:true`.

**Julia first (consistent with the GUI)**: `sparcc` / `spearman` / `pearson` compute correlation matrices with the Julia `SparCC` / `Spearman` / `PearsonCor` packages, `SpiecEasi` / `beemStatic` compute weights/coefficients with the Julia `SpiecEasi` / `BeemStatic` packages, and `FlashWeave` has a Julia-only implementation. `mec.py` injects `PATH=<resources>/julia/bin`, `JULIA_DEPOT_PATH` and `JULIA_PROJECT`. The microeco R implementation is used only when the user explicitly sets `network_backend:"r"` (or when Julia is unavailable in the environment); in that case the response carries `degraded:true` and a warning.

- `sparcc` parameter defaults match the GUI numericInput widgets: `sparcc_iter=20`, `sparcc_boot=100`, `sparcc_perm=100`, `sparcc_th=0.1`, `sparcc_xiter=10`, `threads=1`.
- Julia computation failure → `decision_required(reason:"julia_network_failed")`, with `julia_log` / `julia_log_tail`; there is no automatic switch to R.
- Graph construction always goes through `cal_network(network_method="COR")`: `cor_cut=0.6`, `p_thres=0.05`, `p_adjust=fdr`, `COR_weight=TRUE`.

**FlashWeave (Julia)**:

- The default parameter string is equivalent to the GUI's three inputs: `alpha=0.01,sensitive=true,heterogeneous=true`. To change them individually, use `flash_alpha` / `flash_sensitive` / `flash_heterogeneous`; to change other `learn_network()` arguments (`max_k`, `n_obs_min`), pass the whole string through `flashweave_other_para`.
- On the Julia side, `n_obs_min` defaults to 20. With **too few valid observations**, FlashWeave aborts and writes no GML: the skill returns `decision_required(reason:"too_few_samples")` with options such as `SpiecEasi` / `beemStatic` / explicit downgrade; it will not switch to COR automatically. Only `allow_fallback:true` triggers a downgrade, marked `degraded:true`.
- A successful run with zero edges → `network_no_edge`. This is a result, not a failure: report it as-is and do not switch engines.
- On failure, the response carries `julia_log` (full Julia output) and `julia_log_tail`; use these for troubleshooting.

**COR**: `cor_method` takes `pearson` / `spearman` / `sparcc`; the compute backend defaults to Julia (see above). `cor_cut` and `p_thres` both apply to edge creation; tightening both tends to produce zero edges (`network_no_edge`).

**nullmodel**: if `group` is supplied, `select_group` is mandatory (only one group is analyzed at a time). Values for `metrics`: `betaNTI` (SES based on MNTD), `betaMPD` (SES based on MPD), `NRI`, `NTI`, `NST`, `Cscore`. **Do not confuse `betaNTI` with `betaMPD`**: the former corresponds to `cal_ses_betamntd`, the latter to `cal_ses_betampd`. `nst_method` defaults to `tNST`; `pNST` requires a phylogenetic tree — without one it returns `decision_required(reason:"pNST_needs_tree")` and does not silently fall back to `tNST`. NST significance testing through `nst_test_method` already supports `nst.boot` / `nst.panova`. **Since 2026-12-06 `Cscore` runs on the built-in Julia kernel** (no R fallback; when Julia is unavailable it returns `decision_required(reason:"cscore_needs_julia")`).

## Functional, phylogenetic and niche analyses

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `func` | FAPROTAX / NJC19 functional prediction | `prok_database`, `fungi_database`, `abundance_weighted` | `func_<db>_perc.csv` |
| `func_spe` | Species–function matrix | `prok_database` | `func_<db>_species.csv` |
| `func_fr` | Functional redundancy | `prok_database`, `perc` | `func_FR.csv` |
| `func_tax4fun2` | Tax4Fun2 functional prediction (with optional FRI) | `database_mode`, `reference_data`, `auto_download`, `min_identity`, `num_threads`, `fri` | `func_tax4fun2_<mode>_pathway.csv` + `_KO.csv` (`fri=true` additionally produces `aFRI/rFRI`) |
| `func_faprotax2` | FAPROTAX2 reference-tree functional inference (Julia, same implementation as the GUI) | `mode`, `normalize`, `hsp_algorithm`, `reference_data`, `auto_download`, `only_functions`, etc. | `faprotax2_function_table.csv` + `_otu_function.csv` + `_probabilities.csv` + `_report.json` |
| `phylo` | Phylogenetic tree plotting | `layout`(fan/rect), `show_tip_label` | `phylo_tree.png` |
| `niche` | Niche breadth / overlap | `env_cols`, `metrics`, `taxa_name`(optional), `method_breadth`, `method_overlap` | `niche_breadth.csv` / `niche_overlap.csv` |

`func` uses microeco's built-in database (the FAPROTAX 1.x table) and needs no network access; it is not FAPROTAX2. `func_faprotax2` is the GUI's reference-tree inference (Julia `FAPROTAX` package + official reference database), defaulting to `mode=taxonomy`, and sequence mode requires `rep_fasta`.

`func` requires the genus/species names in `tax_table` to match the database; **zero matches return `func_no_match`** (with a hint to check spelling or switch to `func_faprotax2`), so no empty table is produced and `unhandled` is no longer raised.

`func_tax4fun2` requires a 32 MB reference database. If it is missing, the skill does **not** download it by default; it returns `decision_required(reason:"datapack_required")`. Pass `auto_download:true` only after the user confirms. **`min_identity` is a percentage** (default 97, range 80–100), not a 0–1 fraction. A single call produces both the pathway and KO tables; `fri=true` additionally computes aFRI/rFRI. The `func_faprotax2` reference database is about 13 MB, and a missing database likewise returns `datapack_required`.

**Two constraints for `niche`**: `taxa_level` and `taxa_name` must appear together (supplying only one raises `niche_object_failed`); the overlap is a taxa × taxa matrix, and with more than 5,000 taxa the skill skips it proactively and suggests running `preprocess(filter_thres)` first. `method_overlap` takes `pianka` (default) / `OMI` / `hypervolume` / `TPD` — **there is no `schoener`**.

## Machine learning and source tracking

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `ml` | Random-forest classification | `taxa_level`, `group`, `method`, `prop_train`, `max_runs` | importance / prediction / ROC CSVs + plots |
| `feast` | Microbial source tracking (built-in SourceTrack engine, Julia only) | `source_sink_col`, `env_col`, `id_col`, `different_sources_flag`(default 1), `coverage`(0/empty = automatic), `em_iterations`, `taxa_level` | `feast_result.csv` (sink × source proportions) |

Boruta in `ml` may select no features with small samples or weak signals: it returns `decision_required(reason:"feature_selection_failed")`; only `allow_fallback:true` downgrades to "train on all features", marked `degraded:true` / `degraded_from:"Boruta"`. `max_runs` must be > 10.

`feast` requires sample-table columns whose values contain `Source` / `Sink`; otherwise it returns `bad_source_sink`. The numerical kernel is the built-in `SourceTrack` (cell-for-cell identical to the old FEAST 0.1.0 and tens of times faster); it **no longer depends on the FEAST R package and has no R fallback** — if the engine is missing at runtime it returns `no_sourcetrack`. `different_sources_flag=1` is the GUI default and requires `id_col` (each sink has a unique ID shared with its source), otherwise it returns `decision_required(reason:"id_required")`; with `flag=0` sinks are numbered automatically and all sinks share all sources.

## Skills summary tables (not wrapped individually)

The `mod_skills_*` modules (taxa summary table, sample summary table, multi-factor screening, between-group screening, environmental-factor ordination, cross-domain differences) are essentially "batch-summarize the results of existing analyses into tables", not new statistical methods. Combine existing tools instead:

- Taxa / sample summaries → `abund` + `alpha` + `export`
- Multi-factor / between-group screening → `diff` (vary `group` and `method`) + `alpha_diff`
- Environmental-factor ordination → `env_cor` + `env_ord`
- Cross-domain differences → `diff` (once for each domain) + `metab_cor`

## Typical workflows

- **Basic diversity**: `probe` → `import` → `alpha` → `beta(tests:[permanova])` → `composition` → `export`
- **Differential comparison**: `import` → `preprocess(filter_thres)` → `diff(wilcox, Genus)` → `export`
- **Environmental drivers**: `import` → `env_cor(Genus)` → `env_ord(RDA)` → `env_mantel` → `env_vpa`
- **Co-occurrence network**: `import` → `preprocess(filter_thres=0.001)` → `network(FlashWeave)` → check `degraded` / `julia_log`
- **Community assembly**: `import` → `preprocess` → `nullmodel(group, select_group, metrics:[NST,Cscore])`
- **Batch effects**: `import` → `info` (confirm raw counts) → `batch_correct(batch_col, batch_ref, taus:"fast")` → run `beta` / `diff` on the returned `*_conqur.rds` and compare with `source_dataset`
- **Functional prediction**: `probe` → `datapack(download)` → `func_tax4fun2` (BLAST+, requires `rep_fasta`) or `func_faprotax2` (Julia reference tree; taxonomy mode needs only the taxonomy table); `func` uses the built-in microeco database
