# Parameter Reference (parameter values)

> Accepted values for every tool, grouped by tool name. Tool names, value literals and JSON keys are
> language-neutral; the prose below only explains edge cases and version differences.
>
> Values come from the current `microecoshiny` 0.6.x source (`mod_*.r` + `app_config.r`) and `microeco` 2.4.4.
> After a version change, run `probe` first and then rely on the source of that same version; **the GUI's UI choices often differ from `app_config$*`, so `mod_*.r` is authoritative**.
>
> **This file documents "technical values"; `references/method-contract.md` defines "allowed values"**: the latter contains only options the GUI truly offers and is enforced at runtime by `scripts/contract.R`. Technically valid values absent from the GUI are intercepted as `decision_required`.

## General

| Field | Notes |
|---|---|
| `dataset` | required except for `probe`/`datapack`/`import`/`load_session`; points to the previous step's `dataset.rds` |
| `outdir` | artifact directory; defaults to `./mec_out` |
| `group` | sample-table column name; when omitted, the first candidate grouping column is used (character, 2–20 levels) |

## `expect` of `import` (dimension validation)

```json
{"files": {"feature": "...", "taxonomy": "...", "sample": "..."},
 "domain": "microbiome",
 "expect": {"samples": 120, "taxa": 3200}}
```

| Key | Aliases | Corresponding internal field |
|---|---|---|
| `samples` | `sample` / `n_sample` / `n_samples` | `n_samples` (number of sample-table rows) |
| `taxa` | `taxon` / `features` / `feature` / `asvs` / `asv` / `otus` / `otu` / `genes` / `gene` / `metabolites` / `metab` / `n_features` | `n_features` (number of otu_table rows) |

Only supplied keys are compared; unknown keys return `bad_expect_key`. On success, `validation.status:"passed"` and the normalized result is written to `validation.expect_internal`.

## alpha / alpha_diff

| Parameter | Values |
|---|---|
| `measures` | `Observed` `Chao1` `ACE` `Shannon` `Simpson` `Pielou` `InvSimpson` `Fisher` `Coverage` |
| `pd` | `true` / `false`; requires `phylo_tree`; without a tree it returns `decision_required(reason:"no_tree")` and does not silently disable PD |
| `group` | sample-table column name; written to the CSV and can produce boxplots |
| `measure` / `measures` (alpha_diff) | measure name; defaults to `Shannon` if available, otherwise the first column of `alpha_diversity` |
| `method` (alpha_diff) | GUI single-factor default `wilcox`; options `KW` `KW_dunn` `wilcox` `t.test` `one-way anova` `multi-anova` `scheirerRayHare` `lm` `lme`. `one-way anova`/`multi-anova` map to upstream `anova`; `lm`/`lme`/`multi-anova`/`scheirerRayHare` require `formula`, otherwise `decision_required(reason:"formula_required")` |

`alpha_diff` depends on the result of `alpha`, which must be run first.

## beta

| Parameter | Values |
|---|---|
| `methods` | `bray` `jaccard` `aitchison` `euclidean` `canberra` `manhattan` `gower` |
| `unifrac` | `true` / `false`; requires `phylo_tree` |
| `ordination` | `PCoA` `NMDS` `PCA` `DCA`; NMDS fixes `set.seed(123)` |
| `tests` | array, may contain `permanova` `anosim` `betadisper` `group_distance` |
| `permutations` | number of permutations, default 999 |

`aitchison` and `unifrac` are mutually exclusive.

## core

| Parameter | Values | Notes |
|---|---|---|
| `taxa_level` | `OTU` or a taxonomic rank name | `OTU` means ASV level; other ranks run `merge_taxa` first |
| `freq` | 0–1 or an integer | <= 1 is treated as an occurrence fraction (`ceiling(freq × n_samples)`), > 1 as a sample-count threshold |
| `rel_abund` | 0–1, default **0.0005** | minimum relative abundance; 0 means no filtering. The GUI slider default is 0.0005, not 0 |
| `include_lowest` | `true` / `false` | whether to keep the lowest bin |
| `group` | column name | if supplied, a core taxa set is computed per group |

## venn

| Parameter | Values | Notes |
|---|---|---|
| `group` | column name (required) | one set per level |
| `taxa_level` | `OTU` or a taxonomic rank name | aggregate first, then compute group means |
| `ratio` | `NULL` `seqratio` `numratio` `both` | other values are ignored |

## rarefy

| Parameter | Values |
|---|---|
| `depth` | integer array; by default eight points between 1000 and the minimum sample depth |
| `method` | `rarefy` (default) / `SRS`; uses the GUI's `rarefy_run()` |
| `measures` / `measure` | alpha measures; defaults to `Shannon` |
| `seed` | default 123 |
| `pd` | the GUI rarefaction curve has no PD switch; `true` returns `decision_required(reason:"unsupported_option")` |

## abund / composition

| Parameter | Values |
|---|---|
| `levels` (abund) | `Phylum` `Class` `Order` `Family` `Genus` `Species`; by default the first five present in tax_table |
| `taxa_level` (composition) | same as above; default `Genus` |
| `ntaxa` | show the top N abundant taxa, default 10 |
| `show` | relative-abundance threshold; lower values are merged into Others, default 0 |
| `plots` | `bar` `heatmap` `pie` `donut` `box` |

## summary_tables

| Parameter | Values | Notes |
|---|---|---|
| `tables` | `sample` `taxa` | multiple selection allowed; by default both are produced |

`sample`: reads and number of detected taxa per sample, plus candidate grouping columns; `taxa`: taxon counts, total abundance and feature counts per rank.

## niche

| Parameter | Values | Notes |
|---|---|---|
| `env_cols` | array | environmental factors used in the computation |
| `metrics` | `breadth` `overlap` (aliases `niche_breadth` / `niche_overlap`) | both by default; **unknown values raise `bad_metric` directly** rather than silently returning an empty result |
| `taxa_name` | string | optional; when given, only that single taxon is computed (requires `taxa_level` too) |
| `method_breadth` | `levins` `OMI` `hypervolume` `TPD` | default `levins` |
| `method_overlap` | `pianka` `OMI` `hypervolume` `TPD` | default `pianka`; **no `schoener`** |

When there are more than 5,000 taxa, overlap is skipped with a notice (the matrix is taxa²; 33k ASVs need about 8 GB).

## ml

| Parameter | Values | Notes |
|---|---|---|
| `max_runs` | > 10, default 300 | Boruta `maxRuns`; <= 10 raises `bad_max_runs` directly |
| `p_value` | default 0.01 | Boruta p threshold |
| `repetitions` | default 4 | Boruta `boruta.repetitions` |
| `prop_train` | default 0.7 | training-set proportion |
| `tc_method` | `repeatedcv` (default) / `cv` / `boot` / `LOOCV` / `LGOCV` / `none` | GUI cross-validation method |
| `tc_number` / `tc_repeats` | default 5 / 3 | used with `repeatedcv` |
| `tuneLength` / `max_mtry` / `ntree` | default 3 / 2 / 500 | GUI training parameters |
| `train_seed` | defaults to `seed` | `set.seed()` before training |

When Boruta fails, the skill returns `decision_required(reason:"feature_selection_failed")`; only when the user chooses `allow_fallback:true` does it downgrade to all-feature training, returning `feature_selection:false`, `degraded:true`, `degraded_from:"Boruta"`. The GUI's `tc_method` / `tuneLength` / `max.mtry` / `ntree` / `boruta.repetitions` are supported.

## preprocess

| Parameter | Values | Notes |
|---|---|---|
| `filter_thres` | 0–1 | `filter_taxa(rel_abund = ...)` |
| `rarefy_depth` | integer | `rarefy_samples(sample.size = ...)` |
| `norm` | `rarefy` `SRS` `clr` `rclr` `GMPR` `CSS` `TSS` `eBay` `TMM` `DESeq2` `Wrench` `RLE` (case-insensitive) | goes through `microeco::trans_norm$new()$norm(method=)`. **A microtable has no `cal_norm()` method** — calling it directly raises `attempt to apply non-function` |
| `transform` (alias `trans_method`) | `log` `AST` `total` `max` `frequency` `normalize` `range` `standardize` `pa` `chi.square` `hellinger` `log10` `log1p` `pareto` | data transformation (2026-12-17). Microbiome uses `trans_methods`, metabolome uses `metab_trans_methods` (including `log10` / `log1p` / `pareto`). `log1p` (`ln(x+1)`) and `pareto` (`(x-mean)/sqrt(sd)`, constant features -> 0) are implemented in the app layer; the rest go through `trans_norm` |
| `impute` | `true` / `false`, default `false` | fills NA in `otu_table` per feature row; **writes a new dataset** `<stem>_imputed.rds` (the response's `dataset`) |
| `impute_method` | `half_min` (default) `min` `median` `mean` `zero` | `half_min` / `min` use positive values only, falling back to 0 when none exist; with no missing values nothing changes and `warnings` is set |

At least one parameter is required, otherwise `no_steps`. `filter_thres` / `rarefy_depth` / `norm` / `transform` write back to `dataset.rds` in place (`norm` / `transform` return a **new microtable** which is adopted); `impute=true` writes a separate new dataset.

## split / merge

| Parameter | Values | Notes |
|---|---|---|
| `group` (split) | column name | one split per level of that column, output as `split/split_<level>.rds` |
| `mode` (merge) | `samples` (default) `taxa` | `samples` aggregates samples, `taxa` merges taxa |
| `group` (merge, mode=samples) | column name | passed to `microtable$merge_samples(group=)`; **returns a new dataset** rather than overwriting the original file |
| `taxa_level` (merge, mode=taxa) | taxonomic rank name | passed to `microtable$merge_taxa(taxa=)` |

`split` also writes `split_summary.csv` (sample count / feature count per group). `merge` outputs `merged_*.rds` and the response's `dataset` points to the new file.

## export

| Parameter | Values |
|---|---|
| `tables` | `otu` `tax` `sample` `alpha` |
| `plots` | `alpha_box` `beta_pcoa` |

Unknown keys return `bad_table_key` / `bad_plot_key` with the list of valid values.

## diff

| Parameter | Values |
|---|---|
| `method` | GUI UI values: `KW` `KW_dunn` `wilcox` `t.test` `scheirerRayHare` `one-way anova` `multi-anova` `lefse` `rf` `metastat` `metagenomeSeq` `ALDEx2_t` `ALDEx2_kw` `DESeq2` `edgeR` `lm` `betareg` `lme` `glmm` `glmm_beta` `ancombc2` `linda` `maaslin3`. `one-way anova`/`multi-anova` -> upstream `anova`; `maaslin3` -> `maaslin2` -> `maaslin`. `VIP` is not a GUI value and requires `allow_non_gui:true` |
| `p_adjust_method` | `fdr` (default) / `none` / … passed to `trans_diff`; with few samples LEfSe can be completely killed by FDR, so try `none` |
| `taxa_level` | `Kingdom`…`Species` `OTU`, default `Genus` |
| `pair` | array of length 2; on failure returns `decision_required(reason:"pair_failed")`, never silently falls back to all-group comparison |
| `plots` | `bar` `volcano` |
| `alpha` | significance threshold, default 0.05 |

**Method names are normalized**: the GUI's spelling is not fully consistent with microeco's `match.arg`, which is also case-sensitive. Built-in mappings: `one-way anova`/`multi-anova → anova`, `maaslin3 → maaslin2 → maaslin`, `LEfSe → lefse`, `ALDEx2 → ALDEx2_t`; remaining names are matched case-insensitively. When normalization occurs, the response carries `method_requested` echoing the original value; unrecognized names raise `bad_method`.

`n_significant` = number of taxa with `p_adj < alpha` (`diff` does not filter by logFC). `trans_de` uses a different criterion — see the transcriptome section.

Dependencies: `wilcox`/`KW`/`KW_dunn`/`t.test`/`anova` depend only on base stats and are the most robust; `DESeq2`/`edgeR`/`ALDEx2_*`/`metagenomeSeq`/`ancombc2`/`maaslin`/`linda` need the corresponding Bioconductor packages; `lme`/`glmm`/`glmm_beta`/`lm`/`betareg` require >= 2 grouping levels and a non-degenerate design. `KW`/`KW_dunn` need **>= 3 groups**; for two groups use `wilcox`/`t.test`/`anova`.

## Convention for empty artifacts

`save_csv()` **refuses to write an empty table** (zero rows or columns). Such results no longer masquerade as a CSV containing only `""`:
- a critical artifact is empty → raise an error directly (`env_ord_empty` / `autocor_empty` / `network_empty` / `nullmodel_empty`);
- a secondary artifact is empty → skip writing the file and add to `warnings` (e.g. `network_modules_empty`, `ord_anova_empty`).

`network_modules_empty` is very common: with too few nodes/edges, community detection has no solution; it is not a crash.

## env_*

| Parameter | Values | Notes |
|---|---|---|
| `env_cols` | array of column names; by default all numeric columns of the sample table | common to all env tools |
| `use_data` (env_cor) | taxonomic level name / `all` / `other` | **not** `env` or `taxa` |
| `method` (env_cor) | `pearson` `spearman` `kendall` | |
| `p_adjust` | `fdr` `BH` `none` etc. | |
| `method` (env_ord) | `RDA` `CCA` `dbRDA` | upstream spelling is `dbRDA`; `db-RDA` is aliased to `dbRDA` |
| `taxa_level` (env_ord) | taxonomic rank name | |
| `show_taxa` (env_ord) | default 10 | number of taxa labeled on the ordination plot |
| `use_taxa_num` (env_cor) | default 0 (all) | when `use_data` is a taxonomic level, use only the top N taxa by abundance for correlations |
| `use_measure` (env_mantel) | distance measure name, e.g. `bray` | computed automatically when missing |
| `env_group` (env_vpa) | object, e.g. `{"Soil":["pH","SOM"],"Nutrient":["TN","TP"]}` | required |
| `group` / `block` (env_autocor) | column names | `block` defaults to `group` |

## network

| Parameter | Values | Notes |
|---|---|---|
| `network_method` | GUI: `FlashWeave` `SpiecEasi` `sparcc` `spearman` `pearson` `beemStatic`; internal alias `COR` | default **`FlashWeave`**. GUI's three correlation methods map to `COR` + `cor_method`. Julia unavailable / too few samples returns `decision_required`, no automatic downgrade; `gcoda` is not a GUI value |
| `cor_method` | `pearson` `spearman` `sparcc` | effective only with `COR`; `bicor`/`cclasso`/`ccrepe` are non-GUI and require `allow_non_gui:true`. `kendall` exists only in a private GUI backend and raises `bad_cor_method` |
| `network_backend` | `auto` (default) `julia` `r` | consistent with the GUI: **Julia first**. `julia` is valid only for sparcc/spearman/pearson/SpiecEasi/beemStatic/FlashWeave (non-GUI correlations such as bicor return `unsupported_option`); `r` cannot be used with FlashWeave. `r` results are marked `degraded` |
| `taxa_level` | taxonomic rank name, default `Phylum` (the GUI's `network_default_rank`) | falls back to the first tax_table column if there is no Phylum column |
| `filter_thres` | 0–1, default 0.0001 | low-abundance filtering first; directly determines the node count |
| `p_thres` | 0–0.1, default 0.05 | tightening it together with `cor_cut` easily yields zero edges |
| `cor_cut` | 0–1, default 0.6 | correlation threshold |
| `p_adjust` | `fdr` (default) `holm` `bonferroni` `none` `BH` `BY` | matches the GUI dropdown |
| `sparcc_iter` / `sparcc_boot` / `sparcc_perm` | default 20 / 100 / 100; ranges 1–200 / 0–10000 / 1–10000 | effective only with Julia `SparCC`; matches GUI numericInput defaults |
| `sparcc_th` / `sparcc_xiter` | default 0.1 / 10; ranges 0–1 / 1–100 | high-correlation pair exclusion threshold and iteration count |
| `threads` | 1–64; default sparcc/spearman/pearson=1, SpiecEasi=`cores/2`, beemStatic=4 | Julia-side `-t`, matches GUI per-method defaults |
| `add_taxa_name` / `delete_unlinked_nodes` | default `true` / `true` | add taxonomic names (rank from `network_default_rank`) / delete unlinked nodes |
| `spiecEasi_method` | `glasso` (default) `mb` | effective only when `network_method = "SpiecEasi"` |
| `max_features` | default 500 | only for `beemStatic`: when there are too many features, keep the top N by total abundance (GUI default); then automatically drop low-abundance features that are zero in more than 10 samples |
| `flash_alpha` | default 0.01 | FlashWeave significance threshold |
| `flash_sensitive` | default `true` | sensitivity first; `false` is more permissive but has more false positives |
| `flash_heterogeneous` | default `true` | heterogeneous data (FlashWeaveHE) |
| `flashweave_other_para` | string, e.g. `"alpha=0.05,max_k=2"` | **replaces** the three parameters above as a whole and goes directly into `learn_network(data_path, ...)`; to change `max_k` / `n_obs_min` you must use this |

## nullmodel

| Parameter | Values | Notes |
|---|---|---|
| `group` | column name | optional; when omitted, all samples are analyzed together |
| `select_group` | one level of that column | **mandatory when `group` is given**; only one group is analyzed at a time |
| `filter_thres` | default 0.00001 (GUI `null_filter_thres`) | |
| `runs` | when omitted, GUI defaults by metric: betaNTI/betaMPD **1000**, NRI/NTI **999**; an explicit value overrides uniformly | permutation count; 199 gives a quick trial run |
| `metrics` | `betaNTI` `betaMPD` `NRI` `NTI` `NST` `Cscore` | multiple selection allowed; the first four require a phylogenetic tree |
| `null_model` | `taxa.labels` (default) `richness` `frequency` `sample.pool` `phylogeny.pool` `independentswap` `trialswap` | matches the GUI `null.model` dropdown; applies to all four Julia/R metrics |
| `weighted` | boolean; **when omitted, GUI defaults by metric**: betaNTI/betaMPD = `true`, NRI/NTI = `false` | an explicit value overrides uniformly |
| `nthreads` | default 1 (GUI `nworker` default 1) | number of concurrent threads |
| `iterations` | default 1000 | internal iteration count of the Julia backend, not exposed in the GUI |
| `cscore_group` | column name (optional) | effective only for `Cscore`: compute one C-score per group of that column |
| `nst_method` | `tNST` (default) `pNST` | `pNST` requires a phylogenetic tree; without one it returns `decision_required` |
| `nst_test_method` | `nst.boot` `nst.panova` | implemented; requires `group`, results written to `nullmodel_NST_test.csv` |
| `nst_test_rand` / `nst_test_ses` / `nst_test_rc` | default 999 / false / false | correspond to the GUI's rand / SES / RC |
| `seed` | default 123 | random seed passed to the Julia backend; not accepted by the R fallback path |

**`Cscore` runs on the built-in Julia kernel since 2026-12-06**: `nm_julia_cscore()` (`NullModel` package, bitset + popcount, memory O(p·ceil(n/64)), value-for-value identical to `bipartite::C.score(normalise=TRUE)`). It **does not write `res_Cscore` and has no R fallback**: when Julia is unavailable it returns `decision_required(reason:"cscore_needs_julia")`. Do not approximate it with `cal_Cscore()` (thousands of times slower and prone to OOM with 30,000 taxa).

**Correspondence of metrics to microeco methods (easily confused; older versions of the skill had it backwards)**

| metrics | microeco method | Is it an SES | Backend |
|---|---|---|---|
| `betaNTI` | `cal_ses_betamntd()` → `res_ses_betamntd` | yes | **Julia first** |
| `betaMPD` | `cal_ses_betampd()` → `res_ses_betampd` | yes | **Julia first** |
| `NRI` | `cal_NRI()` → `res_NRI` | yes (single sample) | **Julia first** |
| `NTI` | `cal_NTI()` → `res_NTI` | yes (single sample) | **Julia first** |
| `NST` | `cal_NST(method = "tNST"/"pNST")` | no | R |
| `Cscore` | built-in kernel `nm_julia_cscore()` (**does not write `res_Cscore`**) | no | **Julia only (no R fallback)** |

A Julia failure returns `decision_required(reason:"julia_metric_failed")`; only when the user chooses `allow_fallback:true` does it fall back to R, with `backend` becoming `r_fallback` and `degraded:true` written. `backend` summarizes the **actually executed path**: `julia` / `r` / `r_fallback` / `mixed`; `julia_metrics` / `r_metrics` list which metrics were produced by which backend.

## func / func_spe / func_fr / func_tax4fun2 / func_faprotax2

| Parameter | Values |
|---|---|
| `prok_database` | `FAPROTAX` `NJC19` |
| `fungi_database` | `FUNGuild` `FungalTraits` |
| `abundance_weighted` | `true` / `false`, default true |
| `perc` (func_fr) | `true` outputs 0–100, `false` outputs 0–1 |
| `database_mode` (tax4fun2) | `Ref99NR` (the only mode in the current distribution) `Ref100NR`; the reference root must contain a subfolder with the same name |
| `reference_data` | reference-database directory; when empty, check locally and decide via `auto_download` if missing |
| `auto_download` | default `false`; if missing, returns `decision_required(reason:"datapack_required")`; download only after user confirmation |
| `min_identity` (tax4fun2) | **percentage**, default 97, range 80–100 (not a 0–1 fraction) |
| `num_threads` (tax4fun2) | default 1, range 1–16 |
| `fri` (tax4fun2) | default `false`; when `true`, aFRI/rFRI are also computed in the same run |
| `use_uproc` | default `true` |
| `normalize_by_copy_number` | default `true` |
| `normalize_pathways` | default `false` |

### func_faprotax2 (Julia reference-tree inference)

| Parameter | Values |
|---|---|
| `mode` | `taxonomy` (default, locate by taxonomic name) / `sequence` (ML placement of representative sequences, requires `rep_fasta`) |
| `normalize` | `none` (default) / `binarize_before_collapsing` / `columns_before_collapsing` / `rows_before_collapsing` / `columns_before_collapsing_excluding_unassigned` / `columns_after_collapsing` / `rows_after_collapsing` / `binarize_after_collapsing` |
| `hsp_algorithm` | `config` (default) / `Markov` / `binomial` / `empirical_probabilities` / `max_parsimony` / `nearest_neighbor` / `naive` |
| `unknown_ref_states` | `config` (default) / `omit` / `absent` / `present` |
| `weigh_by_probability` | default `false` |
| `hsp_min_likelihood_for_presence` / `hsp_max_likelihood_for_absence` | default `0.50000001` / `0.49999999`; a number or `config` |
| `only_otus` / `omit_otus` / `only_samples` / `omit_samples` / `only_functions` | string arrays, supporting `*` `?` wildcards; empty = no filtering |
| `taxon_delimiter` | default `;` |
| `placement_failure` | `omit_otus` (default) / `error` |
| `max_placement_length` / `placement_rate_model` / `placement_likelihood_block` | sequence mode only; default empty / `mean` / `0` (automatic) |
| `low_memory` | sequence mode only, default `false`; passing `true` in taxonomy mode returns `unsupported_option` |
| `threads` / `seed` | 1–16 / positive integer; engine defaults are used when omitted |

## phylo / niche / ml / feast

| Parameter | Values |
|---|---|
| `layout` (phylo) | `fan` `rect` |
| `show_tip_label` (phylo) | default `false` (with 30,000 tips, labels would blur into a mess) |
| `metrics` (niche) | `breadth` `overlap`, multiple selection allowed |
| `method_breadth` | `levins` `OMI` `hypervolume` `TPD` (see the niche section above) |
| `method_overlap` | `pianka` `OMI` `hypervolume` `TPD`; **no `schoener`** |
| `taxa_level` (ml) | taxonomic rank name, default `Genus`, used as the predictor matrix |
| `method` (ml) | `rf` `svmRadial` `gbm` etc. caret methods |
| `prop_train` | default 0.7 |
| `max_runs` (ml) | maximum Boruta runs, default 300 |
| `source_sink_col` (feast) | **required**; values must contain `Source` / `Sink` |
| `env_col` (feast) | environmental grouping column; defaults to `group` |
| `id_col` (feast) | Sink-Source pairing column; required when `different_sources_flag=1` (otherwise `decision_required`, same as the GUI) |
| `different_sources_flag` (feast) | `1` (default: each sink uses sources with the same ID; needs `id_col`) / `0` (all sinks share all sources; sinks are numbered automatically) |
| `coverage` (feast) | rarefaction depth; omitted / `0` = automatic (minimum depth of the first sink group, reused for later groups, same as the GUI) |
| `em_iterations` (feast) | default 1000; 200 for debugging |
| `taxa_level` (feast) | aggregate to this taxonomic rank before computation, default `Genus` (the GUI does not aggregate; this is skill preprocessing to avoid oversized inputs) |

### batch_correct (batch correction, ConQuR)

| Parameter | Values / default |
|---|---|
| `batch_col` | **required**; the batch column in the sample table; needs ≥ 2 levels and no NA |
| `batch_ref` | required when `run_mode=standard` (one batch level); omitted → `decision_required(reason:"batch_ref_required")` |
| `covariates` | optional; columns whose effects to preserve (group / age / sex); ignored when `simple_match=true` |
| `run_mode` | `standard` (default, one fit) / `tune` (Tune_ConQuR, several fits across prevalence bins) |
| `mode` | `conqur` (default) / `conqur_libsize` (convert to relative abundance first, then multiply back by library size and round) |
| `simple_match` | default `false`; `true` performs within-batch QQ matching only and ignores covariates and quantile regression |
| `logistic_lasso` | default `false`; `true` estimates zero/non-zero probabilities with L1 logistic regression (falls back automatically when there are too few categories) |
| `quantile_type` | `standard` (default) / `lasso` (L1 quantile regression) |
| `lambda_quantile` | `2p/n` (default) / `2p/logn`; effective only with `quantile_type=lasso` |
| `interplt` / `delta` | boundary interpolation, default `false` / `0.4999` (range (0, 0.5)) |
| `taus` | three presets `standard` (199 points, default) / `fast` (99) / `fine` (399), or a raw `"0.005:0.005:0.995"` |
| `seed` | default 123; affects only standard ConQuR jitter (not used by libsize / simple_match) |
| `nthreads` | number of Julia threads; omitted = recommended value |
| `ref_pool` | `tune` only: candidate reference batches, default all levels |
| `logistic_lasso_pool` / `simple_match_pool` / `interplt_pool` / `lasso_pool` | `tune` only: whether to add these methods to the candidate pool, default `false` |
| `lambda_logn` | `tune` only: additionally try `2p/logn` among lasso candidates, default `false` |
| `frequency_l` / `frequency_u` / `cutoff` | `tune` only: prevalence range and bin step, default `0` / `1` / `0.1` |
| `output_name` | new dataset name (without extension), default `<input stem>_conqur` |

## datapack

| Parameter | Values |
|---|---|
| `name` | `tax4fun2_reference` `faprotax2_reference` `metorigin_db` |
| `action` | `check` `download` |
| `root` | data root directory; defaults to `%APPDATA%/MecoToolkit/data` |
| `force` | `true` forces a re-download |

## `domain` of `import`

| Value | Output file | Notes |
|---|---|---|
| `microbiome` (default) | `dataset.rds` | 16S/18S/ITS, QIIME2, feature table |
| `metabolome` | `metab_dataset.rds` | metabolite × sample matrix + annotation table |
| `transcriptome` | `trans_dataset.rds` | gene × sample raw counts + gene annotation |

All three use the same `detect_file_roles` + `build_microtable_from_roles`; only the output filename and the tools available afterwards differ.

Choose either `files` or `dir`: `dir` automatically expands the files in the directory and runs the same role detection (in testing, all five QIIME2 files were identified correctly). Putting a directory directly inside `files` returns `is_directory` with a hint to use `dir`.

## Metabolome (`metab_*`)

| Parameter | Values | Notes |
|---|---|---|
| `metab_dataset` | path | metabolome dataset; defaults to `outdir/metab_dataset.rds` |
| `taxa_level` | `OTU` or an annotation column name | annotation columns are typically `Super Class` `Class` `Sub Class`; **no Genus** |
| `group` | sample-table column name | same as for the microbiome |
| `method` (metab_diff) | same as [`diff`](#diff) | default `wilcox` |
| `method` (metab_mva) | `PCA` `PLS-DA` `OPLS-DA` | OPLS-DA supports only two groups |
| `measure` (metab_mva) | `euclidean` `bray` etc. | defaults to `euclidean`; `cal_betadiv` runs automatically when missing |
| `ncomp` | integer, default 2 | clamped to `min(n_samples-1, n_features, 10)` when larger (the response reports the actual `ncomp` and `ncomp_requested`); used as `predI` for PLS-DA; OPLS-DA fixes `predI = 1` |
| `orthoI` (metab_mva, OPLS-DA) | integer, default `ncomp - 1` | number of orthogonal components; must be ≥ `ncomp - 1` |
| `trans` / `scale_species` / `scale_species_ratio` (metab_mva, PCA) | boolean / boolean / 0.5–1 (default 0.8) | PCA only: square-root transform / scale feature loading arrows / scaling ratio |
| `db_type` (metab_pathway) | `kegg` `metacyc` `reactome` `custom` | case-insensitive (the skill applies `tolower()`) |
| `db_path` | RData path | leave empty for KEGG to use the bundled snapshot; required for other types |
| `id_type` | annotation column name | inferred by default from db_type (kegg → `KEGG_ID`) |
| `target_metabs` | array | target metabolites for enrichment; by default all row names (then enrichment_factor ≈ 1 and the response carries `target_defaulted:true`) |
| `p_adjust` / `p_cutoff` / `min_count` | — | enrichment parameters |

## Metabolite–microbe joint analysis

| Parameter | Values | Notes |
|---|---|---|
| `microb_dataset` | path | microbiome dataset; defaults to `outdir/dataset.rds` |
| `match_col` | array of annotation column names | by default whichever of `HMDB_ID` + `KEGG_ID` are present |
| `bac_level` | `OTU` or a microbial taxonomic rank | default `Genus` |
| `max_dist` | 0–1, default 0.2 | upper bound of Jaro-Winkler distance for fuzzy name matching |
| `method` (metab_match) | `fuzzy` etc. | passed to `cal_match` |
| `top_n` (metab_cor) | default 20 | top N metabolites by total abundance used as environmental variables |
| `microb_taxa_level` (metab_cor) | microbial taxonomic rank | default `Genus` |
| `auto_download` | default `false` | if the MetOrigin database is missing, returns `decision_required(reason:"datapack_required")`; download only after user confirmation (398 MB) |
| `db_path` | directory | MetOrigin extraction root, must contain `metorigindb_number/` and `metorigindb_source/` |

## detect

| Parameter | Values |
|---|---|
| `dataset` | microbiome dataset path; defaults to `outdir/dataset.rds` |
| `metab_dataset` | metabolome dataset path; defaults to `outdir/metab_dataset.rds` |

If neither exists, returns `no_dataset`.

## Transcriptome (`trans_*`)

| Parameter | Values | Notes |
|---|---|---|
| `trans_dataset` | path | defaults to `outdir/trans_dataset.rds` |
| `min_count` | default 10 | low-expression filtering: count threshold |
| `min_samples` | default 3 | minimum number of samples meeting the threshold |
| `group` | sample-table column name | e.g. `group` |
| `method` (trans_de) | `DESeq2-Wald` `DESeq2-LRT` `edgeR-QLF` `edgeR-LRT` `limma-voom` | |
| `ref_level` / `treat_level` | group levels | may be omitted for two groups; required for > 2 groups, otherwise `decision_required(reason:"contrast_required")` |
| `alpha` / `lfc_cutoff` | default 0.05 / **1** | volcano plot and significance criterion; GUI `trans_de_lfc_threshold` defaults to 1 |
| `covariates` (trans_de) | array of column names, optional | fixed-effect covariates placed before the design variable (`~ cov + ... + group`); columns must exist with no NA, otherwise `bad_covariates`; interaction terms / random effects are not supported |
| `lfc_shrink` (trans_de) | boolean, default `true` | only effective for `DESeq2-Wald` (`lfcShrink(type="normal")`); ignored for LRT |
| `analysis` (trans_enrich) | `ora` (default) / `gsea` | `gsea` requires `de_file` (the output table of `trans_de`) |
| `organism` (trans_enrich) | `hsa` (default) `mmu` `rno` `dre` `dme` `cel` `sce` `gga` `ssc` `bta` `ath` `osa` `zma`; legacy names `human` `mouse` `rat` `zebrafish` `yeast` `arabidopsis` accepted | the GUI's KEGG organism codes, mapped to `org.*.eg.db` |
| `key_type` | `SYMBOL` `ENSEMBL` `ENTREZID` etc. | converted with `bitr` when not ENTREZID |
| `ont` | `BP` `MF` `CC` `ALL` | GO branch |
| `genes` or `de_file` | array / CSV path | with `de_file`, filter significant genes by `alpha` |
| `pvalue_cutoff` / `qvalue_cutoff` | default 0.05 / 0.2 | enrichment significance thresholds (same as the GUI) |
| `simplify` | boolean, default `false` | GO ORA only and only when `ont` ≠ `ALL` (`clusterProfiler::simplify`, cutoff 0.7, Wang) |
| `use_universe` / `universe` | boolean, default `true` / array | ORA background gene set: the full `de_file` table first, otherwise all dataset genes; an explicit `universe` may be given |
| `rank_metric` (GSEA) | `auto` (default) `stat` `t` `signed_F` `signed_LR` `log2FoldChange` | GSEA ranking statistic; `auto` picks from the columns present in the DE table; random seed fixed at 123 |
| `kegg` / `kegg_code` | default true / the KEGG code of `organism` | KEGG branch |
| `net_type` (wgcna) | `unsigned` `signed` `signed hybrid`, default `signed` | network type (aligned with the GUI) |
| `cor_type` / `trait_cor` (wgcna) | `pearson` `bicor`, default `bicor` | network correlation / module-trait correlation |
| `filter_by` | `variance` (default) `mad` `mean` | variability metric for the top genes |
| `min_expr` | default 10 | mean-expression floor on raw counts |
| `ntop` (alias `top_var_genes`) | default 5000 | number of top genes kept |
| `deep_split` | default 2 | `blockwiseModules` deepSplit |
| `power_max` / `r2_cut` | default 20 / 0.85 | upper power scanned / signed R² target |
| `power` | optional | explicit value overrides the automatic choice; otherwise the smallest power reaching the signed R² target (else the highest, flagged `power_compromise:true`) |
| `min_module_size` (wgcna) | default 30 | |
| `merge_cut_height` | default 0.25 | |
| `max_block_size` (wgcna) | default 5000 | `blockwiseModules` block size; reduce when memory is tight |

**Note**: `DESeq2::vst()` refuses to run with fewer than `nsub` genes (default 1000). The GUI's `trans_vst_matrix()` proactively uses `varianceStabilizingTransformation()` when `nrow < 1000`; the skill reuses that function and returns `vst_method` (`vst` / `VST`) in the response. There is no additional silent fallback.

`n_significant` of `trans_de` = `padj < alpha` **and** `|log2FC| >= lfc_cutoff` (same criterion as the volcano plot); `diff` uses only `p_adj < alpha`.

## Metagenome / multi-omics / genome

| Parameter | Values | Notes |
|---|---|---|
| `db` (metagenome_import) | `MetaCyc` `KEGG` `Gene` | passed to `humann2meco` |
| `metagenome_dataset` (metagenome_cor) | path | metagenome species-abundance dataset, must contain a `Genus` column |
| `genus` (metagenome_cor) | string | both sides are filtered by that genus before computing ASV–species correlations; the `g__` prefix is stripped automatically |
| `ref_fasta` / `query_fasta` (blast) | paths | `query_fasta` defaults to the dataset's `rep_fasta` |
| `evalue` / `min_identity` / `max_target_seqs` / `num_threads` (blast) | — | defaults 1e-5 / 70 / 5 / 4 |
| `blast_bin` | directory | defaults to the app's `resources/blast/bin`; if not runnable, point it at a working BLAST+ |
| `files` | array | in order: feature, sample, match tables |
| `ncomp` (multiomics_integrate) | default 2 | number of DIABLO components |
| `keepX` | array | number of variables kept per block |
| `preprocess` | default `clr` | preprocessing method |
| `pseudocount` / `filter_freq` / `weight` | default 1 / 0.1 / 0.1 | |
| `blocks` (multiomics_plspm) | object | `{"Soil":["pH","SOM"],"Plant":["TN"]}`; indicators must be numeric columns |
| `path` | 2D array | `[["from","to"]]`, by block name |
| `modes` | array | default all `A`; count must match the number of blocks |
| `boot` / `boot_runs` | default true / 200 | PLS-PM bootstrap |
| `taxon` (genome_download) | string | e.g. `Escherichia coli` |
| `refseq_only` / `annotated_only` | default true | NCBI filters |
| `limit` | default 5 | maximum number of candidates / downloads |
| `download` | default false | the GUI uses two steps: list candidates/metadata first, then `download=true` after user confirmation |
| `include` | array | passed to `ncbi_download_genome`, default `genome` |
| `genomes_dir` (genome_annot) | directory | defaults to `outdir/genomes` |
| `out_dir` (genome_download) | directory | genome output directory, defaults to `outdir/genomes` |
| `timeout` (genome_download) | default 600 | per-genome download timeout (seconds) |
| `blast_tool_path` (func_tax4fun2) | directory | Tax4Fun2's BLAST+ path; defaults to the app bundle. Note that the `blast` tool uses the parameter name `blast_bin` |
| `temp_folder` (func_tax4fun2) | directory | intermediate-file directory, defaults to `outdir/tax4fun2_tmp` |

## Julia backend (parameter-level switches)

For a per-method backend comparison, see the "Julia backend" section of `SKILL.md`; this section lists only switches that affect behavior:

| Switch | Effect |
|---|---|
| `MICROECOSHINY_NULLMODEL_ENGINE=r` | force null models onto R (same switch as the GUI); `options(microecoshiny.nullmodel.engine = "r")` also works |
| `skip_julia` of `probe` | set `true` to skip the Julia startup probe (saves 30–50 s on a cold cache; little difference on a warm cache); `julia_version` / `nullmodel_julia` then return `null` |
| BLAST of `func_tax4fun2` | uses the portable BLAST+ (not Julia); failure returns `tax4fun2_failed` |

Environment injection is done at startup by `scripts/mec.R` (`PATH` + `JULIA_DEPOT_PATH` + `JULIA_PROJECT`).

## Version comparison

| Item | 0.4.3 | 0.4.4 (source) |
|---|---|---|
| `detect_file_roles` | content first (qza reads metadata.yaml) | same |
| `build_microtable_from_roles` | handles tables only; `.qza` goes through `qiime2meco` | same |
| `trans_nullmodel` | `group` must be paired with `select_group` | same |
| `trans_mst` | a provenance wrapper (`sources`/`sinks`), **not** a minimum spanning tree | same |
| `trans_venn` | input is an abundance matrix; `ratio` accepts only `NULL`/`seqratio`/`numratio`/`both` | same |
