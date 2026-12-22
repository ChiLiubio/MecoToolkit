# Method Contract (based on the microecoshiny source)

> Single source of truth: `MEC_GUI_CONTRACT` in `scripts/contract.R`. This file is its human-readable version.
> **The UI `choices` in `mod_*.r` and the server-side `method_map` are authoritative, not `app_config$*`.**
> The two often differ: for example, the `diff` UI has `one-way anova` / `maaslin3`, while `app_config$diff_methods`
> has `anova` / `maaslin2`.

## 1. Three hard rules

1. **Values must fall inside the contract**. If a request contains a value outside the contract, return `decision_required`
   (`reason:"not_in_gui"`) listing the GUI-supported values plus an option meaning "I confirm I want a non-GUI value".
   Only after the user confirms does resending with `allow_non_gui: true` execute it, and the response carries `non_gui: true`.
2. **Inside the contract but `implemented:false`** → return `decision_required` (`reason:"not_implemented"`),
   telling the user explicitly that "the GUI has it, the skill does not yet". Accepting it and silently ignoring it is forbidden.
3. **No method substitution at runtime**. Whenever a method/backend change is needed (Julia missing for FlashWeave,
   too few samples, `pNST` without a tree, a Julia metric failure, missing formula, ambiguous grouping column, etc.),
   always return `decision_required` + `options` for the user to choose.

The legacy downgrade path is allowed only when the user explicitly sets `allow_fallback: true`; in that case the response must carry
`degraded: true` + `degraded_from`, and your reply must state "you asked for X, but Y was actually run".

## 2. Contract table (UI values)

| tool | Parameter | GUI values | Source location | Notes |
|---|---|---|---|---|
| `alpha` | `measures` | `Observed` `Chao1` `ACE` `Shannon` `Simpson` `Pielou` `InvSimpson` `Fisher` `Coverage` | `app_config.r: alpha_measures`; `mod_alpha.r` measure selectize | — |
| `alpha_diff` | `method` | `KW` `KW_dunn` `wilcox` `t.test` `one-way anova` `multi-anova` `scheirerRayHare` `lm` `lme` | `mod_alpha.r` diff_method_multi + diff_method_single | `one-way anova`/`multi-anova` -> upstream `anova`; `lm`/`lme`/`multi-anova`/`scheirerRayHare` need `formula` |
| `alpha_diff` | `p_adjust_method` | `none` `bonferroni` `holm` `BH` `BY` `hochberg` | `mod_alpha.r: p_adjust_method` | — |
| `beta` | `methods` | `bray` `jaccard` `aitchison` `euclidean` `canberra` `manhattan` `gower` | `app_config.r: beta_measures`; `mod_beta.r` | — |
| `beta` | `ordination` | `PCoA` `NMDS` `PCA` `DCA` | `app_config.r: ordination_methods` | — |
| `beta` | `tests` | `permanova` `anosim` `betadisper` `group_distance` | four tabs of `mod_beta.r` | failures are no longer silently skipped |
| `network` | `network_method` | `FlashWeave` `SpiecEasi` `sparcc` `spearman` `pearson` `beemStatic` | `mod_network.r: net_network_method` | the three correlation methods map to internal `COR` + `cor_method`; `gcoda` is not in the UI |
| `network` | `cor_method` | `pearson` `spearman` `sparcc` | same as above | `bicor`/`cclasso`/`ccrepe` are non-GUI |
| `network` | `spiecEasi_method` | `mb` `glasso` | `mod_network.r: net_spieceasi_method` | — |
| `network` | `network_backend` | `auto` (default) `julia` `r` | not a UI control; `mod_network.r` decides the backend via `julia_available()` | `auto` = GUI behavior (Julia first, R only if Julia is unavailable); `julia` is valid only for sparcc/spearman/pearson/SpiecEasi/beemStatic/FlashWeave; `r` cannot be used with FlashWeave (Julia-only). Invalid combinations return `decision_required` / `unsupported_option` |
| `network` | `module_method` | nine igraph community-detection methods | `mod_network.r: module_method` | see `contract.R` |
| `nullmodel` | `metrics` | `betaNTI` `betaMPD` `NRI` `NTI` `NST` `Cscore` | six tabs of `mod_nullmodel.r` | — |
| `nullmodel` | `null_model` | `taxa.labels` `richness` `frequency` `sample.pool` `phylogeny.pool` `independentswap` `trialswap` | `mod_nullmodel.r: null_model_opts` | — |
| `nullmodel` | `nst_method` | `tNST` `pNST` | `mod_nullmodel.r: null_nst_method` | `pNST` needs a tree |
| `nullmodel` | `nst_test_method` | `nst.boot` `nst.panova` | `mod_nullmodel.r: null_nst_test_method` | implemented; needs `group` |
| `env_cor` | `method` | `pearson` `spearman` `kendall` `maaslin` | `mod_env.r: cor_method` | — |
| `env_cor` | `p_adjust_method` / `p_adjust_type` | `fdr` `holm` `bonferroni` `none` `BH` `BY`; `All` `Taxa` `Env` | `mod_env.r` | — |
| `env_ord` | `method` | `RDA` `dbRDA` `CCA` | `mod_env.r: ord_method` | the upstream spelling is `dbRDA`, not `db-RDA` |
| `env_mantel` | `method` | `pearson` `spearman` `kendall` | `mod_env.r: mantel_method` | — |
| `diff` | `method` | `KW` `KW_dunn` `wilcox` `t.test` `scheirerRayHare` `one-way anova` `multi-anova` `lefse` `rf` `metastat` `metagenomeSeq` `ALDEx2_t` `ALDEx2_kw` `DESeq2` `edgeR` `lm` `betareg` `lme` `glmm` `glmm_beta` `ancombc2` `linda` `maaslin3` | `mod_diff.r: diff_method radioButtons` | `one-way anova`/`multi-anova` -> `anova`; `maaslin3` -> `maaslin2` -> `maaslin` |
| `diff` | `p_adjust_method` | `fdr` `holm` `bonferroni` `none` `BH` `BY` | `mod_diff.r` | — |
| `niche` | `method_breadth` / `method_overlap` | `levins` `OMI` `hypervolume` `TPD`; `pianka` `OMI` `hypervolume` `TPD` | `mod_niche.r` | no `schoener` |
| `rarefy` | `method` | `rarefy` `SRS` | `mod_rarefy.r: rarefy_method` | implemented via `rarefy_run()` |
| `rarefy` | `measures` | same as `alpha$measures` | `mod_rarefy.r` | — |
| `preprocess` | `norm` | `rarefy` `SRS` `clr` `rclr` `GMPR` `CSS` `TSS` `eBay` `TMM` `DESeq2` `Wrench` `RLE` | `mod_norm.r` + `app_config$norm_methods` | — |
| `preprocess` | `transform` | `log` `AST` `total` `max` `frequency` `normalize` `range` `standardize` `pa` `chi.square` `hellinger` `log10` `log1p` `pareto` | `mod_norm.r` + `app_config$trans_methods` / `metab_trans_methods` | metabolome uses `metab_trans_methods` (incl. `log10` `log1p` `pareto`) |
| `ml` | `method` | `rf` `svmRadial` `svmLinear` `logreg` `xgbLinear` `lasso` `enet` `gbm` `nb` `knn` `rpart` `bstTree` | `mod_ml.r: ml_train_method` | — |
| `ml` | `tc_method` | `repeatedcv` `cv` `boot` `LOOCV` `LGOCV` `none` | `mod_ml.r: ml_tc_method` | — |
| `trans_de` | `method` | `DESeq2-Wald` `DESeq2-LRT` `edgeR-QLF` `edgeR-LRT` `limma-voom` | `mod_trans_de.r: methods` | — |
| `trans_enrich` | `analysis` | `ora` `gsea` | `mod_trans_enrich.r` ora_tab / gsea_tab | — |
| `trans_wgcna` | `net_type` | `unsigned` `signed` `signed hybrid` | `mod_trans_wgcna.r: wgcna_net_type` | — |
| `trans_wgcna` | `cor_type` | `pearson` `bicor` | `mod_trans_wgcna.r: wgcna_cor_type` | — |
| `trans_wgcna` | `trait_cor` | `pearson` `bicor` | `mod_trans_wgcna.r: wgcna_mt_cor` | — |
| `trans_wgcna` | `filter_by` | `variance` `mad` `mean` | `mod_trans_wgcna.r: wgcna_filter_by` | — |
| `metab_mva` | `method` | `PCA` `PLS-DA` `OPLS-DA` | `mod_metab_mva.r: mva_method` | OPLS-DA supports only two groups |
| `func_tax4fun2` | `database_mode` | `Ref99NR` `Ref100NR` | `mod_func.r: func_t2k_database_mode` | `min_identity` is a percentage 80–100 |
| `func_faprotax2` | `mode` | `taxonomy` `sequence` | `mod_func.r: func_fa2_mode` | `sequence` requires `rep_fasta` |
| `func_faprotax2` | `normalize` | 8 values, see `params.md` | `mod_func.r: func_fa2_normalize` | — |
| `func_faprotax2` | `hsp_algorithm` | `config` `Markov` `binomial` `empirical_probabilities` `max_parsimony` `nearest_neighbor` `naive` | `mod_func.r: func_fa2_algorithm` | — |
| `func_faprotax2` | `unknown_ref_states` | `config` `omit` `absent` `present` | `mod_func.r: func_fa2_urs` | — |
| `func_faprotax2` | `placement_failure` / `placement_rate_model` | `omit_otus` `error`; `mean` `free` | `mod_func.r` | sequence mode only |
| `metab_pathway` | `db_type` | `kegg` `metacyc` `reactome` `custom` | `mod_metab_pathway.r` | — |

## 2.5 Julia-first principle (network / nullmodel / feast)

The GUI is designed so that **whenever Julia is available, Julia computes first** and R is only a fallback. The skill must
reproduce this: it must not bypass Julia just because an R package can run, because that would produce different numbers
from the interface.

Exception (since 2026-12-06): `nullmodel` `Cscore`, `feast` (source tracking) and `batch_correct` (batch correction) have
**Julia kernels only**, with no R fallback. When the kernel is unavailable, `Cscore` returns `decision_required`, `feast`
returns `no_sourcetrack`, and `batch_correct` returns `no_conqur`; approximating with `cal_Cscore()` /
`FEAST::FEAST()` / `ConQuR::ConQuR()` is not allowed.

| Method | GUI's Julia implementation | Julia package | R fallback |
|---|---|---|---|
| `network` `sparcc` | `sparcc_boot(counts; n_iter, n_boot, n_perm, th, xiter, n_threads)` | `SparCC` | microeco + NetCoMi |
| `network` `spearman` | `spearman(counts; compute_p = true)` | `Spearman` | WGCNA / built-in pairwise |
| `network` `pearson` | `pearson(counts; vars=:cols, pvalue=:student, diagonal=:zero)` | `PearsonCor` | WGCNA / built-in pairwise |
| `network` `SpiecEasi` | `spiec_easi(counts; method, seed=1)` → weight matrix | `SpiecEasi` | SpiecEasi R package |
| `network` `beemStatic` | `func_EM(data; nthreads, spnames)` → `b_est` | `BeemStatic` | beemStatic R package |
| `network` `FlashWeave` | `learn_network(...)` | `FlashWeave` | **none** |
| `nullmodel` `betaNTI`/`betaMPD`/`NRI`/`NTI` | `nm_julia_ses()` / `nm_julia_alpha()` | `NullModel` | microeco / iCAMP |
| `nullmodel` `NST` | — (R implementation: `cal_NST`) | — | microeco (**not** Julia) |
| `nullmodel` `Cscore` | `nm_julia_cscore(comm; groups, normalise=TRUE)` | `NullModel` | **none** |
| `feast` (source tracking) | `st_julia_run(counts, metadata; coverage, flag, em_iterations)` | `SourceTrack` | **none** (the FEAST R package is no longer required) |
| `batch_correct` (batch correction) | `cq_julia_invoke(mt; batch_col, batch_ref, cov_cols, mode, simple_match, logistic_lasso, quantile_type, lambda_quantile, interplt, delta, taus, seed)` / `cq_julia_tune(...)` | `ConQuR` | **none** |

- Parameter defaults for the three correlation methods must match the GUI `numericInput` widgets: `sparcc_iter=20`,
  `sparcc_boot=100`, `sparcc_perm=100`, `sparcc_th=0.1`, `sparcc_xiter=10`, `threads=1`.
  Values outside the GUI control ranges (iter 1–200, boot 0–10000, perm 1–10000, th 0–1, xiter 1–100, threads 1–64) return `bad_param`; no silent clamping.
- Graph-construction parameters are validated against the GUI ranges as well: `cor_cut` 0–1, `p_thres` 0–0.1, `p_adjust` ∈ `fdr/holm/bonferroni/none/BH/BY`.
- Graph construction still goes through `cal_network(network_method="COR")`: Julia only computes the `cor`/`p` matrices;
  thresholds `cor_cut=0.6`, `p_thres=0.05`, `p_adjust=fdr`, `COR_weight=TRUE`,
  `COR_optimization=FALSE` are applied on the R side (consistent with the GUI's graph parameters).
- When a Julia run fails, **do not switch to R automatically**: return `decision_required(reason="julia_network_failed")`
  and let the user choose "use R (result marked degraded)" or "change method".
- `network_backend="r"` is an explicitly chosen fallback path; the response must carry `degraded:true`.

## 3. Present in the GUI but not yet in the skill (report it as-is; do not pretend support)

| GUI capability | Source | Status |
|---|---|---|
| rcBray in `nullmodel` (`cal_rcbray`, with a separate null.model option) | `mod_nullmodel.r` / `mod_skills_assembly.r` | not implemented; requesting `metrics=["rcBray"]` returns `decision_required(reason:"not_implemented")` (not `not_in_gui`) |
| Environmental-factor difference tests in `env` (`env diff_*`) | `mod_env.r` diff_p_adjust_method / diff_plot_type | not implemented |
| Module comparison in `network` (`mn_dist_diff_method` / `mn_coh_diff_method`) | `mod_network.r` | not implemented |
| `prep_method` / `tk_test` of `multiomics_integration` | `mod_multiomics_integration.r` | not verified |
| `mod_cloud` Cloud Computing (genome annotation Bakta / metabolic gapseq+SMETANA / community metabolic simulation gapseq+dFBA / community steady-state MICOM+ctFBA; VIP + online account only) | `mod_cloud.r` / `fct_compute.r` / `fct_community.r` | not provided (cloud-only, not a local capability); returns `not_implemented`; never approximate locally |
| `mod_community_intro` / `mod_metab_sim_intro` landing pages | `mod_community_intro.r` / `mod_metab_sim_intro.r` | GUI navigation pages only |

When these capabilities appear in a request, return `decision_required` / `not_implemented`; do not substitute an approximation.

## 4. Decision protocol (`decision_required`)

```json
{
  "ok": false, "executed": false,
  "error": "decision_required",
  "decision_required": true,
  "reason": "not_in_gui | not_implemented | formula_required | group_required | contrast_required | test_failed | pair_failed | feature_selection_failed | datapack_required | julia_unavailable | julia_network_failed | julia_metric_failed | pNST_needs_tree | unsupported_option | ...",
  "gui_module": "mod_network",
  "message": "Plain-language explanation: why it cannot run directly and what the GUI would do in this situation",
  "options": [
    {"id": "use_COR_spearman", "label": "Switch to COR (spearman)", "patch": {"network_method": "spearman"}},
    {"id": "allow_fallback", "label": "I accept a downgrade", "patch": {"allow_fallback": true}}
  ],
  "violations": [{"param": "network_method", "value": ["gcoda"], "allowed": ["FlashWeave", "…"], "src": "…"}]
}
```

**Handling requirements**:

- Present `message` and `options[].label` to the user verbatim; **do not pick one and continue yourself**;
- after the user chooses, merge that option's `patch` into the original request and resend;
- for `reason:"not_in_gui"`, tell the user explicitly that "this value is not available in the interface and we continue only after confirmation";
- for `reason:"not_implemented"`, tell the user explicitly that "the GUI supports it, the current skill does not yet", and do not pretend it was done.

## 5. Parameters not yet verified (no GUI-equivalence guarantee)

- the `env_group` grouping cap of `env_vpa` (the GUI uses a prompt rather than a dropdown)
- numerical defaults of `ml` such as `prop_train` / `max_runs` / `tuneLength` / `max_mtry` / `ntree` (filled in the handlers with GUI defaults, but not itemized in the contract)
- numerical parameters of `multiomics_integrate` such as `preprocess` / `keepX` / `pseudocount`
- the `include` sub-items of `genome_download`

These parameters do not trigger `not_in_gui` interception. The documentation **does not guarantee** bit-for-bit parity with the GUI; when the contract needs to be extended, add `src` entries one by one from `mod_*.r`.
