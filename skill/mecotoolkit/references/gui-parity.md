# GUI Parity Table (module ↔ tool ↔ default parameters ↔ artifacts)

> When the user says "run it the way the interface does", this table is authoritative. `mod_id` values and categories come from `microecoshiny::app_config$module_categories`. The "Default" column records only values **actually read** from the inputs in `mod_*_server` — do not substitute `app_config$*` for UI defaults. An entry marked `—` is unverified: take the value from `params.md` instead of guessing.
>
> **UI choices often differ from `app_config$*`** (for example, the `diff` UI has `one-way anova`/`maaslin3`, while `app_config$diff_methods` has `anova`/`maaslin2`). The whitelist of methods is in `references/method-contract.md`.

## Microbiome (`module_categories` = Microbiome)

| GUI module | tool | GUI default / key inputs | Artifacts |
|---|---|---|---|
| `mod_dataprep` | `import` / `preprocess` / `split` / `merge` / `export` | after import: filtering, rarefaction, split/merge by group | `dataset.rds`, assorted CSVs |
| `mod_dataprep` "Batch correction" tab (`mod_batchcorr`) | `batch_correct` | **built-in ConQuR (Julia only, no R fallback)**; `batch_col` + `batch_ref` required (standard), `run_mode` standard/tune, `mode` conqur/conqur_libsize, `taus` three presets (199/99/399), `seed` default 123, `nthreads` default CPU-1; tune defaults to all levels as candidate reference batches, prevalence 0–1, step 0.1 | **new dataset** `*_conqur.rds` + diagnostics / run-stat tables; in the GUI it is called `<source>_conqur` and set as the active dataset |
| `mod_abund` | `abund` | taxonomic ranks: `Kingdom…Genus/Species/OTU` | `abund_<rank>.csv` |
| `mod_alpha` | `alpha` / `alpha_diff` | measures: Observed / Chao1 / ACE / Shannon / Simpson / Pielou / InvSimpson / Fisher / Coverage | `alpha_diversity.csv`, `alpha_diff.csv` |
| `mod_beta` | `beta` | distances: bray / jaccard / aitchison / euclidean / canberra / manhattan / gower; ordination: PCoA / NMDS / PCA / DCA | coordinate table + test CSVs |
| `mod_composition` | `composition` | taxonomic level + number of taxa shown + plot type (bar / heatmap / pie) | composition table + plots |
| `mod_core` | `core` | ranks: OTU / Phylum / Class / Order / Family / Genus / Species; frequency + relative-abundance threshold | `core_<rank>.csv` |
| `mod_diff` | `diff` | UI methods: `KW` `KW_dunn` `wilcox` `t.test` `scheirerRayHare` `one-way anova` `multi-anova` `lefse` `rf` `metastat` `metagenomeSeq` `ALDEx2_t` `ALDEx2_kw` `DESeq2` `edgeR` `lm` `betareg` `lme` `glmm` `glmm_beta` `ancombc2` `linda` `maaslin3`; `alpha` default 0.05 | `diff_<method>.csv` |
| `mod_env` | `env_cor` / `env_ord` / `env_mantel` / `env_vpa` / `env_autocor` | environmental columns + taxonomic level; ordination RDA / CCA | correlation / ordination / partitioning tables + plots |
| `mod_network` | `network` | GUI: `FlashWeave` / `SpiecEasi` / `sparcc` / `spearman` / `pearson` / `beemStatic`; the three correlation methods map to `COR`. **Julia first**: sparcc/spearman/pearson use `SparCC`/`Spearman`/`PearsonCor`, SpiecEasi/beemStatic use Julia packages, FlashWeave is Julia-only. `sparcc` defaults: iter=20 / boot=100 / perm=100 / th=0.1 / xiter=10 / threads=1. `taxa_level` default Phylum; `filter_thres=0.0001`; `cor_cut=0.6`, `p_thres=0.05`, `p_adjust=fdr` | `network_nodes/edges/attr/modules.csv` + `network.png` |
| `mod_nullmodel` | `nullmodel` | single-group analysis (`select_group`); `runs` defaults by metric: betaNTI/betaMPD 1000, NRI/NTI 999 (implemented); `null.model=taxa.labels`; `abundance.weighted`: betaNTI/betaMPD **TRUE**, NRI/NTI **FALSE**; `nworker=1`; NST significance `nst.boot/nst.panova` implemented; **since 2026-12-06 Cscore runs on the built-in Julia kernel** (no R fallback; `cscore_group` maps to the GUI grouping column) | one CSV per metric + `nullmodel_NST_test.csv` |
| `mod_func` | `func` / `func_spe` / `func_fr` / `func_tax4fun2` / `func_faprotax2` | FAPROTAX / NJC19 / FAPROTAX2 (Julia reference tree) / Tax4Fun2; Tax4Fun2's `min_identity` is a percentage (default 97), the default thread count is 1, it outputs pathway + KO tables, and `fri=true` additionally produces aFRI/rFRI | `func_*.csv` / `faprotax2_*.csv` |
| `mod_phylo` | `phylo` | layout fan / rect | `phylo_tree.png` |
| `mod_niche` | `niche` | niche breadth / overlap (pianka / OMI / hypervolume / TPD) | `niche_*.csv` |
| `mod_ml` | `ml` | random forest + Boruta feature selection; training proportion | importance / prediction / ROC + plots |
| `mod_feast` | `feast` | needs Source/Sink columns; **built-in SourceTrack engine (Julia only; the FEAST R package is no longer required)**; `source_sink_col`/`env_col` map GUI columns, `id_col` + `different_sources_flag` (default 1, requires IDs) is the different-sources mode, `coverage` 0/empty = automatic, `em_iterations` default 1000 | `feast_result.csv` (sink × source proportions) |
| `mod_blast` | `blast` | reference database + query; evalue / identity | `blast_hits.csv` / `blast_best.csv` |

## Metabolome

| GUI module | tool | GUI default / key inputs | Artifacts |
|---|---|---|---|
| `mod_metab_dataprep` | `import(domain=metabolome)` | metabolite IDs + annotation table | `metab_dataset.rds` |
| `mod_metab_diff` | `metab_diff` | methods same as `diff`; `taxa_level` default `OTU` | `metab_diff_<method>.csv` |
| `mod_metab_mva` | `metab_mva` | PCA / PLS-DA / OPLS-DA; `ncomp` | score table + ordination plot |
| `mod_metab_pathway` | `metab_pathway` | `db_type`: kegg / metacyc / reactome / custom (case-insensitive) | `metab_pathway*.csv` |

## Transcriptome

| GUI module | tool | GUI default / key inputs | Artifacts |
|---|---|---|---|
| `mod_trans_dataprep` | `import(domain=transcriptome)` | count matrix + gene annotation (first column `gene_id`) | `trans_dataset.rds` |
| `mod_trans_de` | `trans_de` | DESeq2-Wald / DESeq2-LRT / edgeR-QLF / edgeR-LRT / limma-voom; `alpha=0.05`, `lfc=1` (`trans_de_lfc_threshold` defaults to 1); `trans_de_covariates` covariates (fixed effects before the design variable); `trans_de_lfc_shrink` on by default (DESeq2-Wald only) | `trans_de_<method>.csv` + volcano plot |
| `mod_trans_enrich` | `trans_enrich` | ORA: GO (BP/CC/MF/ALL) / KEGG, needs `org.*.eg.db`; `ora_simplify_go` off by default (GO redundancy reduction); `ora_use_universe` on by default (background = genes actually tested in DE, falling back to QC-filtered / all features); GSEA: `gsea_db` go/kegg/custom with the ranking statistic generated from the DE result columns, seed 123; `enrich_organism` uses the 13 KEGG organism codes such as hsa | `trans_enrich_*.csv` |
| `mod_trans_wgcna` | `trans_wgcna` | `wgcna_input_method` default vst, `wgcna_ntop` 5000, `wgcna_filter_by` variance, `wgcna_min_expr` 10, `wgcna_net_type` signed, `wgcna_cor_type` bicor, `wgcna_power_max` 20, `wgcna_r2_cut` 0.85, `wgcna_deep_split` 2, `wgcna_min_module_size` 30, `wgcna_merge_cut` 0.25, `wgcna_max_block` 5000, `wgcna_mt_cor` bicor | module table + module–trait table + plots |

## Multiomics / Genome

| GUI module | tool | GUI default / key inputs | Artifacts |
|---|---|---|---|
| `mod_metab_microb` | `metab_match` / `metab_origin` / `metab_network` / `metab_cor` | needs the MetOrigin database (`metorigin_db`, 398 MB) | origin inference / network / correlation tables |
| `mod_multiomics_integration`, `mod_multiomics` | `multiomics_integrate` | DIABLO / sPLS; needs `mixOmics`, sample intersection ≥ 6 | feature table + circle / heatmap plots |
| `mod_plspm` | `multiomics_plspm` | `blocks` / `path` / `modes` | path coefficients + inner / outer model |
| `mod_genome_retrieve` | `genome_download` | `taxon` / `refseq_only` / `limit`; `download=false` lists candidates only | candidate table or download directory |
| `mod_genome_annot` | `genome_annot` | GBFF directory | feature table + KO counts |
| `mod_genome_compare` | `blast` (combination) | homology alignment of two genome sets | `blast_best.csv` |

## Skills-type modules (not wrapped individually)

`mod_autotable` / `mod_sampletable` / `mod_multifactor` / `mod_diffcompare` / `mod_skills_crossdiff` / `mod_skills_groupscreen` / `mod_skills_envrank` / `mod_assembly` / `mod_kb` are essentially "summarize existing results into tables" or non-analysis modules. Implement them with the combinations in the Skills summary section of `references/tools-microbiome.md`; do not invent new methods.

> **The value whitelist is not in this file**: "which values are allowed for each parameter and which source location they come from" is in `references/method-contract.md`, enforced at runtime by `scripts/contract.R`. This file covers only module ↔ tool mapping and defaults.

## Known gaps (report them as they are; do not paper over them)

| GUI capability | Skill status | Handling |
|---|---|---|
| `network` `kendall` | microeco has no kendall | returns `bad_cor_method`; suggest `spearman` |
| `cclasso` in `network_cor_methods` | available (`cor_method=cclasso`, via microeco) | can be used directly |
| GUI `sparcc` / `spearman` / `pearson` | **aligned**: Julia `SparCC` / `Spearman` / `PearsonCor`, R only as fallback | use directly; the NetCoMi fallback is used only with `network_backend="r"` (marked `degraded`) |
| GUI `SpiecEasi` / `beemStatic` | **aligned**: Julia `SpiecEasi` / `BeemStatic` | a Julia failure returns `julia_network_failed`; no automatic fallback to R |
| GUI `gcoda` | not in the UI; R fallback depends on NetCoMi | `not_in_gui` |
| GUI FlashWeave log panel | the skill writes logs to `flashweave.log` and includes `julia_log` in the response | equivalent |
| GUI `mod_norm` (standalone normalization module) | folded into the `norm` parameter of `preprocess` | equivalent, but the skill has no standalone norm tool |
| GUI `mod_kb` (knowledge base) | no corresponding tool | no guarantee |
| GUI `mod_cloud` (Cloud Computing: genome annotation Bakta / metabolic gapseq+SMETANA / community metabolic simulation gapseq+dFBA / community steady-state MICOM+ctFBA; top-level navigation since 2026-12-20) | cloud-only (VIP only, needs an online account); the skill is a local headless tool | `not_implemented`; say honestly that it is not provided and do not approximate locally |
| `mod_community_intro` / `mod_metab_sim_intro` (intro landing pages) | GUI navigation pages only | no corresponding tool |
| GUI `mod_preprocess` missing-value imputation tab and data transformation | folded into the `impute` + `impute_method` and `transform` parameters of `preprocess` | equivalent; `impute=true` writes a new dataset `<stem>_imputed.rds` |
