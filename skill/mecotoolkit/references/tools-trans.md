# Transcriptome Tool Table

> Defaults are in `gui-parity.md`. All calls go through `mec.py` (see SKILL.md §0). Import transcriptome data with `domain=transcriptome`; it is written to `trans_dataset.rds`.

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `trans_qc` | Low-expression filtering + VST + PCA + distance heatmap | `min_count`, `min_samples`, `group` | VST matrix / QC table / two plots |
| `trans_de` | Differential expression | `method`, `group`, `ref_level`, `treat_level`, `alpha`, `lfc_cutoff`, `covariates`, `lfc_shrink` | `trans_de_<method>.csv` + volcano plot |
| `trans_enrich` | GO / KEGG over-representation (ORA) and GSEA | `analysis`(ora/gsea), `organism`, `key_type`, `ont`, `genes` or `de_file`, `pvalue_cutoff`, `qvalue_cutoff`, `simplify`, `use_universe`, `universe`, `rank_metric` | `trans_enrich_GO_*.csv` / `trans_enrich_KEGG.csv` / `trans_enrich_GSEA_*.csv` |
| `trans_wgcna` | Co-expression modules | `net_type`, `cor_type`, `min_expr`, `filter_by`, `ntop`, `deep_split`, `min_module_size`, `merge_cut_height`, `power_max`, `r2_cut`, `trait_cor`, `max_block_size`, `power` | module table / module-trait table / plots |

`trans_de` `method` values: `DESeq2-Wald` / `DESeq2-LRT` / `edgeR-QLF` / `edgeR-LRT` / `limma-voom`. All three methods call the same GUI functions `trans_run_deseq2()` / `trans_run_edger()` / `trans_run_limma()`.

The output CSV is a clean gene-level table (`log2FoldChange` / `logCPM` / `padj` / ...). `n_significant` uses the same criterion as the volcano plot (`padj < alpha` and `|log2FC| >= lfc_cutoff`), and the `summary` field comes from the upstream wrapper.

`trans_de` notes:

- `covariates` (optional, array of column names): fixed-effect covariates (e.g. batch, sex, donor), placed before the design variable (`~ cov + ... + group`); columns must exist in the sample table and have no missing values, otherwise `bad_covariates`. Interaction terms and random effects are not supported yet.
- `lfc_shrink` (default `true`): effective for `DESeq2-Wald` only; equivalent to the GUI's `lfcShrink(type = "normal")`; ignored for `DESeq2-LRT`.
- For multi-level grouping only the selected `ref_level` and `treat_level` groups are compared (same as the GUI).

`trans_enrich` notes:

- `organism` uses the GUI's KEGG organism codes: `hsa` (default) / `mmu` / `rno` / `dre` / `dme` / `cel` / `sce` / `gga` / `ssc` / `bta` / `ath` / `osa` / `zma`; legacy names `human` / `mouse` / `rat` / `zebrafish` / `yeast` / `arabidopsis` are still accepted.
- `analysis="ora"` (default): needs `genes` or `de_file` (significant genes filtered by `alpha`); `use_universe` defaults to `true` — the background gene set takes the full `de_file` table first (= genes actually tested), otherwise all dataset genes, or an explicit `universe`; `simplify=true` deduplicates GO ORA terms (only for `ont` BP/MF/CC, not `ALL`).
- `analysis="gsea"`: requires `de_file` (the output table of `trans_de`); `rank_metric` defaults to `auto` (picked from `stat` / `t` / `signed_F` / `signed_LR` / `log2FoldChange` depending on the columns present); the random seed is fixed at 123 (same as the GUI). Outputs `trans_enrich_GSEA_GO_<ont>.csv` / `trans_enrich_GSEA_KEGG.csv`.
- Needs the `org.*.eg.db` package for the organism; when missing it returns `no_orgdb`. IDs are converted to ENTREZID through `clusterProfiler::bitr`.

`trans_wgcna` notes:

- Defaults aligned with the GUI: `net_type="signed"` (`unsigned` / `signed` / `signed hybrid`), `cor_type="bicor"` (`bicor` / `pearson`), `trait_cor="bicor"`, `filter_by="variance"` (`variance` / `mad` / `mean`), `ntop=5000`, `min_expr=10`, `deep_split=2`, `min_module_size=30`, `merge_cut_height=0.25`, `max_block_size=5000`, `power_max=20`, `r2_cut=0.85`.
- Pipeline: low-expression filter → mean-expression floor `min_expr` → top `ntop` by variability → VST → soft threshold (smallest power whose signed R² `-sign(slope) * SFT.R.sq` reaches `r2_cut`; otherwise the highest, flagged `power_compromise:true`) → network → module-trait correlation (grey excluded). An explicit `power` overrides the automatic choice.
- `WGCNA` must be attached (`library(WGCNA)`): with only `requireNamespace`, the internal `cor()` in `blockwiseModules` resolves to `stats::cor` and raises `unused arguments (weights.x=...)`.

Other notes:

- `DESeq2::vst()` refuses to run with fewer than `nsub` (1000) genes. The GUI's `trans_vst_matrix()` uses `varianceStabilizingTransformation()` when `nrow < 1000`; the skill reuses that function and returns `vst_method` (`vst` / `VST`) in the `trans_qc` response, with no extra silent fallback.
- The first column of a transcriptome annotation table is `gene_id`: `read_taxonomy_file` does not make it the row names. The transcriptome branch of `import` already applies the GUI's four-step handling (rebuild row names / deduplicate / fill NA / reorder); building a table by bypassing that branch trims genes down to single digits.

## Typical workflow

`import(domain=transcriptome)` → `trans_qc` → `trans_de(edgeR-QLF)` → `trans_enrich` → `trans_wgcna`

With confounders such as batch: `trans_de(..., covariates=["batch"], lfc_shrink=true)`; GSEA: `trans_enrich(analysis="gsea", de_file="<outdir>/trans_de_edgeRQLF.csv")`.
