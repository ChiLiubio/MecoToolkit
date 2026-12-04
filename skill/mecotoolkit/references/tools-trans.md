# Transcriptome Tool Table

> Defaults are in `gui-parity.md`. All calls go through `mec.py` (see SKILL.md §0). Import transcriptome data with `domain=transcriptome`; it is written to `trans_dataset.rds`.

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `trans_qc` | Low-expression filtering + VST + PCA + distance heatmap | `min_count`, `min_samples`, `group` | VST matrix / QC table / two plots |
| `trans_de` | Differential expression | `method`, `group`, `ref_level`, `treat_level`, `alpha`, `lfc_cutoff` | `trans_de_<method>.csv` + volcano plot |
| `trans_enrich` | GO / KEGG over-representation analysis | `organism`, `key_type`, `ont`, `genes` or `de_file` | `trans_enrich_GO_*.csv` / `_KEGG.csv` |
| `trans_wgcna` | Co-expression modules | `min_module_size`, `merge_cut_height`, `top_var_genes` | module table / module–trait table / plots |

Values for `trans_de` `method`: `DESeq2-Wald` / `DESeq2-LRT` / `edgeR-QLF` / `edgeR-LRT` / `limma-voom`.

The output CSV is a clean gene-level table (`log2FoldChange` / `logCPM` / `padj` / ...). `n_significant` uses the same criterion as the volcano plot (`padj < alpha` and `|log2FC| >= lfc_cutoff`), and the `summary` field comes from the upstream wrapper.

Notes:

- `trans_enrich` needs the corresponding `org.*.eg.db` package; when it is missing, the skill returns `no_orgdb` (not a crash).
- `trans_wgcna` first takes the top N genes by variance to control TOM memory usage.
- `DESeq2::vst()` refuses to run with fewer than `nsub` (1000) genes. The GUI's `trans_vst_matrix()` uses `varianceStabilizingTransformation()` when `nrow < 1000`; the skill reuses that function and returns `vst_method` (`vst` / `VST`) in the `trans_qc` response, with no extra silent fallback.
- `WGCNA` must be attached (`library(WGCNA)`): with only `requireNamespace`, the internal `cor()` in `blockwiseModules` resolves to `stats::cor` and raises `unused arguments (weights.x=...)`.
- The first column of a transcriptome annotation table is `gene_id`: `read_taxonomy_file` does not make it the row names. The transcriptome branch of `import` already applies the GUI's four-step handling (rebuild row names / deduplicate / fill NA / reorder); building a table by bypassing that branch trims genes down to single digits.

## Typical workflow

`import(domain=transcriptome)` → `trans_qc` → `trans_de(edgeR-QLF)` → `trans_enrich` → `trans_wgcna`
