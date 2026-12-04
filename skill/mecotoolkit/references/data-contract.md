# Data Contract

> What each importer expects, how file roles are detected, the reference dimensions used for regression,
> and the known product defects that affect headless runs. The domain-specific sections below cover
> microbiome / metabolome / transcriptome inputs.

## Input file roles

Determined by `detect_file_roles()`, **content first, filename as fallback**:

| Role | How it is detected | Typical files |
|---|---|---|
| `feature` | `.qza` `metadata.yaml` is `FeatureTable[Frequency]`; for tables, whether the header is samples × features | `feature_table_filter.qza`, `feature_table.tsv` |
| `taxonomy` | `.qza` is `FeatureData[Taxonomy]`; or the filename contains taxon / annot | `taxonomy.qza`, `taxonomy.tsv` |
| `tree` | `.nwk` / `.tree` / `.newick`; `.qza` is `Phylogeny[Rooted]` | `rooted_tree.qza`, `tree.nwk` |
| `seq` | `.fasta` / `.fa` / `.fna`; `.qza` is `FeatureData[Sequence]` | `sequences_filter.qza`, `dna-sequences.fasta` |
| `sample` | the table's first header column is sample IDs and it contains grouping / environmental-factor columns | `Sample_info.xlsx` |
| `match` | an explicit ID mapping table | rare; used only for cross-dataset alignment |

Key points:

- **First come, first served within the same role**: when duplicate files of the same type are uploaded, the later one falls into `sample` or `unassigned` and does not overwrite the first.
- When the header cannot be read, filename keywords are used as a fallback, so keep `feature` / `taxonomy` / `sample` / `tree` / `seq` in filenames where possible.
- `.qza` detection does not look at the filename (artifact metadata has been read since 0.4.3), so renaming is safe.

## Numerical baselines (16S example dataset)

The `Protocol data/1.Amplicon` example directory (four qza files + `Sample_info.xlsx`) should yield, after `import`:

| Metric | Value |
|---|---|
| `n_samples` | 90 |
| `n_features` | 33,079 |
| `n_taxa_levels` | 7 (Kingdom → Species) |
| `total_reads` | 8,734,271 |
| `phylo_tree` tips | 33,079 |
| `rep_fasta` | 33,079 |
| Grouping columns | `Group` 6 levels × 15, `Cropping` 2, `Fertilization` 3, `Compartment` 3 |
| Numeric columns | pH / NO3 / NH4 / TN / PN / PC / SOM / AP / Resp / AK / EC / MN / MC / 16S-copy-num / ITS-copy-num |

Note: the raw feature table is **56,489 ASVs × 210 samples**, while `Sample_info.xlsx` has only 90 rows. After attaching the sample table, `tidy_dataset()` must run, trimming to 90 samples by intersection and removing zero-abundance ASVs. **If you obtain 56,489 × 210 or 56,489 × 90, `tidy` did not run** — the data is wrong; do not continue the analysis.

The `expect` option of `import` is the best place to assert these two values:

```json
{ "expect": { "n_samples": 90, "n_features": 33079 } }
```

## Automatic detection of grouping and numeric columns

`info` returns two candidate lists; the rules are in `mt_summary()` of `mec.R`:

- `group_cols`: character or factor columns with 2–20 levels and not all-identical values. Suitable as grouping variables.
- `numeric_cols`: numeric columns. Suitable for environmental-factor correlations, RDA and Mantel tests.

Automatic selection is a **fallback behavior**, not a judgment. When the user says "group by treatment" or "by block", first check `info`'s `sample_cols` to find the real column name and then pass `group`; do not rely on the default.

## Session files (GUI interoperability)

The GUI stores the current dataset in `<workdir>\.MecoToolkit\session_data.RData`. `load_session` reads that file directly, therefore:

- After the user has imported data and set the working directory in the interface, `load_session` can continue the analysis without re-importing.
- Conversely, `dataset.rds` produced by `import` is **not** written back to the GUI session; the interface cannot see it. For two-way synchronization, export explicitly and re-import into the GUI.
- `session_data.RData` may contain several objects; `load_session` finds the first `microtable` instance and reports `session_no_microtable` if none is found.

## Impact of known defects on route B

| ID | Symptom | Impact on route B |
|---|---|---|
| DEF-001 | progress / notifications during automatic import are in Chinese in English mode | **None**. Shiny is not involved and no notifications are produced |
| DEF-002 | Chinese remnants in tooltips / `<option>` elements | None. No interface is rendered |
| DEF-003 | manual QIIME2 import misses `tidy_dataset()`, producing 210 columns against 90 rows | **Present**. `import` explicitly calls `tidy_dataset()` after building the table and has an `expect` assertion, bypassing this defect |
| DEF-004 | inconsistent version display (0.2.0 vs 0.3.0) | None. Use `probe`'s `pkg_version` as the source of truth |

## Environment constraints

- If `api.mecotoolkit.com` is unreachable, news / forum / update checks fail. Route B does not trigger those modules and works offline.
- `Tax4Fun2` / `qiime2R` may not be installed; functional prediction and some QIIME2 reads are then degraded. Check `probe`'s package list instead of assuming availability.
- Non-ASCII paths: inputs are copied to an ASCII staging directory; an ASCII-only output directory is also recommended because `ggsave()` occasionally fails on non-ASCII paths.

## Metabolome data contract

### Input file roles (measured on the `Protocol data/3.Metabolome` example directory)

| File | `detect_file_roles` verdict | Notes |
|---|---|---|
| `Metabolome.xlsx` (61 columns × 160 rows) | `feature` | rows = metabolites, columns = samples; first column `Peak` becomes row names |
| `Metabolome_mapping.xlsx` | `taxonomy` | columns `HMDB_ID` `KEGG_ID` `Super Class` `Class` `Sub Class`, row names = metabolite names |
| `Sample_info.xlsx` | `sample` | 21 columns, 60 rows |

Resulting table: **159 metabolites × 60 samples**, `tax_table` with 5 columns, `sample_table` 60 × 20.

### Differences from the microbiome

| Item | Microbiome | Metabolome |
|---|---|---|
| `tax_table` columns | `Kingdom`…`Species` | `HMDB_ID` `KEGG_ID` `Super Class` `Class` `Sub Class` |
| `taxa_level` | taxonomic rank name / `OTU` | annotation column name / `OTU`; **there is no Genus** |
| Phylogeny | may have `phylo_tree`, `rep_fasta` | none |
| Beta distances | `bray` / `unifrac` etc. | `euclidean` and other conventional distances |
| Sample count | 90 | 60 (a subset of the microbiome dataset) |

Joint analyses take the **intersection of sample IDs** (60). Fewer than three returns `no_shared_samples` directly.

### Domain-detection rules

Criteria and priority of `detect`:

1. `tax_table` contains `HMDB_ID` / `KEGG_ID` / `Super Class` / `Sub Class` / `CAS` / `PubChem` → `metabolome`
2. Row names match `HMDB\d+` / `C\d{5}` / `CHEM\d+` / `LMDB\d+` / `mz` / `rt` → `metabolome`
3. `phylo_tree` / `rep_fasta` non-empty, or `tax_table` contains `Kingdom`/`Phylum`/`Order`/`Family`/`Genus` → `microbiome`
4. If none of the above, fall back conservatively to a column-count judgment

`Class` can appear on both sides (metabolome annotations use it too) and **must not be used as evidence** — this is a misclassification actually encountered in testing.

### Correspondence with the GUI

| GUI | `app_config` registration | Skill tool |
|---|---|---|
| Metabolome → differential analysis | `module_omics = "metabolome"` | `metab_diff` |
| Metabolome → multivariate analysis | same as above | `metab_mva` |
| Metabolome → pathway analysis | same as above | `metab_pathway` |
| Multi-omics joint → metabolite origin inference | `module_categories = "Multiomics"`, **`module_omics` deliberately not registered** | `metab_match` / `metab_origin` / `metab_network` |
| Multi-omics joint → metabolite–microbe correlation | same as above | `metab_cor` |

The GUI keeps datasets in `rv$workspace` and distinguishes the active one with `metab_active` / `rv$microtable`; the skill expresses this equivalently with the two files `metab_dataset.rds` / `dataset.rds`.

### Databases

| Name | Size | Purpose | Readiness criterion |
|---|---|---|---|
| `metorigin_db` | 398 MB | name matching + origin inference | `metorigindb_number/metorigindb_number.RData` plus a non-empty `metorigindb_source/` |

The KEGG pathway database ships with the package at `system.file("extdata","kegg_pathway_db","KEGG_pathway_db.RData", package="microecoshiny")` and needs no download. Mapping results are in `trans_metab$res_pathway_map` (`pathway_id/pathway_name/metab_id/metab_name`); `res_pathway` is NULL in 2.4.x.

### Runtime environment

On Windows, `Rscript` defaults to `LC_CTYPE=C`, and `jsonlite::toJSON` escapes non-ASCII characters into `<U+XXXX>`. `mec.R` switches to `.UTF-8` at startup, so error messages and non-ASCII paths are readable; keep the same setting when calling internal functions directly.

## Transcriptome data contract

### Input structure (measured on `extdata/demo_transcriptome.rda`)

| Object | Dimensions | Notes |
|---|---|---|
| `count_mat` | 1200 × 20 | rows = genes, columns = samples; **raw integer counts** |
| `gene_annot` | 1200 × 4 | `gene_id` `symbol` `ensembl` `genename` |
| `sample_df` | 20 × 2 | `group` (Control/Treatment), `batch` |

After `import(domain="transcriptome")`: `otu_table` 1200 × 20, `tax_table` 1200 × 4, `sample_table` 20 × 2.

### Three required alignments

1. **The first annotation column is `gene_id`**. `read_taxonomy_file()` does not make it the row names, so a direct `microtable$new(auto_tidy=TRUE)` trims 1,200 genes down to single digits (28 remained in testing) because the otu/tax row names have no intersection. The transcriptome branch of `import` reproduces the GUI's `trans_register_microtable()` four steps: rebuild row names → deduplicate → **fill in missing annotations (NA rows)** → reorder to match the count rows. The third step is the most critical: if only row names are rebuilt, genes missing from the annotation table are still dropped by `tidy_dataset()`. In testing, 1,000 annotation rows against 1,200 genes still yielded 1,200 genes after import, with "200 gene(s) had no annotation" in `warnings`.
2. **The expression matrix must contain integer counts**. VST/CPM-normalized values passed to `trans_de` are rejected as `not_counts`.
3. **Sample-table row names = expression-matrix column names**. If they disagree, `tidy_dataset()` trims samples.

### Dependencies and degradation

| Package | Purpose | When missing |
|---|---|---|
| `DESeq2` | VST, DESeq2 differential expression | `no_deseq2` |
| `edgeR` / `limma` | alternative differential methods | `no_edger` / `no_limma` |
| `WGCNA` | co-expression modules | `no_wgcna` |
| `clusterProfiler` | GO/KEGG | `no_clusterprofiler` |
| `org.Hs.eg.db` etc. | organism annotation | `no_orgdb` (with install hints) |
| `mixOmics` | DIABLO | `no_mixomics` |
| `plspm` | PLS-PM | `no_plspm` |

`vst()` errors when there are fewer than `nsub` genes (default 1000); the GUI's `trans_vst_matrix()` uses `varianceStabilizingTransformation()` on small data, and the skill reuses that function and returns `vst_method` in the response, with no extra silent fallback.
`WGCNA` must be attached with `library()`; with only `requireNamespace`, the internal `cor()` in `blockwiseModules` resolves to `stats::cor` and raises `unused arguments`.

### Genome (NCBI)

`ncbi_taxon_to_assemblies()` returns **`list(ok=, df=)`**, not a data frame; the columns of `df` are
`accession` `organism_name` `taxid` `source_database` `refseq_category` `assembly_level`
`annotated` `annotation_provider` `annotation_name` `total_sequence_length` `gc_percent`
`contig_n50` `ftp_path` `datasets_url`.

`genome_download(download=false)` returns only the candidate table (in testing, `Escherichia coli` matched
`GCF_000008865.2` / `GCF_000005845.2` etc.) and writes nothing to disk.

## Response contract (common to all tools)

Success:

```json
{"ok": true, "tool": "alpha", "dataset": ".../dataset.rds",
 "files": [".../alpha_diversity.csv"], "preview": [{"SampleID": "S1"}],
 "warnings": null, "code": "mt$cal_alphadiv(...)"}
```

Failure:

```json
{"ok": false, "tool": "alpha", "error": "dataset_not_found",
 "message": "...", "hint": "Run the import tool first, ..."}
```

| Field | Type | Notes |
|---|---|---|
| `ok` | bool | the only success/failure criterion; **do not look at the exit code** (always 0) |
| `tool` | string | tool name, for log attribution |
| `dataset` | string | absolute path of the dataset produced by this step (absent for some tools) |
| `files` | array | **canonical field**; absolute artifact paths; still an array when length 1 (`emit()` enforces this) |
| `file` | string | legacy single-file field; new code uses only `files`, and consumers should use `files` |
| `preview` | array | first five rows; structure varies by tool, **not a parsing contract** |
| `warnings` | array / null | recoverable issues; a value does not mean failure |
| `code` | string | reproducible R code snippet |
| `error` / `message` / `hint` | string | present only on failure; see `references/errors.md` for `error` |

Conventions:

1. Paths in `files` are always absolute and already written; do not guess by concatenating `outdir`.
2. `preview` is display-only; no compatibility promise is made about field names.
3. Non-empty `warnings` means results are still usable, but they must be relayed in your reply (e.g. `feature_sel_skipped`).
4. Any tool may return `unhandled`; in that case record `message` and stderr as a bug.
