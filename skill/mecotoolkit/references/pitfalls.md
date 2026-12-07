# Known Pitfalls (complete list)

> SKILL.md §9 keeps only the most frequent ones; this is the full list. Troubleshooting order: check `error` / `original_error` first, then this table, and finally `references/errors.md`.

## Runtime and paths

- **Non-ASCII paths**: `mec.R` switches `LC_CTYPE` to UTF-8 at startup (otherwise non-ASCII characters in errors become `<U+XXXX>`); `import` copies inputs into an ASCII staging directory, but an ASCII-only output directory is still recommended (`ggsave()` occasionally fails).
- **When the user supplies a folder, use `dir`**: `{"dir": "D:/data/amplicon"}` expands automatically and identifies roles; putting a directory inside `files` returns `is_directory`.
- **`--vanilla` cannot be omitted**: otherwise the app's `.Rprofile` rewrites library paths; `mec.py` already adds it.
- **Do not bypass `mec.py` and call `Rscript` directly for null models / FlashWeave**: the launcher sets `MECOTOOLKIT_HOME` and injects Julia's `PATH` and `JULIA_*`. Bypassing it makes Julia unavailable, so those methods return `decision_required` without an automatic downgrade.
- **Do not hardcode developer paths**: the author's historical default directories say nothing about the user's environment; always use `doctor`'s `runtime.rscript` as the source of truth.
- **Missing packages in a system R does not mean "the skill is broken"**: `doctor` returns `runtime_incompatible` along with the missing packages; install them per `references/runtime.md`, or use the MecoToolkit desktop build with its bundled runtime.
- **`probe` being slow is normal**: it really starts a Julia validation backend (30–50 s). `doctor` also validates Julia by default; `--no-julia` reduces that to a 2–5 s quick check. If you do not care about Julia, pass `{"skip_julia": true}` in the `probe` request.

## Network and null models

- **FlashWeave's `n_obs_min`**: Julia's `learn_network()` defaults to 20; with too few **valid observations** it aborts and writes no GML. microeco only calls `system()` without checking the exit code, so the eventual error is `Cannot read GML file, File operation error` — a red herring; the real cause is in the Julia log. The skill captures the log and returns `decision_required(reason:"too_few_samples")`, leaving the choice of method change or downgrade to the user.
- **Other Julia errors from FlashWeave**: errors such as `ArgumentError: reducing over an empty collection` usually come from overly strict `max_k` / `sensitive` combinations or too few taxa; inspect `julia_log_tail` and adjust `flashweave_other_para`.
- **Zero edges is not a crash**: `network_no_edge` is a result. Do not switch engines or relax thresholds to meaningless values just to "get a figure" — report it as-is and suggest how to relax sensibly.
- **Double thresholds in COR**: tightening both `cor_cut` and `p_thres` easily yields zero edges; first narrow the data with `preprocess(filter_thres=0.001~0.01)`, then relax gradually.
- **`plot_network()` returns NULL**: it draws directly to the current device, so a headless environment must open a `png()` device explicitly; `ggsave` cannot get an object from it.
- **Memory**: `network` / `ml` (and `NRI`/`NTI` on the R path) on 30,000 ASVs × 90 samples can consume several GB; first narrow the data with `preprocess(filter_thres=0.001~0.01)`. Since 2026-12-06 `Cscore` uses the built-in bitset kernel and no longer builds a p² matrix, so this scale needs only tens of MB.
- **Do not confuse `betaNTI` with `betaMPD`**: the former corresponds to `cal_ses_betamntd`, the latter to `cal_ses_betampd`.

## Diversity and environment

- **`cal_alphadiv(PD=TRUE)` requires `phylo_tree`**; without one it returns `decision_required(reason:"no_tree")` rather than silently disabling PD.
- **NMDS is stochastic**; the scripts fix `set.seed(123)`.
- **The `use_data` of `env_cor` is a taxonomic level name** (`Genus` / `all` / `other`), not `env` or `taxa`.
- **`merge_samples()` returns a new object** and does not modify itself; `merge(mode=samples)` already captures the return value, but hand-written scripts often lose it.

## Metabolome

- **`taxa_level` cannot be Genus**: the annotation table has only HMDB_ID / KEGG_ID / Super Class / Class / Sub Class; passing Genus returns `bad_taxa_level`.
- **`db_type` of `cal_pathway` is case-sensitive** (it must be lowercase at the microeco layer); the skill applies `tolower()` automatically, so passing `KEGG` also works.
- **Enrichment defaults to all metabolites as targets**: then `enrichment_factor` is always 1 and the p-values are meaningless; pass significant metabolites to `target_metabs`.

## Transcriptome

- **The first annotation column is gene_id**: `read_taxonomy_file` does not make it the row names. The transcriptome branch of `import` already applies the GUI's four-step handling (rebuild row names / deduplicate / fill NA / reorder); genes without annotations are retained and counted in `warnings`. Building a table by bypassing that branch trims genes down to single digits.
- **`WGCNA` must be attached** (`library(WGCNA)`): with only `requireNamespace`, the internal `cor()` in `blockwiseModules` resolves to `stats::cor` and raises `unused arguments (weights.x=...)`.
- **`DESeq2::vst()` refuses to run with fewer than nsub (1000) genes**; the GUI's `trans_vst_matrix()` uses `varianceStabilizingTransformation()` on small data, and the skill reuses that function and returns `vst_method` in the response, with no extra silent fallback.

## Batch correction

- **Raw counts only**: `batch_correct` uses a count model. CLR / relative-abundance / rarefied proportion matrices either raise `conqur_failed` or (worse) are silently treated as counts; first confirm that `info` reports integer counts for the otu table. Samples with zero total abundance must go through `preprocess` first.
- **`batch_ref` must be named**: the GUI does not pick the first batch automatically, and neither does the skill. A missing value returns `decision_required(reason:"batch_ref_required")` with the levels as options — do not substitute `levels()[1]` yourself.
- **The artifact is a new dataset**: `*_conqur.rds` sits next to the original and the original is untouched; the `dataset` field already points to the new file, while `source_dataset` is only the provenance record.
- **Tune is expensive**: it fits once per prevalence bin × reference batch × method, so a few to tens of minutes is normal. Start with `taus:"fast"` and only the necessary candidates; if `conqur_failed` mentions an empty method pool, the `quantile_type` / `lambda_quantile` combination is usually invalid.
- **`final_ref` of Tune_ConQuR**: Tune evaluates every candidate reference batch and then picks the one with the lowest overall batch R², so `batch_ref` has no effect in tune mode.

## Function prediction

- **`min_identity` of `func_tax4fun2` is a percentage** (default 97, range 80–100), not a 0–1 fraction; passing 0.97 returns `bad_param`. The result fields are `res_tax4fun2_pathway` / `res_tax4fun2_KO` (there is no `res_tax4fun2`), and a single call exports both tables; aFRI/rFRI are computed only when `fri=true`.
- **Tax4Fun2 requires `rep_fasta`**: without representative sequences in the dataset it fails before alignment; run `import` with `seqs.qza` / a fasta first.
- **`mode` of FAPROTAX2**: defaults to `taxonomy` (only `tax_table` needed); `sequence` requires `rep_fasta` and is noticeably slower. `low_memory` applies only to `sequence`; passing `true` under taxonomy returns `unsupported_option`.
- **FAPROTAX2 is not the same as `func`**: `func` uses microeco's built-in FAPROTAX 1.x table; `func_faprotax2` is the GUI's reference-tree inference (Julia `FAPROTAX` package + official reference database).

## Version mismatch

- **`skill_update` is not an error**: `ok:true` together with `skill_update.available:true` only means the skill and the app versions differ; relay `message` / `how_to_update` to the user instead of treating it as an execution failure or editing the skill yourself.
- **`versions.app` unreadable** (system R, non-Electron development mode, asar parsing failure) yields `relation:"unknown"`; do not guess versions and do not suggest an update.
- **Remind once per session**: `skill_update` appears in every tool response; do not repeat it for each call.

## Other

- **`fail()` internally calls `quit()`**, which `tryCatch` cannot intercept; check `file.exists()` before optional loading.
- **`expect` keys in `import`**: `samples` / `taxa` are supported (with aliases `asvs`, `features`, `otus`, `genes`, `metabolites`) as are the internal keys `n_samples` / `n_features`; unknown keys return `bad_expect_key`.
- **Joint analyses require aligned sample IDs**: `metab_cor` takes the sample intersection and reports `no_shared_samples` with fewer than three; `multiomics_integrate` requires at least six.
