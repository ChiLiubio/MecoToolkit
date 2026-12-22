---
name: mecotoolkit
version: 0.6.0
display_name: "MecoToolkit Multi-omics Analysis Kernel"
display_name_en: "MecoToolkit Multi-omics Analysis Kernel"
description: "Headless multi-omics analysis via the local MecoToolkit R kernel: microbiome (alpha/beta diversity, composition, core taxa, differential abundance, env factors, networks, null models, function prediction, phylogeny, niche, ML, source tracking, batch correction), metabolome (differential metabolites, PCA/PLS-DA/OPLS-DA, KEGG pathways, MetOrigin origin inference, metabolite-microbe links), transcriptome (QC/VST, DESeq2/edgeR/limma DE, GO/KEGG enrichment, WGCNA), metagenome HUMAnN import, multi-omics DIABLO/sPLS and PLS-PM, and NCBI genome download + GBFF annotation. Use when the user analyzes 16S/18S/ITS amplicon data, QIIME2 artifacts, feature tables, OTU/ASV or metabolome matrices, RNA-seq count matrices, or mentions MecoToolkit, microeco, microecoshiny, MetOrigin, WGCNA, DIABLO, ConQuR, or batch correction. Run doctor first to validate the runtime; if unavailable, report install guidance and never fabricate results."
description_en: "Headless multi-omics analysis via the local MecoToolkit R kernel: microbiome (alpha/beta diversity, composition, core taxa, differential abundance, env factors, networks, null models, function prediction, phylogeny, niche, ML, source tracking, batch correction), metabolome (differential metabolites, PCA/PLS-DA/OPLS-DA, KEGG pathways, MetOrigin origin inference, metabolite-microbe links), transcriptome (QC/VST, DESeq2/edgeR/limma DE, GO/KEGG enrichment, WGCNA), metagenome HUMAnN import, multi-omics DIABLO/sPLS and PLS-PM, and NCBI genome download + GBFF annotation. Use when the user analyzes 16S/18S/ITS amplicon data, QIIME2 artifacts, feature tables, OTU/ASV or metabolome matrices, RNA-seq count matrices, or mentions MecoToolkit, microeco, microecoshiny, MetOrigin, WGCNA, DIABLO, ConQuR, or batch correction. Run doctor first to validate the runtime; if unavailable, report install guidance and never fabricate results."
agent_created: true
---

# MecoToolkit Compute Kernel

## 0. Hard gate (read this section first; any violation counts as an execution failure)

**This skill is not a microeco user guide — it is a wrapper around a CLI.** Every analysis has exactly one valid path:

```bash
python "<SKILL_DIR>/scripts/mec.py" <tool> --request req.json --out res.json [--outdir <dir>]
```

Any of the following behaviors counts as an execution failure. Return to the command above and start over immediately:

- ❌ Writing `library(microeco)` / `microeco::trans_network$new(...)` and analyzing things yourself
- ❌ Calling `read.csv` yourself and assembling a `microtable` (import must go through `import` / `load_session`)
- ❌ Calling `Rscript` directly to run an R script (even a one-line `sessionInfo()`)
- ❌ Using Python / `psych` / `Hmisc` / `igraph` / `vegan` to compute correlations, build networks, or run tests yourself
- ❌ Copying the `code` field out of a response and executing it (it is read-only provenance; see §8)

**Why there is no way around this** (this is a physical constraint, not a matter of discipline): before starting R, `mec.py` injects three things (exactly as the Electron launcher does) —

| Variable | Value |
|---|---|
| `PATH` | prepend `<MECOTOOLKIT_HOME>/resources/julia/bin` |
| `JULIA_DEPOT_PATH` | `<MECOTOOLKIT_HOME>/resources/julia_depot` |
| `JULIA_PROJECT` | `<MECOTOOLKIT_HOME>/resources/julia_env` |

In practice, `which julia` in a plain shell is often empty, or points to a system Julia that lacks the `SparCC` / `Spearman` / `PearsonCor` / `SpiecEasi` / `BeemStatic` / `FlashWeave` / `NullModel` / `SourceTrack` packages. So if you bypass `mec.py` and start a process yourself, `microecoshiny:::julia_available()` will report the runtime as unavailable or resolve the wrong packages: FlashWeave becomes unusable, network correlation methods fall back to R, the null-model `betaNTI` / `betaMPD` methods return `decision_required`, and `Cscore` and `feast` (source tracking) have no R fallback at all and become directly unavailable. Copying microeco code cannot restore this environment.

**Ask yourself before every call**: which `mec.py` command does this step correspond to? If you cannot answer, you are already standing at the entrance to a detour.

**Audit rule**: every numerical claim in your reply must map to a `mec.py` call in the current session. Without a call record, you may not report statistics or say that a run "succeeded".

## 0.5 Method contract and decision protocol (second gate)

Method values are not "whatever runs". **Only values listed in `references/method-contract.md` may be executed directly**, and every entry in that table cites its source in the `microecoshiny` codebase. Numerical parameters not listed in the contract (such as the `env_vpa` grouping cap or `multiomics_*` numerical parameters) do not trigger `not_in_gui`, but they are **not guaranteed** to match the GUI bit-for-bit and must not be described as "consistent with the GUI".

The following situations require you to stop and ask the user — never pick one yourself and keep running:

| Trigger | Return | What you must do |
|---|---|---|
| Value not present in the GUI (e.g. `network_method=gcoda`, `cor_method=bicor`) | `error:"decision_required"`, `reason:"not_in_gui"` | Present `message` + `options[].label` to the user and let them choose; merge the `patch` back into the request and resend |
| Present in the GUI but not implemented in the skill (e.g. rcBray, env diff, network module comparison) | `reason:"not_implemented"` | State clearly that "the current skill does not have this capability"; do not approximate it and do not continue running |
| A method/backend change is needed at runtime (Julia missing for FlashWeave, samples < 20, `pNST` without a tree, Julia metric failure, missing formula, ambiguous grouping column) | `reason` gives the specific cause; `options` gives alternatives | Same as above. The GUI also stops and asks the user to switch in these cases; it never substitutes automatically |
| The user explicitly says "use it anyway, a downgrade is fine" | resend with `allow_fallback: true` | The result must be marked `degraded: true` / `degraded_from`, and your reply must state "you asked for X, but Y was actually run" |

- When the user confirms a non-GUI value, resend with `allow_non_gui: true`; the response will carry `non_gui: true`. **Such a result must never be described as "consistent with the GUI".**
- For `reason:"not_in_gui"`, if a GUI-supported value can serve as a substitute, recommend that first instead of asking the user to confirm the non-GUI value.
- Capabilities that exist in the GUI but are not yet implemented in the skill (rcBray, env diff, network module comparison, etc.) are listed in section 3 of `method-contract.md`. **Do not pretend to support them and do not build an approximation yourself** — tell the user "this capability is not available in the current skill".

## 1. Four-step workflow

```bash
python "<SKILL_DIR>/scripts/mec.py" doctor                               # 1. Runtime self-check (required)
python "<SKILL_DIR>/scripts/mec.py" probe --request p.json --out r.json  # 2. Capability probe
python "<SKILL_DIR>/scripts/mec.py" import --request req.json --out res.json --outdir <dir>
python "<SKILL_DIR>/scripts/mec.py" <tool> --request req.json --out res.json --outdir <dir>
```

Three `doctor` states:

| status | Meaning | Action |
|---|---|---|
| `ready` | Bundled app runtime + core packages available, `parity_verified:true` | Continue to `probe` |
| `degraded` | Core packages available, but BLAST / optional R packages are missing, Julia is unavailable, or a system R was used (`parity_verified:false`) | Only use tools outside `disabled_tools`; methods in `degraded_tools` require the user to decide whether to take the R fallback — do not treat them as "available and equivalent"; never claim GUI parity for a system R runtime |
| `blocked` | No R found, or core packages missing / too old | Stop; report `error`, `attempted`, `install` and `next_actions` verbatim |

By default, `doctor` starts a Julia validation backend once (20–50 s) and returns `julia.verified` and `julia.packages`. Add `--no-julia` if you only want a quick look at the R environment (in that case `julia.packages` may be `null`; do not claim Julia is available based on that).

Always pass requests through a **JSON file** — never build them on the command line (Windows escaping eats backslashes and non-ASCII characters).

### Validate dimensions after import

```json
{"files": ["path/to/feature_table.tsv", "path/to/taxonomy.tsv", "path/to/sample_info.tsv"],
 "domain": "microbiome",
 "expect": {"samples": 120, "taxa": 3200}}
```

`files` is an array of paths; roles are detected from file content, so the order does not matter.

Allowed keys: `samples` + `taxa` (aliases `asvs` / `features` / `otus` / `genes` / `metabolites`), or the internal keys `n_samples` / `n_features`. Only `validation.status:"passed"` may be reported as "passed"; if `import` was not run, write `not_checked`.

## 2. Tool routing

Determine the domain first, then open the corresponding reference file. **Do not guess parameter names from memory**; ask the user about combinations not listed in the tables.

| Domain | Reference file | First tool |
|---|---|---|
| Microbiome | `references/tools-microbiome.md` | `alpha` / `beta` / `diff` |
| Network and null models | `references/tools-microbiome.md` § Network and null models | `network` / `nullmodel` |
| Metabolome | `references/tools-metab.md` | `metab_diff` / `metab_mva` / `metab_pathway` |
| Transcriptome | `references/tools-trans.md` | `trans_qc` / `trans_de` |
| Metagenome / multi-omics / genome | `references/tools-multi.md` | `metagenome_import` / `multiomics_integrate` |

Common prerequisites: `doctor` → `probe` → `import` (or `load_session`). `dataset.rds` is the only state carrier; every tool must be given the path produced by the previous step. Concurrent writes to the same `dataset.rds` are forbidden (call tools serially). When batch effects are obvious (samples separate by sequencing batch), run `batch_correct` first and use the resulting `*_conqur.rds` for downstream analyses — the artifact is a new dataset and the original file is untouched.

> **Cloud computing / knowledge base are GUI-only**: `mod_cloud` (genome annotation, metabolic analysis, community metabolic simulation, community steady-state modelling; VIP + online account only) and `mod_kb` (knowledge base) are outside this skill; return `not_implemented` for such requests and never approximate them locally.

### Version check (once per session)

`doctor` returns `versions`, and any tool response may carry `skill_update`:

| `versions.relation` | Meaning | What you must do |
|---|---|---|
| `skill_older` | the skill is older than the app | Relay `versions` and `skill_update.how_to_update` to the user verbatim: tools/parameters of the newer app may be unavailable, so updating the skill first is recommended; wait for the user's decision and do not pretend they are equivalent |
| `skill_newer` | the skill is newer than the app | Suggest updating the app or switching to a matching skill version; interfaces called by the skill may not exist in the older app |
| `equal` / `unknown` | identical / unreadable | no notice |

Rules:

1. Run `doctor` before the first tool call of a session; when `update_available:true`, notify first and then continue.
2. `skill_update.available:true` in tool responses should be mentioned only once per session — do not repeat it for every tool.
3. **Never overwrite** `~/.workbuddy/skills/mecotoolkit` automatically; updates are installed by the user from the skill marketplace, or the user replaces the skill package and restarts the session.
4. An outdated skill may still run; if the user explicitly chooses to continue, continue — but the result must not claim "fully equivalent to the current GUI".

## 3. Failure-escalation ladder (when `ok:false`, use only these three steps)

1. **Check `decision_required` first**: whenever a response carries `decision_required:true`, hand `message` and `options[].label` to the user verbatim and wait for their choice. **Do not pick a `patch` yourself and keep running.**
2. **Retry with changed parameters**: only when the user has explicitly chosen a `patch`, or the error is a pure parameter error (`bad_group` / `bad_taxa_level` / `no_steps`), rerun the same tool with different parameters.
3. **Stop and report**: if it still fails, stop; hand `error`, `original_error`, `hint` and `attempted` to the user verbatim, and offer two explicit options (add data / change method).

**Prohibited**: never use "hand-written R" as a fallback. Do not mix externally recomputed results into the deliverable. When the user explicitly requests an external recomputation, put that result in a separate section marked `provenance:"external_fallback"` and do not claim it is equivalent to MecoToolkit.

When `executed:false`, do not report statistics, do not write "matches `expect`", and do not say "identical to GUI results".

## 4. Domain detection

The GUI is **menu-driven**: `app_config$module_omics` assigns `mod_metab_*` to `metabolome`, `mod_trans_*` to `transcriptome`, and `mod_metab_microb` to `Multiomics`. The skill uses `detect` to add a "detect the domain from the data" layer, with evidence drawn only from the data structure:

| Evidence | Verdict |
|---|---|
| `phylo_tree` / `rep_fasta` non-empty, or `tax_table` contains `Kingdom`/`Phylum`/`Order`/`Family`/`Genus` | `microbiome` |
| `tax_table` contains `HMDB_ID` / `KEGG_ID` / `Super Class` / `Sub Class`, or row names match `HMDB\d+` / `C\d{5}` / `mz` / `rt` | `metabolome` |
| Integer count matrix, first `tax_table` column is `gene_id`/`symbol`, and the sample table has few columns | `transcriptome` (`detect` still judges by `tax_table`; specifying `domain` explicitly at import is more reliable) |
| Both datasets present | append the four `joint` fields |

Note that `Class` can appear on both sides and must not be used as evidence; metabolome evidence takes precedence over microbiome evidence. At import, `domain` decides which file is written: `metabolome` → `metab_dataset.rds`, `transcriptome` → `trans_dataset.rds`, default → `dataset.rds`.

## 5. Julia backend

The app bundles a portable Julia (measured 1.12.6, located in `resources/julia`), and the GUI is designed **Julia-first**: Julia computes whatever it can, with R only as a fallback. Environment injection is described in §0 and is available **only through `mec.py`**.

| Method | Backend | Notes |
|---|---|---|
| `nullmodel` `betaNTI` / `betaMPD` / `NRI` / `NTI` | **Julia first** | Calls `nm_julia_ses()` / `nm_julia_alpha()`; on failure returns `decision_required`, falls back to R only when the user sets `allow_fallback:true`, and marks `backend:"r_fallback"` |
| `nullmodel` `Cscore` | **Julia only** | Built-in `NullModel` package (`nm_julia_cscore()`, bitset kernel, no p² matrix); **no R fallback** — returns `decision_required(reason:"cscore_needs_julia")` when Julia is unavailable |
| `nullmodel` `NST` | R | Native to microeco (`cal_NST`); there is no Julia version |
| `feast` (source tracking) | **Julia only** | Built-in `SourceTrack` engine (`st_julia_run()`, numerically identical to the original FEAST 0.1.0 and tens of times faster); **no R fallback**, and the FEAST R package is no longer needed |
| `batch_correct` (batch correction) | **Julia only** | Built-in `ConQuR` engine (`cq_julia_invoke()` / `cq_julia_tune()`); **no R fallback**; a missing kernel returns `no_conqur` (with older apps that lack the `cq_*` functions it is `runtime_incompatible`) |
| `network` `FlashWeave` | **Julia only** | FlashWeave.jl; no R fallback; returns `julia_unavailable` when Julia is missing |
| `network` `sparcc` / `spearman` / `pearson` | **Julia first** | `SparCC` / `Spearman` / `PearsonCor` packages compute the cor/p matrices, then `cal_network(network_method="COR")` builds the graph; line-for-line consistent with the GUI script |
| `network` `SpiecEasi` / `beemStatic` | **Julia first** | Julia `SpiecEasi` computes the weight matrix and `BeemStatic` computes `b_est`, with graph construction on the R side; a Julia failure returns `julia_network_failed` and does not fall back to R automatically |
| `func_faprotax2` | **Julia only** | Julia `FAPROTAX` package CLI + official reference database; `taxonomy` is the default, `sequence` requires `rep_fasta` |

`network_backend`: defaults to `auto` (= the GUI's behavior, Julia first). Pass `r` only when the user chose the fallback path at a decision point; the response will then carry `degraded:true`. `r` cannot be used with FlashWeave (it has only a Julia implementation), and `julia` is valid only for sparcc/spearman/pearson/SpiecEasi/beemStatic/FlashWeave; invalid combinations return `unsupported_option`. **Do not** specify `r` just to save effort.

The `backend` field in the response identifies the path actually taken: `julia` / `r` (null models also have `r_fallback` / `mixed`), accompanied by `julia_used` / `julia_log` showing which methods were computed by Julia and where the log is.

**Null-model metric-level defaults differ by metric in the GUI**: `betaNTI` / `betaMPD` default to `abundance.weighted=TRUE`, while `NRI` / `NTI` default to `FALSE`; `null_model` defaults to `taxa.labels` (six other options exist). If `weighted` is not supplied, the metric-specific default applies; if supplied, it overrides uniformly. `Cscore` uses the built-in Julia kernel (`nm_julia_cscore()`, value-for-value identical to `bipartite::C.score(normalise=TRUE)`), **records parameters only and produces no R code**; when Julia is unavailable it returns `decision_required(reason:"cscore_needs_julia")` — do not approximate it with `cal_Cscore()`.

`feast` (source tracking) works the same way: all computation happens in the built-in `SourceTrack` engine, with parameters following GUI semantics (`different_sources_flag` defaults to 1; `coverage` 0/empty = automatic). `different_sources_flag=1` without `id_col` returns `decision_required(reason:"id_required")` — the GUI blocks it the same way and never numbers sinks automatically.

`batch_correct` (batch correction, Data preparation tab) likewise has **only the built-in ConQuR kernel**: `run_mode=standard` uses `cq_julia_invoke()`, `tune` uses `cq_julia_tune()`, with `backend:"julia"` and no R fallback. Three things must be stated clearly:

1. **Raw counts only** (integer, non-negative); convert CLR / relative abundance back to counts first, otherwise it raises `conqur_failed`.
2. `run_mode=standard` requires `batch_ref` (omitting it → `decision_required(reason:"batch_ref_required")`, with the batch levels as options); `taus` takes the three presets `standard`(199) / `fast`(99) / `fine`(399) or a raw `"a:b:c"`.
3. **The artifact is a new dataset** `*_conqur.rds` (the response's `dataset`), and the original dataset is untouched; batch R² before and after correction is in `r2_before` / `r2_after` and `batchcorr_batch_r2.csv`, and a `warnings` entry appears if it did not decrease.

**Two hard constraints for FlashWeave** (`network` has built-in prechecks; you do not need to count samples yourself):

1. On the Julia side, `learn_network()` defaults to `n_obs_min = 20`; when there are too few valid observations it aborts and writes no GML. The skill returns `decision_required(reason:"too_few_samples")` with options such as `SpiecEasi` / `beemStatic` / explicit downgrade; it will **not** switch to COR automatically. Only when the user chooses `allow_fallback:true` does it downgrade, marked `degraded:true` / `degraded_from:"FlashWeave"`.
2. Pass through parameters with `flashweave_other_para`; the string goes directly into `learn_network(data_path, ...)`. The GUI's three inputs correspond to `flash_alpha` / `flash_sensitive` / `flash_heterogeneous`; to change `n_obs_min` or `max_k`, write them into `flashweave_other_para`, e.g. `"alpha=0.05,max_k=2"`.

To force null models onto R (same switch as the GUI): `MICROECOSHINY_NULLMODEL_ENGINE=r`.

`probe` returns `julia_version`, `nullmodel_julia` (`nm_julia_backend()`), `has_sourcetrack` (`st_julia_backend()`) and `has_conqur` (`cq_julia_backend()`) — all three are real load probes that verify whether `NullModel` / `SourceTrack` / `ConQuR` in the portable environment can be loaded. This step starts Julia once, so `probe` takes an extra 20–50 s; pass `{"skip_julia": true}` when you do not care about Julia.

## 6. GUI parity

When the user says "run it the way the interface does", consult `references/gui-parity.md`: `mod_id` ↔ tool ↔ GUI default parameters ↔ output files. Take defaults from the "GUI default" column of that table, not from microeco function defaults (the two are not always the same).

## 7. Interpreting results

- Continue only when `ok:true` **and** `executed:true`; results are unusable when `executed:false`.
- `degraded:true` must be stated explicitly in your reply: "you asked for X, but Y was actually run".
- Common error codes are in `references/errors.md`. `runtime_not_found` / `runtime_incompatible` are environment blockers: report `install` and `next_actions` verbatim; **do not switch to another engine**.
- `network_no_edge` is a **result**, not a crash: report zero edges as-is with suggestions for relaxing thresholds; do not switch engines and recompute.
- `no_tree` — no phylogenetic tree, so PD / UniFrac / phylo are unavailable; return `decision_required` and let the user choose "skip this metric" or "add a tree and rerun"; do not silently disable it.
- `baseline_mismatch` — the sample table was not attached or `tidy_dataset()` was not run; compare `validation.summary` against `expect` rather than rerunning unchanged.

## 8. Delivery format

After an analysis, reply in four sections:

1. **Execution status**: `executed`, `runtime.rscript`, `runtime.parity_verified`, `probe.ok`, `validation.status`, `degraded`. When nothing ran, state `executed:false` and `error` explicitly.
2. **One-sentence conclusion**: only when `executed:true`; sample count, grouping, key finding (no more than two lines).
3. **Artifact list**: absolute paths to CSV / PNG files, ordered by importance.
4. **Reproducible command**: write out the `mec.py` command line actually executed. The `code` field may be pasted verbatim for provenance, **but must not be executed** — to rerun, resend the same tool + request.

Do not paste the full result table and do not describe the script's internal implementation.

## 9. Common pitfalls (full list in `references/pitfalls.md`)

- **Non-ASCII paths**: `mec.R` switches `LC_CTYPE` to UTF-8 at startup; `import` copies inputs into an ASCII staging directory, but an ASCII-only output directory is still recommended (`ggsave()` occasionally fails).
- **When the user supplies a folder, use `dir`**: `{"dir": "D:/data/amplicon"}` expands automatically and identifies roles; placing a directory inside `files` returns `is_directory`.
- **Do not bypass `mec.py` and call `Rscript` directly**: `--vanilla` and the Julia / BLAST environment live in the launcher; bypassing them makes Julia methods unavailable and returns `decision_required`.
- **Do not hardcode developer paths**: always use `doctor`'s `runtime.rscript` as the source of truth.
- **`probe` starts Julia once**: about 5–10 s with a warm cache, 30–50 s with a cold cache; `doctor` also validates Julia by default and `--no-julia` skips it.

## Reference files

- `references/method-contract.md` — **Method contract**: allowed values for every parameter + source citations + decision protocol
- `references/gui-parity.md` — GUI module ↔ tool ↔ default parameters ↔ artifacts
- `references/tools-microbiome.md` — Microbiome tool table (data / diversity / differential / network / null models / function / ML / source tracking)
- `references/tools-metab.md` — Metabolome and metabolome × microbiome joint analysis
- `references/tools-trans.md` — Transcriptome
- `references/tools-multi.md` — Metagenome / multi-omics / genome / reference databases
- `references/params.md` — Parameter values per tool and method-version mapping
- `references/response-schema.md` — Success / degraded / blocked response fields and assertion rules
- `references/errors.md` — Error-code index
- `references/pitfalls.md` — Full list of known pitfalls
- `references/runtime.md` — Runtime installation, path discovery, system-R dependencies and troubleshooting
- `references/data-contract.md` — File-role rules, numerical baselines and known defects
