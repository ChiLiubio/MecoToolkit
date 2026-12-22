# Response Fields and Assertion Rules (Response schema)

> Purpose: let the caller first determine "did it really execute", then decide whether numbers may be cited.
> All responses are JSON; the process exit code is always 0, and success is judged by `ok` / `executed`.

## 1. Common fields

| Field | Type | Meaning |
|---|---|---|
| `ok` | bool | whether this call succeeded; when `false`, `error` is always present |
| `executed` | bool | whether the requested analysis really ran and produced results |
| `engine` | string | `mecotoolkit-r` / `none` |
| `provenance` | string | `mec.R` / `doctor` / `external_fallback` / `none` |
| `runtime` | object? | the `rscript` / `source` / `parity_verified` actually used; always present in `doctor` and `probe` |
| `status` | string? | `ready` / `degraded` / `blocked` (for doctor / environment blockers) |
| `error` | string? | stable error code; always present on failure |
| `message` | string? | human-readable explanation, may change between versions |
| `hint` | string? | repair suggestion |
| `files` | array | absolute paths of artifacts |
| `code` | string? | the R code actually executed by the tool; **read-only provenance, must not be executed**; never fabricate it when nothing ran |
| `degraded` | bool? | whether this run was degraded (e.g. COR ran instead of FlashWeave; or a network step used R where Julia should have been used) |
| `versions` | object? | `doctor`'s skill/app version comparison: `skill` / `app` / `relation` / `update_available` / `update_target` |
| `skill_update` | object? | hint when versions differ: `available` / `update_target` / `message` / `how_to_update`; omitted when `available:false` |
| `degraded_from` | string? | the method that was degraded from, e.g. `FlashWeave` |
| `backend` | string? | backend actually used: `julia` / `r` (`nullmodel` also has `mixed`); `nullmodel`, `feast` and `batch_correct` all carry it, and the latter two are always `julia` |
| `julia_used` | string? | methods actually computed by Julia (`sparcc` / `spearman` / `pearson` / `SpiecEasi` / `beemStatic` / `FlashWeave`); `null` when R was used |
| `julia_log` | string? | path to the Julia run log (always inspect on SparCC / SpiecEasi / beemStatic / FlashWeave failures) |
| `decision_required` | bool? | `true` means "waiting for the user to decide", not an ordinary failure |
| `reason` | string? | `not_in_gui` / `not_implemented` / `formula_required` / `group_required` / `contrast_required` / `test_failed` / `pair_failed` / `feature_selection_failed` / `datapack_required` / `julia_*` / `cscore_needs_julia` / `id_required` / `batch_ref_required` / `no_tree`, etc. |
| `options` | array? | each item is `{id,label,patch}`; must be presented to the user for selection — never pick one yourself |
| `violations` | array? | contract-violation details (param/value/allowed/src) |
| `non_gui` | bool? | flag set when the user explicitly passed `allow_non_gui:true`; must not be described as GUI-consistent |
| `original_error` | string? | raw text thrown by the underlying library (always inspect for network-type errors) |

## 2. Success: analysis tools

```json
{
  "ok": true,
  "tool": "alpha",
  "executed": true,
  "engine": "mecotoolkit-r",
  "provenance": "mec.R",
  "summary": {"n_samples": 11, "n_features": 6},
  "files": ["/abs/out/alpha_diversity.csv"],
  "code": "mt$cal_alphadiv(...)"
}
```

`import` additionally carries:

```json
{
  "validation": {
    "status": "passed",
    "expect": {"samples": 120, "taxa": 3200},
    "summary": {"n_samples": 120, "n_features": 3200},
    "expect_internal": {"n_samples": 120, "n_features": 3200}
  }
}
```

- `status` can only be `passed` / `failed` / `not_checked`.
- `expect` keeps the caller's original key names; `expect_internal` holds normalized internal keys for cross-checking.
- Only `passed` may be reported externally as "dimension validation passed".
- If `import` was not run, write `not_checked`; never say "matches expect".

`batch_correct` additionally carries (the `dataset` field points to the **new** dataset, not the input one):

```json
{
  "dataset": "/abs/out/dataset_conqur.rds",
  "source_dataset": "/abs/out/dataset.rds",
  "run_mode": "standard",
  "backend": "julia",
  "method": "ConQuR",
  "batch_col": "Plate",
  "batch_ref": "P1",
  "final_ref": "P1",
  "covariates": ["Group"],
  "r2_before": 0.213,
  "r2_after": 0.041,
  "diagnostics_preview": [{"taxa": "ASV1", "status": "ok", "n_positive": 87}]
}
```

- With `run_mode=tune` there is no `batch_ref`; `ref_pool` and `final_ref` (the reference batch chosen by Tune) are provided instead.
- When `r2_after >= r2_before` the response carries `warnings` (batch R² did not decrease; first suspect that the batch column contains biological signal).
- Subsequent tools should take `dataset` (the new path) as input; do not pass `source_dataset` onward.

Addendum (2026-12-17): `trans_de` additionally returns `covariates` and `lfc_shrink` (DESeq2-Wald only); `trans_enrich` additionally returns `analysis` / `n_universe` (GSEA also returns `rank_metric`); `trans_wgcna` additionally returns `net_type` / `cor_type` / `trait_cor` and `power_compromise`; `metab_mva` additionally returns `ncomp` and `ncomp_requested`; `preprocess` with `impute=true` points `dataset` to `<stem>_imputed.rds`.

## 3. Degraded: core available, optional components missing

```json
{
  "ok": true,
  "status": "degraded",
  "executed": true,
  "engine": "mecotoolkit-r",
  "provenance": "doctor",
  "optional_missing": ["julia", "blast"],
  "disabled_tools": ["network:FlashWeave", "blast"],
  "degraded_tools": ["network:sparcc", "network:SpiecEasi"],
  "julia": {
    "available": true, "bundled": true, "verified": true,
    "packages": {"SparCC": false, "SpiecEasi": false, "FlashWeave": true}
  },
  "probe": {"ok": true, "julia_skipped": false}
}
```

- Only call tools outside `disabled_tools`; methods in `degraded_tools` either take the R fallback at runtime or return `decision_required` — they must not be treated as "available and equivalent".
- When Julia methods are unverified (`julia.verified:false` / `julia.packages:null`), include `backend` and `warnings` in your response; do not claim "Julia is available".

## 4. Blocked: runtime unavailable

```json
{
  "ok": false,
  "status": "blocked",
  "executed": false,
  "engine": "none",
  "provenance": "none",
  "error": "runtime_not_found",
  "attempted": [
    {"path": "C:/Program Files/R/R-4.5.2/bin/x64/Rscript.exe", "source": "system_R", "status": "not_found"}
  ],
  "install": {
    "recommended": "MecoToolkit desktop app (bundles the R runtime)",
    "url": "https://mecotoolkit.com/#download",
    "auto_download": false
  },
  "next_actions": ["Install MecoToolkit", "Re-run: python scripts/mec.py doctor"]
}
```

When blocked:

- Do not produce `dataset.rds`, CSVs or PNGs.
- Do not give statistics, p-values, or claims that "sample / feature counts match".
- Do not give `code`; if a script is needed, provide only `reproduction_plan` marked `verified:false`.
- Report `error`, `attempted`, `install` and `next_actions` verbatim.

## 4.5 Awaiting a decision: `decision_required`

```json
{
  "ok": false,
  "executed": false,
  "error": "decision_required",
  "decision_required": true,
  "reason": "not_in_gui",
  "gui_module": "mod_diff",
  "message": "maaslin2 is not a value offered by the GUI; the GUI supports maaslin3.",
  "options": [
    {"id": "use_maaslin3", "label": "Switch to maaslin3", "patch": {"method": "maaslin3"}},
    {"id": "confirm_non_gui", "label": "I confirm I want maaslin2, which is outside the GUI", "patch": {"allow_non_gui": true}}
  ],
  "violations": [{"param": "method", "value": ["maaslin2"], "allowed": ["maaslin3", "…"], "src": "mod_diff.r"}]
}
```

Handling rules:

- This is not a failure; it is "stop and wait for the user to decide". Do not treat `options` as a set of suggestions and pick one yourself.
- After the user chooses, merge the `patch` into the original request and resend.
- `reason:"not_implemented"` means the capability exists in the GUI but not in the skill; do not substitute an approximation.
- When `reason` is `formula_required` / `group_required` / `contrast_required`, add the corresponding field and resend.
- When `reason` is `test_failed` / `pair_failed` / `feature_selection_failed` / `datapack_required`, first ask the user to decide whether to drop that step, downgrade, or download.

## 5. External recomputation (only when the user explicitly requests it)

```json
{
  "ok": true,
  "executed": true,
  "engine": "python-fallback",
  "provenance": "external_fallback",
  "verified": false,
  "code": "...",
  "files": ["..."]
}
```

- It must not be marked `mecotoolkit-r`, and you must not write "consistent with `mec.R`".
- Equivalence may be claimed only after both engines have actually been run and `max_abs_diff` / `n_mismatch` have been provided.

## 6. Assertion red lines

| Scenario | Allowed | Prohibited |
|---|---|---|
| `executed:false` | report the blocker and installation steps | any numbers, p-values, dimension validation passed, equivalence |
| `validation.status:"not_checked"` | state that import was not run | "matches expect" |
| `provenance:"external_fallback"` | label the engine and `verified:false` | passing it off as `mec.R` output |
| Julia not probed | `julia_skipped:true` | "the Julia backend is available" |
| `probe.ok:false` | stop and report | continue running `alpha` / `beta` / `export` |
| `degraded:true` | say explicitly "you asked for X, but Y was actually run" | presenting COR results as FlashWeave results |
| `network_no_edge` | report zero edges + relaxation advice | switching engines, recomputing, or relaxing thresholds to meaningless values just to get a figure |
