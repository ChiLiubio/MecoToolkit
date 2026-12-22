# Metabolome / Metabolome × Microbiome Tool Table

> Defaults are in `gui-parity.md`. All calls go through `mec.py` (see SKILL.md §0); `metab_*` tools consume only `metab_dataset`.

## Metabolome (standalone analysis)

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `metab_info` | Metabolome summary | `metab_dataset` | dimensions / annotation columns / ID columns |
| `metab_diff` | Differential metabolites | `group`, `method`, `taxa_level`, `pair` | `metab_diff_<method>.csv` |
| `metab_mva` | PCA / PLS-DA / OPLS-DA | `method`, `group`, `measure`, `ncomp`, `orthoI`(OPLS-DA), `trans` / `scale_species` / `scale_species_ratio`(PCA) | score table + ordination plot |
| `metab_pathway` | KEGG pathways + enrichment | `db_type`, `db_path`, `id_type`, `target_metabs` | `metab_pathway*.csv` |

`taxa_level` defaults to `OTU` (the metabolites themselves); an annotation column name (`Class` / `Super Class`) may also be supplied.

`metab_mva` notes:

- When `ncomp` exceeds the data limit `min(n_samples-1, n_features, 10)` it is clamped to that limit; the response reports both `ncomp` (actual) and `ncomp_requested`.
- `PLS-DA`: `orthoI=0, predI=ncomp`; `OPLS-DA` (two groups only): `predI=1, orthoI=ncomp-1`, and `orthoI` can be set explicitly (must be ≥ `ncomp-1`).
- PCA accepts `trans` (square-root transform, default `false`), `scale_species` (feature loading arrow scaling, default `false`), and `scale_species_ratio` (default 0.8).
- Upstream preprocessing is available through the shared `preprocess` (pass the metabolome rds path as `dataset`): `transform` (`log` / `log10` / `log1p` / `total` / `max` / `range` / `standardize` / `pareto`) and `impute` missing-value imputation (`impute_method`: `half_min` default / `min` / `median` / `mean` / `zero`, writing a new dataset `<stem>_imputed.rds`).

`metab_pathway`:

- `db_type` is automatically lowercased (`kegg`/`metacyc`/`reactome`/`custom`), so passing `KEGG` also works. When `db_path` is omitted, the bundled KEGG snapshot is used and works offline.
- `n_pathways` comes from `trans_metab$res_pathway_map` (`res_pathway` is NULL in 2.4.x).
- **Enrichment defaults to all metabolites as targets**, in which case `enrichment_factor` is always 1 and the p-values are meaningless. For meaningful results, pass the significant metabolites from `metab_diff` to `target_metabs` (the response carries `target_defaulted:true` as a reminder).

## Metabolome × microbiome (joint analysis)

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `metab_match` | Match metabolite names to TidyMass2 | `metab_dataset`, `db_path`, `method`, `max_dist` | `metab_match.csv` |
| `metab_origin` | MetOrigin origin inference | `metab_dataset`, `microb_dataset`, `match_col`, `bac_level` | `metab_origin.csv` |
| `metab_network` | Metabolite → bacteria directed network | same as above | edge table / node table |
| `metab_cor` | Metabolite–microbe correlations | `metab_dataset`, `microb_dataset`, `top_n`, `microb_taxa_level` | correlation table + heatmap |

Joint tools require **both** `metab_dataset` and `microb_dataset`; the former is the metabolome and the latter the microbiome. `metab_origin` / `metab_network` / `metab_match` need the MetOrigin database (398 MB). If it is missing, the default response is `decision_required(reason:"datapack_required")`, and the download happens only after the user confirms with `auto_download:true`.

`metab_cor` takes the intersection of samples from both datasets; fewer than three raises `no_shared_samples`.

## Typical workflows

- **Standalone metabolome**: `detect` → `import(domain=metabolome)` → `metab_diff` → `metab_mva(PLS-DA)` → `metab_pathway(kegg)`
- **Metabolite–microbe joint analysis**: `import(domain=metabolome)` + `import(domain=microbiome)` → `detect` → `metab_match` → `metab_origin` → `metab_network` / `metab_cor`
