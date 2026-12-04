# Metagenome / Multi-omics / Genome / Reference Databases

> Defaults are in `gui-parity.md`. All calls go through `mec.py` (see SKILL.md §0).

## Metagenome / multi-omics / genome

| tool | Purpose | Key parameters | Artifacts |
|---|---|---|---|
| `metagenome_import` | HUMAnN functional profile import | `files`, `db`(`MetaCyc`/`KEGG`/`Gene`, mapped internally to `MetaCyc`/`KEGG`/`gene`) | `metagenome_dataset.rds` |
| `metagenome_cor` | ASV–species correlation (metagenome × microbiome) | `dataset` + `metagenome_dataset`, `genus`, `method` | correlation table + heatmap |
| `blast` | Local BLAST alignment | `ref_fasta`, `query_fasta`, `evalue`, `min_identity` | `blast_hits.csv` / `blast_best.csv` |
| `multiomics_integrate` | DIABLO / sPLS integration | `dataset` + `metab_dataset`, `group`, `ncomp`, `keepX` | feature table + sample / loading / circle / heatmap plots |
| `multiomics_plspm` | PLS-PM path model | `blocks`, `path`, `modes` | path coefficients / inner model / outer model |
| `genome_download` | NCBI genome lookup and download by species | `taxon`, `refseq_only`, `limit`, `download` | candidate table or download directory |
| `genome_annot` | GBFF parsing + KO counting | `genomes_dir` | feature table / KO count table |

Notes:

- `multiomics_integrate` automatically takes the sample intersection of the two domains and reports `no_shared_samples` if there are fewer than six. It requires `mixOmics`.
- `multiomics_plspm` needs only one of `dataset` or `metab_dataset`; a metabolome-only run also works.
- `genome_download` defaults to `download=false` and only lists candidates (including accessions) without writing anything to disk. Downloading (a GBFF is tens of MB) happens only after the user explicitly sets `download=true`.
- `ncbi_taxon_to_assemblies()` returns `list(ok=, df=)`, not a data frame.
- `blast` needs a working BLAST+: the mirror's bundled `resources/blast/bin` may fail to start because of missing DLLs; in that case the skill returns `blast_not_runnable` and you should point `blast_bin` at a working NCBI BLAST+ directory.
- `humann2meco()` requires `file2meco` to be attached: it uses `data("MetaCyc_pathway_map")` internally, and `requireNamespace` alone raises `object not found`.

## Reference databases (automatic download)

The `datapacks` field of `probe` lists the available packs:

| name | Size | Purpose |
|---|---|---|
| `tax4fun2_reference` | 32.7 MB | Tax4Fun2 functional prediction |
| `faprotax2_reference` | 12.7 MB | FAPROTAX2 sequence patterns |
| `metorigin_db` | 398 MB | MetOrigin metabolite origin inference |

Workflow:

1. `{"tool":"datapack","name":"tax4fun2_reference","action":"check"}` — check `ready`
2. If not ready, use `action:"download"`; it returns `path` (if already present, `from_cache:true` and no re-download)
3. Pass `path` as `reference_data` to `func_tax4fun2`

Downloads land in `%APPDATA%/MecoToolkit/data/`; back this up before reinstalling the app. When `reference_data` is empty, `func_tax4fun2` runs steps 1–3 automatically.

## Typical workflows

- **Multi-omics integration**: `import(domain=microbiome)` + `import(domain=metabolome)` → `multiomics_integrate(DIABLO)` → `multiomics_plspm(blocks, path)`
- **Genome**: `genome_download(taxon, download=false)` to review candidates → `genome_download(download=true)` → `genome_annot`
- **Metagenome alignment**: `metagenome_import` → `metagenome_cor`
