# MecoToolkit

<p align="center">
  <img src="https://mecotoolkit.com/assets/img/og-cover.png" alt="MecoToolkit — interactive microbiome multi-omics analysis" width="860">
</p>

<p align="center">
  <a href="https://mecotoolkit.com"><img src="https://img.shields.io/badge/website-mecotoolkit.com-0b8f6a?style=flat-square" alt="Website"></a>
  <a href="https://github.com/ChiLiubio/microeco"><img src="https://img.shields.io/badge/engine-microeco-blue?style=flat-square" alt="Engine: microeco"></a>
  <img src="https://img.shields.io/badge/platform-Windows%20x64-lightgrey?style=flat-square" alt="Platform: Windows x64">
  <img src="https://img.shields.io/badge/repo%20license-CC%20BY%204.0-lightgrey?style=flat-square" alt="Repository license: CC BY 4.0">
  <img src="https://img.shields.io/badge/app-free%20for%20academic%20use-brightgreen?style=flat-square" alt="App: free for academic use">
  <img src="https://img.shields.io/badge/agent-skill%20ready-6f42c1?style=flat-square" alt="Agent skill ready">
</p>

<p align="center">
  <a href="README.zh-CN.md">简体中文</a> · <strong>English</strong>
</p>

**MecoToolkit** is a desktop application for microbiome multi-omics analysis. It is the graphical front end of the [`microeco`](https://github.com/ChiLiubio/microeco) ecosystem: the same data structures and methods, plus a menu-driven interface and reproducible R code — without asking you to write R.

The application ships with its own R runtime, so it installs like any other desktop program. Point it at a feature table, a metabolome matrix or an RNA-seq count table, and you can go from import to publication-ready figures through a menu-driven interface — or hand the same analysis to an AI agent through the skill in this repository.

This repository is the companion to the application. It hosts the reusable, community-facing material around MecoToolkit: the **agent skill**, **tutorials**, **reference documentation** and **worked examples**. The application source itself lives in [`microecoshiny`](https://github.com/ChiLiubio/microecoshiny).

> **Status.** MecoToolkit is under active development (v0.4.x; the skill manifest currently reports 0.4.8). The desktop interface is usable for day-to-day analysis; the agent skill's JSON schema may still gain fields between minor releases, so pin a commit if you build automation on top of it.

---

## What MecoToolkit does

- **One interface for four omics domains.** Amplicon data (16S/18S/ITS), metabolomics, transcriptomics (RNA-seq) and metagenomics, plus the joint analyses that connect them.
- **No R installation.** The installer bundles an R runtime, a portable Julia, and the core R packages the analyses need. First launch is ready to use; optional methods may download extra packages or reference databases on first use.
- **Local by default.** Import, computation and plotting run on your machine. A small number of features use the network: usage telemetry (on by default), update checks, content feeds, optional reference-database downloads, the model catalogue, knowledge-base search, the optional user profile/message board, and the AI assistant you configure with your own API key. See [Privacy and network access](#privacy-and-network-access).
- **Not a black box.** Switch on *Generate code* in any module header, and every exported table or figure is written next to a companion `.R` file containing the exact call — parameters included — that produced it.
- **Bilingual.** The interface switches between English and Chinese at runtime, and the installer lets you pick the language up front.
- **Agent-ready.** The skill in [`skill/mecotoolkit/`](skill/mecotoolkit/) exposes the same R kernel to an AI agent as a headless, JSON-driven command line. No GUI needs to be open. See [its usage guide](skill/mecotoolkit/README.md).

---

## Where it fits in the microeco ecosystem

```mermaid
flowchart LR
    A["file2meco<br/>any format → microtable"] --> B["microeco<br/>analysis engine"]
    B --> C["microecoshiny<br/>Shiny modules"]
    C --> D["MecoToolkit<br/>desktop app"]
    D --> E["Desktop GUI<br/>point and click"]
    D --> F["Agent skill<br/>headless JSON"]
    B --> G["meconetcomp<br/>network comparison"]
    G --> C
```

| Layer | Project | Role |
|---|---|---|
| Engine | [`microeco`](https://github.com/ChiLiubio/microeco) | Data classes (`microtable`, `trans_*`) and all statistical methods |
| Import | [`file2meco`](https://github.com/ChiLiubio/file2meco) | Converts QIIME2, BIOM, HUMAnN and other formats into `microtable` objects |
| Network comparison | [`meconetcomp`](https://github.com/ChiLiubio/meconetcomp) | Compares co-occurrence networks across groups |
| Application | [`microecoshiny`](https://github.com/ChiLiubio/microecoshiny) | Shiny modules that wrap the engine into an interface |
| Desktop | **MecoToolkit** | Electron shell, bundled runtime, installers, updates |
| Agent access | **This repository** | Skill, tutorials and documentation for headless and guided use |

If you already work in R, MecoToolkit is a way to explore the same methods interactively and then take the generated code back into your scripts. If you do not, it is a complete analysis environment that never asks you to open a terminal.

---

## What is in this repository

```text
MecoToolkit/
├── README.md
├── README.zh-CN.md
├── LICENSE
├── CITATION.cff
├── CONTRIBUTING.md
├── SECURITY.md
├── skill/
│   └── mecotoolkit/     # Agent skill: SKILL.md, README.md, scripts/mec.py, references
├── tutorials/           # Planned: end-to-end walkthroughs
├── docs/                # Planned: reference material and troubleshooting
├── examples/            # Planned: small datasets with expected outputs
└── assets/              # Planned: figures and screenshots
```

| Path | Contents | Status |
|---|---|---|
| `skill/mecotoolkit/` | The agent skill: `SKILL.md`, usage guide (`README.md`), `scripts/mec.py`, `scripts/mec.R`, and references | Ready |
| `tutorials/` | Step-by-step analyses with screenshots, expected outputs and the generated R code | Planned |
| `docs/` | Data-format notes, parameter semantics, method selection guidance, FAQ | Planned |
| `examples/` | Compact datasets for testing an installation and following the tutorials | Planned |
| `assets/` | Figures used across the documentation | Planned |

The repository is being populated in stages. Contributions of tutorials and examples are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md).

---

## Install the desktop app

1. **Download** the latest Windows x64 installer from **[mecotoolkit.com](https://mecotoolkit.com)**.
2. **Run the installer.** It installs per user by default, lets you choose the installation directory, and asks for a language (English or Chinese).
3. **Launch MecoToolkit.** No R or Julia installation is required — both runtimes are bundled. RStudio is not included.
4. **Load the built-in example data** from the *Import* module to confirm that everything works before bringing your own data.
5. **Keep it current.** MecoToolkit checks for updates on launch; the latest installer is always available on the website.

Because the R runtime, Julia and the core analysis packages are bundled, the installer is substantially larger than a typical R package (about 700–800 MB), and the first launch takes longer than subsequent ones while the runtime initialises. Optional packages and reference databases may download on first use.

**Requirements:** Windows 10 or 11, 64-bit. Public installers currently target Windows x64. The underlying Shiny application can be installed from GitHub and run on any platform with R, but native macOS and Linux desktop builds are not yet published. The headless skill can also run on macOS/Linux with a system R; see [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md).

---

## Agent skill

The headless skill lives in [`skill/mecotoolkit/`](skill/mecotoolkit/). It exposes the same analysis kernel to an AI agent as a JSON-driven command line, so an agent can import data, run a workflow, and leave CSV, PNG and R outputs on disk without opening the GUI.

See [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) for prerequisites, installation, `MECOTOOLKIT_HOME` / `MECOTOOLKIT_RSCRIPT` setup, the `doctor`/`probe` checks, the JSON contract, state files, error codes and troubleshooting.

The skill is a documented subset of the GUI; unsupported methods return `decision_required(not_implemented)` rather than approximating the result.

---

## Analysis coverage

The GUI is the reference implementation. A headless skill covers a documented subset; see [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) for the parity table and limitations. The table below summarizes the GUI's coverage.

| Area | What you can do |
|---|---|
| Data preparation | Import QIIME2, BIOM-exported TSV, TSV/CSV and RDS/RData; filter, rarefy and normalise; aggregate samples or taxa; split by group; export tables and overview figures; reload a saved GUI session |
| Alpha diversity | Observed, Chao1, ACE, Shannon, Simpson, Pielou, InvSimpson, Fisher and Coverage (9 metrics), plus PD, with group-wise tests and rarefaction curves |
| Beta diversity | Bray–Curtis, Jaccard, weighted and unweighted UniFrac, Aitchison; PCoA and NMDS; PERMANOVA, ANOSIM and betadisper |
| Composition | Stacked bars, heatmaps, pie and donut charts, box and line plots with facets; abundance tables at every rank; core microbiome; Venn diagrams |
| Differential abundance | 20+ methods, including LEfSe, DESeq2, edgeR, ANCOM-BC2, ALDEx2, and Wilcoxon/Kruskal–Wallis, with volcano plots and per-method result tables |
| Environmental drivers | Correlation heatmaps, RDA and CCA with permutation tests, Mantel tests, variance partitioning, autocorrelation |
| Networks | Co-occurrence networks with FlashWeave, SpiecEasi, SparCC, Spearman, Pearson and beemStatic; node and edge tables; modules and topological roles |
| Community assembly | NTI, NRI, betaNTI, betaMPD, NST and C-score; Julia-accelerated null models with an explicit R fallback |
| Functional prediction | FAPROTAX, fungal trait databases, Tax4Fun2, functional redundancy, species–function matrices |
| Phylogeny and niche | Fan and rectangular tree layouts; niche breadth and overlap |
| Machine learning | Random forest, SVM, KNN and other `caret` classifiers with feature selection, cross-validation and ROC curves |
| Source tracking | FEAST source attribution |
| Metabolome | Differential metabolites, PCA/PLS-DA/OPLS-DA, KEGG pathway mapping and enrichment |
| Metabolome × microbiome | MetOrigin origin inference, metabolite–microbe networks, correlation heatmaps |
| Transcriptome | Low-expression filtering, VST, PCA; DESeq2, edgeR and limma-voom; GO/KEGG over-representation and GSEA; WGCNA |
| Metagenome | HUMAnN functional profiles; ASV–species correlation against metagenomic data |
| Multi-omics integration | DIABLO/sPLS with feature selection, PLS-PM path models |
| Genome | NCBI genome search and download, GBFF annotation and KO counting, local BLAST |

Optional methods degrade gracefully. If a suggested package, Julia backend or reference database is missing, the affected tool reports why and either falls back to a supported implementation or stops with a clear message — it does not silently produce a different result.

---

## Reproducible by design

Most GUI tools end at a figure. MecoToolkit ends at a figure **and** the code that made it.

- Turn on *Generate code* in a module header (it is off by default). Every table or figure you export is accompanied by a `.R` file with the exact call, thresholds and parameters used.
- Because the code targets `microeco` directly, it keeps working outside the app — in RStudio, in a script, or in a reproducible report.

This is the main reason the project exists as an application rather than a set of scripts: the interface lowers the barrier to entry, while the generated code keeps the analysis transparent and portable.

---

## Tutorials

The tutorial series is being written for this repository. Each chapter is a self-contained walkthrough with the data, the clicks, the resulting figures, and the R code that reproduces them.

> **Status:** the table below is a roadmap. Chapters are marked as published only when their files are in `tutorials/`.

| # | Chapter | What it covers |
|---|---|---|
| 01 | Installation and first analysis | Install, load example data, run alpha and beta diversity, export results |
| 02 | Importing your own data | QIIME2, BIOM-exported TSV and delimited files; metadata and taxonomy; common pitfalls |
| 03 | From raw table to community structure | Filtering, rarefaction, composition, diversity |
| 04 | Differential abundance | Choosing among 20+ methods, reading the output, avoiding false positives |
| 05 | Environmental drivers | RDA/CCA, Mantel tests, variance partitioning |
| 06 | Co-occurrence networks | Construction, modules, topological roles, group comparison |
| 07 | Community assembly | Null models, NST, and how to interpret stochasticity |
| 08 | Functional prediction | FAPROTAX and Tax4Fun2, with the caveats that matter |
| 09 | Metabolomics and microbe–metabolite links | PLS-DA, KEGG enrichment, MetOrigin |
| 10 | Transcriptomics | QC, differential expression, enrichment, WGCNA |
| 11 | Multi-omics integration | DIABLO and PLS-PM on matched samples |
| 12 | Reproducible reporting | Generated code, parameter logs, and moving results into a paper |
| 13 | Agent workflows | Prompts, batch runs, and quality gates for AI-driven analysis |

If a topic you need is missing, open an issue — tutorial requests are a useful signal for what to write next.

---

## Data formats

| Data type | Accepted inputs |
|---|---|
| Amplicon feature table | QIIME2 artefacts (`.qza`), BIOM-exported TSV (text), TSV/CSV, RDS/RData |
| Taxonomy | Delimited table with rank columns, or the taxonomy inside a QIIME2 artefact |
| Sample metadata | TSV/CSV with one row per sample and a sample-ID column |
| Phylogenetic tree | Newick, when phylogenetic metrics are required |
| Metabolome | Feature matrix plus an annotation table with KEGG/HMDB identifiers |
| Transcriptome | Count matrix, sample metadata and gene annotation (CSV, TSV or XLSX) |
| Metagenome | HUMAnN functional profiles |
| Genome | NCBI accessions, or local GBFF files |

Exact column requirements and worked examples will live in `docs/` and `examples/` as those sections are published.

Binary `.biom` files are not read directly; export them as a BIOM-exported TSV first.

---

## Privacy and network access

MecoToolkit runs import, computation and plotting locally. The following features use the network; the table lists what is sent so you can decide what to enable.

| Feature | Default | Endpoint | What is sent | How to disable |
|---|---|---|---|---|
| Usage telemetry | On | `https://api.mecotoolkit.com/api/v1/telemetry/batch` | event type, module and method names, success/failure, timestamps, session ID, random device ID, app/OS/R version; error events include the error message and stack | Source installs: set `app_config$telemetry$enabled = FALSE` or clear `api_url` / `api_key`. Desktop builds do not currently expose a toggle in the UI; contact support for a telemetry-free build. |
| Update check | On | `https://api.mecotoolkit.com/api/v1/update/check` | current app version | Set `app_config$update_ui$enabled = FALSE` in a source install; the desktop updater is controlled by the Electron shell |
| Content feed | On | `https://api.mecotoolkit.com/api/v1/content/feed` | none (read-only) | Set `app_config$news$enabled = FALSE` |
| Model catalogue | On | `https://api.mecotoolkit.com/api/v1/models/catalog` | none (read-only) | Clear `app_config$llm_catalog_source` |
| Knowledge-base cloud search | Auto | `https://api.mecotoolkit.com/api/v1/kb/*` | search query | Set `app_config$kb_search_mode = "local"` |
| User profile / message board | Available | `api.mecotoolkit.com` | name, affiliation, email and message content you provide | Leave the profile empty / do not use the message board |
| AI assistant | Only when configured | your model provider | the prompt and the table/plot context you send | Do not configure a provider |
| Reference databases | Only when requested | `static.youxiangbio.com` | none (download only) | Use local files or skip the optional method |

Telemetry does not upload your data tables. Error events may include error messages and stack traces. The AI assistant sends prompts to the model provider you configure, not to MecoToolkit's servers; API keys are stored locally.

---

## FAQ

**Do I need to install R?**
No. MecoToolkit bundles its own R runtime and Julia. Core R packages ship with the app; packages installed on demand (for example `hypervolume` or OrgDb annotations) live in the user data directory (such as `%APPDATA%\MecoToolkit\r-lib`) and are not visible to a system R installation.

**How do I use the agent skill?**
See [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) for prerequisites, installation, runtime setup and examples.

**Does it run on macOS or Linux?**
Public installers currently target Windows x64. The Shiny application underneath (`microecoshiny`) can be installed from GitHub and run on any platform with R; native macOS and Linux desktop builds are not yet published.

**Can I work offline?**
Yes for the core workflow. Some features need the network: optional reference-database downloads, update checks, content feeds, usage telemetry (on by default), knowledge-base cloud search, the model catalogue, and the AI assistant, which calls the model provider you configure with your own API key. Model credentials are stored locally and are never sent to MecoToolkit's servers. See [Privacy and network access](#privacy-and-network-access).

**How do I know which method and parameters produced a result?**
Turn on *Generate code*. Each export gets a companion `.R` file; parameter logs are also kept for the session.

**Where should I report a problem?**
Application bugs and installation issues: [microecoshiny issues](https://github.com/ChiLiubio/microecoshiny/issues). Engine or method questions: [microeco issues](https://github.com/ChiLiubio/microeco/issues). Skill, tutorial or documentation problems: the issues of this repository. Security issues: follow [SECURITY.md](SECURITY.md) and do not open a public issue.

**Can I use it commercially?**
The repository content (skill, tutorials and documentation) is CC BY 4.0 and may be used commercially with attribution. The MecoToolkit desktop application requires a commercial license for commercial or enterprise deployment. See [License](#license).

---

## Citation

If MecoToolkit contributes to a publication, please cite the application and the methods it relies on. The engine papers:

Chi Liu, Xiangzhen Li, Felipe R. P. Mansoldo, Tong Chen, Fanzheng Meng, Ruixiang Tang, Siyu Zhou, Qinghua Yang, Ruixin Shao & Minjie Yao.
**microeco 2: A comprehensive R package for downstream analysis of microbiome omics data.**
*iMeta*, 2026, 5: e70132. <https://doi.org/10.1002/imt2.70132>

```bibtex
@article{liu2026microeco2,
  title   = {microeco 2: A comprehensive R package for downstream analysis of microbiome omics data},
  author  = {Liu, Chi and Li, Xiangzhen and Mansoldo, Felipe R. P. and Chen, Tong and Meng, Fanzheng and Tang, Ruixiang and Zhou, Siyu and Yang, Qinghua and Shao, Ruixin and Yao, Minjie},
  journal = {iMeta},
  year    = {2026},
  volume  = {5},
  pages   = {e70132},
  doi     = {10.1002/imt2.70132}
}
```

Chi Liu, Felipe R. P. Mansoldo, Hankang Li, Alane Beatriz Vermelho, Raymond Jianxiong Zeng, Xiangzhen Li & Minjie Yao.
**A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package.**
*Nature Protocols*, 2026, 21: 1300–1324. <https://doi.org/10.1038/s41596-025-01239-4>

Chi Liu, Yaoming Cui, Xiangzhen Li & Minjie Yao.
**microeco: an R package for data mining in microbial community ecology.**
*FEMS Microbiology Ecology*, 2021, 97(2): fiaa255. <https://doi.org/10.1093/femsec/fiaa255>

For the application itself, please cite MecoToolkit with its version number and the URL of this repository. A machine-readable `CITATION.cff` for this repository is included; it covers the skill and documentation, not the application binary.

---

## License

**This repository.** The skill, tutorials, documentation and examples in this repository are licensed under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). You may share and adapt them for any purpose, including commercial use, provided you give appropriate credit, link to the license, and indicate whether changes were made. See [LICENSE](LICENSE) for the attribution notice.

**Engine.** The R packages behind MecoToolkit — `microeco`, `microecoshiny`, `file2meco` and `meconetcomp` — are open source under GPL-3. They remain under GPL-3 when distributed with the application.

**Application.** The MecoToolkit desktop application is free for non-commercial personal academic research. Commercial or enterprise deployment — including use inside for-profit organisations, SaaS products or paid services — requires a commercial license obtained in advance. Contact <support@mecotoolkit.com>. This application license does not change the GPL-3 terms of the engine packages.

If you are unsure which license applies to your use case, contact <support@mecotoolkit.com>.

---

## Contributing

Contributions are welcome, especially tutorials, example datasets and corrections to the documentation. See [CONTRIBUTING.md](CONTRIBUTING.md) for the full guide.

- Open an issue before starting a substantial tutorial, so we can agree on scope and avoid duplication.
- Keep examples small enough to live in the repository, and include the expected output so a reader can tell whether their run succeeded.
- For skill changes, see [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) and [CONTRIBUTING.md](CONTRIBUTING.md).
- Screenshots should show the English interface unless the tutorial is specifically about the Chinese interface.

---

## Contact

- Website and downloads: <https://mecotoolkit.com>
- Support and commercial licensing: <support@mecotoolkit.com>
- Issues: <https://github.com/ChiLiubio/MecoToolkit/issues>
- Engine documentation: <https://github.com/ChiLiubio/microeco>

## Acknowledgements

MecoToolkit stands on the work of the `microeco` ecosystem and the wider R and Bioconductor communities. The methods it exposes were developed and published by the authors of those packages; this project contributes the interface, the runtime packaging and the reproducibility layer around them.
