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

The application ships with its own R runtime, so it installs like any other desktop program. Point it at a feature table, a metabolome matrix or an RNA-seq count table, and you can go from import and batch correction to publication-ready figures through a menu-driven interface — or hand the same analysis to an AI agent through the skill in this repository.

This repository is the companion to the application. It hosts the reusable, community-facing material around MecoToolkit: the **agent skill**, **tutorials**, **reference documentation** and **worked examples**.

> **Status.** The desktop interface is usable for day-to-day analysis; the agent skill's JSON schema may still gain fields between minor releases, so pin a commit if you build automation on top of it. The skill reports whether it matches the app version through `doctor` and every tool response, and points to an update when they differ.

---

## What MecoToolkit does

- **One interface for multiple omics domains.** Amplicon data (16S/18S/ITS), metabolomics, transcriptomics (RNA-seq), metagenomics, genomics, plus the joint analyses that connect them.
- **No R installation.** The installer bundles an R runtime, a portable Julia, and the core R packages the analyses need. First launch is ready to use; optional methods may download extra packages or reference databases on first use.
- **Local by default.** Import, computation and plotting run on your machine. A small number of features use the network: update checks, content feeds, optional reference-database downloads, the model catalogue, knowledge-base search, the optional user profile/message board, and the AI assistant you configure with your own API key.
- **Not a black box.** *Generate code* is on by default in every module header. Every exported table or figure gets a companion `<stem>_log.md` beside it, recording the method, the parameters actually used, references and the exact R code that produced it.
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
├── skill/
│   └── mecotoolkit/     # Agent skill: SKILL.md, README.md, scripts/mec.py, references
└── tutorials/           # End-to-end walkthroughs
```

| Path | Contents |
|---|---|
| `skill/mecotoolkit/` | The agent skill: `SKILL.md`, usage guide (`README.md`), `scripts/mec.py`, `scripts/mec.R`, and references |
| `tutorials/` | Step-by-step analyses with screenshots, expected outputs and the generated R code |

The repository is being populated in stages. Contributions of tutorials and examples are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md).

---

## Install the desktop app

1. **Download** the latest Windows x64 installer from **[mecotoolkit.com](https://mecotoolkit.com)**.
2. **Run the installer.** It installs per user by default, lets you choose the installation directory, and asks for a language (English or Chinese).

**Requirements:** Windows 10 or 11, 64-bit. Public installers currently target Windows x64. Native macOS and Linux desktop builds are not yet published. The headless skill can also run on macOS/Linux with a system R; see [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md).

---

## Agent skill

The headless skill lives in [`skill/mecotoolkit/`](skill/mecotoolkit/). It exposes the same analysis kernel to an AI agent as a JSON-driven command line, so an agent can import data, run a workflow, and leave CSV, PNG and R outputs on disk without opening the GUI.

See [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) for prerequisites, installation, `MECOTOOLKIT_HOME` / `MECOTOOLKIT_RSCRIPT` setup, the `doctor`/`probe` checks, the JSON contract, state files, error codes and troubleshooting.

If you use WorkBuddy, you can also search for `mecotoolkit` in its Skills section and install it directly.

The skill is a documented subset of the GUI; unsupported methods return `decision_required(not_implemented)` rather than approximating the result.

### Version and compatibility

The app and the skill are updated independently. `doctor` returns `versions` (`skill` / `app` / `relation` / `update_available`), and every tool response may carry `skill_update`:

- The skill is older than the app (`skill_older`): tools or parameters of the newer app may be unavailable; update the skill from the skill marketplace first.
- The skill is newer than the app (`skill_newer`): interfaces called by the skill may not exist in the older app; update the app or switch to a matching skill version.
- Versions match or cannot be read (`equal` / `unknown`): no notice.

An outdated skill usually still runs, but its results should not be described as "fully equivalent to the current GUI".

---

## Analysis coverage

The GUI is the reference implementation. A headless skill covers a documented subset; see [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) for the parity table and limitations. The table below summarizes the GUI's coverage.

| Area | What you can do |
|---|---|
| Data preparation | Import QIIME2, BIOM-exported TSV, TSV/CSV and RDS/RData; filter, rarefy and normalise; batch correction; aggregate samples or taxa; split by group; export tables and overview figures; reload a saved GUI session |
| Alpha diversity | Observed, Chao1, ACE, Shannon, Simpson, Pielou, InvSimpson, Fisher and Coverage (9 metrics), plus PD, with group-wise tests and rarefaction curves |
| Beta diversity | Bray–Curtis, Jaccard, weighted and unweighted UniFrac, Aitchison; PCoA and NMDS; PERMANOVA, ANOSIM and betadisper |
| Composition | Stacked bars, heatmaps, pie and donut charts, box and line plots with facets; abundance tables at every rank; core microbiome; Venn diagrams |
| Differential abundance | 20+ methods, including LEfSe, DESeq2, metagenomeSeq, ANCOM-BC2, ALDEx2, and Wilcoxon/Kruskal–Wallis, with volcano plots and per-method result tables |
| Environmental drivers | Correlation heatmaps, RDA and CCA with permutation tests, Mantel tests, variance partitioning, autocorrelation |
| Networks | Co-occurrence networks with FlashWeave, SpiecEasi, SparCC, Spearman, Pearson and beemStatic; node and edge tables; modules and topological roles; multi-network comparison |
| Community assembly | NTI, NRI, betaNTI, betaMPD, NST and C-score |
| Functional prediction | FAPROTAX (built-in database), FAPROTAX2 reference-tree inference, fungal trait databases, Tax4Fun2 (with aFRI/rFRI), functional redundancy, species–function matrices |
| Phylogeny and niche | Fan and rectangular tree layouts; niche breadth and overlap |
| Machine learning | Random forest, SVM, KNN and other `caret` classifiers with feature selection, cross-validation and ROC curves |
| Source tracking | Microbial source tracking with the built-in SourceTrack engine |
| Metabolome | Differential metabolites, PCA/PLS-DA/OPLS-DA, KEGG pathway mapping and enrichment |
| Metabolome × microbiome | MetOrigin origin inference, metabolite–microbe networks, correlation heatmaps |
| Transcriptome | Low-expression filtering, VST, PCA; DESeq2, edgeR and limma-voom with optional covariates; GO/KEGG over-representation (optional GO simplification and background universe) and GSEA; WGCNA (signed / bicor defaults) |
| Metagenome | HUMAnN functional profiles and Kraken taxonomic profiles; ASV–species correlation against metagenomic data |
| Multi-omics integration | DIABLO/sPLS with feature selection, PLS-PM path models |
| Genome | NCBI genome search and download, GBFF annotation and KO counting, local BLAST |
| Cloud computing (GUI, VIP) | Genome annotation (Bakta), metabolic analysis (gapseq + SMETANA), community metabolic simulation (dFBA) and community steady-state modelling (ctFBA); cloud service requiring a VIP account, not available in the headless skill |

---

## Reproducible by design

Most GUI tools end at a figure. MecoToolkit ends at a figure **and** the code that made it.

- *Generate code* is on by default in module headers and can be switched off per module. Every table or figure you export is accompanied by a `<stem>_log.md` sidecar with the method, the exact call, thresholds, parameters, references and a runnable R code block.
- The skill returns the same code in its `code` field for manual auditing, re-running and editing. `code` is provenance, not an instruction for the agent to execute.
- Because the code targets `microeco` directly, it keeps working outside the app — in RStudio, in a script, or in a reproducible report.

This is the main reason the project exists as an application rather than a set of scripts: the interface lowers the barrier to entry, while the generated code keeps the analysis transparent and portable.

---

## Tutorials

Sixteen hands-on tutorials live in [`tutorials/`](tutorials/). Each is a self-contained walkthrough with screenshots, real results and the R code that reproduces them.

**[Browse the tutorial gallery →](https://chiliubio.github.io/MecoToolkit/tutorials/)**

| # | Tutorial | Topic |
|---|---|---|
| 001 | [From Zero to FAPROTAX2: A Complete Functional Prediction Workflow in MecoToolkit (with Screenshots)](https://chiliubio.github.io/MecoToolkit/tutorials/001_FAPROTAX2_tutorial_en.html) | Functional prediction |
| 002 | [Six Network Methods, Explained: A hands-on Co-occurrence Network Workflow in MecoToolkit](https://chiliubio.github.io/MecoToolkit/tutorials/002_network_methods_en.html) | Co-occurrence networks |
| 003 | [One Formula, Four Tests: Getting Started with the Multi-Factor Analysis Skill in MecoToolkit](https://chiliubio.github.io/MecoToolkit/tutorials/003_MultiFactor_tutorial_en.html) | Multi-factor analysis |
| 004 | [Differential Analysis Is More Than Picking a Method: A Hands-on Guide in MecoToolkit](https://chiliubio.github.io/MecoToolkit/tutorials/004_DifferentialAnalysis_tutorial_en.html) | Differential abundance |
| 005 | [glmm_beta in Practice: Beta Mixed Models for Relative Abundance and Repeated Measures](https://chiliubio.github.io/MecoToolkit/tutorials/005_GLMMbeta_tutorial_en.html) | Beta mixed models |
| 006 | [Who Produces This Metabolite? A Complete Metabolite Origin Inference Workflow in MecoToolkit](https://chiliubio.github.io/MecoToolkit/tutorials/006_MetaboliteOrigin_tutorial_en.html) | Metabolomics |
| 009 | [ASV Method Comparison: Don't Let One Method Decide the Conclusion](https://chiliubio.github.io/MecoToolkit/tutorials/009_DiffCompare_tutorial_en.html) | Method comparison |
| 010 | [Microbiome Batch Correction: Is a 69% Drop in R² Enough?](https://chiliubio.github.io/MecoToolkit/tutorials/010_BatchCorrection_tutorial_en.html) | Batch correction |
| 011 | [HUMAnN Functional Profiles: From RPK Tables to Pathway Differences](https://chiliubio.github.io/MecoToolkit/tutorials/011_HUMAnN_tutorial_en.html) | Functional profiles (HUMAnN) |
| 012 | [Bracken Species Abundance: From MPA Import to LEfSe Differences](https://chiliubio.github.io/MecoToolkit/tutorials/012_Bracken_tutorial_en.html) | Species abundance (Bracken) |
| 014 | [How to Run FEAST Source Tracking: Three-Column Mapping and Unknown](https://chiliubio.github.io/MecoToolkit/tutorials/014_SourceTracking_tutorial_en.html) | Source tracking (FEAST) |
| 015 | [How to Use the Sample Summary Table: Alpha Metrics and PCoA Axes in One Table](https://chiliubio.github.io/MecoToolkit/tutorials/015_SampleSummaryTable_tutorial_en.html) | Sample summary tables |
| 016 | [Run Five Analyses at Once and Combine Taxa into One Table](https://chiliubio.github.io/MecoToolkit/tutorials/016_TaxaSummaryTable_tutorial_en.html) | Taxa summary tables |
| 017 | [Phylogenetic Tree Plot: Making a Readable Tree](https://chiliubio.github.io/MecoToolkit/tutorials/017_PhyloTree_tutorial_en.html) | Phylogenetic trees |
| 018 | [From Genomes to Dynamic Communities: What Community Metabolic Simulation Actually Computes](https://chiliubio.github.io/MecoToolkit/tutorials/018_CommunitySimulation_tutorial_en.html) | Community simulation |
| 019 | [Predict Before You Culture: How Steady-State Simulation Predicts Short-Chain Fatty Acids](https://chiliubio.github.io/MecoToolkit/tutorials/019_SteadyState_tutorial_en.html) | Steady-state simulation |

If a topic you need is missing, open an issue — tutorial requests are a useful signal for what to write next.

---

## Data formats

| Data type | Accepted inputs |
|---|---|
| Amplicon feature table | QIIME2 artefacts (`.qza`), BIOM-exported TSV (text), TSV/CSV, RDS/RData |
| Taxonomy | Delimited table with rank columns, or the taxonomy inside a QIIME2 artefact |
| Sample metadata | TSV/CSV with one row per sample and a sample-ID column; batch correction additionally needs a batch-label column (≥ 2 levels, no missing values) |
| Phylogenetic tree | Newick, when phylogenetic metrics are required |
| Metabolome | Feature matrix plus an annotation table with KEGG/HMDB identifiers |
| Transcriptome | Count matrix, sample metadata and gene annotation (CSV, TSV or XLSX) |
| Metagenome | HUMAnN functional profiles and Kraken taxonomic profiles |
| Genome | NCBI accessions, or local GBFF files |

Exact column requirements and worked examples will live in `docs/` and `examples/` as those sections are published.

Binary `.biom` files are not read directly; export them as a BIOM-exported TSV first.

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
- Report security issues as described in [SECURITY.md](SECURITY.md).

---

## Contact

- Website and downloads: <https://mecotoolkit.com>
- Support and commercial licensing: <support@mecotoolkit.com>
- Issues: <https://github.com/ChiLiubio/MecoToolkit/issues>
- Engine documentation: <https://github.com/ChiLiubio/microeco>

## Acknowledgements

MecoToolkit stands on the work of the `microeco` ecosystem and the wider R and Bioconductor communities. The methods it exposes were developed and published by the authors of those packages; this project contributes the interface, the runtime packaging and the reproducibility layer around them.
