# MecoToolkit

<p align="center">
  <strong>简体中文</strong> · <a href="README.md">English</a>
</p>

**MecoToolkit** 是面向微生物组多组学分析的桌面应用，也是 [`microeco`](https://github.com/ChiLiubio/microeco) 生态的图形前端：相同的数据结构与统计方法，加上菜单式界面和可复现的 R 代码，无需自己写 R。

应用自带 R 运行时，安装方式与普通桌面软件一致。把丰度表、代谢组矩阵或 RNA-seq count 表交给它，就可以从导入一路走到可发表的图；也可以把同一套分析交给 AI Agent，通过本仓库的 skill 以无界面方式运行。

本仓库是应用的配套仓库，提供 **agent skill**、**教程**、**参考文档** 和 **示例**。应用源码在 [`microecoshiny`](https://github.com/ChiLiubio/microecoshiny)。

> **状态：** MecoToolkit 仍在开发中（v0.4.x；skill manifest 当前为 0.4.8）。桌面界面可用于日常分析；skill 的 JSON schema 仍可能在小版本间增加字段，若要构建自动化，请固定 commit。

---

## 主要功能

- **一套界面覆盖四个组学方向。** 扩增子（16S/18S/ITS）、代谢组、转录组（RNA-seq）、宏基因组，以及它们之间的联合分析。
- **无需安装 R。** 安装包自带 R、便携 Julia 和核心 R 包；首次启动即可使用。可选方法可能首次使用时下载额外包或参考数据库。
- **默认本地运行。** 导入、计算和绘图都在本机完成。少数功能使用网络：使用情况遥测（默认开启）、更新检查、内容推送、可选参考数据库下载、模型目录、知识库检索、可选的用户资料/留言板，以及使用你自己的 API key 配置的 AI 助手。详见[隐私与网络](#隐私与网络)。
- **不是黑盒。** 在模块标题栏打开 *Generate code*，每个导出的表或图旁边都会写入一个 `.R` 文件，包含产生该结果的完整调用和参数。
- **双语界面。** 界面可在英语和中文之间切换，安装器也会让你先选语言。
- **Agent 可用。** [`skill/mecotoolkit/`](skill/mecotoolkit/) 中的 skill 把同一套 R 内核以无界面、JSON 驱动的方式交给 AI Agent，无需打开 GUI。使用指南见 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md)。

---

## 仓库内容

```text
MecoToolkit/
├── README.md
├── README.zh-CN.md
├── LICENSE
├── CITATION.cff
├── CONTRIBUTING.md
├── SECURITY.md
├── skill/
│   └── mecotoolkit/     # Agent skill：SKILL.md、README.md、scripts/mec.py、references
├── tutorials/           # 计划中：端到端教程
├── docs/                # 计划中：参考文档与排障
├── examples/            # 计划中：小型示例数据与预期输出
└── assets/              # 计划中：文档图片与截图
```

| 路径 | 内容 | 状态 |
|---|---|---|
| `skill/mecotoolkit/` | Agent skill：`SKILL.md`、使用指南（`README.md`）、`scripts/mec.py`、`scripts/mec.R`、参考文档 | 已就绪 |
| `tutorials/` | 带截图、预期输出和生成 R 代码的分步教程 | 计划中 |
| `docs/` | 数据格式、参数语义、方法选择、FAQ | 计划中 |
| `examples/` | 用于验证安装和跟做教程的小型数据集 | 计划中 |
| `assets/` | 文档使用的图片 | 计划中 |

仓库会分阶段补充内容。欢迎贡献教程和示例，详见 [CONTRIBUTING.md](CONTRIBUTING.md)。

---

## 安装桌面版

1. **下载**：从 **[mecotoolkit.com](https://mecotoolkit.com)** 下载最新的 Windows x64 安装包。
2. **运行安装器**：默认按当前用户安装，可选择安装目录，并选择界面语言（英语或中文）。
3. **启动 MecoToolkit**：无需安装 R 或 Julia，两者已随应用打包；不包含 RStudio。
4. **加载内置示例数据**：在 *Import* 模块中先确认环境正常，再导入自己的数据。
5. **保持更新**：应用启动时会检查更新，最新安装包始终在官网。

由于打包了 R、Julia 和核心分析包，安装包明显大于普通 R 包（约 700–800 MB），首次启动也会比后续启动慢；可选包和参考数据库可能首次使用时下载。

**系统要求：** Windows 10 或 11，64 位。当前公开安装包仅面向 Windows x64；底层 Shiny 应用可从 GitHub 安装并在任何有 R 的平台上运行，但 macOS/Linux 桌面安装包尚未发布。无界面 skill 的跨平台说明见 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md)。

---

## Agent skill

无界面 skill 位于 [`skill/mecotoolkit/`](skill/mecotoolkit/)，把同一套分析内核以 JSON 驱动的方式交给 AI Agent。使用指南（英文）见 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md)，包含 Python 前置条件、安装、`MECOTOOLKIT_HOME` / `MECOTOOLKIT_RSCRIPT`、`doctor`/`probe`、JSON 契约、状态文件、错误码和排障。

skill 是 GUI 的子集；未实现的方法返回 `decision_required(not_implemented)`，不会近似替代。

---

## 分析覆盖

GUI 是参考实现。无界面 skill 覆盖有文档的子集，逐项对比与限制见 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md)。下表概括 GUI 的覆盖范围。

| 领域 | 可以做什么 |
|---|---|
| 数据准备 | 导入 QIIME2、BIOM 导出的 TSV、TSV/CSV、RDS/RData；过滤、稀疏化、归一化；按样本或分类聚合；按组拆分；导出表和概览图；读取已保存的 GUI 会话 |
| Alpha 多样性 | Observed、Chao1、ACE、Shannon、Simpson、Pielou、InvSimpson、Fisher、Coverage（9 项）加 PD；组间检验和稀释曲线 |
| Beta 多样性 | Bray–Curtis、Jaccard、加权/非加权 UniFrac、Aitchison；PCoA 和 NMDS；PERMANOVA、ANOSIM、betadisper |
| 群落组成 | 堆叠柱、热图、饼图/环形图、箱线图和折线图（支持分面）；各分类层级丰度表；核心微生物；Venn 图 |
| 差异丰度 | 20+ 方法，包括 LEfSe、DESeq2、edgeR、ANCOM-BC2、ALDEx2、Wilcoxon/Kruskal–Wallis；火山图和逐方法结果表 |
| 环境因子 | 相关热图、RDA/CCA 与置换检验、Mantel 检验、方差分解、自相关 |
| 网络 | FlashWeave、SpiecEasi、SparCC、Spearman、Pearson、beemStatic；节点/边表；模块和拓扑角色 |
| 群落构建 | NTI、NRI、betaNTI、betaMPD、NST、C-score；Julia 加速零模型，显式 R 回退 |
| 功能预测 | FAPROTAX、真菌性状库、Tax4Fun2、功能冗余、物种–功能矩阵 |
| 系统发育与生态位 | 扇形/矩形树图；生态位宽度和重叠 |
| 机器学习 | 随机森林、SVM、KNN 及其他 `caret` 分类器；特征选择、交叉验证、ROC |
| 溯源 | FEAST 来源归因 |
| 代谢组 | 差异代谢物、PCA/PLS-DA/OPLS-DA、KEGG 通路映射与富集 |
| 代谢组 × 微生物组 | MetOrigin 来源推断、代谢物–微生物网络、相关热图 |
| 转录组 | 低表达过滤、VST、PCA；DESeq2、edgeR、limma-voom；GO/KEGG ORA 和 GSEA；WGCNA |
| 宏基因组 | HUMAnN 功能谱；ASV–物种相关 |
| 多组学整合 | DIABLO/sPLS 特征选择、PLS-PM 路径模型 |
| 基因组 | NCBI 基因组检索与下载、GBFF 注释与 KO 计数、本地 BLAST |

可选方法会优雅降级。缺少包、Julia 后端或参考数据库时，工具会说明原因，并回退到受支持的实现或给出明确错误，不会静默产生不同结果。

---

## 可复现设计

多数 GUI 工具止于一张图；MecoToolkit 止于一张图**加上**产生它的代码。

- 在模块标题栏打开 *Generate code*（默认关闭）。每个导出的表或图旁边都会写一个 `.R` 文件，包含完整调用、阈值和参数。
- skill 在 `code` 字段返回同一份代码，便于人工审计、复跑和修改。`code` 是 provenance，不是让 Agent 执行的指令。
- 代码直接面向 `microeco`，离开应用后仍可在 RStudio、脚本或可复现报告中运行。

这正是项目以应用而不是脚本集合存在的原因：界面降低门槛，生成代码保持分析透明、可迁移。

---

## 数据格式

| 数据类型 | 接受的输入 |
|---|---|
| 扩增子丰度表 | QIIME2 artefact（`.qza`）、BIOM 导出的 TSV（文本）、TSV/CSV、RDS/RData |
| 分类表 | 带分类层级列的表格，或 QIIME2 artefact 内的 taxonomy |
| 样本元数据 | 每行一个样本、带 sample-ID 列的 TSV/CSV |
| 系统发育树 | Newick；需要系统发育指标时使用 |
| 代谢组 | 特征矩阵 + 带 KEGG/HMDB 标识的注释表 |
| 转录组 | Count 矩阵、样本元数据、基因注释（CSV、TSV 或 XLSX） |
| 宏基因组 | HUMAnN 功能谱 |
| 基因组 | NCBI accession，或本地 GBFF 文件 |

二进制 `.biom` 不直接读取；请先导出为 BIOM TSV。完整列要求和示例将在 `docs/`、`examples/` 发布后提供。

---

## 隐私与网络

MecoToolkit 的导入、计算和绘图默认在本机完成。以下功能使用网络：

- **使用情况遥测（默认开启）：** 发送事件类型、模块/方法名、成功/失败、时间戳、会话 ID、随机设备 ID、应用/OS/R 版本；错误事件包含错误消息和堆栈。不上传数据表。源安装可通过 `app_config$telemetry$enabled = FALSE` 关闭；桌面版目前没有 UI 开关，可联系支持获取无遥测构建。
- **更新检查、内容推送、模型目录：** 只发送当前版本或不发送数据。
- **知识库云端检索：** 发送检索词；可设为 `local`。
- **用户资料/留言板：** 只在你填写时发送姓名、单位、邮箱和留言内容。
- **AI 助手：** 提示词和表/图上下文发送给你配置的模型提供商，不发送到 MecoToolkit 服务器；API key 保存在本地。
- **参考数据库下载：** 只在你请求时从 `static.youxiangbio.com` 下载。

---

## 常见问题

**需要安装 R 吗？**
不需要。MecoToolkit 自带 R 和 Julia。核心 R 包随应用提供；按需安装的包（如 `hypervolume`、OrgDb 注释）放在用户数据目录（如 `%APPDATA%\MecoToolkit\r-lib`），系统 R 看不到。

**如何使用 agent skill？**
见 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md)，包含前置条件、安装、运行时设置和示例。

**支持 macOS/Linux 吗？**
当前公开安装包面向 Windows x64。底层 Shiny 应用可在任何有 R 的平台上运行；原生 macOS/Linux 桌面安装包尚未发布。

**可以离线使用吗？**
核心流程可以。可选参考数据库、更新检查、内容推送、遥测、知识库检索、模型目录和 AI 助手需要网络。模型凭据保存在本地，不会发送到 MecoToolkit 服务器。

**如何知道结果用了什么方法和参数？**
打开 *Generate code*；每个导出都有配套 `.R` 文件，会话中也会保留参数日志。

**遇到问题去哪里报告？**
应用和安装问题：[microecoshiny issues](https://github.com/ChiLiubio/microecoshiny/issues)。引擎/方法问题：[microeco issues](https://github.com/ChiLiubio/microeco/issues)。skill、教程、文档问题：本仓库 issues。安全问题请按 [SECURITY.md](SECURITY.md) 私下报告，不要开公开 issue。

**可以商用吗？**
本仓库内容（skill、教程、文档）采用 CC BY 4.0，可商用但需署名。MecoToolkit 桌面应用对非商业个人学术研究免费；商业或企业部署需要商业授权。详见[许可](#许可)。

---

## 引用

如果 MecoToolkit 对发表有帮助，请引用应用及所依赖的方法。引擎论文：

Chi Liu, Xiangzhen Li, Felipe R. P. Mansoldo, Tong Chen, Fanzheng Meng, Ruixiang Tang, Siyu Zhou, Qinghua Yang, Ruixin Shao & Minjie Yao.
**microeco 2: A comprehensive R package for downstream analysis of microbiome omics data.**
*iMeta*, 2026, 5: e70132. <https://doi.org/10.1002/imt2.70132>

Chi Liu, Felipe R. P. Mansoldo, Hankang Li, Alane Beatriz Vermelho, Raymond Jianxiong Zeng, Xiangzhen Li & Minjie Yao.
**A workflow for statistical analysis and visualization of microbiome omics data using the R microeco package.**
*Nature Protocols*, 2026, 21: 1300–1324. <https://doi.org/10.1038/s41596-025-01239-4>

Chi Liu, Yaoming Cui, Xiangzhen Li & Minjie Yao.
**microeco: an R package for data mining in microbial community ecology.**
*FEMS Microbiology Ecology*, 2021, 97(2): fiaa255. <https://doi.org/10.1093/femsec/fiaa255>

应用本身请引用 MecoToolkit 及版本号和本仓库 URL。仓库内提供机器可读的 `CITATION.cff`，覆盖本仓库的 skill 与文档，不包含应用二进制。

---

## 许可

- **本仓库：** skill、教程、文档和示例采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。可共享和改编（包括商用），需署名、链接许可证并说明是否修改。见 [LICENSE](LICENSE)。
- **引擎：** `microeco`、`microecoshiny`、`file2meco`、`meconetcomp` 采用 GPL-3；随应用分发时仍受 GPL-3 约束。
- **应用：** MecoToolkit 桌面应用对非商业个人学术研究免费；商业或企业部署（包括营利组织内部使用、SaaS、付费服务）需提前获得商业授权，联系 <support@mecotoolkit.com>。应用授权不改变引擎包的 GPL-3 条款。

不确定适用哪种许可时，请联系 <support@mecotoolkit.com>。

---

## 贡献

欢迎贡献教程、示例数据和文档修正。开始较大的教程或 skill 改动前，请先开 issue 对齐范围。完整指南见 [CONTRIBUTING.md](CONTRIBUTING.md)。

- 示例要足够小，能放进仓库，并包含预期输出。
- 截图默认使用英文界面，除非教程专门讲中文界面。
- skill 改动请先看 [skill/mecotoolkit/README.md](skill/mecotoolkit/README.md) 和 [CONTRIBUTING.md](CONTRIBUTING.md)。
- 安全问题请按 [SECURITY.md](SECURITY.md) 处理。

---

## 联系

- 网站与下载：<https://mecotoolkit.com>
- 支持与商业授权：<support@mecotoolkit.com>
- Issues：<https://github.com/ChiLiubio/MecoToolkit/issues>
- 引擎文档：<https://github.com/ChiLiubio/microeco>

## 致谢

MecoToolkit 建立在 `microeco` 生态以及更广泛的 R / Bioconductor 社区之上。应用贡献的是界面、运行时打包和可复现层；方法本身由相应包的作者开发并发表。
