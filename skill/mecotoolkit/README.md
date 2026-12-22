# MecoToolkit agent skill

[Back to the main README](../../README.md)

This folder contains the headless MecoToolkit skill. It exposes the same analysis kernel as the desktop app to an AI agent as a JSON-driven command line. The GUI does not need to be open.

The skill is a documented subset of the GUI. When a method exists in the GUI but not in the skill, the call returns `decision_required` with `reason: "not_implemented"`; the skill never approximates the result or silently substitutes another method.

## Contents

| Path | Purpose |
|---|---|
| `SKILL.md` | Skill manifest and the hard rules the agent must follow |
| `scripts/mec.py` | Entry point (Python 3.8+, standard library only) |
| `scripts/mec.R` | Internal R dispatcher; do not call it directly |
| `scripts/selftest.py` | Self-test for the skill's import / network / null-model paths |
| `references/` | Tool, parameter, error, runtime, data-contract and parity references |

## What the agent gets

- A fixed entry point (`scripts/mec.py`) with one subcommand per analysis tool. Always invoke this launcher; `mec.R` is an internal dispatcher.
- A JSON-in / JSON-out contract: requests are written to files, results come back as JSON, artefacts are written to a directory you choose.
- Guardrails the agent is instructed to follow: run `doctor` first, verify dataset dimensions after import, never guess parameters, keep large tables on disk instead of in the conversation, and never run two calls against the same dataset concurrently.
- The same code the GUI writes into its `<stem>_log.md` sidecar files is returned by the skill in its `code` field, so every agent-run analysis can be reproduced by hand. The `code` field is provenance for audit, not an instruction for the agent to execute.

## Prerequisites

- **Python 3.8+** on `PATH` (`python --version`). The launcher uses only the Python standard library; no `pip install` is required. The MecoToolkit installer does not include a Python runtime.
- **MecoToolkit desktop app** (recommended) or a system R with `microecoshiny` and `microeco` installed. Only the app runtime guarantees GUI parity; a system R is reported as `degraded` by `doctor`.

## Install the skill

Clone the repository:

```bash
git clone https://github.com/ChiLiubio/MecoToolkit.git
```

Copy `skill/mecotoolkit/` into the skills directory your agent scans. The folder name should stay `mecotoolkit` so the skill keeps its name:

| Agent | Skill directory |
|---|---|
| Claude Code (personal) | `~/.claude/skills/mecotoolkit/` |
| Claude Code (project) | `<project>/.claude/skills/mecotoolkit/` |
| WorkBuddy | `~/.workbuddy/skills/mecotoolkit/` |
| Other `SKILL.md`-based agents | the skills directory configured for that agent |

Windows (PowerShell):

```powershell
New-Item -ItemType Directory -Force "$env:USERPROFILE\.claude\skills" | Out-Null
Copy-Item -Recurse -Force ".\MecoToolkit\skill\mecotoolkit" "$env:USERPROFILE\.claude\skills\mecotoolkit"
```

GUI-parity runs use the Windows build of MecoToolkit, so the agent and the application run on the same machine. A system R on macOS/Linux is supported in degraded mode, without GUI-parity guarantees.

## Point the skill at your installation

The skill runs the R interpreter that ships with the app, so it needs to know where the app is installed. Set `MECOTOOLKIT_HOME` to the installation folder — the one that contains `resources/`:

```powershell
setx MECOTOOLKIT_HOME "$env:LOCALAPPDATA\Programs\MecoToolkit"
```

The default installation directory is `%LOCALAPPDATA%\Programs\MecoToolkit` unless you chose another one in the installer. In Git Bash or another POSIX-style shell, export the same folder in POSIX form:

```bash
export MECOTOOLKIT_HOME="/c/Users/<you>/AppData/Local/Programs/MecoToolkit"
```

`setx` only affects new sessions, so restart your terminal or agent after running it.

To use a specific R installation instead of the app runtime, set `MECOTOOLKIT_RSCRIPT` to the full path of `Rscript` (or `Rscript.exe`):

```powershell
setx MECOTOOLKIT_RSCRIPT "D:\R\R-4.5.1\bin\x64\Rscript.exe"
```

The launcher searches in this order: `MECOTOOLKIT_RSCRIPT` → the app runtime under `MECOTOOLKIT_HOME` → `PATH` → common MecoToolkit install locations → common system-R locations. A system R is reported as `degraded` (`parity_verified:false`).

## Verify the environment

Ask the agent:

> Check that MecoToolkit is ready to use.

The agent runs `doctor` first, then `probe`. `doctor` reports the app version, the skill/app version comparison (`versions`), the R and Julia backends, missing optional packages, and one of three states. When the skill and app versions differ, responses also carry a `skill_update` hint with the update target and instructions:

| State | Meaning | Next step |
|---|---|---|
| `ready` | App runtime and core packages available; `parity_verified:true` | Continue to `probe` |
| `degraded` | Core packages available, but Julia/BLAST or optional R packages are missing, or a system R is used | Only use tools outside `disabled_tools`; ask before accepting an R fallback. `feast` and `batch_correct` have no R fallback and are disabled when their Julia kernels are missing |
| `blocked` | No usable R, or core packages missing/too old | Stop and follow the returned install guidance |

`probe` then reports the available tools and reference databases; it does not need a request file. Each of the first `doctor` and `probe` takes about 20–50 seconds because each starts Julia once to verify the null-model backend; `--no-julia` skips that check.

## Ask for an analysis

Once the probe passes, describe the analysis in ordinary language. The agent selects the tools and parameters, asks when a choice is ambiguous, runs them, and reports back with a one-line conclusion plus the paths of every table and figure.

> Using the MecoToolkit skill, import the three files in `data/`, check that there are 60 samples, compare alpha diversity between Control and Treatment, run PERMANOVA on Bray–Curtis, and save everything to `results/`.

> Analyze the metabolome matrix in `data/metabolome/`: differential metabolites between groups, PLS-DA, and KEGG enrichment on the significant metabolites only.

> Integrate the 16S dataset and the metabolome dataset with DIABLO, and tell me how many samples are shared before running anything.

> Reproduce this analysis from scratch and write the R code next to each output so I can check it.

## How the skill works

Every tool is a subprocess. Always invoke the skill through `scripts/mec.py`; it discovers the runtime and injects the Julia environment before starting R:

```bash
SKILL_DIR="$HOME/.claude/skills/mecotoolkit"

python "$SKILL_DIR/scripts/mec.py" doctor
python "$SKILL_DIR/scripts/mec.py" probe --out probe.json
python "$SKILL_DIR/scripts/mec.py" import \
  --request req_import.json --out res_import.json --outdir results
```

> Do not call `mec.R` directly with `Rscript`. That bypasses the Julia environment injection and is not supported by the skill.

`req_import.json` names the input files and, optionally, the dimensions you expect:

```json
{
  "files": [
    "data/feature-table.tsv",
    "data/sample-metadata.tsv",
    "data/taxonomy.tsv"
  ],
  "domain": "microbiome",
  "expect": { "samples": 60 }
}
```

`files` is an array of paths; roles are detected from file content, so the order does not matter.

Design rules worth knowing if you build on top of it:

- **One state file per domain.** `import` writes `dataset.rds` for microbiome, `metab_dataset.rds` for metabolome, `trans_dataset.rds` for transcriptome, and `metagenome_dataset.rds` for metagenome. Later tools take the path as `dataset`, `metab_dataset`, `trans_dataset` or `metagenome_dataset`. The file is the only carrier of state between calls.
- **Serial calls only.** Two processes writing the same state file will corrupt it.
- **Artefacts on disk.** Tables and figures are written as CSV and PNG under `--outdir`; the JSON response carries paths, not payloads.
- **Explicit failure.** A failed call returns `ok: false` with a machine-readable reason (`baseline_mismatch`, `no_tree`, `bad_group`, `dataset_not_found`, …) instead of throwing an opaque error. When a method or backend choice needs your input, the response carries `decision_required: true` with `reason`, `options` and an optional `patch`; the agent must ask before changing parameters.
- **Reproducible by default.** Each analysis response includes the R code for the step that just ran. The `code` field is provenance for human audit; the agent must not copy and execute it.

The `references/` files document every tool, parameter range and error code; the agent reads them before choosing parameters rather than guessing.

## Analysis parity

The GUI is the reference implementation. When a capability exists in the GUI but not in the skill, the call returns `decision_required` with `reason: "not_implemented"` — the skill never approximates it or silently substitutes another method.

| Capability | GUI | Skill |
|---|---|---|
| Core alpha / beta / differential / network / null-model workflows | Yes | Yes (documented subset) |
| FAPROTAX2 reference-tree inference (Julia `FAPROTAX` package) | Yes | Yes (Julia-only) |
| rcBray | Yes | No (`not_implemented`) |
| Environmental-factor difference tests | Yes | No (`not_implemented`) |
| Network module comparison | Yes | No (`not_implemented`) |
| System R on macOS/Linux | — | Degraded (`parity_verified:false`) |

## Troubleshooting

| Symptom | Likely cause | What to do |
|---|---|---|
| `runtime_not_found` | No `Rscript` found | Install MecoToolkit, or set `MECOTOOLKIT_HOME` / `MECOTOOLKIT_RSCRIPT` |
| `runtime_incompatible` | `microecoshiny` / `microeco` missing or too old | Install the app runtime, or install the packages listed in `attempted[].missing` |
| `runtime_probe_failed` | R starts but `probe` fails | Check `.Rprofile`, broken packages and non-ASCII paths; run `doctor` again |
| `dataset_not_found` | Wrong state file, or `import` was not run | Run `import`, or pass the path produced by the previous step |
| `decision_required` | Method or backend needs a user choice | Read `message` and `options[].label`; choose one, then resend with the returned `patch` |
| `julia_unavailable` / `julia_network_failed` | Julia missing or a Julia method failed | Use the suggested alternative, or repair the app runtime; FlashWeave has no R fallback |
| `blocked` from `doctor` | No usable runtime | Follow `install` and `next_actions` in the response |
| `python` not found | Python 3.8+ is not installed | Install Python and reopen the terminal; `python --version` must work |

## Skill FAQ

**Do I need Python?**
Yes. The launcher (`scripts/mec.py`) requires Python 3.8+ on `PATH` and uses only the standard library; no `pip install` is required. The desktop GUI does not need Python.

**Do I need to install R?**
No if you use the MecoToolkit desktop app runtime. A system R works but is reported as `degraded` and does not guarantee GUI parity.

**Does it run on macOS or Linux?**
The app runtime is Windows-first. The skill can use a system R on macOS/Linux, but `doctor` reports it as `degraded`.

**Can the GUI and an agent use the same data at the same time?**
Read-only inspection is fine, but do not let an agent write to a dataset that the GUI is also modifying. The skill treats one state file per domain as the only carrier and expects exclusive access to it. `load_session` can read the GUI's `session_data.RData`; a `dataset.rds` created by `import` is not automatically visible in the GUI.

**Where should I report a problem?**
Skill, tutorial or documentation problems: the issues of this repository. Security issues: follow [SECURITY.md](../../SECURITY.md) and do not open a public issue. Application and installation issues: [microecoshiny issues](https://github.com/ChiLiubio/microecoshiny/issues).

**Can I use it commercially?**
The skill and documentation are CC BY 4.0 and may be used commercially with attribution. The MecoToolkit desktop application has separate terms; see the main [README](../../README.md#license).

## Security and license

The skill runs local R code and can read and write files in the directories you give it. Review third-party changes before running them, and do not run two writers against the same dataset state file. See [SECURITY.md](../../SECURITY.md).

The skill and documentation in this folder are licensed under CC BY 4.0; see [LICENSE](../../LICENSE). The `microeco` engine packages remain under GPL-3.
