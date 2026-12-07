# Runtime Installation and Discovery

> This skill does not download or install anything. If the runtime is missing, it only returns `blocked` plus installation guidance;
> whether to install is up to the user. All commands are handled uniformly at the `scripts/mec.py` layer.

## 1. What is needed

| Option | Suitable for | Notes |
|---|---|---|
| **MecoToolkit desktop app** (recommended) | Windows x64 | Bundles R, microecoshiny, microeco, Julia and BLAST; ready to use after installation |
| **System R** | Windows / macOS / Linux | You must install R + microecoshiny + microeco + dependencies yourself; **not the same runtime as the GUI, `parity_verified:false`, results are not guaranteed to match the GUI** |

Minimum versions:

- R >= 4.1.0
- microecoshiny >= 0.4.3 (this skill was validated against 0.5.0)
- microeco >= 2.4.4
- jsonlite (used by `mec.R` to emit JSON)

## 2. Recommended: install the MecoToolkit desktop app

1. Open <https://mecotoolkit.com/#download>.
2. Download the Windows x64 installer (about 700–800 MB; check the exact release at
   <https://api.mecotoolkit.com/releases/latest.yml>).
3. Install into the default directory, or note your custom installation directory.
4. Run the self-check:

```bash
python "<SKILL_DIR>/scripts/mec.py" doctor
```

Default installation directories (auto-discovered):

- `%LOCALAPPDATA%\Programs\MecoToolkit`
- `%PROGRAMFILES%\MecoToolkit`
- `%PROGRAMFILES(X86)%\MecoToolkit`

For a non-default directory, set an environment variable before running:

```bat
set MECOTOOLKIT_HOME=D:\MecoToolkit
python "<SKILL_DIR>/scripts/mec.py" doctor
```

## 3. Alternative: system R (not the GUI runtime)

> A system R, even with the same version numbers, is not the MecoToolkit bundled runtime. `doctor` returns
> `parity_verified:false` and `status:"degraded"`; you must not describe results as "consistent with the GUI".
> If GUI equivalence is required, install the MecoToolkit desktop app.

### Windows

```powershell
winget install --id RProject.R -e
```

Or install from <https://cran.r-project.org/bin/windows/base/>. After installation, verify:

```bat
where Rscript
```

### macOS

```bash
brew install r
```

Or install from <https://cran.r-project.org/bin/macosx/>.

### Linux (Debian/Ubuntu)

```bash
sudo apt-get update
sudo apt-get install -y r-base
```

### Install R packages

In R, run:

```r
install.packages(c("jsonlite", "microeco", "file2meco", "remotes"))
remotes::install_github("ChiLiubio/microecoshiny")
```

> A system R must satisfy the Imports of `microecoshiny`; if dependencies are missing, `doctor` returns
> `runtime_incompatible` with a list of missing packages. If you cannot install them all, prefer the MecoToolkit desktop app.

## 4. Discovery order

`scripts/mec.py` searches in the following order and uses the first runtime that passes `runtime_check.R`:

| Order | Source | Example |
|---|---|---|
| 1 | `MECOTOOLKIT_RSCRIPT` | explicitly specified `...\Rscript.exe` or `/usr/bin/Rscript` |
| 2 | App runtime under `MECOTOOLKIT_HOME` | `<home>/resources/R-runtime/bin/x64/Rscript.exe` |
| 3 | `PATH` | `where Rscript` / `which Rscript` |
| 4 | Common MecoToolkit directories + Windows registry | `%LOCALAPPDATA%\Programs\MecoToolkit`, uninstall key `DisplayName` |
| 5 | Common system-R paths | `%PROGRAMFILES%\R\R-*\bin\x64`, `/Library/Frameworks/R.framework/...`, `/usr/bin/Rscript` |

There is no full-disk recursive search, and no developer-machine paths are baked into the script.

Manual override:

```bash
# specify Rscript
MECOTOOLKIT_RSCRIPT=/path/to/Rscript python scripts/mec.py doctor

# specify the app root (for Julia / BLAST resources)
MECOTOOLKIT_HOME=/path/to/MecoToolkit python scripts/mec.py doctor
```

Windows cmd:

```bat
set MECOTOOLKIT_RSCRIPT=D:\MecoToolkit\resources\R-runtime\bin\x64\Rscript.exe
set MECOTOOLKIT_HOME=D:\MecoToolkit
python scripts\mec.py doctor
```

## 4.5. Julia runtime (same as the Electron launcher)

The GUI's network methods and null-model metrics prefer Julia. Before starting R, `mec.py` does the same thing as
`resources/run_app.R` / `r-launcher.js`:

| Variable | Value |
|---|---|
| `PATH` | prepend `<app>/resources/julia/bin` |
| `JULIA_DEPOT_PATH` | `<app>/resources/julia_depot` |
| `JULIA_PROJECT` | `<app>/resources/julia_env` |

Consequently, `microecoshiny:::julia_available()` sees the same Julia and the same packages as the GUI.
Overrides:

```bash
MECOTOOLKIT_JULIA=/path/to/julia          # specify the julia executable
MECOTOOLKIT_JULIA_DEPOT=/path/to/depot
MECOTOOLKIT_JULIA_PROJECT=/path/to/env
```

**Do not bypass `mec.py` and call `Rscript` directly**: PATH / JULIA_* are not injected that way, so sparcc / spearman / pearson / SpiecEasi / beemStatic in `network` fall back to R implementations (results marked `degraded`) and FlashWeave becomes unavailable.

By default, `doctor` starts Julia once to validate `julia.packages` (20–50 s). Add `--no-julia` if you only want a quick look at the R environment, or `--no-probe` to skip the probe entirely. Under `--no-probe`, if the result can only be determined statically, `julia.packages` may be `null` (unknown); in that case do not claim Julia is available, and do not disable methods on that basis.

## 5. How to read `doctor` output

| Field | Meaning |
|---|---|
| `status: "ready"` | bundled app runtime + core packages available, `parity_verified:true` |
| `status: "degraded"` | core available, but Julia / BLAST / FEAST / optional R packages are missing, or a system R was used (`parity_verified:false`); inspect `disabled_tools` and `julia.packages` |
| `status: "blocked"` | no usable R, or core packages missing / too old |
| `runtime.rscript` | absolute path of the Rscript actually used |
| `runtime.source` | origin (`MECOTOOLKIT_RSCRIPT` / `app_bundle` / `PATH` / `system_R` / `windows_registry`) |
| `runtime.parity_verified` | `true` only for `app_bundle`; `false` for a system R, which must not be claimed as GUI-consistent |
| `packages` | jsonlite / microecoshiny / microeco / file2meco plus optional packages (mixOmics / plspm / DESeq2 / edgeR / limma / WGCNA / Boruta / caret / ropls / SRS / ggplot2 / ape) and R-fallback packages (NetCoMi / SpiecEasi / beemStatic) |
| `julia` | Julia runtime: `available` / `path` / `version` / `bundled` / `project` / `depot` / `packages` (FlashWeave / SparCC / Spearman / PearsonCor / SpiecEasi / BeemStatic / FAPROTAX / NullModel / SourceTrack / ConQuR) / `verified` |
| `r_fallback_missing` | missing R-fallback packages (e.g. NetCoMi / SpiecEasi / beemStatic). **Does not affect the GUI's primary path**, only `network_backend="r"`; the corresponding methods then enter `degraded_tools` or `disabled_tools` |
| `versions` | `doctor`'s version comparison: `skill` (read from the `SKILL.md` frontmatter) / `app` (read from `resources/app.asar/package.json`) / `relation` (`equal` / `skill_older` / `skill_newer` / `unknown`) / `update_available` / `update_target`. When `app` cannot be read it falls back to `probe.pkg_version` (the microecoshiny package version) |
| `skill_update` | version hint in any tool response: `available` / `update_target` / `skill_version` / `app_version` / `message` / `how_to_update`. Omitted when `available:false` |
| `disabled_tools` | capabilities genuinely unavailable (both Julia and R fallbacks missing, or no fallback exists) |
| `degraded_tools` | Julia packages missing but the R fallback is available/unknown: at runtime the user must decide whether to take R; not to be treated as "available and equivalent" |
| `attempted` | paths already checked and why they failed |
| `install` | installation guidance (URLs, system-R commands, package-install commands) |
| `next_actions` | suggested next commands |

## 6. Common errors

| error | Meaning | Handling |
|---|---|---|
| `runtime_not_found` | no Rscript found at all | install the MecoToolkit desktop app or a system R, then rerun doctor |
| `runtime_incompatible` | R found, but jsonlite / microecoshiny / microeco missing or too old | install the corresponding packages per `attempted[].missing` / `too_old` |
| `runtime_probe_failed` | Rscript starts but `mec.R probe` fails | inspect `probe.stderr`; common causes are broken packages, `.Rprofile` interference, special characters in paths |
| `pkg_not_found` | a package is not visible when an analysis tool starts | run doctor first, check `runtime.rscript` and `packages` |
| `blast_not_runnable` | BLAST+ exists but cannot run | point `blast_bin` at a working NCBI BLAST+ directory |

## 7. What not to do

- Do not run `find /` or search the whole disk for `Rscript`; run `doctor` first.
- Do not switch to Python or hand-written R recomputation and claim equivalence just because R was not found.
- Do not bake the author's historical default directories into scripts or docs; runtime paths are always discovered by `doctor`.
- Do not silently downgrade Julia methods; inspect `probe.julia_skipped` / `nullmodel_julia`, and mark `backend` and `warnings` in the response.
