#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""MecoToolkit headless launcher and runtime doctor.

Usage:
  python mec.py doctor [--no-probe] [--pretty] [--timeout SEC] [--out FILE]
  python mec.py <tool> [mec.R arguments...]

Design rules:
  * Python 3.8+ standard library only; no pip install.
  * Never hard-code a developer machine path.
  * Never download or install anything automatically. When a runtime is
    missing, return a structured blocked response with install guidance.
  * Always emit JSON; process exit code stays 0 so callers read `ok`.
"""

from __future__ import annotations

import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
MEC_R = SCRIPT_DIR / "mec.R"
RUNTIME_CHECK = SCRIPT_DIR / "runtime_check.R"

MIN_R = "4.1.0"
MIN_MICROECOSHINY = "0.4.3"
MIN_MICROECO = "2.4.4"

# Runtime capabilities that change which GUI methods can actually run.
# A missing optional package is reported, not silently treated as available.
#
# Note: in the GUI, network's sparcc / spearman / pearson / SpiecEasi / beemStatic
# **prefer the Julia libraries** (resources/julia + julia_depot + julia_env), falling back to R implementations
# only when Julia is unavailable. So NetCoMi is not included here -- it affects only the R fallback path,
# it must not mark the GUI's primary path as unavailable. See JULIA_PACKAGE_TOOLS for Julia-side availability.
OPTIONAL_PACKAGES = {
    "mixOmics": ["multiomics_integrate"],
    "plspm": ["multiomics_plspm"],
    "DESeq2": ["trans_qc", "trans_de:DESeq2-Wald", "trans_de:DESeq2-LRT", "trans_wgcna"],
    "edgeR": ["trans_de:edgeR-QLF", "trans_de:edgeR-LRT"],
    "limma": ["trans_de:limma-voom"],
    "WGCNA": ["trans_wgcna"],
    "Boruta": ["ml:Boruta"],
    "caret": ["ml"],
    "ropls": ["metab_mva:PLS-DA", "metab_mva:OPLS-DA"],
    "SRS": ["rarefy:SRS"],
    "ggplot2": ["plots"],
    "ape": ["alpha:PD", "beta:unifrac", "phylo"],
}

INSTALL_URL = "https://mecotoolkit.com/#download"
LATEST_MANIFEST = "https://api.mecotoolkit.com/releases/latest.yml"

# When Julia is available, the GUI's network methods **prefer** Julia libraries (identical to microecoshiny's
# mod_network.r). A method is unavailable only when its Julia package is missing.
JULIA_PACKAGE_TOOLS = {
    "FlashWeave": ["network:FlashWeave"],
    "SparCC": ["network:sparcc"],
    "Spearman": ["network:spearman"],
    "PearsonCor": ["network:pearson"],
    "SpiecEasi": ["network:SpiecEasi"],
    "BeemStatic": ["network:beemStatic"],
    "FAPROTAX": ["func_faprotax2"],
    # 2026-12-06: the C-score and source-tracking numerical kernels moved to Julia and neither has an R fallback
    "NullModel": ["nullmodel:Cscore"],
    "SourceTrack": ["feast"],
    # Batch correction (Data preparation -> Batch correction tab) has only the built-in ConQuR kernel
    "ConQuR": ["batch_correct"],
}

# These packages serve only the GUI's R fallback path; missing them does not affect the primary Julia path,
# so they are reported as hints only and are not added to disabled_tools.
R_FALLBACK_PACKAGES = {
    "NetCoMi": "network:sparcc / gcoda via microeco (only when Julia is absent)",
    "SpiecEasi": "network:SpiecEasi R fallback",
    "beemStatic": "network:beemStatic R fallback",
    "WGCNA": "network:spearman / pearson R fallback",
}

# When a Julia package is missing, whether the method has an R fallback:
#   None -> no fallback; the method is directly unavailable
#   ""   -> built into microeco; always available
#   package name -> requires that R package; the method is unavailable if it is missing
JULIA_R_FALLBACK = {
    "FlashWeave": None,
    "SparCC": "NetCoMi",
    "Spearman": "",
    "PearsonCor": "",
    "SpiecEasi": "SpiecEasi",
    "BeemStatic": "beemStatic",
    "FAPROTAX": None,  # Julia CLI only; there is no R fallback
    "NullModel": None,  # C-score has only the built-in Julia kernel (2026-12-06)
    "SourceTrack": None,  # source tracking has only the built-in SourceTrack engine (2026-12-06)
    "ConQuR": None,  # batch correction has only the built-in ConQuR kernel (2026-12-06)
}


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------

def _norm(path: Any) -> str:
    p = os.path.expanduser(str(path))
    try:
        return str(Path(p).resolve())
    except OSError:
        return os.path.abspath(p)


def _key(path: Any) -> str:
    p = _norm(path)
    return p.lower() if os.name == "nt" else p


def _is_file(path: Any) -> bool:
    try:
        return Path(path).is_file()
    except OSError:
        return False


def _vtuple(text: Any) -> Tuple[int, ...]:
    m = re.search(r"(\d+(?:\.\d+)*)", str(text or ""))
    if not m:
        return ()
    return tuple(int(x) for x in m.group(1).split("."))


def _vge(version: Any, minimum: str) -> bool:
    a, b = _vtuple(version), _vtuple(minimum)
    if not a or not b:
        return False
    n = max(len(a), len(b))
    return a + (0,) * (n - len(a)) >= b + (0,) * (n - len(b))


def _parse_kv(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for line in (text or "").splitlines():
        if "=" not in line:
            continue
        k, v = line.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def _parse_json(text: str) -> Optional[Dict[str, Any]]:
    text = (text or "").strip()
    if not text:
        return None
    try:
        obj = json.loads(text)
        return obj if isinstance(obj, dict) else None
    except ValueError:
        i, j = text.find("{"), text.rfind("}")
        if i >= 0 and j > i:
            try:
                obj = json.loads(text[i:j + 1])
                return obj if isinstance(obj, dict) else None
            except ValueError:
                return None
    return None


def _tail(text: str, limit: int = 1200) -> str:
    text = (text or "").strip()
    return text[-limit:] if len(text) > limit else text


def _find_out_arg(argv: Sequence[str]) -> Optional[str]:
    for i, arg in enumerate(argv):
        if arg == "--out" and i + 1 < len(argv):
            return argv[i + 1]
        if arg.startswith("--out="):
            return arg.split("=", 1)[1]
    return None


def _pop_timeout(argv: List[str], default: int) -> int:
    out: List[str] = []
    timeout = default
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--timeout" and i + 1 < len(argv):
            try:
                timeout = int(argv[i + 1])
            except ValueError:
                pass
            i += 2
            continue
        if arg.startswith("--timeout="):
            try:
                timeout = int(arg.split("=", 1)[1])
            except ValueError:
                pass
            i += 1
            continue
        out.append(arg)
        i += 1
    argv[:] = out
    return max(1, timeout)


def _emit(payload: Dict[str, Any], out_path: Optional[str] = None,
          pretty: bool = False) -> int:
    text = json.dumps(payload, ensure_ascii=False, indent=2 if pretty else None)
    if out_path:
        try:
            path = Path(out_path)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text if text.endswith("\n") else text + "\n",
                            encoding="utf-8")
        except OSError:
            pass
    sys.stdout.write(text + ("\n" if not text.endswith("\n") else ""))
    sys.stdout.flush()
    return 0


def _run(cmd: Sequence[str], timeout: int,
         env: Optional[Dict[str, str]] = None) -> Dict[str, Any]:
    try:
        proc = subprocess.run(
            list(cmd),
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=timeout,
            env=env,
        )
        return {
            "ok": proc.returncode == 0,
            "returncode": proc.returncode,
            "stdout": proc.stdout or "",
            "stderr": proc.stderr or "",
            "error": None,
        }
    except subprocess.TimeoutExpired as exc:
        return {
            "ok": False,
            "returncode": None,
            "stdout": exc.stdout or "",
            "stderr": exc.stderr or "",
            "error": "timeout",
        }
    except OSError as exc:
        return {
            "ok": False,
            "returncode": None,
            "stdout": "",
            "stderr": str(exc),
            "error": "cannot_start",
        }


# ---------------------------------------------------------------------------
# app home / Rscript discovery
# ---------------------------------------------------------------------------

def _normalize_app_home(path: Any) -> str:
    p = Path(os.path.expanduser(str(path)))
    # Accept MECOTOOLKIT_HOME pointing at the Electron resources folder.
    if os.name == "nt" and p.name.lower() == "resources":
        p = p.parent
    return _norm(p)


def _reg_value(key: Any, name: str) -> str:
    try:
        import winreg  # type: ignore
        value, _ = winreg.QueryValueEx(key, name)
        return str(value or "")
    except Exception:
        return ""


def _registry_app_dirs() -> List[str]:
    if os.name != "nt":
        return []
    try:
        import winreg  # type: ignore
    except Exception:
        return []

    roots = [
        (winreg.HKEY_CURRENT_USER,
         r"Software\Microsoft\Windows\CurrentVersion\Uninstall"),
        (winreg.HKEY_LOCAL_MACHINE,
         r"Software\Microsoft\Windows\CurrentVersion\Uninstall"),
        (winreg.HKEY_LOCAL_MACHINE,
         r"Software\WOW6432Node\Microsoft\Windows\CurrentVersion\Uninstall"),
    ]
    found: List[str] = []
    for hive, sub in roots:
        try:
            root = winreg.OpenKey(hive, sub)
        except OSError:
            continue
        try:
            count = winreg.QueryInfoKey(root)[0]
            for i in range(count):
                try:
                    name = winreg.EnumKey(root, i)
                except OSError:
                    continue
                try:
                    child = winreg.OpenKey(root, name)
                except OSError:
                    continue
                try:
                    display = _reg_value(child, "DisplayName")
                    if "mecotoolkit" not in display.lower():
                        continue
                    location = _reg_value(child, "InstallLocation")
                    icon = _reg_value(child, "DisplayIcon")
                    if location:
                        found.append(location)
                    if icon:
                        icon_path = icon.strip().strip('"').split(",")[0]
                        if icon_path:
                            found.append(str(Path(icon_path).parent))
                finally:
                    child.Close()
        finally:
            root.Close()
    return found


def _app_home_candidates() -> List[Dict[str, str]]:
    out: List[Dict[str, str]] = []
    seen = set()

    def add(path: Any, source: str) -> None:
        if not path:
            return
        normalized = _normalize_app_home(path)
        key = _key(normalized)
        if key in seen:
            return
        seen.add(key)
        out.append({"path": normalized, "source": source})

    env_home = os.environ.get("MECOTOOLKIT_HOME", "").strip()
    if env_home:
        add(env_home, "MECOTOOLKIT_HOME")

    if os.name == "nt":
        local = os.environ.get("LOCALAPPDATA", "")
        program_files = os.environ.get("PROGRAMFILES", "")
        program_files_x86 = os.environ.get("PROGRAMFILES(X86)", "")
        if local:
            for name in ("MecoToolkit", "mecotoolkit"):
                add(Path(local) / "Programs" / name, "common_install")
        for base in (program_files, program_files_x86):
            if base:
                for name in ("MecoToolkit", "mecotoolkit"):
                    add(Path(base) / name, "common_install")
        for path in _registry_app_dirs():
            add(path, "windows_registry")
    elif sys.platform == "darwin":
        add("/Applications/MecoToolkit.app/Contents", "application")
        add("/Applications/MecoToolkit.app/Contents/Resources", "application")
    else:
        add(str(Path.home() / "MecoToolkit"), "home")
        add("/opt/MecoToolkit", "common_install")
        add("/usr/local/MecoToolkit", "common_install")

    return out


def _discover_app_home(app_homes: Sequence[Dict[str, str]]) -> Optional[str]:
    existing = [x["path"] for x in app_homes if Path(x["path"]).is_dir()]
    if not existing:
        return None
    for path in existing:
        p = Path(path)
        if (p / "MecoToolkit.exe").is_file():
            return path
        if (p / "resources").is_dir() or (p / "Resources").is_dir():
            return path
    return existing[0]


def _rscript_paths_for_home(home: str) -> List[str]:
    p = Path(home)
    rels = [
        "resources/R-runtime/bin/x64/Rscript.exe",
        "resources/R-runtime/bin/Rscript.exe",
        "resources/R-runtime/bin/i386/Rscript.exe",
        "resources/R-runtime/bin/Rscript",
        "Resources/R-runtime/bin/Rscript",
        "Resources/R-runtime/bin/x64/Rscript",
        "resources/R-runtime/bin/x64/Rscript",
    ]
    return [str(p / rel) for rel in rels]


def _rscript_candidates(app_homes: Sequence[Dict[str, str]]) -> List[Dict[str, str]]:
    out: List[Dict[str, str]] = []
    seen = set()

    def add(path: Any, source: str) -> None:
        if not path:
            return
        normalized = _norm(path)
        key = _key(normalized)
        if key in seen:
            return
        seen.add(key)
        out.append({"path": normalized, "source": source})

    env_rscript = os.environ.get("MECOTOOLKIT_RSCRIPT", "").strip()
    if env_rscript:
        add(env_rscript, "MECOTOOLKIT_RSCRIPT")

    for home in app_homes:
        for path in _rscript_paths_for_home(home["path"]):
            add(path, "app_bundle")

    for exe in ("Rscript", "Rscript.exe"):
        found = shutil.which(exe)
        if found:
            add(found, "PATH")

    if os.name == "nt":
        local = os.environ.get("LOCALAPPDATA", "")
        program_files = os.environ.get("PROGRAMFILES", r"C:\Program Files")
        patterns = [
            str(Path(program_files) / "R" / "R-*" / "bin" / "x64" / "Rscript.exe"),
            str(Path(program_files) / "R" / "R-*" / "bin" / "Rscript.exe"),
        ]
        if local:
            patterns.extend([
                str(Path(local) / "Programs" / "R" / "R-*" / "bin" / "x64" / "Rscript.exe"),
                str(Path(local) / "Programs" / "R" / "R-*" / "bin" / "Rscript.exe"),
            ])
        for pattern in patterns:
            for path in sorted(glob.glob(pattern), reverse=True):
                add(path, "system_R")
    else:
        for path in (
            "/usr/bin/Rscript",
            "/usr/local/bin/Rscript",
            "/opt/homebrew/bin/Rscript",
            "/opt/local/bin/Rscript",
        ):
            add(path, "system_R")
        for pattern in (
            "/Library/Frameworks/R.framework/Versions/*/Resources/bin/Rscript",
            "/opt/R/*/bin/Rscript",
        ):
            for path in sorted(glob.glob(pattern), reverse=True):
                add(path, "system_R")

    return out


# ---------------------------------------------------------------------------
# runtime validation
# ---------------------------------------------------------------------------

def _check_candidate(candidate: Dict[str, str], timeout: int) -> Dict[str, Any]:
    path = candidate["path"]
    base = {"path": path, "source": candidate["source"]}
    if not _is_file(path):
        return dict(base, status="not_found", error="not_found")
    if not _is_file(RUNTIME_CHECK):
        return dict(base, status="check_failed", error="runtime_check_missing")

    result = _run([path, "--vanilla", str(RUNTIME_CHECK)], timeout)
    if result["error"]:
        return dict(base, status="check_failed", error=result["error"],
                    stderr=_tail(result["stderr"]))

    kv = _parse_kv(result["stdout"])
    if kv.get("OK", "").upper() != "TRUE" or "R_VERSION" not in kv:
        return dict(base, status="check_failed", error="runtime_probe_failed",
                    stderr=_tail(result["stderr"] or result["stdout"]))

    packages = {}
    missing = []
    too_old = []
    core = ("jsonlite", "microecoshiny", "microeco")
    # R fallback packages are also checked: they do not decide the GUI's primary path, but whether a downgrade is possible when Julia is missing
    optional = tuple(dict.fromkeys(list(OPTIONAL_PACKAGES) + list(R_FALLBACK_PACKAGES)))
    for pkg in core + ("file2meco",) + optional:
        key = re.sub(r"[^A-Za-z0-9]", "_", pkg).upper()
        present = kv.get("HAS_" + key, "").upper() == "TRUE"
        version = kv.get("VERSION_" + key, "")
        packages[pkg] = {"ok": present, "version": version or None}
        if pkg in core and not present:
            missing.append(pkg)

    if not _vge(kv.get("R_NUM"), MIN_R):
        too_old.append({"package": "R", "found": kv.get("R_NUM"),
                        "required": ">=" + MIN_R})
    if packages["microecoshiny"]["ok"] and not _vge(
            packages["microecoshiny"]["version"], MIN_MICROECOSHINY):
        too_old.append({"package": "microecoshiny",
                        "found": packages["microecoshiny"]["version"],
                        "required": ">=" + MIN_MICROECOSHINY})
    if packages["microeco"]["ok"] and not _vge(
            packages["microeco"]["version"], MIN_MICROECO):
        too_old.append({"package": "microeco",
                        "found": packages["microeco"]["version"],
                        "required": ">=" + MIN_MICROECO})

    status = "ready" if not missing and not too_old else "incompatible"
    return dict(
        base,
        status=status,
        error=None if status == "ready" else "runtime_incompatible",
        r_version=kv.get("R_VERSION"),
        r_num=kv.get("R_NUM"),
        r_home=kv.get("R_HOME"),
        r_arch=kv.get("R_ARCH"),
        lib_paths=[x for x in (kv.get("LIB_PATHS") or "").split("|") if x],
        packages=packages,
        missing=missing,
        too_old=too_old,
    )


def _resources_dir(app_home: Optional[str]) -> Optional[Path]:
    """Locate the Electron `resources` folder (julia / julia_depot / R-runtime live here)."""
    if not app_home:
        return None
    root = Path(app_home)
    for cand in (root / "resources", root / "Resources", root):
        if (cand / "julia").is_dir() or (cand / "R-runtime").is_dir():
            return cand
    return None


def _julia_paths(app_home: Optional[str]) -> Dict[str, Any]:
    """Describe the Julia runtime the GUI would use.

    Mirrors `resources/run_app.R` / `r-launcher.js`: PATH gets `<resources>/julia/bin`,
    JULIA_DEPOT_PATH=`<resources>/julia_depot`, JULIA_PROJECT=`<resources>/julia_env`.
    """
    info: Dict[str, Any] = {
        "bundled": False, "home": None, "bin": None,
        "depot": None, "project": None,
    }
    override = os.environ.get("MECOTOOLKIT_JULIA", "").strip()
    if override:
        exe = Path(override)
        if exe.is_file():
            info.update(bundled=True, bin=str(exe), home=str(exe.parent.parent))
    if not info["bin"]:
        res = _resources_dir(app_home)
        if res is not None:
            jdir = res / "julia"
            exe = jdir / "bin" / ("julia.exe" if os.name == "nt" else "julia")
            if exe.is_file():
                info.update(bundled=True, bin=str(exe), home=str(jdir))
    res = _resources_dir(app_home)
    if res is not None:
        depot = res / "julia_depot"
        project = res / "julia_env"
        if depot.is_dir():
            info["depot"] = str(depot)
        if project.is_dir():
            info["project"] = str(project)
    info["depot"] = os.environ.get("MECOTOOLKIT_JULIA_DEPOT", "").strip() or info["depot"]
    info["project"] = os.environ.get("MECOTOOLKIT_JULIA_PROJECT", "").strip() or info["project"]
    return info


def _apply_julia_env(env: Dict[str, str], app_home: Optional[str]) -> Dict[str, Any]:
    """Inject the same Julia env the Electron launcher gives the GUI."""
    info = _julia_paths(app_home)
    if info["bin"]:
        env["PATH"] = str(Path(info["bin"]).parent) + os.pathsep + env.get("PATH", "")
    if info["depot"]:
        env["JULIA_DEPOT_PATH"] = info["depot"]
    if info["project"]:
        env["JULIA_PROJECT"] = info["project"]
    env["MECOTOOLKIT_JULIA_BUNDLED"] = "true" if info["bundled"] else "false"
    return info


def _julia_packages_static(info: Dict[str, Any]) -> Dict[str, bool]:
    """Best-effort presence check without starting Julia (used when probe is skipped)."""
    names = list(JULIA_PACKAGE_TOOLS)
    out: Dict[str, bool] = {}
    project = info.get("project")
    if project:
        toml = Path(project) / "Project.toml"
        if toml.is_file():
            try:
                text = toml.read_text(encoding="utf-8", errors="replace")
                deps = set(re.findall(r'^([A-Za-z0-9_]+)\s*=\s*"', text, re.M))
                for name in names:
                    if name in deps:
                        out[name] = True
            except OSError:
                pass
    depot = info.get("depot")
    if depot:
        pkg_root = Path(depot) / "packages"
        for name in names:
            if out.get(name):
                continue
            if (pkg_root / name).is_dir():
                out[name] = True
    return out


def _runtime_env(candidate: Dict[str, str], app_home: Optional[str]) -> Dict[str, str]:
    env = os.environ.copy()
    env["MECOTOOLKIT_RSCRIPT"] = candidate["path"]
    env["MECOTOOLKIT_RUNTIME_SOURCE"] = candidate.get("source", "unknown")
    env["MECOTOOLKIT_RUNTIME_PARITY"] = "true" if candidate.get("source") == "app_bundle" else "false"
    if app_home:
        env["MECOTOOLKIT_HOME"] = app_home
    _apply_julia_env(env, app_home)
    return env


def _probe(candidate: Dict[str, str], app_home: Optional[str],
           timeout: int, skip_julia: bool = True) -> Dict[str, Any]:
    if not _is_file(MEC_R):
        return {"ok": False, "error": "mec_r_missing",
                "message": "scripts/mec.R not found"}
    with tempfile.TemporaryDirectory(prefix="mec_probe_") as tmp:
        req = Path(tmp) / "req.json"
        out = Path(tmp) / "res.json"
        req.write_text(json.dumps({"skip_julia": bool(skip_julia)}), encoding="utf-8")
        result = _run(
            [candidate["path"], "--vanilla", str(MEC_R), "probe",
             "--request", str(req), "--out", str(out)],
            timeout,
            _runtime_env(candidate, app_home),
        )
        response = _parse_json(result["stdout"])
        if response is None and out.is_file():
            response = _parse_json(out.read_text(encoding="utf-8", errors="replace"))
        return {
            "ok": bool(response and response.get("ok")),
            "returncode": result.get("returncode"),
            "error": result.get("error"),
            "stderr": _tail(result.get("stderr", "")),
            "response": response,
        }


# ---------------------------------------------------------------------------
# cache
# ---------------------------------------------------------------------------

def _cache_path() -> Path:
    if os.name == "nt":
        base = os.environ.get("LOCALAPPDATA") or str(Path.home() / "AppData" / "Local")
        return Path(base) / "MecoToolkit" / "skill-runtime.json"
    base = os.environ.get("XDG_CACHE_HOME") or str(Path.home() / ".cache")
    return Path(base) / "mecotoolkit" / "runtime.json"


def _write_cache(candidate: Dict[str, str], app_home: Optional[str]) -> None:
    try:
        path = _cache_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({
            "checked_at": time.time(),
            "rscript": candidate["path"],
            "source": candidate.get("source"),
            "app_home": app_home,
        }, ensure_ascii=False), encoding="utf-8")
    except OSError:
        pass


def _read_cache() -> Optional[Dict[str, Any]]:
    try:
        path = _cache_path()
        if not path.is_file():
            return None
        data = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            return None
        if time.time() - float(data.get("checked_at", 0)) > 7 * 24 * 3600:
            return None
        if not _is_file(data.get("rscript", "")):
            return None
        env_home = os.environ.get("MECOTOOLKIT_HOME", "").strip()
        if env_home and data.get("app_home"):
            if _key(_normalize_app_home(env_home)) != _key(data["app_home"]):
                return None
        return data
    except (OSError, ValueError, TypeError):
        return None


# ---------------------------------------------------------------------------
# version check: skill (SKILL.md) vs app (app.asar/package.json)
# ---------------------------------------------------------------------------

_VERSION_RE = re.compile(r"^v?(\d+(?:\.\d+)*)")


def _version_tuple(value: Any) -> Optional[Tuple[int, ...]]:
    """'0.4.9' -> (0, 4, 9, 0); non-numeric/empty -> None."""
    if value is None:
        return None
    match = _VERSION_RE.match(str(value).strip())
    if not match:
        return None
    parts = [int(x) for x in match.group(1).split(".")]
    while len(parts) < 4:
        parts.append(0)
    return tuple(parts[:4])


def _skill_version() -> Tuple[Optional[str], Optional[str]]:
    override = os.environ.get("MECOTOOLKIT_SKILL_VERSION", "").strip()
    if override:
        return override, "env:MECOTOOLKIT_SKILL_VERSION"
    path = Path(__file__).resolve().parent.parent / "SKILL.md"
    if not path.is_file():
        return None, "SKILL.md (not found)"
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None, "SKILL.md (unreadable)"
    # Scan only the first 40 lines of the frontmatter so that a "version" mention in the body is not mistaken for the version
    for line in text.splitlines()[:40]:
        match = re.match(r'^version:\s*["\']?([0-9][^"\'\s]*)', line.strip())
        if match:
            return match.group(1), "SKILL.md"
    return None, "SKILL.md"


def _read_asar_package_version(path: Path) -> Optional[str]:
    """Read package.json's version out of an Electron app.asar without depending on asar tooling."""
    try:
        with open(path, "rb") as handle:
            head = handle.read(4 * 1024 * 1024)
    except OSError:
        return None
    start = head.find(b'{"files":')
    if start < 0:
        return None
    decoder = json.JSONDecoder()
    try:
        header, end = decoder.raw_decode(head[start:].decode("utf-8", "replace"))
    except ValueError:
        return None
    node = (header.get("files") or {}).get("package.json")
    if not isinstance(node, dict):
        return None
    try:
        with open(path, "rb") as handle:
            handle.seek(start + end + int(node["offset"]))
            raw = handle.read(int(node["size"]))
        pkg = json.loads(raw.decode("utf-8", "replace"))
    except (OSError, ValueError, KeyError, TypeError):
        return None
    version = pkg.get("version") if isinstance(pkg, dict) else None
    return str(version) if version else None


def _app_version(app_home: Optional[str]) -> Tuple[Optional[str], Optional[str]]:
    """Prefer the Electron app.asar package.json; a development install may expose resources/app/package.json."""
    resources = _resources_dir(app_home)
    candidates: List[Tuple[Path, str]] = []
    if resources is not None:
        candidates.append((resources / "app.asar", "app.asar/package.json"))
        candidates.append((resources / "app" / "package.json", "app/package.json"))
    if app_home:
        candidates.append((Path(app_home) / "package.json", "package.json"))
    for path, source in candidates:
        if not path.is_file():
            continue
        try:
            if path.name.lower() == "app.asar":
                version = _read_asar_package_version(path)
            else:
                pkg = json.loads(path.read_text(encoding="utf-8", errors="replace"))
                version = pkg.get("version") if isinstance(pkg, dict) else None
        except (OSError, ValueError):
            continue
        if version:
            return str(version), source
    return None, None


def _version_state(app_home: Optional[str],
                   app_fallback: Optional[str] = None) -> Dict[str, Any]:
    """Compare skill and app versions. When the app version is unreadable, fall back to the microecoshiny version reported by probe."""
    skill, skill_source = _skill_version()
    app, app_source = _app_version(app_home)
    if not app and app_fallback:
        app, app_source = str(app_fallback), "microecoshiny_package"
    skill_v, app_v = _version_tuple(skill), _version_tuple(app)
    relation = "unknown"
    target = None
    if skill_v is not None and app_v is not None:
        if skill_v == app_v:
            relation = "equal"
        elif skill_v < app_v:
            relation, target = "skill_older", "skill"
        else:
            relation, target = "skill_newer", "app"
    return {
        "skill": skill,
        "app": app,
        "skill_source": skill_source,
        "app_source": app_source,
        "relation": relation,
        "update_available": target is not None,
        "update_target": target,
    }


def _skill_update_block(state: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    target = state.get("update_target")
    if not target:
        return None
    skill, app = state.get("skill"), state.get("app")
    if target == "skill":
        message = (f"The current mecotoolkit skill ({skill}) is older than the MecoToolkit app ({app}); "
                   "tools/parameters of the newer app may be unavailable, so updating the skill first is recommended.")
        how = [
            "Reinstall mecotoolkit from the WorkBuddy skill marketplace",
            "Or download the latest skill package, replace ~/.workbuddy/skills/mecotoolkit, and restart the session",
        ]
    else:
        message = (f"The current mecotoolkit skill ({skill}) is newer than the MecoToolkit app ({app}); "
                   "interfaces called by the skill may not exist in the older app, so update the app or switch to a matching skill version.")
        how = [
            "Update MecoToolkit to the latest version",
            "Or switch to a skill package that matches the current app version",
        ]
    return {
        "available": True,
        "update_target": target,
        "skill_version": skill,
        "app_version": app,
        "message": message,
        "how_to_update": how,
    }


def _apply_version_info(payload: Dict[str, Any], app_home: Optional[str],
                        app_fallback: Optional[str] = None,
                        include_versions: bool = False) -> Dict[str, Any]:
    """Inject version state into a response: doctor carries a versions block, tool responses carry only skill_update."""
    if not isinstance(payload, dict):
        return payload
    state = _version_state(app_home, app_fallback)
    if include_versions:
        payload["versions"] = state
    update = _skill_update_block(state)
    if update:
        payload["skill_update"] = update
        warning = update["message"]
        warnings = payload.get("warnings")
        if isinstance(warnings, list):
            if warning not in warnings:
                warnings.append(warning)
        elif isinstance(warnings, str) and warnings.strip():
            payload["warnings"] = warnings + " | " + warning
        elif warnings:
            payload["warnings"] = [str(warnings), warning]
        else:
            payload["warnings"] = [warning]
        actions = list(update["how_to_update"])
        existing = payload.get("next_actions")
        if isinstance(existing, list):
            payload["next_actions"] = actions + existing
        elif isinstance(existing, str) and existing.strip():
            payload["next_actions"] = actions + [existing]
    return payload


# ---------------------------------------------------------------------------
# payloads
# ---------------------------------------------------------------------------

def _install_payload() -> Dict[str, Any]:
    return {
        "recommended": "MecoToolkit desktop app (bundles the R runtime)",
        "url": INSTALL_URL,
        "latest_manifest": LATEST_MANIFEST,
        "auto_download": False,
        "note": ("This skill only reports install guidance; it never downloads "
                 "or installs automatically."),
        "size_note": "The Windows x64 installer is roughly 700-800 MB; check latest.yml for the current version.",
        "system_r": {
            "windows": "winget install --id RProject.R -e",
            "macos": "brew install r",
            "linux": "sudo apt-get install r-base",
            "packages": [
                'install.packages(c("jsonlite", "microeco", "file2meco", "remotes"))',
                'remotes::install_github("ChiLiubio/microecoshiny")',
            ],
            "note": "System R needs all microecoshiny imports; the desktop app is the safer path.",
        },
    }


def _blocked_payload(error: str, message: str, message_zh: str,
                     attempted: Sequence[Dict[str, Any]],
                     next_actions: Sequence[str],
                     runtime: Optional[Dict[str, Any]] = None,
                     probe: Optional[Dict[str, Any]] = None,
                     kind: str = "doctor") -> Dict[str, Any]:
    payload: Dict[str, Any] = {
        "ok": False,
        "kind": kind,
        "status": "blocked",
        "executed": False,
        "engine": "none",
        "provenance": "none",
        "error": error,
        "message": message,
        "message_zh": message_zh,
        "attempted": list(attempted),
        "install": _install_payload(),
        "next_actions": list(next_actions),
    }
    if runtime:
        payload["runtime"] = runtime
    if probe:
        payload["probe"] = probe
    return payload


def _ready_payload(candidate: Dict[str, Any], app_home: Optional[str],
                   probe: Dict[str, Any]) -> Dict[str, Any]:
    response = probe.get("response") or {}
    packages = candidate.get("packages", {})
    optional_missing = []
    disabled_tools = []
    degraded_tools = []

    # Julia packages (SparCC / Spearman / PearsonCor / SpiecEasi / BeemStatic / FlashWeave)
    # decide whether the GUI's accelerated path can run. probe verifies with Base.identify_package;
    # with skip_julia, it falls back to a static check (julia_env's Project.toml + julia_depot/packages);
    # if the static check finds nothing, set None (unknown): neither available nor unavailable can be assumed.
    jp = _julia_paths(app_home)
    julia_packages = response.get("julia_packages")
    if not isinstance(julia_packages, dict) or not julia_packages:
        julia_packages = _julia_packages_static(jp) or None

    def add_fallback(name: str, tools: List[str]) -> None:
        """When a Julia package is missing, classify into disabled / degraded based on R fallback availability."""
        fb = JULIA_R_FALLBACK.get(name)
        if fb is None:
            disabled_tools.extend(tools)
        elif fb == "":
            degraded_tools.extend(tools)
        elif fb in packages and packages[fb].get("ok") is False:
            disabled_tools.extend(tools)
        else:
            # R fallback package status unknown: cannot assert the method is unavailable; treat as requiring a user decision
            degraded_tools.extend(tools)

    julia_missing = not response.get("has_julia")
    if julia_missing:
        optional_missing.append("julia")
        for name, tools in JULIA_PACKAGE_TOOLS.items():
            add_fallback(name, tools)
    if not response.get("has_blast"):
        optional_missing.append("blast")
        disabled_tools.append("blast")
    if not response.get("has_sourcetrack"):
        # None (not probed because of --no-julia) must not be treated as unavailable: disable only on an explicit False
        if response.get("has_sourcetrack") is False:
            optional_missing.append("sourcetrack")
            disabled_tools.append("feast")
    if response.get("has_conqur") is False:
        # Same rule: None (not probed) does not disable; batch correction has no R fallback
        optional_missing.append("conqur")
        disabled_tools.append("batch_correct")
    for pkg, tools in OPTIONAL_PACKAGES.items():
        if pkg in packages and not packages[pkg].get("ok"):
            optional_missing.append(pkg)
            disabled_tools.extend(tools)

    # Missing R fallback packages: hint only; do not change status (the GUI's primary path uses Julia)
    r_fallback_missing = [
        {"package": pkg, "affects": desc}
        for pkg, desc in R_FALLBACK_PACKAGES.items()
        if pkg in packages and not packages[pkg].get("ok")
    ]
    if not julia_missing and isinstance(julia_packages, dict):
        for name, tools in JULIA_PACKAGE_TOOLS.items():
            if julia_packages.get(name) is False:
                optional_missing.append("julia:" + name)
                add_fallback(name, tools)

    # A tool may appear in both disabled / degraded; disabled takes precedence
    degraded_tools = [t for t in dict.fromkeys(degraded_tools) if t not in disabled_tools]
    disabled_tools = list(dict.fromkeys(disabled_tools))

    # Only the MecoToolkit bundled runtime counts as the same R/packages as the GUI.
    # A system R, even with the same version numbers, cannot be guaranteed bit-for-bit consistent with the GUI.
    parity_verified = candidate.get("source") == "app_bundle"
    if not parity_verified:
        optional_missing.append("runtime_parity")
        disabled_tools.append("GUI-identical results (system R is not the bundled runtime)")
    status = "degraded" if optional_missing else "ready"
    warnings = []
    if response.get("julia_skipped"):
        warnings.append(
            "Julia backend was not verified because probe used skip_julia=true; "
            "run a full probe before network / nullmodel."
        )
    if not parity_verified:
        warnings.append(
            "System R was found, not the MecoToolkit bundled runtime; results are not "
            "guaranteed to match the GUI. Install/use MecoToolkit for GUI-identical runs."
        )
    for pkg, tools in OPTIONAL_PACKAGES.items():
        if pkg in packages and not packages[pkg].get("ok"):
            warnings.append(f"{pkg} is missing; disabled: {', '.join(tools)}")
    if julia_missing:
        warnings.append(
            "Julia runtime not found; network methods that have an R fallback will use it "
            "(results may differ from the GUI); FlashWeave is unavailable."
        )
    if isinstance(julia_packages, dict):
        for name, tools in JULIA_PACKAGE_TOOLS.items():
            if julia_packages.get(name) is False:
                where = "disabled" if any(t in disabled_tools for t in tools) else "degraded (R fallback)"
                warnings.append(f"Julia package {name} is missing; {where}: {', '.join(tools)}")
    elif response.get("has_julia") and not response.get("julia_skipped"):
        warnings.append(
            "Julia runtime exists but its package set could not be verified; "
            "run a full probe (without --no-probe) before network runs."
        )
    payload = {
        "ok": True,
        "kind": "doctor",
        "status": status,
        "executed": True,
        "engine": "mecotoolkit-r",
        "provenance": "doctor",
        "runtime": {
            "rscript": candidate["path"],
            "source": candidate.get("source"),
            "r_version": candidate.get("r_version"),
            "r_home": candidate.get("r_home"),
            "lib_paths": candidate.get("lib_paths", []),
            "app_home": app_home,
            "parity_verified": parity_verified,
        },
        "r_fallback_missing": r_fallback_missing,
        "julia": {
            "available": bool(response.get("has_julia")),
            "path": response.get("julia_bin") or jp.get("bin"),
            "version": response.get("julia_version"),
            "bundled": bool(jp.get("bundled")),
            "project": response.get("julia_project") or jp.get("project"),
            "depot": response.get("julia_depot") or jp.get("depot"),
            "packages": julia_packages,
            "verified": not bool(response.get("julia_skipped")) and isinstance(julia_packages, dict),
        },
        "packages": packages,
        "probe": response,
        "optional_missing": optional_missing,
        "disabled_tools": disabled_tools,
        "degraded_tools": degraded_tools,
        "warnings": warnings,
        "install": None,
        "next_actions": [
            "Run: python scripts/mec.py probe --request req.json --out res.json",
            "If status is degraded, only call tools that do not need the missing components.",
            "For GUI-identical results, use the MecoToolkit bundled runtime (source=app_bundle).",
        ],
    }
    return _apply_version_info(payload, app_home, response.get("pkg_version"),
                               include_versions=True)


# ---------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------

def cmd_doctor(argv: List[str]) -> int:
    pretty = "--pretty" in argv
    no_probe = "--no-probe" in argv
    # Julia probing takes an extra 20-50 s (cold cache), but the correctness of network / nullmodel depends on it,
    # so it is enabled by default; use --no-julia for a quick look at the R environment only.
    skip_julia = "--no-julia" in argv
    out_path = _find_out_arg(argv)
    timeout = _pop_timeout(argv, 180)

    app_homes = _app_home_candidates()
    candidates = _rscript_candidates(app_homes)
    checked: List[Dict[str, Any]] = []
    ready: Optional[Dict[str, Any]] = None

    for candidate in candidates:
        result = _check_candidate(candidate, min(timeout, 120))
        checked.append(result)
        if result.get("status") == "ready":
            ready = result
            break

    if ready is None:
        has_r = any(x.get("r_version") for x in checked)
        error = "runtime_incompatible" if has_r else "runtime_not_found"
        if has_r:
            message = "R was found, but the required packages/versions are missing."
            message_zh = "R was found, but microecoshiny / microeco are missing or too old."
        else:
            message = "No usable Rscript was found. Install MecoToolkit or R first."
            message_zh = "No usable Rscript was found; please install MecoToolkit or R first."
        payload = _blocked_payload(
            error, message, message_zh, checked,
            [
                "Install MecoToolkit from " + INSTALL_URL,
                "Or install R and the microecoshiny/microeco packages (see references/runtime.md).",
                "Re-run: python scripts/mec.py doctor",
            ],
        )
        return _emit(payload, out_path, pretty)

    app_home = _discover_app_home(app_homes)
    if no_probe:
        packages = ready.get("packages", {})
        optional_missing = []
        disabled_tools = []
        degraded_tools = []
        jp = _julia_paths(app_home)
        julia_packages = _julia_packages_static(jp) or None
        julia_available = bool(jp.get("bin")) or bool(shutil.which("julia"))

        def add_fallback(name: str, tools: List[str]) -> None:
            fb = JULIA_R_FALLBACK.get(name)
            if fb is None:
                disabled_tools.extend(tools)
            elif fb == "":
                degraded_tools.extend(tools)
            elif fb in packages and packages[fb].get("ok") is False:
                disabled_tools.extend(tools)
            else:
                degraded_tools.extend(tools)

        for pkg, tools in OPTIONAL_PACKAGES.items():
            if pkg in packages and not packages[pkg].get("ok"):
                optional_missing.append(pkg)
                disabled_tools.extend(tools)
        if not julia_available:
            optional_missing.append("julia")
            for name, tools in JULIA_PACKAGE_TOOLS.items():
                add_fallback(name, tools)
        elif isinstance(julia_packages, dict):
            for name, tools in JULIA_PACKAGE_TOOLS.items():
                if julia_packages.get(name) is False:
                    optional_missing.append("julia:" + name)
                    add_fallback(name, tools)
        degraded_tools = [x for x in dict.fromkeys(degraded_tools) if x not in disabled_tools]
        disabled_tools = list(dict.fromkeys(disabled_tools))
        r_fallback_missing = [
            {"package": pkg, "affects": desc}
            for pkg, desc in R_FALLBACK_PACKAGES.items()
            if pkg in packages and not packages[pkg].get("ok")
        ]
        parity_verified = ready.get("source") == "app_bundle"
        if not parity_verified:
            optional_missing.append("runtime_parity")
            disabled_tools.append("GUI-identical results (system R is not the bundled runtime)")
        payload = {
            "ok": True,
            "kind": "doctor",
            "status": "degraded" if optional_missing else "ready",
            "executed": True,
            "engine": "mecotoolkit-r",
            "provenance": "doctor",
            "runtime": {
                "rscript": ready["path"],
                "source": ready.get("source"),
                "r_version": ready.get("r_version"),
                "r_home": ready.get("r_home"),
                "lib_paths": ready.get("lib_paths", []),
                "app_home": app_home,
                "parity_verified": parity_verified,
            },
            "julia": {
                "available": julia_available,
                "path": jp.get("bin"),
                "version": None,
                "bundled": bool(jp.get("bundled")),
                "project": jp.get("project"),
                "depot": jp.get("depot"),
                "packages": julia_packages,
                "verified": False,
            },
            "packages": packages,
            "r_fallback_missing": r_fallback_missing,
            "probe": None,
            "optional_missing": optional_missing,
            "disabled_tools": disabled_tools,
            "degraded_tools": degraded_tools,
            "warnings": ([] if parity_verified else [
                "System R was found, not the MecoToolkit bundled runtime; "
                "results are not guaranteed to match the GUI."
            ]) + [
                f"{pkg} is missing; disabled: {', '.join(tools)}"
                for pkg, tools in OPTIONAL_PACKAGES.items()
                if pkg in packages and not packages[pkg].get("ok")
            ] + ([
                "Julia runtime was not found; network methods that have an R fallback will use it "
                "(results may differ from the GUI); FlashWeave is unavailable."
            ] if not julia_available else ([
                "Julia runtime exists but its package set could not be verified; "
                "run a full doctor (without --no-probe) before network runs."
            ] if julia_packages is None else [
                f"Julia package {name} is missing; "
                + ("disabled" if any(x in disabled_tools for x in tools) else "degraded (R fallback)")
                + f": {', '.join(tools)}"
                for name, tools in JULIA_PACKAGE_TOOLS.items()
                if julia_packages.get(name) is False
            ])),
            "install": None,
            "next_actions": [
                "Runtime check passed; run probe before the first analysis.",
                "For GUI-identical results, use the MecoToolkit bundled runtime (source=app_bundle).",
            ],
        }
        _apply_version_info(payload, app_home, None, include_versions=True)
        _write_cache(ready, app_home)
        return _emit(payload, out_path, pretty)

    probe = _probe(ready, app_home, min(timeout, 240), skip_julia=skip_julia)
    if not probe.get("ok"):
        response = probe.get("response") or {}
        payload = _blocked_payload(
            "runtime_probe_failed",
            "Rscript was found, but mec.R probe failed.",
            "Rscript was found, but mec.R probe failed.",
            checked,
            [
                "Read message / probe.stderr, then fix the runtime.",
                "Re-run: python scripts/mec.py doctor",
            ],
            runtime={
                "rscript": ready["path"],
                "source": ready.get("source"),
                "r_version": ready.get("r_version"),
                "app_home": app_home,
            },
            probe={
                "ok": False,
                "error": response.get("error") or probe.get("error"),
                "message": response.get("message"),
                "stderr": probe.get("stderr"),
            },
        )
        return _emit(payload, out_path, pretty)

    payload = _ready_payload(ready, app_home, probe)
    _write_cache(ready, app_home)
    return _emit(payload, out_path, pretty)


def cmd_run(argv: List[str]) -> int:
    out_path = _find_out_arg(argv)
    timeout = _pop_timeout(argv, 1800)
    app_homes = _app_home_candidates()

    cached = _read_cache()
    candidate: Optional[Dict[str, str]] = None
    app_home: Optional[str] = None
    candidates = _rscript_candidates(app_homes)
    if cached:
        candidate = {"path": cached["rscript"],
                     "source": cached.get("source") or "cache"}
        app_home = cached.get("app_home")
    else:
        for item in candidates:
            if _is_file(item["path"]):
                candidate = item
                break
        app_home = _discover_app_home(app_homes)
    if app_home is None:
        app_home = _discover_app_home(app_homes)

    if candidate is None:
        attempted = [
            {"path": item["path"], "source": item["source"], "status": "not_found"}
            for item in candidates
        ]
        payload = _blocked_payload(
            "runtime_not_found",
            "No usable Rscript was found. Run doctor and install MecoToolkit first.",
            "No usable Rscript was found; please run doctor and install MecoToolkit as instructed.",
            attempted,
            [
                "Run: python scripts/mec.py doctor",
                "Install MecoToolkit from " + INSTALL_URL,
            ],
            kind="run",
        )
        _apply_version_info(payload, app_home)
        return _emit(payload, out_path)

    result = _run(
        [candidate["path"], "--vanilla", str(MEC_R)] + list(argv),
        timeout,
        _runtime_env(candidate, app_home),
    )
    if result.get("error"):
        payload = _blocked_payload(
            "runtime_probe_failed",
            "The R runtime could not start or timed out.",
            "The R runtime could not start or timed out.",
            [{"path": candidate["path"], "source": candidate.get("source"),
              "status": "check_failed", "error": result.get("error")}],
            ["Re-run doctor and check the Rscript path."],
            kind="run",
        )
        _apply_version_info(payload, app_home)
        return _emit(payload, out_path)

    stdout = (result.get("stdout") or "").strip()
    if stdout:
        obj = _parse_json(stdout)
        if obj is not None:
            _apply_version_info(obj, app_home)
            text_out = json.dumps(obj, ensure_ascii=False)
            if out_path:
                try:
                    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
                    Path(out_path).write_text(text_out + "\n", encoding="utf-8")
                except OSError:
                    pass
            sys.stdout.write(text_out + "\n")
            sys.stdout.flush()
            return 0
        sys.stdout.write(stdout + "\n")
        sys.stdout.flush()
        if out_path and not Path(out_path).exists():
            try:
                Path(out_path).parent.mkdir(parents=True, exist_ok=True)
                Path(out_path).write_text(stdout + "\n", encoding="utf-8")
            except OSError:
                pass
        return 0

    if out_path and Path(out_path).is_file():
        text = Path(out_path).read_text(encoding="utf-8", errors="replace")
        obj = _parse_json(text)
        if obj is not None:
            _apply_version_info(obj, app_home)
            text = json.dumps(obj, ensure_ascii=False)
            try:
                Path(out_path).write_text(text + "\n", encoding="utf-8")
            except OSError:
                pass
        sys.stdout.write(text if text.endswith("\n") else text + "\n")
        sys.stdout.flush()
        return 0

    payload = _blocked_payload(
        "runtime_probe_failed",
        "mec.R produced no JSON response.",
        "mec.R did not return a JSON response.",
        [{"path": candidate["path"], "source": candidate.get("source"),
          "status": "check_failed", "error": "empty_stdout"}],
        ["Check stderr below; run doctor to re-validate the runtime."],
        kind="run",
    )
    payload["stderr"] = _tail(result.get("stderr", ""))
    _apply_version_info(payload, app_home)
    return _emit(payload, out_path)


def main(argv: Sequence[str]) -> int:
    args = list(argv)
    if not args:
        return _emit({
            "ok": False,
            "executed": False,
            "error": "usage",
            "message": "mec.py doctor [--no-probe] [--no-julia] | mec.py <tool> [mec.R arguments...]",
        })
    if args[0] in ("doctor", "--doctor"):
        return cmd_doctor(args[1:])
    return cmd_run(args)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
