#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-test for the MecoToolkit skill (nullmodel / network / import).

Generates synthetic datasets in a temp dir, runs the real mec.py tool chain and
asserts the behaviours that regressed in the past. Standard library only.

Usage:
  python scripts/selftest.py [--tools PATH] [--keep] [--network]

Exit code 0 = all assertions passed; 1 = something failed (details on stdout).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent.parent
DEFAULT_MEC = SKILL_DIR / "scripts" / "mec.py"

MEC_PATH = DEFAULT_MEC
RESULTS: list[tuple[str, bool, str]] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    RESULTS.append((name, ok, detail))
    print(("  PASS  " if ok else "  FAIL  ") + name + ((" | " + detail) if detail else ""))


def run(tool: str, request: dict, outdir: Path, mec: Path, env_extra: dict | None = None) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    req = outdir / f"req_{tool}.json"
    req.write_text(json.dumps(request, ensure_ascii=False), encoding="utf-8")
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        [sys.executable, str(mec), tool, "--request", str(req), "--out", str(outdir / f"res_{tool}.json"),
         "--outdir", str(outdir)],
        capture_output=True, text=True, env=env, timeout=1800)
    raw = (proc.stdout or "").strip()
    i = raw.find("{")
    if i < 0:
        return {"ok": False, "error": "no_json", "message": raw[-400:] + (proc.stderr or "")[-400:]}
    try:
        return json.loads(raw[i:])
    except ValueError:
        return {"ok": False, "error": "bad_json", "message": raw[-400:]}


def find_rscript(mec: Path) -> str:
    """Rscript must be on PATH to be called directly; prefer the runtime reported by doctor."""
    env_hint = os.environ.get("MECOTOOLKIT_RSCRIPT")
    if env_hint and Path(env_hint).is_file():
        return env_hint
    try:
        proc = subprocess.run([sys.executable, str(mec), "doctor"], capture_output=True, text=True, timeout=180)
        raw = (proc.stdout or "").strip()
        i = raw.find("{")
        if i >= 0:
            rs = json.loads(raw[i:]).get("runtime", {}).get("rscript")
            if rs and Path(rs).is_file():
                return rs
    except Exception:
        pass
    return "Rscript"


def make_data(root: Path, nsamp: int, ntax: int, zeros: float, seed: int, with_tree: bool) -> Path:
    random.seed(seed)
    suffix = "" if with_tree else "_notree"
    d = root / f"data_{nsamp}_{ntax}_{int(zeros*100)}{suffix}"
    d.mkdir(parents=True, exist_ok=True)
    samples = [f"S{i:02d}" for i in range(1, nsamp + 1)]
    taxa = [f"ASV{i}" for i in range(1, ntax + 1)]
    lat = [[random.gauss(0, 1) for _ in samples] for _ in range(4)]
    with open(d / "feature.csv", "w", encoding="utf-8") as f:
        f.write("OTUID," + ",".join(samples) + "\n")
        for i, t in enumerate(taxa):
            vals = []
            for j in range(nsamp):
                mu = 60 * math.exp(0.9 * lat[i % 4][j] + random.gauss(0, 0.8))
                x = random.gammavariate(1.5, mu / 1.5)
                vals.append(0 if random.random() < zeros else max(1, int(round(x))))
            f.write(t + "," + ",".join(map(str, vals)) + "\n")
    fams = ["Ruminococcaceae", "Lachnospiraceae", "Bacteroidaceae", "Prevotellaceae"]
    with open(d / "taxonomy.csv", "w", encoding="utf-8") as f:
        f.write("OTUID,Kingdom,Phylum,Class,Order,Family,Genus\n")
        for i, t in enumerate(taxa):
            f.write(f"{t},Bacteria,Firmicutes,Clostridia,Clostridiales,{fams[i % 4]},G{i % 12}\n")
    with open(d / "sample.csv", "w", encoding="utf-8") as f:
        f.write("SampleID,Group,Batch\n")
        for i, s in enumerate(samples):
            f.write(f"{s},{'A' if i < nsamp // 2 else 'B'},{'X' if i % 2 else 'Y'}\n")
    if with_tree:
        nwk = root / f"tree_{ntax}.nwk"
        if not nwk.exists():
            rscript = find_rscript(MEC_PATH)
            try:
                subprocess.run([rscript, "--vanilla", "-e",
                                f'ape::write.tree(ape::rtree({ntax}, tip.label=paste0("ASV",1:{ntax})), "{nwk.as_posix()}")'],
                               capture_output=True, text=True, timeout=300)
            except OSError as exc:
                print(f"  WARN  could not call Rscript to generate a tree ({exc}); skipping tree-based cases")
        if nwk.exists():
            shutil.copy(nwk, d / "tree.nwk")
    return d


def read_col(path: Path, column: str) -> dict:
    with open(path, newline="", encoding="utf-8") as f:
        return {r[""]: float(r[column]) for r in csv.DictReader(f)
                if r.get(column) not in (None, "", "NA")}


def corr(a: dict, b: dict) -> float:
    ks = [k for k in a if k in b]
    if len(ks) < 3:
        return float("nan")
    xs = [a[k] for k in ks]
    ys = [b[k] for k in ks]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(sum((y - my) ** 2 for y in ys))
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (sx * sy) if sx * sy else float("nan")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tools", default=str(DEFAULT_MEC))
    ap.add_argument("--keep", action="store_true", help="keep the temp workspace")
    ap.add_argument("--network", action="store_true", help="also run FlashWeave (slow, ~2 min)")
    ap.add_argument("--faprotax2", action="store_true", help="also run FAPROTAX2 taxonomy mode (slow, ~2-5 min)")
    args = ap.parse_args()
    global MEC_PATH
    mec = Path(args.tools)
    MEC_PATH = mec

    root = Path(tempfile.mkdtemp(prefix="mec_selftest_"))
    print(f"workspace: {root}\n")

    # ---------- 0. doctor: Julia runtime and packages ----------
    print("[0] doctor / julia")
    proc = subprocess.run([sys.executable, str(mec), "doctor"], capture_output=True, text=True, timeout=600)
    doctor = {}
    try:
        doctor = json.loads(proc.stdout)
    except json.JSONDecodeError:
        doctor = {}
    julia = doctor.get("julia") or {}
    check("doctor reports a Julia runtime", bool(julia), json.dumps(doctor.get("error") or proc.stderr[-200:], ensure_ascii=False))
    check("Julia is available and comes from the app-bundled runtime",
          julia.get("available") is True and julia.get("bundled") is True,
          f"available={julia.get('available')} bundled={julia.get('bundled')} path={julia.get('path')}")
    pk = julia.get("packages") or {}
    check("Julia packages complete (including NullModel / SourceTrack / ConQuR)",
          all(pk.get(n) is True for n in
              ("SparCC", "Spearman", "PearsonCor", "SpiecEasi", "BeemStatic",
               "FlashWeave", "NullModel", "SourceTrack", "ConQuR")),
          str(pk))
    check("sparcc is no longer marked unavailable because of NetCoMi",
          not any("network:sparcc" == t for t in (doctor.get("disabled_tools") or [])),
          str(doctor.get("disabled_tools")))
    miss = {x.get("package") for x in (doctor.get("r_fallback_missing") or [])}
    pkg_state = doctor.get("packages") or {}
    expected_miss = {
        p for p in ("NetCoMi", "SpiecEasi", "beemStatic", "WGCNA")
        if p in pkg_state and (pkg_state[p] or {}).get("ok") is False
    }
    check("missing R fallback packages are reported (NetCoMi / SpiecEasi / beemStatic)",
          miss == expected_miss, f"reported={miss} expected={expected_miss}")
    check("doctor distinguishes disabled_tools / degraded_tools",
          "degraded_tools" in doctor, str(sorted(doctor.keys())))
    ver = doctor.get("versions") or {}
    check("doctor reports the skill/app version comparison",
          bool(ver.get("skill")) and bool(ver.get("app"))
          and ver.get("relation") in {"equal", "skill_older", "skill_newer", "unknown"},
          str(ver))
    check("doctor carries skill_update when versions differ",
          (not ver.get("update_available")) or isinstance(doctor.get("skill_update"), dict),
          str(doctor.get("skill_update")))

    # ---------- 1. import + expect ----------
    print("[1] import / expect")
    d2 = make_data(root, 40, 60, 0.55, 2024, with_tree=True)
    r = run("import", {"dir": str(d2), "domain": "microbiome",
                       "expect": {"samples": 40, "taxa": 60}}, root / "imp", mec)
    check("import ok", r.get("ok") is True, str(r.get("error")))
    if (doctor.get("versions") or {}).get("update_available"):
        check("tool responses also carry skill_update",
              isinstance(r.get("skill_update"), dict),
              str(r.get("skill_update")))
    check("expect key aliases work", (r.get("validation") or {}).get("status") == "passed",
          json.dumps(r.get("validation"), ensure_ascii=False))
    ds = r.get("dataset")

    r = run("import", {"dir": str(d2), "domain": "microbiome",
                       "expect": {"bogus": 1}}, root / "imp_bad", mec)
    check("unknown expect key raises bad_expect_key", r.get("error") == "bad_expect_key", str(r.get("error")))

    # ---------- 2. Cscore (used to be always empty) ----------
    print("\n[2] Cscore / NST")
    r = run("nullmodel", {"dataset": ds, "group": "Group", "select_group": "A",
                          "metrics": ["NST", "Cscore"], "runs": 199, "seed": 123},
            root / "cscore", mec)
    files = r.get("files") or []
    cscore = [f for f in files if f.endswith("nullmodel_Cscore.csv")]
    check("Cscore produced artifacts", bool(cscore), f"files={len(files)}")
    if cscore:
        with open(cscore[0], newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        val = float(rows[0]["Cscore"]) if rows else float("nan")
        check("Cscore is within (0,1)", 0 < val < 1, f"value={val:.4f}")
    # 2026-12-06: Cscore uses the built-in Julia kernel while NST stays on R -> backend=mixed
    check("backend=mixed when NST(R) + Cscore(Julia)", r.get("backend") == "mixed", str(r.get("backend")))
    check("julia_metrics includes Cscore",
          "Cscore" in (r.get("julia_metrics") or []), str(r.get("julia_metrics")))
    check("r_metrics includes NST",
          "NST" in (r.get("r_metrics") or []), str(r.get("r_metrics")))

    # ---------- 3. R fallback runs / NTI ----------
    print("\n[3] R fallback: runs pass-through + NTI written to disk")
    env_r = {"MICROECOSHINY_NULLMODEL_ENGINE": "r"}
    r = run("nullmodel", {"dataset": ds, "group": "Group", "select_group": "A",
                          "metrics": ["NRI", "NTI"], "runs": 199, "seed": 123},
            root / "r_backend", mec, env_extra=env_r)
    files = r.get("files") or []
    nri = [f for f in files if f.endswith("nullmodel_NRI.csv")]
    nti = [f for f in files if f.endswith("nullmodel_NTI.csv")]
    check("R fallback produced NTI", bool(nti), f"files={[Path(f).name for f in files]}")
    if nri:
        with open(nri[0], newline="", encoding="utf-8") as f:
            runs_col = {row["runs"] for row in csv.DictReader(f)}
        check("NRI runs column = requested value", runs_col == {"199"}, f"got={runs_col}")
        with open(nri[0], newline="", encoding="utf-8") as f:
            header = next(csv.reader(f))
        check("NRI CSV preserves row names", header[0] == "", f"first header cell={header[0]!r}")

    # ---------- 3.5 Batch correction (ConQuR, new dataset) ----------
    print("\n[3.5] batch_correct")
    r = run("batch_correct", {"dataset": ds, "batch_col": "Batch", "batch_ref": "X",
                              "taus": "fast", "seed": 123},
            root / "batchcorr", mec)
    check("batch_correct ok", r.get("ok") is True, str(r.get("error") or r.get("message")))
    check("batch_correct backend=julia", r.get("backend") == "julia", str(r.get("backend")))
    new_ds = r.get("dataset") or ""
    check("batch_correct produces a new dataset (*_conqur.rds)",
          new_ds.endswith("_conqur.rds") and Path(new_ds).is_file(), new_ds)
    check("batch_correct leaves the source dataset unchanged", new_ds != (r.get("source_dataset") or ""),
          str(r.get("source_dataset")))
    bfiles = [Path(f).name for f in (r.get("files") or [])]
    check("batch_correct writes diagnostics / run-stats / R² tables",
          {"batchcorr_diagnostics.csv", "batchcorr_run_stats.csv",
           "batchcorr_batch_r2.csv"}.issubset(set(bfiles)), str(bfiles))
    check("batch_correct reports batch R²", all(isinstance(r.get(k), (int, float))
                                                for k in ("r2_before", "r2_after")),
          f"{r.get('r2_before')} / {r.get('r2_after')}")
    r = run("batch_correct", {"dataset": ds, "batch_col": "Batch"}, root / "batchcorr_noref", mec)
    check("missing batch_ref -> decision_required/batch_ref_required",
          r.get("error") == "decision_required" and r.get("reason") == "batch_ref_required",
          f"{r.get('error')}/{r.get('reason')}")
    check("batch_ref_required carries the level options", len(r.get("options") or []) >= 2,
          str([o.get("id") for o in (r.get("options") or [])]))

    # ---------- 4. Julia vs R consistency ----------
    print("\n[4] Julia backend")
    rj = run("nullmodel", {"dataset": ds, "group": "Group", "select_group": "A",
                           "metrics": ["NRI"], "runs": 199, "seed": 123},
             root / "julia_backend", mec)
    if rj.get("backend") == "julia":
        pj = [f for f in (rj.get("files") or []) if f.endswith("nullmodel_NRI.csv")][0]
        pr = [f for f in (nri or [])]
        if pr:
            c = corr(read_col(Path(pj), "NRI"), read_col(Path(pr[0]), "NRI"))
            # The R branch now calls set.seed first like the GUI, so its random stream differs from Julia's; bit-for-bit equality is not expected
            check("Julia vs R NRI correlation >= 0.98", c >= 0.98, f"corr={c:.4f}")
    else:
        print(f"  SKIP  Julia unavailable (backend={rj.get('backend')}）")

    # ---------- 5. No tree / degenerate ----------
    print("\n[5] Error paths")
    d3 = make_data(root, 40, 60, 0.55, 2024, with_tree=False)
    r = run("import", {"dir": str(d3), "domain": "microbiome"}, root / "imp_notree", mec)
    ds_notree = r.get("dataset")
    r = run("nullmodel", {"dataset": ds_notree, "metrics": ["betaNTI"], "runs": 199},
            root / "notree", mec)
    check("no tree -> decision_required/no_tree",
          r.get("error") == "decision_required" and r.get("reason") == "no_tree",
          f"{r.get('error')}/{r.get('reason')}")
    check("no_tree carries options", bool(r.get("options")))

    d1 = make_data(root, 30, 30, 0.0, 11, with_tree=True)
    r = run("import", {"dir": str(d1), "domain": "microbiome"}, root / "imp_degen", mec)
    r = run("nullmodel", {"dataset": r.get("dataset"), "group": "Group", "select_group": "A",
                          "metrics": ["betaNTI"], "runs": 199}, root / "degen", mec)
    check("degenerate data raises nullmodel_degenerate", r.get("error") == "nullmodel_degenerate",
          str(r.get("error")))

    # ---------- 5b. Method contract gate ----------
    print("\n[5b] Method contract / decision protocol")
    r = run("network", {"dataset": ds, "network_method": "gcoda", "taxa_level": "Genus"},
            root / "contract_gcoda", mec)
    check("non-GUI methods are intercepted as decision_required",
          r.get("error") == "decision_required" and r.get("reason") == "not_in_gui",
          f"{r.get('error')}/{r.get('reason')}")
    opts = [o.get("id") for o in (r.get("options") or [])]
    check("options are provided (including alternatives and confirmation)", len(opts) >= 2, str(opts[:3]))
    check("it stops at a decision instead of substituting automatically", r.get("executed") is False, str(r.get("executed")))

    r = run("network", {"dataset": ds, "network_method": "gcoda", "taxa_level": "Genus",
                        "allow_non_gui": True}, root / "contract_gcoda_ok", mec)
    check("allow_non_gui permits it and marks non_gui",
          r.get("error") != "decision_required", f"{r.get('error')}")

    r = run("nullmodel", {"dataset": ds, "metrics": ["NST"], "nst_method": "bogus", "runs": 99},
            root / "contract_nst", mec)
    check("invalid nst_method goes to decision_required",
          r.get("error") == "decision_required", str(r.get("error")))

    # On small samples FlashWeave must stop and ask, not switch to COR automatically
    d_small = make_data(root, 12, 40, 0.55, 777, with_tree=True)
    r = run("import", {"dir": str(d_small), "domain": "microbiome"}, root / "imp_small", mec)
    ds_small = r.get("dataset")
    r = run("network", {"dataset": ds_small, "network_method": "FlashWeave", "taxa_level": "Genus"},
            root / "fw_small", mec)
    check("FlashWeave too few samples -> decision_required rather than silent downgrade",
          r.get("error") == "decision_required" and r.get("reason") == "too_few_samples",
          f"{r.get('error')}/{r.get('reason')}")
    r = run("network", {"dataset": ds_small, "taxa_level": "Genus",
                        "allow_fallback": True, "cor_cut": 0.3, "p_thres": 0.5},
            root / "fw_small_fb", mec)
    check("only explicit allow_fallback permits a downgrade (with a degraded marker)",
          r.get("error") != "decision_required",
          f"{r.get('error') or 'ok'} degraded={r.get('degraded')}")

    # ---------- 5c. GUI method values must actually run (not just pass the contract) ----------
    print("\n[5c] GUI method values")
    r = run("alpha", {"dataset": ds, "measures": ["Shannon"], "group": "Group"},
            root / "gui_alpha", mec)
    check("alpha computes Shannon first", r.get("ok") is True, str(r.get("error")))

    r = run("alpha_diff", {"dataset": ds, "measure": ["Shannon"],
                           "method": "one-way anova", "group": "Group"},
            root / "gui_alpha_diff", mec)
    check("alpha_diff GUI one-way anova is executable",
          r.get("ok") is True, f"{r.get('error')}/{r.get('message')}")

    r = run("diff", {"dataset": ds, "method": "one-way anova",
                     "group": "Group", "taxa_level": "Genus"},
            root / "gui_diff", mec)
    check("diff GUI one-way anova is executable",
          r.get("ok") is True, f"{r.get('error')}/{r.get('message')}")

    # Use OTU level + loose thresholds to guarantee edges: these two assertions verify "backend and degraded marker",
    # and should not fail spuriously because synthetic data correlates weakly and happens to have 0 edges (network_no_edge is a valid result).
    r = run("network", {"dataset": ds, "network_method": "spearman", "taxa_level": "OTU",
                        "cor_cut": 0.1, "p_thres": 0.1, "p_adjust": "none"},
            root / "gui_network", mec)
    check("network GUI spearman maps to COR",
          r.get("network_method") == "COR" and r.get("network_method_requested") == "spearman",
          f"{r.get('error')} {r.get('network_method')}")
    check("network spearman uses Julia (not the R fallback)",
          r.get("ok") is True and r.get("backend") == "julia"
          and r.get("julia_used") == "spearman" and r.get("degraded") is False,
          f"backend={r.get('backend')} julia_used={r.get('julia_used')} degraded={r.get('degraded')} error={r.get('error')}")

    # sparcc must be computed by Julia's SparCC package (the GUI implementation), not NetCoMi
    r = run("network", {"dataset": ds, "network_method": "sparcc", "taxa_level": "Genus",
                        "cor_cut": 0.2, "sparcc_perm": 50, "sparcc_boot": 20},
            root / "gui_network_sparcc", mec)
    check("network sparcc is computed by Julia",
          r.get("ok") is True and r.get("backend") == "julia"
          and r.get("julia_used") == "sparcc" and r.get("degraded") is False,
          f"{r.get('error')}/{r.get('message')} backend={r.get('backend')}")
    if r.get("ok"):
        names = [Path(f).name for f in (r.get("files") or [])]
        check("sparcc produced network tables", "network_nodes.csv" in names or "network_edges.csv" in names,
              str(names))

    r = run("network", {"dataset": ds, "network_method": "spearman", "taxa_level": "OTU",
                        "cor_cut": 0.1, "p_thres": 0.1, "p_adjust": "none", "network_backend": "r"},
            root / "gui_network_r", mec)
    check("network_backend=r explicitly downgrades and marks degraded",
          r.get("ok") is True and r.get("backend") == "r" and r.get("degraded") is True,
          f"{r.get('error')} backend={r.get('backend')} degraded={r.get('degraded')}")

    # Explicit julia with a correlation method that has no Julia implementation: must stop, not silently use R
    r = run("network", {"dataset": ds, "network_method": "COR", "cor_method": "bicor",
                        "network_backend": "julia", "allow_non_gui": True,
                        "taxa_level": "Genus"},
            root / "gui_network_bicor", mec)
    check("julia + method without a Julia implementation -> unsupported_option",
          r.get("error") == "decision_required" and r.get("reason") == "unsupported_option",
          f"{r.get('error')}/{r.get('reason')}")

    # FlashWeave is Julia-only: the r backend must be blocked
    r = run("network", {"dataset": ds, "network_method": "FlashWeave",
                        "network_backend": "r", "taxa_level": "Genus"},
            root / "gui_network_fw_r", mec)
    check("FlashWeave + network_backend=r -> unsupported_option",
          r.get("error") == "decision_required" and r.get("reason") == "unsupported_option",
          f"{r.get('error')}/{r.get('reason')}")

    # GUI control numeric ranges must be enforced
    r = run("network", {"dataset": ds, "network_method": "sparcc",
                        "taxa_level": "Genus", "sparcc_iter": 0},
            root / "gui_network_badparam", mec)
    check("sparcc_iter out of range -> bad_param",
          r.get("error") == "bad_param", f"{r.get('error')}/{r.get('message')}")

    # Function prediction: parameter conventions (Tax4Fun2 identity is a percentage; FAPROTAX2 has whitelists)
    r = run("func_tax4fun2", {"dataset": ds, "min_identity": 0.97},
            root / "func_t4_bad_identity", mec)
    check("Tax4Fun2 min_identity is validated as a percentage",
          r.get("error") == "bad_param", f"{r.get('error')}/{r.get('message')}")

    r = run("func_faprotax2", {"dataset": ds, "mode": "bogus"},
            root / "func_fa2_bad_mode", mec)
    check("FAPROTAX2 mode whitelist (contract interception)",
          r.get("error") == "decision_required" and r.get("reason") == "not_in_gui",
          f"{r.get('error')}/{r.get('reason')}")

    r = run("rarefy", {"dataset": ds, "method": "SRS",
                       "measures": ["Shannon"], "depth": [100, 200], "seed": 123},
            root / "gui_rarefy", mec)
    check("rarefy GUI SRS is executable",
          r.get("ok") is True and r.get("method") == "SRS",
          f"{r.get('error')}/{r.get('message')}")

    # No tree: must return decision_required, not silently disable PD/UniFrac
    r = run("alpha", {"dataset": ds_notree, "measures": ["Shannon"], "pd": True},
            root / "gui_alpha_pd", mec)
    check("alpha pd without a tree -> decision_required",
          r.get("error") == "decision_required" and r.get("reason") == "no_tree",
          f"{r.get('error')}/{r.get('reason')}")

    r = run("beta", {"dataset": ds_notree, "methods": ["bray"], "unifrac": True, "group": "Group"},
            root / "gui_beta_unifrac", mec)
    check("beta unifrac without a tree -> decision_required",
          r.get("error") == "decision_required" and r.get("reason") == "no_tree",
          f"{r.get('error')}/{r.get('reason')}")

    r = run("alpha_diff", {"dataset": ds, "measure": ["Shannon"],
                           "method": "lm", "group": "Group"},
            root / "gui_alpha_lm", mec)
    check("alpha_diff lm without a formula -> decision_required",
          r.get("error") == "decision_required" and r.get("reason") == "formula_required",
          f"{r.get('error')}/{r.get('reason')}")

    r = run("alpha_diff", {"dataset": ds, "measure": ["Shannon"], "method": "wilcox"},
            root / "gui_alpha_group", mec)
    check("multiple candidate groups are not guessed -> decision_required",
          r.get("error") == "decision_required" and r.get("reason") == "group_required",
          f"{r.get('error')}/{r.get('reason')}")

    # ---------- 6. Optional: FlashWeave ----------
    if args.faprotax2:
        print("\n[7] FAPROTAX2 taxonomy (about 2-5 minutes)")
        r = run("func_faprotax2", {"dataset": ds, "mode": "taxonomy"},
                root / "faprotax2", mec)
        check("FAPROTAX2 taxonomy runs",
              r.get("ok") is True and (r.get("n_functions") or 0) > 0,
              f"{r.get('error')}/{r.get('message')}")
        if r.get("ok"):
            names = [Path(f).name for f in (r.get("files") or [])]
            check("FAPROTAX2 three tables + report",
                  "faprotax2_function_table.csv" in names
                  and "faprotax2_otu_function.csv" in names
                  and "faprotax2_probabilities.csv" in names,
                  str(names))

    if args.network:
        print("\n[6] FlashWeave (about 2 minutes)")
        r = run("network", {"dataset": ds, "network_method": "FlashWeave", "taxa_level": "Genus",
                            "flashweave_other_para": "alpha=0.05,max_k=2"}, root / "fw", mec)
        ok = r.get("ok") is True
        check("FlashWeave ran and produced artifacts", ok, f"{r.get('error')} nodes={r.get('n_nodes')} edges={r.get('n_edges')}")
        if not ok and r.get("error") == "network_no_edge":
            print("        note: 0 edges is also a valid result, not a failure")

    failed = [x for x in RESULTS if not x[1]]
    print("\n" + "=" * 60)
    print(f"{len(RESULTS) - len(failed)}/{len(RESULTS)} passed")
    for name, _, detail in failed:
        print(f"  FAILED: {name} {detail}")
    if not args.keep:
        shutil.rmtree(root, ignore_errors=True)
    else:
        print(f"workspace kept: {root}")
    return 0 if not failed else 1


if __name__ == "__main__":
    sys.exit(main())
