"""Driver: geometry -> case -> mesh -> solve -> results, for one part, flow condition and mesh level.

    from flowbench_cfd.config import load_part
    from flowbench_cfd.run import run_case, mesh_study, sweep
    part = load_part("examples/elbow90/part.toml")
    r = run_case(part, part.study_condition(), mesh_level="coarse")
    s = mesh_study(part)                 # coarse/medium/fine on the study condition, picks a level
    sweep(part, s["selected"])           # every configured condition on that level

Layout under runs_root (default ./runs): <part key>/geometry/ (shared by all runs of the part), <part key>/<level>/<condition>/
(results.json, summary.md, images/, case/), <part key>/mesh_study.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import shutil
import signal
import subprocess
import time
import traceback
from dataclasses import asdict
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

import numpy as np

from . import post
from .case import MESH_LEVELS, build_case, estimate_cells, mesh_params
from .config import Condition, Part, default_nprocs
from .foam_env import ensure_openfoam_env, openfoam_version
from .geometry import GeometryError, GeometryReport, geometry_key, prepare_geometry

SOLVER_DEFAULTS = {"max_iter": 3000, "min_iter": 300, "first_chunk": 300, "chunk": 100, "stall_window": 500}
RETAIN_MODES = ("all", "last", "none")
HARD_MESH_FAILURES = ("unused", "upper triangular", "Zero or negative", "incorrectly oriented", "underdetermined",
                      "Boundary openness", "pyramid")
MAX_CELLS = 15_000_000


class RunFailure(RuntimeError):
    """A run that cannot produce a result; `status` is one of post.FAILED_STATUSES."""
    def __init__(self, status: str, msg: str):
        super().__init__(msg); self.status = status


def _log(msg: str) -> None:
    print(time.strftime("[%H:%M:%S] ") + msg, flush=True)


def runs_root(root: str | Path | None = None) -> Path:
    return Path(root or os.environ.get("FLOWBENCH_RUNS") or "runs").resolve()


def run_dir_for(part: Part, cond: Condition, level: str, root: str | Path | None = None) -> Path:
    return runs_root(root) / part.key / level / cond.name


# ---------------------------------------------------------------------------------------------------------
# OpenFOAM process control
def _run_foam(case_dir: Path, args: list[str], nprocs: int = 1, timeout: float | None = None, check: bool = True,
              log_name: str | None = None) -> int:
    """Run an OpenFOAM application (mpiexec when nprocs > 1), logging to log.<app>; kills the whole process group on
    timeout. Raises TimeoutExpired, or CalledProcessError when check and the exit code is not 0."""
    cmd = ["mpiexec", "-n", str(nprocs), *args, "-parallel"] if nprocs > 1 else list(args)
    env = os.environ.copy(); env["PWD"] = str(case_dir)
    if env.get("FOAM_LD_LIBRARY_PATH") and not env.get("DYLD_LIBRARY_PATH"):
        env["DYLD_LIBRARY_PATH"] = env["FOAM_LD_LIBRARY_PATH"]           # macOS OpenFOAM.app
    with open(case_dir / f"log.{log_name or args[0]}", "w") as log:
        p = subprocess.Popen(cmd, cwd=case_dir, env=env, stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            rc = p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            for sig, grace in ((signal.SIGTERM, 10), (signal.SIGKILL, 30)):
                try:
                    os.killpg(p.pid, sig); p.wait(timeout=grace); break
                except (ProcessLookupError, subprocess.TimeoutExpired):
                    continue
            raise
    if check and rc != 0:
        raise subprocess.CalledProcessError(rc, cmd)
    return rc


def _log_tail(case_dir: Path, app: str, n: int = 1500) -> str:
    f = case_dir / f"log.{app}"
    return f.read_text(errors="replace")[-n:] if f.exists() else ""


def _set_end_time(case_dir: Path, end_time: int, write_interval: int) -> None:
    f = case_dir / "system" / "controlDict"
    s = f.read_text()
    s = re.sub(r"(\nendTime\s+)[^;]+;", rf"\g<1>{end_time};", s)
    s = re.sub(r"(\nwriteInterval\s+)[^;]+;", rf"\g<1>{write_interval};", s)
    f.write_text(s)


def _restore_zero(case_dir: Path) -> None:
    for p in list(case_dir.glob("processor*")) + [case_dir]:
        if (p / "0").exists():
            shutil.rmtree(p / "0")
        shutil.copytree(case_dir / "0.orig", p / "0")


# ---------------------------------------------------------------------------------------------------------
# provenance
def _sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def _git_sha() -> str:
    repo = Path(__file__).resolve().parent.parent
    try:
        return subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=repo, capture_output=True, text=True,
                              check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _version() -> str:
    try:
        return metadata.version("flowbench-cfd")
    except metadata.PackageNotFoundError:
        return "dev"


def part_geometry_key(part: Part) -> str:
    settings = {**part.geometry_settings(), "core_offset": part.core_offset}
    specs = [{k: p[k] for k in ("name", "role", "near", "extension_dh") if k in p} for p in part.ports]
    return geometry_key(_sha256(part.stl), part.units, settings, specs)


def run_id_for(part: Part, cond: Condition, level: str, nprocs_free_mesh: dict, solver: dict) -> str:
    ident = {"geometry": part_geometry_key(part), "states": cond.states, "mesh": nprocs_free_mesh,
             "fluid": asdict(part.fluid), "solver": {k: int(solver[k]) for k in SOLVER_DEFAULTS}}
    return hashlib.sha256(json.dumps(ident, sort_keys=True, default=float).encode()).hexdigest()[:12]


# ---------------------------------------------------------------------------------------------------------
def get_geometry(part: Part, root: str | Path | None = None, *, force: bool = False) -> GeometryReport:
    """The part's prepared geometry (runs/<key>/geometry), rebuilt when the STL or the port/geometry settings changed."""
    gdir = runs_root(root) / part.key / "geometry"
    key = part_geometry_key(part)
    f = gdir / "geometry_report.json"
    if f.exists() and not force:
        geo = GeometryReport.load(gdir)
        if geo.key == key:
            return geo
        _log("geometry settings or STL changed; rebuilding the geometry")
    if gdir.exists():
        shutil.rmtree(gdir)
    g = part.geometry_settings()
    t = time.time()
    geo = prepare_geometry(part.stl, part.units, gdir, part.ports, input=g["input"], flood_angle_deg=g["flood_angle_deg"],
                           merge_sharp_edges=g["merge_sharp_edges"], seed_point=g["seed_point"],
                           core_offset=part.core_offset, key=key)
    _log(f"geometry: {len(geo.ports)} ports (" + ", ".join(f"{p['name']} {p['role']} Dh {p['hydraulic_diameter']*1e3:.1f} mm"
                                                       for p in geo.ports) + f") in {time.time() - t:.0f} s")
    for w in geo.warnings:
        _log(f"geometry warning: {w}")
    return geo


def prune_case(case_dir: Path, retain: str = "last") -> dict:
    """Trim a finished case: 'last' keeps the latest time step (needed for images), 'none' also drops it and the mesh."""
    if retain not in RETAIN_MODES:
        raise ValueError(f"retain must be one of {RETAIN_MODES}")
    doomed = [] if retain == "all" else sorted(case_dir.glob("processor*"))
    if retain != "all":
        times = sorted((p for p in case_dir.iterdir() if p.is_dir() and re.fullmatch(r"[0-9.e+-]+", p.name)),
                       key=lambda p: float(p.name))
        doomed += times if retain == "none" else times[:-1]
        if retain == "none":
            doomed.append(case_dir / "constant" / "polyMesh")
    freed = 0
    for d in doomed:
        if d.exists():
            freed += sum(f.stat().st_size for f in d.rglob("*") if f.is_file()) if d.is_dir() else d.stat().st_size
            shutil.rmtree(d) if d.is_dir() else d.unlink()
    return {"retain": retain, "freed_bytes": freed}


def run_case(part: Part, cond: Condition, *, mesh_level: str = "medium", run_dir: str | Path | None = None,
             runs: str | Path | None = None, nprocs: int | None = None, max_iter: int = 3000, min_iter: int = 300,
             first_chunk: int = 300, chunk: int = 100, stall_window: int = 500, render: bool = True,
             retain: str = "last", timeout_s: float | None = None, raise_on_failure: bool = False,
             cell_size: float | None = None, viewer: bool = False) -> dict:
    """One steady run. Writes run_dir/results.json and run_dir/summary.md and returns the results dict.
    viewer=True also writes run_dir/viewer.html, an interactive 3D view of the flow (see viewer.py).
    Failures (geometry, mesh, solver, timeout) are recorded with a status and an explanation; with
    raise_on_failure=True they raise RunFailure instead."""
    ensure_openfoam_env()
    t0 = time.time(); wall: dict = {}
    nprocs = nprocs or part.nprocs or default_nprocs()
    run_dir = Path(run_dir) if run_dir else run_dir_for(part, cond, mesh_level, runs)
    run_dir = run_dir.resolve(); run_dir.mkdir(parents=True, exist_ok=True)
    case_dir = run_dir / "case"
    solver = {"max_iter": max_iter, "min_iter": min_iter, "first_chunk": first_chunk, "chunk": chunk, "stall_window": stall_window}
    try:
        ofv = openfoam_version()
    except Exception:  # noqa: BLE001
        ofv = "unknown"
    manifest = {"flowbench_version": _version(), "git_sha": _git_sha(), "part": part.key, "part_config": str(part.config_path),
                "stl": str(part.stl), "stl_sha256": _sha256(part.stl), "units": part.units, "condition": cond.public(),
                "mesh_level": mesh_level, "nprocs": nprocs, "solver": {**solver, "timeout_s": timeout_s},
                "fluid": asdict(part.fluid), "openfoam_version": ofv, "python": platform.python_version(),
                "host": platform.node(), "timestamp": datetime.fromtimestamp(t0, timezone.utc).isoformat(timespec="seconds")}
    head = {"schema_version": post.SCHEMA_VERSION, "part": part.key, "part_name": part.name, "condition": cond.name,
            "condition_description": cond.description, "flow_value": cond.value, "flow_unit": cond.unit, "mesh_level": mesh_level}
    stage = "geometry"; extra: dict = {}; t = t0
    try:
        geo = get_geometry(part, runs)
        wall["geometry"] = time.time() - t0
        mesh = mesh_params(mesh_level, geo, cell_size=cell_size or part.cell_size, nprocs=nprocs)
        run_id = run_id_for(part, cond, mesh_level, {k: v for k, v in asdict(mesh).items() if k != "nprocs"}, solver)
        head["run_id"] = run_id
        est = estimate_cells(geo, mesh)
        if est > MAX_CELLS:
            raise RunFailure("mesh_failed", f"the {mesh_level} mesh would have about {est/1e6:.1f} M cells (limit {MAX_CELLS/1e6:.0f} M); "
                                            "use a coarser level or set [mesh] cell_size_mm larger")

        stage = "mesh"; t = time.time()
        P = build_case(case_dir, geo, cond, mesh, part.fluid, end_time=first_chunk)
        _log(f"{part.key} {cond.name} {mesh_level}: Q={cond.total_q*1e3:.2f} L/s, fastest port {P.ref_port} "
             f"{P.port_velocity_estimate[P.ref_port]:.1f} m/s, h={mesh.h*1e3:.2f} mm, core cells {mesh.core_cell*1e3:.2f} mm, "
             f"layers {P.layers['n_layers']} x first {P.layers['t1']*1e3:.2f} mm, ~{est/1e6:.2f} M cells, {nprocs} procs")
        _run_foam(case_dir, ["surfaceFeatureExtract"])
        _run_foam(case_dir, ["blockMesh"])
        _run_foam(case_dir, ["decomposePar", "-force"])
        try:
            _run_foam(case_dir, ["snappyHexMesh", "-overwrite"], nprocs)
        except subprocess.CalledProcessError:
            raise RunFailure("mesh_failed", "snappyHexMesh failed:\n" + _log_tail(case_dir, "snappyHexMesh")) from None
        _run_foam(case_dir, ["checkMesh", "-constant", "-allGeometry", "-allTopology"], nprocs, check=False)
        _restore_zero(case_dir)
        _run_foam(case_dir, ["renumberMesh", "-overwrite"], nprocs)
        wall["mesh"] = time.time() - t
        cm = post.checkmesh_summary(case_dir / "log.checkMesh")
        layers = post.snappy_layer_summary(case_dir / "log.snappyHexMesh")
        extra = {"mesh": {**cm, "layers": layers, "n_layers": P.layers["n_layers"], "first_layer_m": P.layers["t1"],
                          "cell_size_m": mesh.h, "core_cell_m": mesh.core_cell, "wall_cell_m": mesh.wall_cell},
                 "wall_layers_avg": layers.get("wall", {}).get("layers_avg")}
        _log(f"mesh: {cm['cells']} cells, max non-ortho {cm['max_non_orthogonality']}, max skew {cm['max_skewness']}, "
             f"wall layers {extra['wall_layers_avg']}/{P.layers['n_layers']}, failed checks {cm['failed_checks']}")
        if cm["cells"] is None:
            raise RunFailure("mesh_failed", "checkMesh reported no cells; see case/log.checkMesh and case/log.snappyHexMesh")
        hard = [f for f in cm["failed_checks"] if any(w in f for w in HARD_MESH_FAILURES)]
        if hard:
            raise RunFailure("mesh_failed", f"checkMesh hard failures: {hard}")

        stage = "solve"; t = time.time(); it = 0; res: dict = {}; hist_res: list[dict] = []
        converged = {"residuals": False, "dp_stable": False, "stalled": False}
        deadline = None if timeout_s is None else t + timeout_s
        cdict = cond.public()
        while it < max_iter:
            n = min(first_chunk if it == 0 else chunk, max_iter - it)
            _set_end_time(case_dir, it + n, n)
            remaining = None if deadline is None else max(deadline - time.time(), 1.0)
            try:
                _run_foam(case_dir, ["simpleFoam"], nprocs, timeout=remaining)
            except subprocess.TimeoutExpired:
                raise RunFailure("timeout", f"simpleFoam exceeded timeout_s={timeout_s:g} s near iteration {it}") from None
            except subprocess.CalledProcessError as e:
                raise RunFailure("solver_failed", f"simpleFoam exited with code {e.returncode} in iterations {it}-{it + n}\n"
                                 + _log_tail(case_dir, "simpleFoam")) from None
            it += n
            res = post.residuals_last(case_dir); hist_res.append(res)
            ser = post.loss_series(post.port_histories(case_dir, cdict), cdict, asdict(geo), asdict(part.fluid))
            rel, dp_ok = post.dp_stability(ser["dp_installed"], 200)
            dp = float(ser["dp_installed"][-1])
            if not np.isfinite(dp) or any(not np.isfinite(v) for v in res.values()):
                raise RunFailure("solver_failed", f"NaN/inf in the solution at iteration {it} (dp={dp}, residuals={res})")
            res_ok = all(v < 1e-4 for k, v in res.items() if k in ("U", "p", "k", "omega"))
            _log(f"iter {it}: installed loss {dp:.2f} Pa, residuals { {k: f'{v:.1e}' for k, v in res.items()} }, "
                 f"spread(200) {rel*100:.2f} %")
            converged = {"residuals": res_ok, "dp_stable": dp_ok, "stalled": False}
            if it >= min_iter and res_ok and dp_ok:
                break
            k_back = stall_window // chunk
            if dp_ok and it >= min_iter + stall_window and len(hist_res) > k_back:
                old = hist_res[-1 - k_back]
                if not any(res[f] < 0.8 * old[f] for f in res if f in old):
                    converged["stalled"] = True
                    _log(f"residuals flat for {stall_window} iterations with a stable loss; stopping")
                    break
        wall["solve"] = time.time() - t
        converged.update(iterations=it, final_residuals=res, all=bool(converged["residuals"] and converged["dp_stable"]))

        stage = "post"; t = time.time()
        _run_foam(case_dir, ["reconstructParMesh", "-constant"], check=False)
        _run_foam(case_dir, ["reconstructPar", "-latestTime"])
        (case_dir / "case.foam").touch()
        results = post.summarize(case_dir, asdict(P), asdict(geo), cdict, converged, first_chunk=first_chunk)
    except Exception as e:  # noqa: BLE001
        status = e.status if isinstance(e, RunFailure) else (
            "geometry_failed" if stage == "geometry" or isinstance(e, GeometryError) else
            "mesh_failed" if stage == "mesh" else "solver_failed")
        wall[stage] = time.time() - t; wall["total"] = time.time() - t0
        msg = str(e).strip() or type(e).__name__
        results = {**head, "status": status, "status_detail": f"{status} during {stage}: {msg.splitlines()[0][:400]}",
                   "error": "".join(traceback.format_exception(type(e), e, e.__traceback__))[-4000:], "failed_stage": stage,
                   "dp_installed_Pa": None, "quality_flags": [], "wall_time_s": wall, "run_dir": str(run_dir), **extra,
                   "manifest": manifest}
        (run_dir / "results.json").write_text(json.dumps(results, indent=2, default=float))
        _write_summary(run_dir, results, part)
        _log(f"FAILED ({status}): {results['status_detail']}")
        if raise_on_failure:
            raise RunFailure(status, results["status_detail"]) from e
        return results

    results = {**head, **results, **extra, "geometry_warnings": geo.warnings, "assumptions": geo.assumptions,
               "case_dir": str(case_dir), "run_dir": str(run_dir)}
    results = post.finalize(results)
    if render:
        try:
            from .render import render_run
            results["images"] = render_run(case_dir, run_dir / "images", geo, cond, title=f"{part.name}: {cond.name}, {mesh_level} mesh")
        except Exception as e:  # noqa: BLE001  (images must never cost a result)
            results["images"] = {"error": f"{type(e).__name__}: {e}"}
    if viewer:
        try:
            from .viewer import write_viewer
            results["viewer"] = str(write_viewer(run_dir, geo=geo, results=results, case_dir=case_dir))
        except Exception as e:  # noqa: BLE001  (the viewer must never cost a result)
            results["viewer"] = {"error": f"{type(e).__name__}: {e}"}
    results["retention"] = prune_case(case_dir, retain)
    wall["post"] = time.time() - t; wall["total"] = time.time() - t0
    results["wall_time_s"] = wall
    results["manifest"] = manifest
    (run_dir / "results.json").write_text(json.dumps(results, indent=2, default=float))
    _write_summary(run_dir, results, part)
    _log(f"done ({results['status']}): installed loss {results['dp_installed_Pa']:.2f} Pa "
         f"({results['dp_installed_inH2O']:.3f} inH2O), K {results['K_installed']:.3f}, {wall['total']/60:.1f} min")
    return results


def _write_summary(run_dir: Path, results: dict, part: Part) -> None:
    try:
        from .report import run_summary
        (run_dir / "summary.md").write_text(run_summary(results, part))
    except Exception as e:  # noqa: BLE001
        _log(f"summary.md not written: {e}")


def _ok(r: dict) -> bool:
    return r.get("status") not in post.FAILED_STATUSES and r.get("dp_installed_Pa") is not None


def _existing(run_dir: Path) -> dict | None:
    f = run_dir / "results.json"
    return json.loads(f.read_text()) if f.exists() else None


def mesh_study(part: Part, *, levels: tuple[str, ...] = ("coarse", "medium", "fine"), tol: float = 0.03,
               runs: str | Path | None = None, rerun: bool = False, **kw) -> dict:
    """Run the study condition on each mesh level and pick the coarsest whose installed loss is within `tol` of the
    finest. Writes runs/<key>/mesh_study.json. Finished levels are reused unless rerun=True."""
    cond = part.study_condition()
    rows = {}
    for lv in levels:
        rd = run_dir_for(part, cond, lv, runs)
        r = None if rerun else _existing(rd)
        if r is None or r.get("status") in post.FAILED_STATUSES:
            r = run_case(part, cond, mesh_level=lv, runs=runs, **kw)
        rows[lv] = r
    ok = [lv for lv in levels if _ok(rows[lv])]
    failed = {lv: rows[lv].get("status_detail") for lv in levels if lv not in ok}
    table = {lv: {"status": r.get("status"), "cells": (r.get("mesh") or {}).get("cells"), "dp_installed_Pa": r.get("dp_installed_Pa"),
                  "dp_installed_band_Pa": r.get("dp_installed_band_Pa"), "K_installed": r.get("K_installed"),
                  "wall_layers_avg": r.get("wall_layers_avg"), "minutes": (r.get("wall_time_s") or {}).get("total", 0) / 60,
                  "run_dir": r.get("run_dir")} for lv, r in rows.items()}
    note = None; selected = None; converged = False
    if not ok:
        note = "every mesh level failed; see `failed`"
    else:
        ref = ok[-1]; dp_ref = rows[ref]["dp_installed_Pa"]
        for lv in ok:
            table[lv]["rel_diff_vs_finest"] = (rows[lv]["dp_installed_Pa"] - dp_ref) / dp_ref if dp_ref else None
        within = [lv for lv in ok[:-1] if abs(table[lv]["rel_diff_vs_finest"]) <= tol]
        converged = bool(within)
        selected = within[0] if within else ref
        if not converged:
            note = (f"no level is within {tol*100:.0f} % of the finest ({ref}); the result still depends on the mesh. "
                    f"Using {ref}; treat differences between designs smaller than the level-to-level change as noise.")
        lay = rows[ref].get("wall_layers_avg"); n_lay = (rows[ref].get("mesh") or {}).get("n_layers", 3)
        if lay is not None and lay < 0.8 * n_lay:
            note = ((note or "") + f" The {ref} level kept only {lay:.1f}/{n_lay} prism layers on the wall, so it is not a clean "
                    "refinement of the others; set a larger [mesh] core_offset_mm.").strip()
    summary = {"part": part.key, "condition": cond.name, "levels": table, "selected": selected, "tolerance": tol,
               "mesh_converged": converged, "failed": failed, "note": note}
    out = runs_root(runs) / part.key / "mesh_study.json"
    out.write_text(json.dumps(summary, indent=2, default=float))
    _log(f"mesh study: selected {selected} ({'converged' if converged else 'NOT converged'}); {note or ''}")
    return summary


def sweep(part: Part, level: str, *, runs: str | Path | None = None, rerun: bool = False, **kw) -> dict:
    """Every configured flow condition on one mesh level (finished runs are reused)."""
    out = {}
    for cond in part.conditions():
        rd = run_dir_for(part, cond, level, runs)
        r = None if rerun else _existing(rd)
        if r is None or r.get("status") in post.FAILED_STATUSES:
            r = run_case(part, cond, mesh_level=level, runs=runs, **kw)
        out[cond.name] = r
    return out


def selected_level(part: Part, runs: str | Path | None = None) -> str | None:
    f = runs_root(runs) / part.key / "mesh_study.json"
    return json.loads(f.read_text()).get("selected") if f.exists() else None


__all__ = ["run_case", "mesh_study", "sweep", "get_geometry", "selected_level", "run_dir_for", "MESH_LEVELS", "RunFailure"]
