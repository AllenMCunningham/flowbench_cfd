"""Read OpenFOAM postProcessing output and turn it into results.

Loss definitions (all pressures are total pressure, Pa; Q in m^3/s):

* installed loss, the headline number. Energy (flow-weighted) average over all ports:
      dp_installed = [ sum_in Q_i pT_i  -  sum_out Q_j (pT_cap_j + friction_j) ] / Q_total
  where pT_i is the area-averaged total pressure on the inlet port's cross-section, pT_cap_j the total pressure at
  the far end of outlet j's straight extension (10 Dh downstream, where swirl and jets have mixed out) and friction_j
  the straight-pipe (Blasius) friction of that extension, which is not part of the part. This is the loss the part
  causes when installed with straight pipe after it, and it is much less sensitive to the mesh than a loss measured
  right at the outlet face. With one inlet and one outlet it is simply pT_in - pT_cap - friction.
* port loss: the same balance with flow-weighted total pressures taken on the port cross-sections themselves
  (excludes the downstream mixing loss; useful to compare with test-bench data measured at the flange).
* path losses: inlet i to outlet j, pT_i - (pT_cap_j + friction_j), for multi-port parts.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from .units import PA_PER_INH2O

SCHEMA_VERSION = 1
STATUSES = ("ok", "unconverged", "oscillating", "mesh_failed", "geometry_failed", "solver_failed", "timeout")
FAILED_STATUSES = ("mesh_failed", "geometry_failed", "solver_failed", "timeout")
BAND_WINDOW = 1000
SETTLED_WINDOW = 100
OSC_REL_HALF = 0.01
OSC_MAX_DRIFT = 0.5
OSC_MIN_CROSSINGS = 6
YPLUS_WINDOW = (30.0, 100.0)
YPLUS_MARGIN = 2.0


def _num(tok: str) -> float:
    try:
        return float(tok)
    except ValueError:
        return float("nan")


def read_dat(fo_dir: Path) -> tuple[list[str], np.ndarray]:
    """All <time>/*.dat files of one function object (chunked restarts) as one table, last write wins."""
    rows = []; header = None
    tdirs = [p for p in fo_dir.iterdir() if p.is_dir()] if fo_dir.is_dir() else []
    for tdir in sorted(tdirs, key=lambda p: float(p.name)):
        for f in sorted(tdir.glob("*.dat")):
            for line in f.read_text().splitlines():
                if line.startswith("#"):
                    if re.match(r"#\s*Time", line):
                        header = re.sub(r"^#\s*", "", line).split()
                    continue
                parts = line.replace("(", " ").replace(")", " ").split()
                if parts:
                    rows.append([_num(x) for x in parts])
    if not rows:
        raise FileNotFoundError(f"no data in {fo_dir}")
    width = max(len(r) for r in rows)
    arr = np.array([r + [np.nan] * (width - len(r)) for r in rows])
    _, idx = np.unique(arr[::-1, 0], return_index=True)
    arr = arr[::-1][idx]
    return header or [], arr[np.argsort(arr[:, 0])]


def _series(case_dir: Path, fo: str, contains: str) -> dict[float, float]:
    h, a = read_dat(case_dir / "postProcessing" / fo)
    for i, k in enumerate(h):
        if contains in k:
            return dict(zip(a[:, 0].tolist(), a[:, i].tolist()))
    raise KeyError(f"{contains} not in {h} ({fo})")


def read_solver_info(case_dir: Path) -> dict:
    header, arr = read_dat(case_dir / "postProcessing" / "solverInfo")
    out = {"time": arr[:, 0]}
    for i, name in enumerate(header):
        if name.endswith("_initial"):
            out[name] = arr[:, i]
    return out


def residuals_last(case_dir: Path) -> dict:
    si = read_solver_info(case_dir)
    res = {}
    for k, v in si.items():
        if k == "time":
            continue
        field = k.replace("_initial", "")
        base = re.sub(r"[xyz]$", "", field) if re.match(r"^U[xyz]$", field) else field
        res[base] = max(res.get(base, 0.0), float(v[-1]))
    return res


# -------------------------------------------------------------------------------------------------------
def _friction(Q, A, Dh, L, nu, rho):
    """Blasius straight-pipe friction loss (Pa) over length L for flow Q (array ok)."""
    U = np.abs(Q) / A
    Re = np.maximum(U * Dh / nu, 1.0)
    f = np.where(Re > 4000, 0.316 * Re**-0.25, 64.0 / Re)
    return f * (L / Dh) * 0.5 * rho * U**2


def port_histories(case_dir: Path, cond: dict) -> dict:
    """Per-iteration values for every open port, on the iterations all of them have:
    {time, ports: {name: {pT, pS, pT_flux, pS_flux, Q_plane, pT_cap, phi_cap}}}."""
    case_dir = Path(case_dir)
    open_ports = [n for n, s in cond["states"].items() if s["type"] != "closed"]
    raw = {}
    for n in open_ports:
        raw[n] = {"pT": _series(case_dir, f"{n}_pAvg", "areaAverage(pTotal)"),
                  "pS": _series(case_dir, f"{n}_pAvg", "areaAverage(pStatic)"),
                  "pT_flux": _series(case_dir, f"{n}_pFlowAvg", "pTotal"),
                  "Q_plane": _series(case_dir, f"{n}_Q", "areaNormalIntegrate(U)"),
                  "pT_cap": _series(case_dir, f"{n}Cap_pAvg", "areaAverage(pTotal)"),
                  "phi_cap": _series(case_dir, f"{n}Cap_phi", "sum(phi)")}
    times = None
    for d in raw.values():
        for s in d.values():
            times = set(s) if times is None else times & set(s)
    t = np.array(sorted(times or []))
    if len(t) == 0:
        raise FileNotFoundError("no common iterations in the port sampling output")
    return {"time": t, "ports": {n: {k: np.array([s[x] for x in t]) for k, s in d.items()} for n, d in raw.items()}}


def loss_series(hist: dict, cond: dict, geo: dict, fluid: dict) -> dict:
    """dp_installed, dp_ports (flow-weighted at the port faces) and dp_ports_area per iteration, plus the
    per-port quantities they are built from (last iteration)."""
    ports = {p["name"]: p for p in geo["ports"]}
    st = cond["states"]; rho, nu = fluid["rho"], fluid["nu"]
    fin = [n for n, s in st.items() if s["type"] == "flow"]
    pout = [n for n, s in st.items() if s["type"] == "pressure"]
    H = hist["ports"]
    Qtot = sum(st[n]["Q"] for n in fin)
    E_in = sum(st[n]["Q"] * H[n]["pT"] for n in fin)
    E_in_flux = sum(st[n]["Q"] * H[n]["pT_flux"] for n in fin)
    E_out = 0.0; E_out_flux = 0.0; E_out_area = 0.0; fric = {}
    for n in pout:
        Q = H[n]["phi_cap"]
        p = ports[n]
        fric[n] = _friction(Q, p["area"], p["hydraulic_diameter"], p["extension_length"], nu, rho)
        E_out = E_out + Q * (H[n]["pT_cap"] + fric[n])
        E_out_flux = E_out_flux + Q * H[n]["pT_flux"]
        E_out_area = E_out_area + Q * H[n]["pT"]
    return {"time": hist["time"], "dp_installed": (E_in - E_out) / Qtot, "dp_ports": (E_in_flux - E_out_flux) / Qtot,
            "dp_ports_area": (E_in - E_out_area) / Qtot, "friction": fric, "Q_total": Qtot, "inflow": fin, "outflow": pout}


def dp_stability(series: np.ndarray, window: int = 200, tol: float = 0.005) -> tuple[float, bool]:
    if len(series) < window:
        return float("nan"), False
    w = series[-window:]
    rel = (w.max() - w.min()) / max(abs(w.mean()), 1e-12)
    return float(rel), bool(rel < tol)


def yplus_summary(case_dir: Path) -> dict:
    f = Path(case_dir) / "postProcessing" / "yPlus"
    out = {}
    if not f.is_dir():
        return out
    for tdir in sorted([p for p in f.iterdir() if p.is_dir()], key=lambda p: float(p.name)):
        for line in (tdir / "yPlus.dat").read_text().splitlines():
            if line.startswith("#") or not line.strip():
                continue
            t, patch, mn, mx, av = line.split()[:5]
            out[patch] = {"min": float(mn), "max": float(mx), "avg": float(av)}
    return out


def checkmesh_summary(log: Path) -> dict:
    s = Path(log).read_text() if Path(log).exists() else ""
    def g(pat, cast=float):
        m = re.search(pat, s)
        return cast(m.group(1)) if m else None
    return {"cells": g(r"\n\s*cells:\s+(\d+)", int), "faces": g(r"\n\s*faces:\s+(\d+)", int),
            "points": g(r"\n\s*points:\s+(\d+)", int),
            "max_non_orthogonality": g(r"Mesh non-orthogonality Max:\s+([\d.e+-]+)"),
            "max_skewness": g(r"Max skewness =\s+([\d.e+-]+)"),
            "max_aspect_ratio": g(r"Max aspect ratio =\s+([\d.e+-]+)"),
            "mesh_ok": "Mesh OK" in s, "failed_checks": [m.strip() for m in re.findall(r"\*\*\*(.*)", s)]}


def snappy_layer_summary(log: Path) -> dict:
    s = Path(log).read_text() if Path(log).exists() else ""
    starts = [m.start() for m in re.finditer(r"patch\s+faces\s+layers\s+overall thickness", s)]
    if not starts:
        return {}
    out = {}
    for line in s[starts[-1]:starts[-1] + 5000].splitlines()[2:]:
        m = re.match(r"\s*(\w+)\s+(\d+)\s+(\d+)\s+([\d.]+)\s+([\d.e+-]+)\s+([\d.]+)", line)
        if m:
            out[m.group(1)] = {"faces": int(m.group(2)), "layers_target": int(m.group(3)), "layers_avg": float(m.group(4)),
                               "thickness_m": float(m.group(5)), "thickness_frac": float(m.group(6))}
        elif out and not line.strip():
            break
    return out


# -------------------------------------------------------------------------------------------------------
def _band_stats(x: np.ndarray) -> dict:
    m = float(x.mean()); half = float(np.ptp(x) / 2); k = max(len(x) // 3, 1)
    return {"mean": m, "lo": float(x.min()), "hi": float(x.max()), "half": half, "rel_half": half / max(abs(m), 1e-12),
            "drift": float((x[-k:].mean() - x[:k].mean()) / max(half, 1e-12)),
            "crossings": int(np.sum(np.diff(np.sign(x - m)) != 0))}


def loss_band(series: dict, *, converged: bool, skip: int = 300) -> dict:
    t = series["time"]; n_it = int(t[-1])
    w = SETTLED_WINDOW if converged else min(BAND_WINDOW, max(100, n_it - skip))
    sel = t > t[-1] - w
    return {"window": int(sel.sum()), "installed": _band_stats(series["dp_installed"][sel]),
            "ports": _band_stats(series["dp_ports"][sel])}


def classify(converged: dict, band: dict | None) -> tuple[str, str]:
    it = converged.get("iterations"); res = converged.get("final_residuals") or {}
    rmax = max(res.values()) if res else float("nan")
    if converged.get("all"):
        return "ok", f"converged in {it} iterations (max residual {rmax:.1e})"
    b = (band or {}).get("installed")
    if b is not None:
        span = f"installed loss {b['mean']:.1f} ± {b['half']:.1f} Pa ({b['rel_half']*100:.1f} %) over the last {band['window']} iterations"
        if b["rel_half"] > OSC_REL_HALF and abs(b["drift"]) < OSC_MAX_DRIFT and b["crossings"] >= OSC_MIN_CROSSINGS:
            return "oscillating", f"oscillating: {span}, {b['crossings']} mean crossings, max residual {rmax:.1e}"
    else:
        span = "no pressure history"
    why = (f"residuals plateaued at {rmax:.1e} with a stable loss (stalled)" if converged.get("stalled")
           else f"criteria not met after {it} iterations (max residual {rmax:.1e})")
    return "unconverged", f"unconverged: {why}; {span}"


def quality_flags(r: dict) -> list[str]:
    flags = []
    lay = r.get("wall_layers_avg"); n_lay = (r.get("mesh") or {}).get("n_layers", 3)
    if lay is not None and lay < 0.8 * n_lay:
        flags.append("layers_collapsed")
    if (r.get("flow_conservation_error") or 0) > 0.01:
        flags.append("flow_conservation")
    if (r.get("sampling_error") or 0) > 0.03:
        flags.append("sampling")
    yp = r.get("yplus_part_wall")
    if yp and (yp["min"] < YPLUS_WINDOW[0] / YPLUS_MARGIN or yp["max"] > YPLUS_WINDOW[1] * YPLUS_MARGIN):
        flags.append("yplus_out_of_range")
    if (r.get("converged") or {}).get("stalled"):
        flags.append("residuals_stalled")
    if any((p.get("Q_m3s") or 0) < 0 for p in (r.get("ports") or {}).values() if p.get("bc") == "pressure"):
        flags.append("backflow")
    return flags


def summarize(case_dir: Path, params: dict, geo: dict, cond: dict, converged: dict, *, first_chunk: int = 300) -> dict:
    """Results of a finished solve (everything but provenance and timing)."""
    case_dir = Path(case_dir)
    fluid = params["fluid"]; rho = fluid["rho"]
    hist = port_histories(case_dir, cond)
    ser = loss_series(hist, cond, geo, fluid)
    H = hist["ports"]; st = cond["states"]
    ports_geo = {p["name"]: p for p in geo["ports"]}
    Qtot = ser["Q_total"]
    # K's reference: the dynamic pressure on the faster side (inlets or outlets, mean velocity over that side's
    # flowing area). One runner into a big collector is referenced to the runner, a plenum feeding a runner to the
    # runner; a pipe of constant section is the same either way.
    A_in = sum(ports_geo[n]["area"] for n in ser["inflow"])
    A_out = sum(ports_geo[n]["area"] for n in ser["outflow"])
    ref_side, A_ref = ("inlets", A_in) if A_in < A_out else ("outlets", A_out)
    q_ref = 0.5 * rho * (Qtot / A_ref) ** 2
    yp = yplus_summary(case_dir)

    ports = {}
    for n, s in st.items():
        g = ports_geo[n]
        d = {"role": g["role"], "bc": s["type"], "area_m2": g["area"], "hydraulic_diameter_m": g["hydraulic_diameter"]}
        if s["type"] != "closed":
            h = {k: float(v[-1]) for k, v in H[n].items()}
            Q = s["Q"] if s["type"] == "flow" else h["phi_cap"]
            d.update(Q_m3s=Q, velocity_m_s=Q / g["area"], pT_Pa=h["pT"], pS_Pa=h["pS"], pT_flowweighted_Pa=h["pT_flux"],
                     pT_far_Pa=h["pT_cap"], Q_sampled_m3s=h["Q_plane"] * (-1 if s["type"] == "flow" else 1),
                     uniformity=_last_ui(case_dir, n))
            if s["type"] == "pressure":
                d["friction_extension_Pa"] = float(ser["friction"][n][-1])
                d["flow_share"] = Q / Qtot
        ports[n] = d

    outs = ser["outflow"]; ins = ser["inflow"]
    paths = []
    for i in ins:
        for j in outs:
            paths.append({"from": i, "to": j, "dp_Pa": ports[i]["pT_Pa"] - ports[j]["pT_far_Pa"] - ports[j]["friction_extension_Pa"]})
    out_level = sum(ports[j]["Q_m3s"] * (ports[j]["pT_far_Pa"] + ports[j]["friction_extension_Pa"]) for j in outs) / max(
        sum(ports[j]["Q_m3s"] for j in outs), 1e-30)
    for i in ins:
        ports[i]["dp_to_outlets_Pa"] = ports[i]["pT_Pa"] - out_level
    in_level = sum(st[i]["Q"] * ports[i]["pT_Pa"] for i in ins) / Qtot
    for j in outs:
        ports[j]["dp_from_inlets_Pa"] = in_level - ports[j]["pT_far_Pa"] - ports[j]["friction_extension_Pa"]

    def imbalance(vals):
        vals = np.array(vals, float)
        return float((vals.max() - vals.min()) / max(abs(vals.mean()), 1e-30)) if len(vals) > 1 else None

    Q_out = sum(ports[j]["Q_m3s"] for j in outs)
    samp = [abs(ports[n]["Q_sampled_m3s"] - ports[n]["Q_m3s"]) / Qtot for n in ins + outs]
    dp_inst = float(ser["dp_installed"][-1])
    rel, _ = dp_stability(ser["dp_installed"])
    res = {
        "flow_total_m3s": Qtot, "reference_velocity_m_s": Qtot / A_ref, "reference_dynamic_pressure_Pa": q_ref,
        "reference_side": ref_side, "outlet_velocity_m_s": Qtot / A_out,
        "dp_installed_Pa": dp_inst, "dp_installed_inH2O": dp_inst / PA_PER_INH2O, "K_installed": dp_inst / q_ref,
        "dp_ports_Pa": float(ser["dp_ports"][-1]), "dp_ports_area_Pa": float(ser["dp_ports_area"][-1]),
        "ports": ports, "paths": paths,
        "flow_imbalance": imbalance([ports[j]["Q_m3s"] for j in outs]),
        "loss_imbalance_inlets": imbalance([ports[i]["dp_to_outlets_Pa"] for i in ins]),
        "uniformity_outlet_min": min(ports[j]["uniformity"] for j in outs),
        "flow_conservation_error": abs(Qtot - Q_out) / Qtot, "sampling_error": max(samp),
        "yplus": yp, "yplus_part_wall": yp.get("wall"),
        "iterations": int(hist["time"][-1]), "dp_rel_change_last200": rel, "converged": converged,
    }
    band = loss_band(ser, converged=bool(converged.get("all")), skip=first_chunk)
    res.update(dp_installed_band_Pa=[band["installed"]["lo"], band["installed"]["hi"]],
               dp_installed_mean_Pa=band["installed"]["mean"], dp_band_window_iterations=band["window"])
    status, detail = classify(converged, band)
    res["status"], res["status_detail"] = status, detail
    return res


def _last_ui(case_dir: Path, n: str) -> float | None:
    try:
        s = _series(case_dir, f"{n}_UI", "uniformity(U)")
        return float(s[max(s)])
    except (FileNotFoundError, KeyError):
        return None


def finalize(results: dict) -> dict:
    """Add quality flags to a summarized run (needs mesh/layer info already merged in)."""
    flags = quality_flags(results)
    results["quality_flags"] = flags
    if flags:
        results["status_detail"] += "; quality flags: " + ", ".join(flags)
    return results


def load_results(run_dir: Path) -> dict:
    return json.loads((Path(run_dir) / "results.json").read_text())
