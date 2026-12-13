"""Interactive 3D flow viewer for a finished run: one self-contained run_dir/viewer.html.

What it shows (all extracted with plain VTK, no ParaView and no OpenGL, so it works headless and in Docker):

* the part's wall (decimated) and a short, faint stub of each port's straight extension;
* streamlines seeded evenly over every port the flow enters by (seed count split by flow share), coloured by
  speed, trimmed a little beyond the part so the extensions do not dominate the picture;
* a "slow region" surface, |U| = slow_fraction (default 0.5) x the mean outlet speed, inside the part only, with the thin shell
  it forms in every wall boundary layer removed; what is left is where the flow slows, stalls or separates;
* the ports, labelled and coloured by role.

The page embeds its data as JSON and loads three.js from a CDN (cdnjs), so it needs a network connection the first
time it is opened; nothing else is fetched. Open it straight from disk in any browser.
"""
from __future__ import annotations

import html
import json
from pathlib import Path

import numpy as np

from .geometry import GeometryReport, port_loops

THREE_URL = "https://cdnjs.cloudflare.com/ajax/libs/three.js/r128/three.min.js"
MAX_WALL_TRIS = 20000
MAX_ISO_TRIS = 15000


class ViewerError(RuntimeError):
    pass


# ------------------------------------------------------------------------------------------------ geometry helpers
def _frame(geo: GeometryReport, wall_pts: np.ndarray):
    """Local frame for the page: origin at the middle of the part, z along the overview plane's normal (so the
    default view is the same as overview.png), y along its 'up'. Returns (origin, 3x3 rows x, y, z)."""
    from .render import _basis
    ov = geo.overview_plane or {}
    n = ov.get("normal") or [0.0, 0.0, 1.0]
    x, y, z = _basis(n, ov.get("up"))
    o = 0.5 * (wall_pts.min(0) + wall_pts.max(0))
    return o, np.vstack([x, y, z])


def _to_local(p, o, R, mm=True):
    q = (np.asarray(p, float) - o) @ R.T
    return q * 1000.0 if mm else q


def _dir_local(v, R):
    return np.asarray(v, float) @ R.T


def _decimate(V: np.ndarray, F: np.ndarray, target: int):
    if len(F) <= target:
        return V, F
    from vtkmodules.vtkFiltersCore import vtkQuadricDecimation
    pd = _polydata(V, F)
    d = vtkQuadricDecimation(); d.SetInputData(pd); d.SetTargetReduction(1.0 - target / len(F)); d.Update()
    return _arrays(d.GetOutput())


def _polydata(V, F):
    from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData
    pts = vtkPoints(); pts.SetData(numpy_to_vtk(np.ascontiguousarray(V, dtype=float), deep=True))
    cells = vtkCellArray()
    conn = np.hstack([np.full((len(F), 1), 3), np.asarray(F)]).astype(np.int64).ravel()
    cells.SetCells(len(F), numpy_to_vtkIdTypeArray(conn, deep=True))
    pd = vtkPolyData(); pd.SetPoints(pts); pd.SetPolys(cells)
    return pd


def _arrays(pd):
    from vtkmodules.util.numpy_support import vtk_to_numpy
    if pd.GetNumberOfPoints() == 0 or pd.GetNumberOfPolys() == 0:
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    V = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
    raw = vtk_to_numpy(pd.GetPolys().GetConnectivityArray()).astype(np.int64)
    off = vtk_to_numpy(pd.GetPolys().GetOffsetsArray()).astype(np.int64)
    if np.all(np.diff(off) == 3):
        F = raw.reshape(-1, 3)
    else:  # fan-triangulate anything that is not a triangle
        tris = []
        for a, b in zip(off[:-1], off[1:]):
            c = raw[a:b]
            tris += [[c[0], c[k], c[k + 1]] for k in range(1, len(c) - 1)]
        F = np.asarray(tris, dtype=np.int64).reshape(-1, 3)
    return V, F


def _compact(V, F):
    used = np.unique(F)
    remap = -np.ones(len(V), dtype=np.int64); remap[used] = np.arange(len(used))
    return V[used], remap[F]


def _seed_points(loop: np.ndarray, c: np.ndarray, n: np.ndarray, offset: float, count: int, rng) -> np.ndarray:
    """`count` points spread evenly over the port's cross-section, `offset` into its extension."""
    from shapely.geometry import Point, Polygon
    from .render import _basis
    if count <= 0:
        return np.zeros((0, 3))
    ex, ey, _ = _basis(n)
    P2 = np.c_[(loop - c) @ ex, (loop - c) @ ey] * 0.88     # stay clear of the wall cells
    poly = Polygon(P2)
    if not poly.is_valid:
        poly = poly.buffer(0)
    lo, hi = P2.min(0), P2.max(0)
    cand = lo + rng.random((count * 40, 2)) * (hi - lo)
    cand = np.array([q for q in cand if poly.contains(Point(q))])
    if len(cand) == 0:
        cand = np.zeros((1, 2))
    pick = [int(np.argmin(np.linalg.norm(cand - cand.mean(0), axis=1)))]
    dmin = np.linalg.norm(cand - cand[pick[0]], axis=1)
    for _ in range(min(count, len(cand)) - 1):          # farthest-point thinning: an even spread
        j = int(np.argmax(dmin)); pick.append(j)
        dmin = np.minimum(dmin, np.linalg.norm(cand - cand[j], axis=1))
    Q = cand[pick]
    return c + n * offset + np.outer(Q[:, 0], ex) + np.outer(Q[:, 1], ey)


def _inside_margin(P: np.ndarray, open_ports: list[dict], margin: dict[str, float]) -> np.ndarray:
    keep = np.ones(len(P), bool)
    for p in open_ports:
        keep &= (P - np.asarray(p["centroid"])) @ np.asarray(p["normal"]) < margin[p["name"]]
    return keep


# ------------------------------------------------------------------------------------------------ extraction
def extract(case_dir: Path, geo: GeometryReport, results: dict, *, n_seeds: int = 240,
            slow_fraction: float = 0.5, seed: int = 7) -> dict:
    """Everything the page draws, in the page's local frame, in mm."""
    import trimesh
    from scipy.spatial import cKDTree
    from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
    from vtkmodules.vtkCommonCore import vtkPoints
    from vtkmodules.vtkCommonDataModel import vtkDataObject, vtkPolyData
    from vtkmodules.vtkFiltersCore import vtkContourFilter
    from vtkmodules.vtkFiltersFlowPaths import vtkStreamTracer
    from vtkmodules.vtkFiltersGeometry import vtkGeometryFilter
    from .render import _read_internal

    rng = np.random.default_rng(seed)
    rports = results.get("ports") or {}
    ports = [dict(p) for p in geo.ports]
    for p in ports:
        rp = rports.get(p["name"], {})
        p["bc"] = rp.get("bc", "closed" if p["role"] == "closed" else "?")
        p["Q"] = float(rp.get("Q_m3s") or 0.0)
        p["velocity"] = rp.get("velocity_m_s")
    open_ports = [p for p in ports if p["bc"] != "closed" and p["role"] != "closed"]
    if not open_ports:
        raise ViewerError("no open ports in the results")
    dh_min = min(p["hydraulic_diameter"] for p in open_ports)
    margin = {p["name"]: 0.6 * p["hydraulic_diameter"] for p in open_ports}
    loops = port_loops(Path(geo.files["wall"]).parent)

    wall = trimesh.load(geo.files["wall"], force="mesh")
    o, R = _frame(geo, np.asarray(wall.vertices))
    WV, WF = _decimate(np.asarray(wall.vertices), np.asarray(wall.faces), MAX_WALL_TRIS)

    # straight extension stubs: the port loop swept out to the streamline trim distance
    EV, EF = [], []
    for p in open_ports:
        L = loops.get(p["name"])
        if L is None or len(L) < 3:
            continue
        L = np.asarray(L, float); k = len(L); base = sum(len(v) for v in EV)
        EV.append(np.vstack([L, L + np.asarray(p["normal"]) * margin[p["name"]]]))
        i = np.arange(k); j = (i + 1) % k
        EF.append(np.vstack([np.c_[i, j, k + i], np.c_[j, k + j, k + i]]) + base)
    EV = np.vstack(EV) if EV else np.zeros((0, 3)); EF = np.vstack(EF) if EF else np.zeros((0, 3), int)

    ds = _read_internal(Path(case_dir), point_data=True)
    U = ds.GetPointData().GetArray("U")
    if U is None:
        raise ViewerError("the case has no point velocity (U) at the last time step")
    Un = vtk_to_numpy(U).astype(float)
    umag_arr = numpy_to_vtk(np.linalg.norm(Un, axis=1), deep=True); umag_arr.SetName("Umag")
    ds.GetPointData().AddArray(umag_arr)

    # ---- streamlines: seeds over the ports the flow enters by, split by flow share
    entries = [p for p in open_ports if p["role"] == "inlet"] or [open_ports[0]]
    qs = np.array([max(p["Q"], 0.0) for p in entries]); qs = qs if qs.sum() > 0 else np.ones(len(entries))
    S = []
    for p, q in zip(entries, qs):
        cnt = max(12, int(round(n_seeds * q / qs.sum())))
        loop = loops.get(p["name"])
        if loop is None:
            continue
        S.append(_seed_points(np.asarray(loop, float), np.asarray(p["centroid"]), np.asarray(p["normal"]),
                              0.4 * p["hydraulic_diameter"], cnt, rng))
    S = np.vstack(S) if S else np.zeros((0, 3))
    seeds = vtkPolyData(); vp = vtkPoints(); vp.SetData(numpy_to_vtk(np.ascontiguousarray(S), deep=True)); seeds.SetPoints(vp)
    size = float(np.linalg.norm(WV.max(0) - WV.min(0)))
    st = vtkStreamTracer()
    st.SetInputData(ds); st.SetSourceData(seeds)
    st.SetInputArrayToProcess(0, 0, 0, vtkDataObject.FIELD_ASSOCIATION_POINTS, "U")
    st.SetIntegratorTypeToRungeKutta45(); st.SetIntegrationDirectionToForward()
    st.SetInterpolatorTypeToCellLocator()   # the default point-locator walk can step out through polyhedral cells
    st.SetMaximumPropagation(20 * size + 20 * max(p["extension_length"] for p in open_ports))
    st.SetIntegrationStepUnit(2)  # cell length
    st.SetInitialIntegrationStep(0.3); st.SetMinimumIntegrationStep(0.05); st.SetMaximumIntegrationStep(0.6)
    st.SetMaximumNumberOfSteps(6000); st.SetTerminalSpeed(1e-6); st.SetComputeVorticity(False)
    st.Update()
    sp = st.GetOutput()
    lines = []
    if sp.GetNumberOfPoints():
        P = vtk_to_numpy(sp.GetPoints().GetData()).astype(float)
        Us = np.linalg.norm(vtk_to_numpy(sp.GetPointData().GetArray("U")).astype(float), axis=1)
        conn = vtk_to_numpy(sp.GetLines().GetConnectivityArray()); off = vtk_to_numpy(sp.GetLines().GetOffsetsArray())
        step = dh_min / 16
        for a, b in zip(off[:-1], off[1:]):
            ids = conn[a:b]; pts = P[ids]; um = Us[ids]
            keep = _inside_margin(pts, open_ports, margin)
            # longest contiguous stretch inside the trim box (the seed sits inside it already)
            best, cur = (0, 0), None
            for i, kflag in enumerate(np.r_[keep, False]):
                if kflag and cur is None:
                    cur = i
                elif not kflag and cur is not None:
                    if i - cur > best[1] - best[0]:
                        best = (cur, i)
                    cur = None
            pts, um = pts[best[0]:best[1]], um[best[0]:best[1]]
            if len(pts) < 3:
                continue
            s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
            if s[-1] < 2 * dh_min * 0.5:
                continue
            si = np.r_[np.arange(0, s[-1], step), s[-1]]
            q = np.c_[np.interp(si, s, pts[:, 0]), np.interp(si, s, pts[:, 1]), np.interp(si, s, pts[:, 2])]
            lines.append(np.c_[np.round(_to_local(q, o, R), 1), np.round(np.interp(si, s, um), 1)].ravel().tolist())
    rng.shuffle(lines)   # the page shows the first N for its "count" slider: keep that subset spread over every port

    # ---- slow region: |U| = slow_fraction x mean outlet speed, inside the part, without the wall-layer shell
    uref = float(results.get("outlet_velocity_m_s") or results.get("reference_velocity_m_s") or np.median(Un.max(0)))
    level = slow_fraction * uref
    iso = None
    ds.GetPointData().SetActiveScalars("Umag")
    cf = vtkContourFilter(); cf.SetInputData(ds); cf.SetValue(0, level); cf.ComputeScalarsOff(); cf.ComputeNormalsOff()
    cf.SetInputArrayToProcess(0, 0, 0, vtkDataObject.FIELD_ASSOCIATION_POINTS, "Umag")
    cf.Update()
    gf = vtkGeometryFilter(); gf.SetInputData(cf.GetOutput()); gf.Update()
    IV, IF = _arrays(gf.GetOutput())
    if len(IF):
        cen = IV[IF].mean(1)
        inside = np.ones(len(IF), bool)
        for p in open_ports:
            inside &= (cen - np.asarray(p["centroid"])) @ np.asarray(p["normal"]) < 0
        IF = IF[inside]
    if len(IF):
        wpts = np.vstack([np.asarray(wall.vertices), trimesh.sample.sample_surface(wall, 150000, seed=seed)[0]])
        d, _ = cKDTree(wpts).query(IV)
        shell = 0.07 * dh_min
        IF = IF[~np.all(d[IF] < shell, axis=1)]
    if len(IF):
        IV, IF = _compact(IV, IF)
        IV, IF = _decimate(IV, IF, MAX_ISO_TRIS)
        if len(IF):
            iso = {"v": np.round(_to_local(IV, o, R), 1).ravel().tolist(), "f": IF.ravel().astype(int).tolist(),
                   "level": round(level, 2)}

    speeds = np.concatenate([np.asarray(L[3::4]) for L in lines]) if lines else Un.max(0)
    umax = float(np.percentile(speeds, 99.5)) if len(speeds) else 1.0
    port_out = []
    for p in ports:
        loop = loops.get(p["name"])
        port_out.append({
            "name": p["name"], "role": p["role"], "bc": p["bc"],
            "c": np.round(_to_local(p["centroid"], o, R), 1).tolist(),
            "n": np.round(_dir_local(p["normal"], R), 4).tolist(),
            "dh": round(p["hydraulic_diameter"] * 1000, 1),
            "flow_m3s": p["Q"], "velocity": p["velocity"],
            "loop": [] if loop is None else np.round(_to_local(np.asarray(loop, float), o, R), 1).ravel().tolist(),
        })
    return {
        "units": "mm", "umax": round(max(umax, 1e-3), 2), "uref": round(uref, 2), "slow_fraction": slow_fraction,
        "wall": {"v": np.round(_to_local(WV, o, R), 2).ravel().tolist(), "f": WF.ravel().astype(int).tolist()},
        "ext": {"v": np.round(_to_local(EV, o, R), 1).ravel().tolist(), "f": EF.ravel().astype(int).tolist()},
        "iso": iso, "lines": lines, "ports": port_out, "dh_min_mm": round(dh_min * 1000, 1),
        "counts": {"wall_tris": int(len(WF)), "streamlines": len(lines), "seeds": int(len(S)),
                   "iso_tris": 0 if iso is None else len(iso["f"]) // 3},
    }


# ------------------------------------------------------------------------------------------------ page
def _meta(results: dict) -> dict:
    from .report import _flow
    unit = results.get("flow_unit") or "cfm"
    q = results.get("flow_total_m3s")
    dp = results.get("dp_installed_Pa")
    return {
        "title": f"{results.get('part_name') or results.get('part', 'part')}: {results.get('condition', '')}",
        "mesh_level": results.get("mesh_level"), "status": results.get("status"),
        "status_detail": results.get("status_detail"),
        "flow": None if q is None else _flow(q, unit),
        "dp_Pa": dp, "dp_inH2O": results.get("dp_installed_inH2O"), "K": results.get("K_installed"),
        "flags": results.get("quality_flags") or [],
    }


def build_html(data: dict, meta: dict) -> str:
    """The page, with `data` (from extract) and `meta` (title and headline numbers) embedded as JSON."""
    payload = json.dumps({"meta": meta, **data}, separators=(",", ":"), allow_nan=False)
    payload = payload.replace("</", "<\\/")            # cannot close the <script> element early
    return (_PAGE.replace("@@TITLE@@", html.escape(meta.get("title") or "Flow viewer"))
            .replace("@@THREE@@", THREE_URL).replace("@@DATA@@", payload))


def read_embedded(page: str) -> dict:
    """The JSON embedded in a viewer page (for tests and tooling)."""
    a = page.index('<script id="flow-data" type="application/json">') + len('<script id="flow-data" type="application/json">')
    b = page.index("</script>", a)
    return json.loads(page[a:b].replace("<\\/", "</"))


def write_viewer(run_dir: str | Path, *, geo: GeometryReport | None = None, results: dict | None = None,
                 case_dir: str | Path | None = None, out: str | Path | None = None, **kw) -> Path:
    """Write run_dir/viewer.html for a finished run. Needs the case's last time step (retain 'last' or 'all')."""
    run_dir = Path(run_dir)
    if results is None:
        f = run_dir / "results.json"
        if not f.exists():
            raise ViewerError(f"no results.json in {run_dir}")
        results = json.loads(f.read_text())
    if results.get("dp_installed_Pa") is None:
        raise ViewerError(f"run {run_dir} has no result ({results.get('status')}); nothing to show")
    case_dir = Path(case_dir or results.get("case_dir") or run_dir / "case")
    if not (case_dir / "constant" / "polyMesh").exists() and not any(case_dir.glob("processor*")):
        raise ViewerError(f"the case at {case_dir} has no mesh: it was pruned (retain='none') or moved. "
                          "Re-run with retain 'last' to get a viewer.")
    if geo is None:
        gdir = run_dir.parent.parent / "geometry"
        if not (gdir / "geometry_report.json").exists():
            raise ViewerError(f"no geometry for this run in {gdir}")
        geo = GeometryReport.load(gdir)
    data = extract(case_dir, geo, results, **kw)
    if not data["lines"]:
        raise ViewerError("no streamlines could be traced (is the velocity field empty?)")
    out = Path(out) if out else run_dir / "viewer.html"
    out.write_text(build_html(data, _meta(results)))
    return out


_PAGE = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>@@TITLE@@</title>
<!-- flowbench 3D flow viewer. The flow data is embedded below; three.js r128 is loaded from cdnjs (needs network). -->
<style>
:root { --bg:#f1efe9; --panel:rgba(255,255,255,.93); --fg:#1d2126; --muted:#5d6670; --line:#d6d1c6; --accent:#b23a1d;
  --scene:#ecebe6; --wall:#8a919a; --iso:#d84a2a; --mono:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
  --body:system-ui,-apple-system,"Segoe UI",Roboto,sans-serif; }
@media (prefers-color-scheme: dark) { :root { --bg:#121519; --panel:rgba(24,28,33,.93); --fg:#e8e4dc; --muted:#a2a8b0;
  --line:#343b44; --accent:#e4674a; --scene:#15191e; --wall:#aab2bc; --iso:#ff6a45; color-scheme:dark; } }
html,body { height:100%; } body { margin:0; background:var(--bg); color:var(--fg); font:14px var(--body); overflow:hidden; }
#view { position:fixed; inset:0; width:100%; height:100%; display:block; touch-action:none; cursor:grab; } #view:active { cursor:grabbing; }
.panel { position:fixed; top:12px; left:16px; width:min(310px,calc(100vw - 32px)); background:var(--panel); border:1px solid var(--line);
  border-radius:8px; padding:14px 16px; display:grid; gap:10px; max-height:calc(100vh - 24px); overflow-y:auto; box-sizing:border-box; }
h1 { font-size:1.05rem; margin:0; font-weight:600; } .sub { color:var(--muted); font-size:12.5px; margin:-4px 0 0; }
.head { font-family:var(--mono); font-size:13px; } .warn { color:var(--accent); font-size:12.5px; }
.row { display:flex; align-items:center; justify-content:space-between; gap:10px; }
label.t { display:flex; align-items:center; gap:8px; cursor:pointer; }
input[type=range] { width:110px; accent-color:var(--accent); } input[type=checkbox] { accent-color:var(--accent); }
button { font:inherit; font-size:12.5px; background:transparent; color:var(--fg); border:1px solid var(--line); border-radius:6px; padding:5px 9px; cursor:pointer; }
button:hover { border-color:var(--accent); }
.views { display:flex; flex-wrap:wrap; gap:6px; }
.bar { height:10px; border-radius:3px; background:linear-gradient(90deg,#440154,#414487,#2a788e,#22a884,#7ad151,#fde725); }
.ticks { display:flex; justify-content:space-between; font-family:var(--mono); font-size:11.5px; color:var(--muted); }
.hint { color:var(--muted); font-size:12px; line-height:1.4; } .sw { display:inline-block; width:10px; height:10px; border-radius:2px; margin-right:4px; }
.kv { display:grid; grid-template-columns:auto auto auto auto; gap:2px 10px; font-size:12px; font-family:var(--mono); }
.lbl { position:fixed; transform:translate(-50%,-50%); font:600 12px var(--body); padding:2px 6px; border-radius:4px; color:#fff;
  pointer-events:none; white-space:nowrap; }
#status { position:fixed; bottom:12px; right:16px; font-family:var(--mono); font-size:12px; color:var(--muted); }
details summary { cursor:pointer; font-weight:500; }
</style>
</head>
<body>
<canvas id="view"></canvas>
<div id="labels"></div>
<div class="panel">
  <h1 id="title"></h1>
  <div class="head" id="headline"></div>
  <div class="warn" id="warn"></div>
  <p class="sub">Steady RANS solution. Drag to rotate, scroll or pinch to zoom, right-drag or shift-drag to pan.</p>
  <div><div class="bar"></div><div class="ticks"><span>0</span><span id="umid"></span><span id="umax"></span></div>
    <div class="hint">Streamline and arrow colour: speed in m/s</div></div>
  <div class="row"><label class="t"><input type="checkbox" id="cbArrows" checked> Moving arrows</label><label class="t">speed <input type="range" id="spd" min="0.2" max="3" step="0.1" value="1"></label></div>
  <div class="row"><label class="t"><input type="checkbox" id="cbLines" checked> Streamlines</label><label class="t">count <input type="range" id="cnt" min="10" max="300" step="10" value="150"></label></div>
  <div class="row"><label class="t"><input type="checkbox" id="cbWall" checked> Wall</label><label class="t">opacity <input type="range" id="opa" min="0" max="1" step="0.05" value="0.28"></label></div>
  <div class="row"><label class="t"><input type="checkbox" id="cbIso" checked> <span class="sw" style="background:var(--iso)"></span><span>Slow region (|U| &lt; <span id="isolvl"></span> m/s)</span></label></div>
  <div class="row"><label class="t"><input type="checkbox" id="cbLabels" checked> Port labels</label></div>
  <div class="views" id="views"><button id="vHome">Reset view</button></div>
  <details><summary>What you are looking at</summary>
    <p class="hint">Streamlines start evenly spread over every port the flow enters by (more lines through the ports that carry more flow) and are coloured by local speed. The faint tubes are the straight pipe added at each port for the simulation, cut short here. The translucent red surface encloses air moving slower than <span id="frac"></span> % of the mean outlet speed inside the part (the thin layer of slow air hugging every wall is left out): what remains is where the flow slows down, stalls or separates, and that is usually where the loss comes from. Arrows travel at the local speed (slowed down), so they dawdle in slow regions and race through fast ones.</p>
    <div class="kv" id="kv"></div>
  </details>
</div>
<div id="status">loading…</div>
<script id="flow-data" type="application/json">@@DATA@@</script>
<script src="@@THREE@@"></script>
<script>
(function () {
  const ui = id => document.getElementById(id);
  const D = JSON.parse(ui('flow-data').textContent.replace(/<\\\//g, '</'));
  const M = D.meta;
  ui('title').textContent = M.title + (M.mesh_level ? `, ${M.mesh_level} mesh` : '');
  const f1 = (x, d) => (x === null || x === undefined) ? '–' : Number(x).toFixed(d);
  ui('headline').textContent = `${M.flow || ''}  installed loss ${f1(M.dp_Pa, 1)} Pa (${f1(M.dp_inH2O, 3)} inH2O)  K ${f1(M.K, 3)}`;
  if (M.status && M.status !== 'ok') ui('warn').textContent = `Status ${M.status}: ${M.status_detail || ''}`;
  else if (M.flags && M.flags.length) ui('warn').textContent = 'Flags: ' + M.flags.join(', ');
  ui('frac').textContent = Math.round(D.slow_fraction * 100);
  const ROLE = { inlet: '#2f6fb3', outlet: '#b23a1d', closed: '#7a7f86' };
  ui('kv').innerHTML = '<span>port</span><span>role</span><span>Dh mm</span><span>m/s</span>' + D.ports.map(p =>
    `<span style="color:${ROLE[p.role] || ROLE.closed}">${p.name}</span><span>${p.bc === 'closed' ? 'closed' : p.role}</span><span>${p.dh}</span><span>${p.velocity == null ? '–' : p.velocity.toFixed(1)}</span>`).join('');
  if (typeof THREE === 'undefined') { ui('status').textContent = 'Could not load three.js from cdnjs: the 3D view needs a network connection.'; return; }

  const canvas = ui('view');
  const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
  renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
  const scene = new THREE.Scene();
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  scene.background = new THREE.Color(css('--scene'));
  scene.add(new THREE.HemisphereLight(0xffffff, 0x667788, 0.9));
  const dl = new THREE.DirectionalLight(0xffffff, 0.6); dl.position.set(1, 2, 1.5); scene.add(dl);
  const G = new THREE.Group(); scene.add(G);

  function meshFrom(d, mat) {
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.Float32BufferAttribute(d.v, 3)); g.setIndex(d.f); g.computeVertexNormals();
    return new THREE.Mesh(g, mat);
  }
  const wallMat = new THREE.MeshPhongMaterial({ color: css('--wall'), transparent: true, opacity: 0.28, side: THREE.DoubleSide, depthWrite: false, shininess: 30 });
  const wallMesh = meshFrom(D.wall, wallMat); G.add(wallMesh);
  const extMesh = D.ext.f.length ? meshFrom(D.ext, new THREE.MeshPhongMaterial({ color: css('--wall'), transparent: true, opacity: 0.1, side: THREE.DoubleSide, depthWrite: false })) : null;
  if (extMesh) G.add(extMesh);
  let isoMesh = null;
  if (D.iso) { isoMesh = meshFrom(D.iso, new THREE.MeshPhongMaterial({ color: css('--iso'), transparent: true, opacity: 0.55, side: THREE.DoubleSide, depthWrite: false })); G.add(isoMesh); ui('isolvl').textContent = D.iso.level.toFixed(1); }
  else { ui('cbIso').disabled = true; ui('isolvl').textContent = (D.slow_fraction * D.uref).toFixed(1) + ', none found'; }

  // port outlines and labels
  const labels = [];
  D.ports.forEach(p => {
    const col = ROLE[p.bc === 'closed' ? 'closed' : p.role] || ROLE.closed;
    if (p.loop.length >= 9) {
      const pts = []; for (let i = 0; i < p.loop.length; i += 3) pts.push(new THREE.Vector3(p.loop[i], p.loop[i + 1], p.loop[i + 2]));
      pts.push(pts[0].clone());
      G.add(new THREE.Line(new THREE.BufferGeometry().setFromPoints(pts), new THREE.LineBasicMaterial({ color: col })));
    }
    const el = document.createElement('div'); el.className = 'lbl'; el.style.background = col;
    el.textContent = p.name + (p.bc === 'closed' ? ' (closed)' : ''); ui('labels').appendChild(el);
    labels.push({ el, pos: new THREE.Vector3(...p.c).addScaledVector(new THREE.Vector3(...p.n), 0.35 * p.dh) });
  });

  const VIR = [[68,1,84],[72,40,120],[62,74,137],[49,104,142],[38,130,142],[31,158,137],[53,183,121],[109,205,89],[180,222,44],[253,231,37]];
  function viridis(t) { t = Math.max(0, Math.min(1, t)) * (VIR.length - 1); const i = Math.floor(t), f = t - i, a = VIR[i], b = VIR[Math.min(i + 1, VIR.length - 1)]; return [(a[0] + (b[0] - a[0]) * f) / 255, (a[1] + (b[1] - a[1]) * f) / 255, (a[2] + (b[2] - a[2]) * f) / 255]; }
  const umax = D.umax;
  ui('umax').textContent = umax.toFixed(0); ui('umid').textContent = (umax / 2).toFixed(0);

  const lines = D.lines.map(flat => { const n = flat.length / 4, p = new Float32Array(n * 3), s = new Float32Array(n), cum = new Float32Array(n);
    for (let i = 0; i < n; i++) { p[3 * i] = flat[4 * i]; p[3 * i + 1] = flat[4 * i + 1]; p[3 * i + 2] = flat[4 * i + 2]; s[i] = flat[4 * i + 3];
      if (i) cum[i] = cum[i - 1] + Math.hypot(p[3 * i] - p[3 * i - 3], p[3 * i + 1] - p[3 * i - 2], p[3 * i + 2] - p[3 * i - 1]); }
    return { p, s, cum, n, len: Math.max(cum[n - 1], 1e-6) }; });
  ui('cnt').max = Math.max(10, lines.length); ui('cnt').value = Math.min(150, lines.length);
  let lineObj = null, arrows = null, shown = 0;
  const cone = new THREE.ConeGeometry(D.dh_min_mm * 0.035, D.dh_min_mm * 0.12, 10); cone.rotateX(Math.PI / 2);
  const perLine = 3; let state = null;
  function build(count) {
    shown = Math.min(count, lines.length);
    if (lineObj) { G.remove(lineObj); lineObj.geometry.dispose(); }
    let segs = 0; for (let i = 0; i < shown; i++) segs += lines[i].n - 1;
    const pos = new Float32Array(segs * 6), col = new Float32Array(segs * 6); let k = 0;
    for (let li = 0; li < shown; li++) { const l = lines[li]; for (let i = 0; i < l.n - 1; i++) for (const j of [i, i + 1]) {
      pos[k] = l.p[3 * j]; pos[k + 1] = l.p[3 * j + 1]; pos[k + 2] = l.p[3 * j + 2]; const c = viridis(l.s[j] / umax); col[k] = c[0]; col[k + 1] = c[1]; col[k + 2] = c[2]; k += 3; } }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.BufferAttribute(col, 3));
    lineObj = new THREE.LineSegments(g, new THREE.LineBasicMaterial({ vertexColors: true, transparent: true, opacity: 0.85 }));
    lineObj.visible = ui('cbLines').checked; G.add(lineObj);
    if (arrows) { G.remove(arrows); arrows.dispose(); }
    arrows = new THREE.InstancedMesh(cone, new THREE.MeshPhongMaterial({ shininess: 60 }), Math.max(1, shown * perLine));
    arrows.visible = ui('cbArrows').checked; state = new Float32Array(shown * perLine).map(() => Math.random()); G.add(arrows); step(0);
  }
  const tmp = new THREE.Object3D(), colr = new THREE.Color(), P = new THREE.Vector3(), Q = new THREE.Vector3();
  function sample(l, s, out) { let i = 0, j = l.n - 1; while (j - i > 1) { const m = (i + j) >> 1; if (l.cum[m] <= s) i = m; else j = m; }
    const f = (s - l.cum[i]) / Math.max(1e-6, l.cum[j] - l.cum[i]);
    out.set(l.p[3 * i] + (l.p[3 * j] - l.p[3 * i]) * f, l.p[3 * i + 1] + (l.p[3 * j + 1] - l.p[3 * i + 1]) * f, l.p[3 * i + 2] + (l.p[3 * j + 2] - l.p[3 * i + 2]) * f);
    return l.s[i] + (l.s[j] - l.s[i]) * f; }
  function step(dt) {
    const k = 1000 * 0.012 * +ui('spd').value;   // m/s -> mm/s on screen (slow motion)
    for (let i = 0; i < shown * perLine; i++) { const l = lines[Math.floor(i / perLine)]; let s = state[i] * l.len;
      const u = sample(l, s, P); s += u * k * dt; if (s >= l.len) s -= l.len; state[i] = s / l.len;
      sample(l, Math.min(l.len, s + 1), Q); tmp.position.copy(P); tmp.lookAt(Q); tmp.updateMatrix(); arrows.setMatrixAt(i, tmp.matrix);
      const c = viridis(u / umax); arrows.setColorAt(i, colr.setRGB(c[0], c[1], c[2])); }
    arrows.instanceMatrix.needsUpdate = true; if (arrows.instanceColor) arrows.instanceColor.needsUpdate = true;
  }
  if (matchMedia('(prefers-reduced-motion: reduce)').matches) ui('cbArrows').checked = false;
  build(+ui('cnt').value);

  // orbit camera, y up (the data is already turned so the default view matches overview.png)
  const camera = new THREE.PerspectiveCamera(40, 1, 0.5, 1e5);
  wallMesh.geometry.computeBoundingBox(); const bb = wallMesh.geometry.boundingBox;
  const size = bb.getSize(new THREE.Vector3()).length(), center = bb.getCenter(new THREE.Vector3());
  const target = center.clone(); let dist = size * 1.5, theta = 0.35, phi = 1.25;
  function updateCamera() { phi = Math.max(0.03, Math.min(Math.PI - 0.03, phi));
    camera.position.set(target.x + dist * Math.sin(phi) * Math.sin(theta), target.y + dist * Math.cos(phi), target.z + dist * Math.sin(phi) * Math.cos(theta));
    camera.up.set(0, 1, 0); camera.lookAt(target); }
  function go(t, d, th, ph) { target.copy(t); dist = d; theta = th; phi = ph; updateCamera(); }
  ui('vHome').onclick = () => go(center, size * 1.5, 0.35, 1.25);
  D.ports.filter(p => p.bc !== 'closed').forEach(p => { const b = document.createElement('button'); b.textContent = 'Into ' + p.name;
    b.onclick = () => { const n = new THREE.Vector3(...p.n).normalize(); go(new THREE.Vector3(...p.c), Math.max(size * 0.9, p.dh * 4), Math.atan2(n.x, n.z), Math.acos(Math.max(-1, Math.min(1, n.y)))); };
    ui('views').appendChild(b); });
  let drag = null, pinch = null;
  canvas.addEventListener('pointerdown', e => { drag = { x: e.clientX, y: e.clientY, pan: e.button === 2 || e.shiftKey }; canvas.setPointerCapture(e.pointerId); });
  canvas.addEventListener('pointermove', e => { if (!drag || pinch) return; const dx = e.clientX - drag.x, dy = e.clientY - drag.y; drag.x = e.clientX; drag.y = e.clientY;
    if (drag.pan) { const r = new THREE.Vector3().setFromMatrixColumn(camera.matrix, 0), u = new THREE.Vector3().setFromMatrixColumn(camera.matrix, 1), k = dist * 0.0015;
      target.addScaledVector(r, -dx * k).addScaledVector(u, dy * k); } else { theta -= dx * 0.006; phi -= dy * 0.006; }
    updateCamera(); });
  canvas.addEventListener('pointerup', () => { drag = null; }); canvas.addEventListener('pointercancel', () => { drag = null; });
  canvas.addEventListener('contextmenu', e => e.preventDefault());
  canvas.addEventListener('wheel', e => { e.preventDefault(); dist = Math.max(size * 0.05, Math.min(size * 20, dist * Math.exp(e.deltaY * 0.0012))); updateCamera(); }, { passive: false });
  canvas.addEventListener('touchstart', e => { if (e.touches.length === 2) pinch = Math.hypot(e.touches[0].clientX - e.touches[1].clientX, e.touches[0].clientY - e.touches[1].clientY); }, { passive: true });
  canvas.addEventListener('touchmove', e => { if (e.touches.length === 2 && pinch) { const d = Math.hypot(e.touches[0].clientX - e.touches[1].clientX, e.touches[0].clientY - e.touches[1].clientY); dist *= pinch / d; pinch = d; updateCamera(); } }, { passive: true });
  canvas.addEventListener('touchend', () => { pinch = null; });
  function resize() { renderer.setSize(innerWidth, innerHeight, false); camera.aspect = innerWidth / innerHeight; camera.updateProjectionMatrix(); }
  addEventListener('resize', resize); resize(); updateCamera();

  ui('cbArrows').onchange = e => arrows.visible = e.target.checked;
  ui('cbLines').onchange = e => lineObj.visible = e.target.checked;
  ui('cbWall').onchange = e => { wallMesh.visible = e.target.checked; if (extMesh) extMesh.visible = e.target.checked; };
  ui('opa').oninput = e => wallMat.opacity = +e.target.value;
  ui('cbIso').onchange = e => { if (isoMesh) isoMesh.visible = e.target.checked; };
  ui('cbLabels').onchange = e => labels.forEach(l => l.el.style.display = e.target.checked ? '' : 'none');
  ui('cnt').oninput = e => build(+e.target.value);
  ui('status').textContent = `${lines.length} streamlines · ${(D.wall.f.length / 3).toLocaleString()} wall triangles · mm`;

  const v = new THREE.Vector3(); let last = performance.now();
  (function loop(now) { const dt = Math.min(0.05, (now - last) / 1000); last = now;
    if (arrows && arrows.visible) step(dt);
    renderer.render(scene, camera);
    if (ui('cbLabels').checked) labels.forEach(l => { v.copy(l.pos).project(camera); const vis = v.z < 1;
      l.el.style.display = vis ? '' : 'none'; l.el.style.left = ((v.x + 1) / 2 * innerWidth) + 'px'; l.el.style.top = ((1 - v.y) / 2 * innerHeight) + 'px'; });
    requestAnimationFrame(loop); })(last);
})();
</script>
</body>
</html>
"""
