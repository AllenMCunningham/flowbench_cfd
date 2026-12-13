"""Velocity images of a finished run, drawn with VTK (read + cut) and matplotlib (no OpenGL, no ParaView, so it
works headless and in Docker).

* overview.png: speed on the plane through the part that shows the most of it (the plane of least spread of the
  wetted surface: the bend plane of an elbow, the plane of the runners of a header), with the walls outlined.
* ports.png: speed on each open port's cross-section, seen from outside the part, with in-plane velocity arrows.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from .config import Condition
from .geometry import GeometryReport


def _read_internal(case_dir: Path, point_data: bool = False):
    """The internal mesh at the latest time with cell U (and point U too when point_data, for streamlines)."""
    from vtkmodules.vtkIOGeometry import vtkOpenFOAMReader
    foam = case_dir / "case.foam"; foam.touch()
    r = vtkOpenFOAMReader()
    r.SetFileName(str(foam))
    r.SetCreateCellToPoint(1 if point_data else 0)
    r.UpdateInformation()
    r.DisableAllPatchArrays()
    r.SetPatchArrayStatus("internalMesh", 1)
    r.DisableAllCellArrays()
    r.SetCellArrayStatus("U", 1)
    times = r.GetTimeValues()
    if times is not None and times.GetNumberOfTuples():
        r.SetTimeValue(times.GetValue(times.GetNumberOfTuples() - 1))
    r.Update()
    mb = r.GetOutput()
    it = mb.NewIterator(); it.InitTraversal()
    while not it.IsDoneWithTraversal():
        ds = it.GetCurrentDataObject()
        if ds is not None and ds.GetNumberOfCells() > 0:
            return ds
        it.GoToNextItem()
    raise RuntimeError("no internal mesh in the case (was the case pruned with retain='none'?)")


def _cut(ds, origin, normal):
    """Polygons of the cut and their cell velocity (N x 3)."""
    from vtkmodules.util.numpy_support import vtk_to_numpy
    from vtkmodules.vtkCommonDataModel import vtkPlane
    from vtkmodules.vtkFiltersCore import vtkCutter
    pl = vtkPlane(); pl.SetOrigin(*origin); pl.SetNormal(*normal)
    c = vtkCutter(); c.SetInputData(ds); c.SetCutFunction(pl); c.GenerateTrianglesOff(); c.Update()
    out = c.GetOutput()
    if out.GetNumberOfCells() == 0:
        return [], np.zeros((0, 3))
    pts = vtk_to_numpy(out.GetPoints().GetData())
    U = vtk_to_numpy(out.GetCellData().GetArray("U"))
    polys = []
    ids = out.GetPolys()
    from vtkmodules.vtkCommonCore import vtkIdList
    idl = vtkIdList(); ids.InitTraversal()
    while ids.GetNextCell(idl):
        polys.append(pts[[idl.GetId(i) for i in range(idl.GetNumberOfIds())]])
    return polys, U[: len(polys)]


def _basis(normal, up=None):
    n = np.asarray(normal, float); n /= np.linalg.norm(n)
    u = np.asarray(up if up is not None else ([0, 0, 1.0] if abs(n[2]) < 0.9 else [1.0, 0, 0]), float)
    u = u - n * (u @ n); u /= np.linalg.norm(u)
    return np.cross(u, n), u, n          # x (right), y (up), n


def _outline(geo: GeometryReport, names: list[str], origin, normal):
    import trimesh
    segs = []
    for name in names:
        f = geo.files.get(name)
        if not f:
            continue
        m = trimesh.load(f, force="mesh")
        # nudge off the plane: a plane exactly through mesh vertices can return no section
        s = m.section(plane_origin=np.asarray(origin) + 1e-6 * np.asarray(normal), plane_normal=normal)
        if s is not None:
            for e in s.discrete:
                segs.append(e)
    return segs


def render_run(case_dir: str | Path, out_dir: str | Path, geo: GeometryReport, cond: Condition, title: str = "") -> dict:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    case_dir = Path(case_dir); out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    ds = _read_internal(case_dir)
    surfaces = ["wall"] + [f"{n}_ext" if s["type"] != "closed" else f"{n}_plug" for n, s in cond.states.items()]
    open_ports = [n for n, s in cond.states.items() if s["type"] != "closed"]
    ports = {p["name"]: p for p in geo.ports}
    q_ref = max(cond.total_q / ports[n]["area"] for n in open_ports)
    vmax = 1.6 * q_ref
    images = {}

    # overview
    ov = geo.overview_plane
    ex, ey, n = _basis(ov["normal"], ov["up"])
    polys, U = _cut(ds, ov["origin"], n)
    o = np.array(ov["origin"])
    fig, ax = plt.subplots(figsize=(11, 8), dpi=130)
    if polys:
        P2 = [np.c_[(p - o) @ ex, (p - o) @ ey] * 1e3 for p in polys]
        pc = PolyCollection(P2, array=np.linalg.norm(U, axis=1), cmap="viridis", clim=(0, vmax), edgecolors="face", linewidths=0.2)
        ax.add_collection(pc)
        fig.colorbar(pc, ax=ax, label="speed |U| [m/s]", shrink=0.8)
    for s in _outline(geo, surfaces, o, n):
        ax.plot((s - o) @ ex * 1e3, (s - o) @ ey * 1e3, color="k", lw=0.8)
    for name in open_ports:
        c = (np.array(ports[name]["centroid"]) - o)
        ax.annotate(name, (c @ ex * 1e3, c @ ey * 1e3), fontsize=9, color="crimson", ha="center")
    ax.set_aspect("equal"); ax.autoscale_view()
    ax.set_xlabel("mm"); ax.set_ylabel("mm")
    ax.set_title(f"{title}\nspeed on the plane through the part (extensions included)", fontsize=11)
    fig.tight_layout(); f = out_dir / "overview.png"; fig.savefig(f); plt.close(fig)
    images["overview"] = str(f)

    # port sections
    k = len(open_ports); cols = min(k, 3); rows = int(np.ceil(k / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(5 * cols, 4.6 * rows), dpi=120, squeeze=False)
    pc = None
    for ax, name in zip(axes.flat, open_ports):
        p = ports[name]
        nrm = np.array(p["normal"]); c = np.array(p["centroid"]) - 0.02 * p["hydraulic_diameter"] * nrm
        ex, ey, nn = _basis(nrm)
        polys, U = _cut(ds, c, nn)
        if polys:
            # keep only the polygons of this port's own passage (the plane may cut other parts of the domain)
            cen = np.array([q.mean(axis=0) for q in polys])
            keep = np.linalg.norm(cen - c, axis=1) < 0.75 * max(p["extents"])
            polys = [q for q, kp in zip(polys, keep) if kp]; U = U[keep]
            P2 = [np.c_[(q - c) @ ex, (q - c) @ ey] * 1e3 for q in polys]
            pc = PolyCollection(P2, array=np.linalg.norm(U, axis=1), cmap="viridis", clim=(0, vmax), edgecolors="face", linewidths=0.2)
            ax.add_collection(pc)
            cc = np.array([q.mean(axis=0) for q in P2])
            sel = np.linspace(0, len(cc) - 1, min(len(cc), 250)).astype(int)
            ax.quiver(cc[sel, 0], cc[sel, 1], (U[sel] @ ex), (U[sel] @ ey), color="w", width=0.003, scale=8 * q_ref)
        bc = cond.states[name]["type"]
        ax.set_title(f"{name} ({'flow in' if bc == 'flow' else 'outlet'})", fontsize=10)
        ax.set_aspect("equal"); ax.autoscale_view(); ax.set_xticks([]); ax.set_yticks([])
    for ax in list(axes.flat)[k:]:
        ax.axis("off")
    if pc is not None:
        fig.colorbar(pc, ax=axes.ravel().tolist(), label="speed |U| [m/s]", shrink=0.8)
    fig.suptitle(f"{title}\nport cross-sections, seen from outside; arrows = swirl / secondary flow", fontsize=11)
    f = out_dir / "ports.png"; fig.savefig(f); plt.close(fig)
    images["ports"] = str(f)
    return images
