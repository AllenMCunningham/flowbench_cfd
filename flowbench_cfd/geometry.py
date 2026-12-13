"""Geometry: STL -> ports and the fluid-domain surfaces snappyHexMesh needs.

Two kinds of input STL are accepted (part config `[geometry] input`):

* "solid" (default): the part itself, with walls, as exported from CAD (a tube, a header, a manifold). The
  internal (wetted) surface is found by flood-filling smooth triangles from a face that rays show to be
  enclosed. Sharp internal edges (a runner welded into a collector without a fillet) stop that fill; the
  neighbouring piece is merged when it is enclosed as well, while the flat end faces of the part (flange
  faces), which face outwards, are not. The open boundary loops of the internal surface are the ports.
* "fluid": the fluid volume itself (the "core" or "negative" of the part: a closed solid whose flat end
  faces are the ports). More robust for complicated manifolds. Ports are the flat faces named in the part
  config, or, when none are named, every flat face that caps the volume (nothing of the volume lies beyond it).

Then, for every port, a straight extension is extruded along its outward normal (inlets 3 Dh, outlets 10 Dh,
so the flow is developed and the outlet pressure condition sits far from the part) with a cap at the far end,
and a flat "plug" in the port plane is written for runs where that port is closed. The original wetted
surface is never modified.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

import networkx as nx
import numpy as np
import trimesh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from shapely.geometry import Point, Polygon

from .units import length_scale, length_unit

RESERVED_NAMES = {"wall", "background", "core", "partBox", "default", "internal"}
DEFAULT_EXTENSION_DH = {"inlet": 3.0, "outlet": 10.0, "closed": 0.0}
ENCLOSED_MIN = 0.6           # a sharp-edged neighbour of the wetted surface is merged if this enclosed (fraction of rays)
SEED_SAMPLES = 600
FLAT_ANGLE_DEG = 1.0         # fluid input: neighbouring triangles within this angle form one flat face
MAX_VOXELS = 6e6             # cap on the voxel grid used for the core surface and the interior point


class GeometryError(RuntimeError):
    """The STL cannot be turned into a fluid domain as configured. The message says what to change."""


# ----------------------------------------------------------------------------------------------------------
@dataclass
class Port:
    index: int                   # detection order (stable for a given STL and settings)
    centroid: list[float]        # m
    normal: list[float]          # unit, pointing OUT of the fluid
    area: float                  # m^2
    perimeter: float             # m
    hydraulic_diameter: float    # m, 4A/P
    circularity: float           # 4 pi A / P^2 (1 = circle)
    extents: list[float]         # in-plane bounding box (m)
    n_points: int
    name: str = ""
    role: str = ""               # inlet | outlet | closed
    extension_length: float = 0.0
    loop: np.ndarray = field(repr=False, default=None)   # ordered 3D boundary points (m)

    def public(self) -> dict:
        d = asdict(self); d.pop("loop"); return d


@dataclass
class Detection:
    """What detect_ports() found: the wetted surface (open at the ports), the ports, and diagnostics."""
    bore: trimesh.Trimesh
    ports: list[Port]
    part: trimesh.Trimesh        # the body the bore belongs to (solid input) or the fluid volume (fluid input)
    scale: float
    info: dict
    candidates: list[dict] = field(default_factory=list)   # fluid input: every flat face considered


# ----------------------------------------------------------------------------------------------------------
# helpers
def load_scaled(stl_path: str | Path, units: str) -> trimesh.Trimesh:
    m = trimesh.load(str(stl_path), force="mesh")
    if not isinstance(m, trimesh.Trimesh) or len(m.faces) == 0:
        raise GeometryError(f"{stl_path}: no triangles could be read")
    m.merge_vertices()
    m.apply_scale(length_scale(units))
    return m


def guess_units(extent_raw: float, plausible_mm: tuple[float, float] = (15.0, 3000.0)) -> list[str]:
    """Length units under which the largest bounding-box extent is a plausible part size."""
    return [u for u in ("mm", "in", "cm", "m") if plausible_mm[0] <= extent_raw * length_scale(u) * 1e3 <= plausible_mm[1]]


def _ordered_loops(mesh: trimesh.Trimesh) -> list[np.ndarray]:
    """Ordered vertex-index cycles for each open boundary loop of an open mesh."""
    e = mesh.edges_sorted
    uq, cnt = np.unique(e, axis=0, return_counts=True)
    be = uq[cnt == 1]
    if len(be) == 0:
        return []
    g = nx.Graph(); g.add_edges_from(be.tolist())
    loops = []
    for comp in nx.connected_components(g):
        sub = g.subgraph(comp)
        if any(d != 2 for _, d in sub.degree()):
            raise GeometryError("An opening's boundary is not a simple loop (non-manifold STL near a port). "
                                "Re-export the STL from CAD, or repair it (e.g. in Blender/MeshLab).")
        start = next(iter(comp)); order = [start]; prev = None; cur = start
        while True:
            nxt = [n for n in sub.neighbors(cur) if n != prev][0]
            if nxt == start:
                break
            order.append(nxt); prev, cur = cur, nxt
        loops.append(np.array(order))
    return loops


def _segments(mesh: trimesh.Trimesh, angle_deg: float) -> np.ndarray:
    """Label of every face: connected regions whose neighbouring faces meet at less than angle_deg."""
    adj = mesh.face_adjacency; ang = mesh.face_adjacency_angles
    keep = adj[ang < np.radians(angle_deg)]
    n = len(mesh.faces)
    g = coo_matrix((np.ones(len(keep)), (keep[:, 0], keep[:, 1])), shape=(n, n))
    _, labels = connected_components(g, directed=False)
    return labels


_DIRS = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)], float)
_DIRS /= np.linalg.norm(_DIRS, axis=1)[:, None]


def _enclosure(mesh: trimesh.Trimesh, faces: np.ndarray) -> np.ndarray:
    """Fraction of 26 ray directions from just off each face (on its normal side) that hit the mesh.
    Faces of an internal passage are enclosed (most rays hit); outward-facing faces are not."""
    eps = 0.002 * mesh.scale
    origins = mesh.triangles_center[faces] + mesh.face_normals[faces] * eps
    O = np.repeat(origins, len(_DIRS), axis=0); D = np.tile(_DIRS, (len(faces), 1))
    hit = mesh.ray.intersects_any(O, D).reshape(len(faces), len(_DIRS))
    return hit.mean(axis=1)


def _segment_enclosure(mesh, labels, seg, rng, n=16) -> float:
    faces = np.where(labels == seg)[0]
    if len(faces) > n:
        faces = rng.choice(faces, n, replace=False)
    return float(np.median(_enclosure(mesh, faces)))


def _port_from_loop(surf: trimesh.Trimesh, loop_idx: np.ndarray, index: int) -> Port:
    pts = surf.vertices[loop_idx]
    c = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - c)
    n = vt[2] / np.linalg.norm(vt[2])
    # outward = away from the wetted surface next to the loop
    near = np.isin(surf.faces, loop_idx).any(axis=1)
    inward = surf.triangles_center[near].mean(axis=0) - c
    if np.dot(inward, n) > 0:
        n = -n
    a, b = vt[0], vt[1]
    x = (pts - c) @ a; y = (pts - c) @ b
    poly = Polygon(np.c_[x, y])
    if not poly.is_valid:
        poly = poly.buffer(0)
    A, P = poly.area, poly.length
    cc = np.array(poly.centroid.coords[0]); c3 = c + cc[0] * a + cc[1] * b
    return Port(index=index, centroid=c3.tolist(), normal=n.tolist(), area=float(A), perimeter=float(P),
                hydraulic_diameter=float(4 * A / P), circularity=float(4 * np.pi * A / P**2),
                extents=[float(x.max() - x.min()), float(y.max() - y.min())], n_points=len(pts), loop=pts)


# ----------------------------------------------------------------------------------------------------------
# solid input
def _bore_from_solid(mesh: trimesh.Trimesh, *, flood_angle_deg: float, merge_sharp_edges: bool,
                     seed_point_m: np.ndarray | None, seed_samples: int) -> tuple[trimesh.Trimesh, trimesh.Trimesh, dict]:
    bodies = mesh.split(only_watertight=False)
    part = max(bodies, key=lambda b: b.area)
    info: dict = {"n_bodies": len(bodies)}
    labels = _segments(part, flood_angle_deg)
    seg_area = np.bincount(labels, weights=part.area_faces)
    rng = np.random.default_rng(0)
    if seed_point_m is not None:
        _, _, fid = trimesh.proximity.closest_point(part, [seed_point_m])
        seed = int(fid[0]); info["seed"] = "seed_point"
    else:
        cand = rng.choice(len(part.faces), size=min(seed_samples, len(part.faces)), replace=False)
        frac = _enclosure(part, cand)
        # among the most enclosed faces, take the one on the largest smooth region (a bolt hole is enclosed
        # too, but small)
        top = cand[frac >= frac.max() - 0.08]
        seed = int(top[np.argmax(seg_area[labels[top]])])
        info["seed"] = "ray cast"; info["seed_enclosure"] = float(frac.max())
    keep = {int(labels[seed])}
    merged = []
    if merge_sharp_edges:
        adj = part.face_adjacency
        la, lb = labels[adj[:, 0]], labels[adj[:, 1]]
        diff = la != lb
        nbrs: dict[int, set] = {}
        for a, b in zip(la[diff].tolist(), lb[diff].tolist()):
            nbrs.setdefault(a, set()).add(b); nbrs.setdefault(b, set()).add(a)
        queue = list(keep); seen = set(keep)
        while queue:
            s = queue.pop()
            for t in nbrs.get(s, ()):
                if t in seen:
                    continue
                seen.add(t)
                e = _segment_enclosure(part, labels, t, rng)
                if e >= ENCLOSED_MIN:
                    keep.add(t); queue.append(t); merged.append(round(e, 2))
    info["merged_sharp_edge_regions"] = len(merged)
    faces = np.where(np.isin(labels, list(keep)))[0]
    bore = part.submesh([faces], append=True)
    bore.merge_vertices()
    info["wetted_area_fraction"] = float(bore.area / part.area)
    return bore, part, info


# ----------------------------------------------------------------------------------------------------------
# fluid input
def flat_faces(fluid: trimesh.Trimesh) -> tuple[np.ndarray, list[dict]]:
    """Flat faces of a fluid-volume STL that could be ports: (face labels, candidate list sorted by area).
    `caps` = nothing of the volume lies beyond the face within 1.5 diameters of it (an end cap)."""
    labels = _segments(fluid, FLAT_ANGLE_DEG)
    total = fluid.area
    seg_area = np.bincount(labels, weights=fluid.area_faces)
    out = []
    V = fluid.vertices
    for s in np.where(seg_area > 2e-4 * total)[0]:
        f = np.where(labels == s)[0]
        sub = fluid.submesh([f], append=True); sub.merge_vertices()
        try:
            loops = _ordered_loops(sub)
        except GeometryError:
            continue
        if len(loops) != 1:
            continue                                   # a face with holes is not a port
        pts = sub.vertices[loops[0]]
        c = pts.mean(axis=0)
        _, sv, vt = np.linalg.svd(pts - c)
        n = vt[2] * np.sign(np.dot(vt[2], fluid.face_normals[f].mean(axis=0)))   # outward (STL normals)
        a, b = vt[0], vt[1]
        poly = Polygon(np.c_[(pts - c) @ a, (pts - c) @ b]).buffer(0)
        A, P = poly.area, poly.length
        if A <= 0 or 4 * np.pi * A / P**2 < 0.3:
            continue                                   # empty, or a long thin facet strip (not a port)
        cc = np.array(poly.centroid.coords[0]); c3 = c + cc[0] * a + cc[1] * b
        Dh = 4 * A / P
        d = V - c3
        along = d @ n
        lateral = np.linalg.norm(d - along[:, None] * n, axis=1)
        beyond = (along > 0.01 * Dh) & (lateral < 1.5 * Dh)
        out.append({"segment": int(s), "centroid": c3.tolist(), "normal": n.tolist(), "area": float(A),
                    "hydraulic_diameter": float(Dh), "circularity": float(4 * np.pi * A / P**2), "cap": not bool(beyond.any())})
    out.sort(key=lambda d: -d["area"])
    return labels, out


def _bore_from_fluid(fluid: trimesh.Trimesh, hints_m: list[np.ndarray] | None) -> tuple[trimesh.Trimesh, dict, list[dict]]:
    if not fluid.is_watertight:
        raise GeometryError("input = \"fluid\" needs a closed (watertight) fluid volume; this STL has open or "
                            "non-manifold edges. Repair it, or export the part's walls and use input = \"solid\".")
    labels, cands = flat_faces(fluid)
    if hints_m:
        chosen = []
        for h in hints_m:
            dist = [np.linalg.norm(np.array(c["centroid"]) - h) for c in cands]
            if not dist:
                raise GeometryError("no flat faces found on the fluid volume")
            k = int(np.argmin(dist))
            if dist[k] > max(cands[k]["hydraulic_diameter"], 1e-6):
                raise GeometryError(f"no flat face near {np.round(h, 4).tolist()} m (closest is {dist[k]*1e3:.1f} mm away); "
                                    "check the port's `near` point and the units")
            chosen.append(k)
        if len(set(chosen)) != len(chosen):
            raise GeometryError("two ports' `near` points select the same flat face")
    else:
        chosen = [i for i, c in enumerate(cands) if c["cap"]]
    if len(chosen) < 2:
        raise GeometryError(f"found {len(chosen)} port face(s) on the fluid volume; need at least 2. List the ports "
                            "with `near` points in the part config (see `flowbench ports`).")
    port_segs = {cands[k]["segment"] for k in chosen}
    faces = np.where(~np.isin(labels, list(port_segs)))[0]
    bore = fluid.submesh([faces], append=True); bore.merge_vertices()
    for k, c in enumerate(cands):
        c["selected"] = k in chosen
    return bore, {"n_bodies": len(fluid.split(only_watertight=False)), "flat_faces": len(cands)}, cands


# ----------------------------------------------------------------------------------------------------------
def detect_ports(stl_path: str | Path, units: str, *, input: str = "solid", flood_angle_deg: float = 30.0,
                 merge_sharp_edges: bool = True, seed_point: list[float] | None = None,
                 port_hints: list[list[float]] | None = None, seed_samples: int = SEED_SAMPLES) -> Detection:
    """Find the wetted surface and its openings (ports). seed_point and port_hints are in STL units."""
    scale = length_scale(units)
    mesh = load_scaled(stl_path, units)
    hints = [np.asarray(h, float) * scale for h in port_hints] if port_hints else None
    cands: list[dict] = []
    if input == "solid":
        bore, part, info = _bore_from_solid(mesh, flood_angle_deg=flood_angle_deg, merge_sharp_edges=merge_sharp_edges,
                                            seed_point_m=None if seed_point is None else np.asarray(seed_point) * scale,
                                            seed_samples=seed_samples)
    elif input == "fluid":
        part = mesh
        bore, info, cands = _bore_from_fluid(mesh, hints)
    else:
        raise GeometryError(f"[geometry] input must be \"solid\" or \"fluid\", got {input!r}")
    loops = _ordered_loops(bore)
    info.update(n_triangles=int(len(mesh.faces)), watertight=bool(mesh.is_watertight),
                bbox_min=mesh.bounds[0].tolist(), bbox_max=mesh.bounds[1].tolist(), wetted_triangles=int(len(bore.faces)))
    if len(loops) < 2:
        raise GeometryError(
            f"the wetted surface has {len(loops)} opening(s); a flow passage needs at least 2. "
            + ("The fill probably leaked onto the outside of the part through a smooth (filleted or chamfered) port "
               "edge, or the STL is not a closed solid. Try input = \"fluid\" with a fluid-volume STL, or a seed_point "
               "inside the passage." if input == "solid" else ""))
    ports = sorted((_port_from_loop(bore, l, 0) for l in loops), key=lambda p: (-p.area, p.centroid))
    for i, p in enumerate(ports):
        p.index = i
    return Detection(bore=bore, ports=ports, part=part, scale=scale, info=info, candidates=cands)


def assign_ports(det: Detection, specs: list[dict], units: str) -> list[Port]:
    """Give every detected opening its name and role from the part config's [[ports]] (matched by `near`,
    in STL units). Every opening must be named: an unnamed one would leave the domain open."""
    scale = length_scale(units)
    if len(specs) != len(det.ports):
        found = "; ".join(f"#{p.index} at {np.round(np.array(p.centroid) / scale, 1).tolist()} {units}, "
                          f"Dh {p.hydraulic_diameter / scale:.3g} {units}" for p in det.ports)
        raise GeometryError(f"the part config lists {len(specs)} port(s) but the STL has {len(det.ports)} opening(s): {found}. "
                            "Every opening needs a [[ports]] entry (use role = \"closed\" for one that is plugged).")
    used: dict[int, str] = {}
    out = []
    for s in specs:
        h = np.asarray(s["near"], float) * scale
        d = [np.linalg.norm(np.array(p.centroid) - h) for p in det.ports]
        k = int(np.argmin(d)); p = det.ports[k]
        if d[k] > max(p.hydraulic_diameter, 1e-6):
            raise GeometryError(f"port '{s['name']}': no opening near {s['near']} {units} (closest is "
                                f"{d[k] / scale:.3g} {units} away, at {np.round(np.array(p.centroid) / scale, 2).tolist()})")
        if k in used:
            raise GeometryError(f"ports '{used[k]}' and '{s['name']}' both match opening #{k}; move one `near` point")
        used[k] = s["name"]
        q = Port(**{**asdict(p), "loop": p.loop})
        q.name = s["name"]; q.role = s["role"]
        ext_dh = s.get("extension_dh", DEFAULT_EXTENSION_DH[q.role])
        q.extension_length = float(ext_dh) * q.hydraulic_diameter
        out.append(q)
    return out


# ----------------------------------------------------------------------------------------------------------
# surfaces for meshing
def _cap(loop: np.ndarray, normal: np.ndarray) -> trimesh.Trimesh:
    """Flat triangulated cap over a loop, normal along `normal`."""
    c = loop.mean(axis=0)
    _, _, vt = np.linalg.svd(loop - c)
    a, b = vt[0], vt[1]
    poly = Polygon(np.c_[(loop - c) @ a, (loop - c) @ b])
    if not poly.is_valid:
        poly = poly.buffer(0)
    v2, f2 = trimesh.creation.triangulate_polygon(poly, engine="earcut")
    cap = trimesh.Trimesh(c + v2[:, :1] * a + v2[:, 1:2] * b, f2, process=False)
    if np.dot(cap.face_normals.mean(axis=0), normal) < 0:
        cap.invert()
    return cap


def _extrude(loop: np.ndarray, normal: np.ndarray, length: float, seg_len: float):
    """Open prism (side wall) along `normal` and its far cap."""
    n = np.asarray(normal) / np.linalg.norm(normal)
    nseg = max(1, int(np.ceil(length / seg_len)))
    N = len(loop)
    V = np.vstack([loop + n * (length * k / nseg) for k in range(nseg + 1)])
    F = []
    for k in range(nseg):
        o0, o1 = k * N, (k + 1) * N
        for i in range(N):
            j = (i + 1) % N
            F.append([o0 + i, o0 + j, o1 + j]); F.append([o0 + i, o1 + j, o1 + i])
    side = trimesh.Trimesh(V, np.array(F), process=False)
    c = loop.mean(axis=0)
    mid = side.triangles_center
    radial = mid - (c + n * ((mid - c) @ n)[:, None])
    if (np.einsum("ij,ij->i", side.face_normals, radial) < 0).mean() > 0.5:
        side.invert()
    return side, _cap(loop + n * length, n)


def sample_disc(port: dict | Port, offset: float, spacing: float) -> trimesh.Trimesh:
    """Finely triangulated copy of a port's cross-section, moved `offset` into the part: the surface the
    solver samples pressure and velocity on (triangles smaller than the cells so every cell is seen)."""
    import shapely
    from scipy.spatial import Delaunay
    loop = np.asarray(port["loop"] if isinstance(port, dict) else port.loop)
    n = np.asarray(port["normal"] if isinstance(port, dict) else port.normal)
    c = loop.mean(axis=0)
    _, _, vt = np.linalg.svd(loop - c)
    a, b = vt[0], vt[1]
    xy = np.c_[(loop - c) @ a, (loop - c) @ b]
    poly = Polygon(xy).buffer(0)
    lo, hi = xy.min(axis=0), xy.max(axis=0)
    gx = np.arange(lo[0] + spacing / 2, hi[0], spacing); gy = np.arange(lo[1] + spacing / 2, hi[1], spacing)
    G = np.array(np.meshgrid(gx, gy)).reshape(2, -1).T
    inner = poly.buffer(-0.3 * spacing)
    G = G[shapely.contains_xy(inner, G[:, 0], G[:, 1])] if len(G) else G
    # boundary points resampled to the spacing
    seg = np.diff(np.vstack([xy, xy[:1]]), axis=0)
    B = [xy[i] + seg[i] * t for i in range(len(xy)) for t in np.arange(0, 1, spacing / max(np.linalg.norm(seg[i]), 1e-12))]
    P2 = np.vstack([np.array(B), G]) if len(G) else np.array(B)
    S = Delaunay(P2).simplices
    T = P2[S]
    cen = T.mean(axis=1)
    area2 = (T[:, 1, 0] - T[:, 0, 0]) * (T[:, 2, 1] - T[:, 0, 1]) - (T[:, 2, 0] - T[:, 0, 0]) * (T[:, 1, 1] - T[:, 0, 1])
    keep = shapely.contains_xy(poly, cen[:, 0], cen[:, 1]) & (np.abs(area2) > 1e-6 * spacing**2)
    S, area2 = S[keep], area2[keep]
    S[area2 < 0] = S[area2 < 0][:, [0, 2, 1]]                 # every triangle counter-clockwise in (a, b)
    if np.dot(np.cross(a, b), n) < 0:                         # ... so its normal is a x b; make it the port's outward normal
        S = S[:, [0, 2, 1]]
    V = c - offset * n + P2[:, :1] * a + P2[:, 1:2] * b
    return trimesh.Trimesh(V, S, process=False)


def _fluid_closed(bore: trimesh.Trimesh, ports: list[Port]) -> trimesh.Trimesh:
    """The part's own fluid volume: wetted surface plus flat caps on every port."""
    solid = trimesh.util.concatenate([bore] + [_cap(p.loop, np.array(p.normal)) for p in ports])
    solid.merge_vertices()
    return solid


def _voxel_inside(solid: trimesh.Trimesh, gx, gy, gz) -> np.ndarray:
    """Inside mask on a regular grid via planar sections and 2D point-in-polygon (even-odd rule)."""
    import shapely
    inside = np.zeros((len(gx), len(gy), len(gz)), dtype=bool)
    X, Y = np.meshgrid(gx, gy, indexing="ij")
    for k, z in enumerate(gz):
        sec = solid.section(plane_origin=[0, 0, z], plane_normal=[0, 0, 1])
        if sec is None:
            continue
        count = np.zeros(X.shape, dtype=int)
        for ent in sec.entities:
            pts = sec.vertices[ent.points][:, :2]
            if len(pts) >= 3:
                pg = Polygon(pts)
                if not pg.is_valid:
                    pg = pg.buffer(0)
                if pg.area > 0:
                    count += shapely.contains_xy(pg, X, Y).astype(int)
        inside[:, :, k] = (count % 2) == 1
    return inside


def _distance_field(bore: trimesh.Trimesh, ports: list[Port], voxel: float):
    from scipy import ndimage
    solid = _fluid_closed(bore, ports)
    lo = solid.bounds[0] - 2 * voxel; hi = solid.bounds[1] + 2 * voxel
    vol = np.prod(hi - lo)
    voxel = max(voxel, (vol / MAX_VOXELS) ** (1 / 3))
    shape = np.ceil((hi - lo) / voxel).astype(int) + 1
    gx, gy, gz = [lo[i] + voxel * np.arange(shape[i]) for i in range(3)]
    inside = _voxel_inside(solid, gx, gy, gz)
    if inside.sum() < 50:
        raise GeometryError("could not voxelise the fluid volume (it looks empty or open); check the STL")
    return ndimage.distance_transform_edt(inside) * voxel, lo, voxel, float(inside.sum() * voxel**3)


def _core_surface(dist, lo, voxel, offset) -> trimesh.Trimesh:
    """Closed surface of the fluid volume eroded by `offset`: the bulk-refinement region. Near-wall cells
    (which carry the prism layers) keep their size on every mesh level."""
    from skimage.measure import marching_cubes
    if dist.max() <= offset * 1.05:
        raise GeometryError(f"core_offset {offset*1e3:.1f} mm is larger than the widest passage's half-width "
                            f"({dist.max()*1e3:.1f} mm); set a smaller [mesh] core_offset_mm")
    verts, faces, _, _ = marching_cubes(dist, level=offset, spacing=(voxel, voxel, voxel))
    core = trimesh.Trimesh(verts + lo, faces, process=True)
    core.fix_normals()
    return core


def _extension_clearance(part: trimesh.Trimesh, ports: list[Port]) -> list[str]:
    """Warnings for straight extensions that run into the part or into each other."""
    warn = []
    axes = []
    for p in ports:
        if p.extension_length <= 0:
            continue
        c = np.array(p.centroid); n = np.array(p.normal)
        r = 0.5 * max(p.extents)
        axes.append((p, c + n * 0.25 * p.hydraulic_diameter, c + n * p.extension_length, r))
        # points on the extension wall beyond half a diameter from the port
        s = np.linspace(0.5 * p.hydraulic_diameter, p.extension_length, 12)
        loop = p.loop[:: max(1, len(p.loop) // 24)]
        pts = (loop[None, :, :] + s[:, None, None] * n).reshape(-1, 3)
        _, d, _ = trimesh.proximity.closest_point(part, pts)
        if d.min() < 0.02 * p.hydraulic_diameter:
            k = int(np.argmin(d)) // len(loop)
            warn.append(f"port '{p.name}': its straight {p.role} extension touches the part about "
                        f"{s[k]*1e3:.0f} mm out; shorten it with extension_dh, or check the port's direction")

    def seg_dist(p0, p1, q0, q1):
        u, v, w = p1 - p0, q1 - q0, p0 - q0
        a, b, c, d, e = u @ u, u @ v, v @ v, u @ w, v @ w
        D = a * c - b * b
        sc = np.clip((b * e - c * d) / D, 0, 1) if D > 1e-12 else 0.0
        tc = np.clip((a * e - b * d) / D if D > 1e-12 else e / c, 0, 1)
        return np.linalg.norm(w + sc * u - tc * v)
    for i in range(len(axes)):
        for j in range(i + 1, len(axes)):
            pi, a0, a1, ri = axes[i]; pj, b0, b1, rj = axes[j]
            if seg_dist(a0, a1, b0, b1) < ri + rj:
                warn.append(f"the extensions of ports '{pi.name}' and '{pj.name}' overlap; shorten one with extension_dh")
    return warn


def geometry_key(stl_sha256: str, units: str, settings: dict, specs: list[dict]) -> str:
    """Hash of everything that determines the prepared geometry (to reuse it safely between runs)."""
    blob = json.dumps({"stl": stl_sha256, "units": length_unit(units), "settings": settings, "ports": specs},
                      sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode()).hexdigest()[:12]


@dataclass
class GeometryReport:
    stl_path: str
    units: str
    scale: float
    key: str
    input: str
    info: dict
    ports: list[dict]
    location_in_mesh: list[float]
    part_box: list[list[float]]
    overview_plane: dict
    fluid_volume_m3: float
    max_half_width_m: float
    core_offset: float
    files: dict
    warnings: list[str]
    assumptions: list[str]

    def port(self, name: str) -> dict:
        return next(p for p in self.ports if p["name"] == name)

    @property
    def min_dh(self) -> float:
        return min(p["hydraulic_diameter"] for p in self.ports if p["role"] != "closed")

    @classmethod
    def load(cls, geo_dir: str | Path) -> "GeometryReport":
        d = json.loads((Path(geo_dir) / "geometry_report.json").read_text())
        return cls(**d)


def prepare_geometry(stl_path: str | Path, units: str, out_dir: str | Path, port_specs: list[dict], *,
                     input: str = "solid", flood_angle_deg: float = 30.0, merge_sharp_edges: bool = True,
                     seed_point: list[float] | None = None, core_offset: float | None = None,
                     key: str = "") -> GeometryReport:
    """Detect and name the ports, and write the meshing surfaces (metres, binary STL) to out_dir:
    wall.stl (the part's wetted surface), <port>_ext.stl / <port>.stl (extension and its far cap),
    <port>_plug.stl (flat cap in the port plane, used when the port is closed), core.stl (refinement region).
    core_offset defaults to a quarter of the smallest open port's hydraulic diameter."""
    out_dir = Path(out_dir); out_dir.mkdir(parents=True, exist_ok=True)
    hints = [s["near"] for s in port_specs] if input == "fluid" else None
    det = detect_ports(stl_path, units, input=input, flood_angle_deg=flood_angle_deg, merge_sharp_edges=merge_sharp_edges,
                       seed_point=seed_point, port_hints=hints)
    ports = assign_ports(det, port_specs, units)
    open_ports = [p for p in ports if p.role != "closed"]
    dh_min = min(p.hydraulic_diameter for p in open_ports)
    core_offset = 0.25 * dh_min if core_offset is None else core_offset
    assumptions = [f"Input is the part's {'walls (solid)' if input == 'solid' else 'fluid volume'}; "
                   f"{len(ports)} openings: " + ", ".join(f"{p.name} ({p.role}, Dh {p.hydraulic_diameter*1e3:.1f} mm)" for p in ports) + "."]
    if det.info.get("merged_sharp_edge_regions"):
        assumptions.append(f"{det.info['merged_sharp_edge_regions']} internal region(s) behind sharp edges were merged into the "
                           "wetted surface (they are enclosed, so they are inside the passage).")
    if det.info.get("n_bodies", 1) > 1 and input == "solid":
        assumptions.append(f"The STL has {det.info['n_bodies']} separate bodies; the one with the largest surface area is the part.")

    files = {"wall": det.bore}
    for p in ports:
        n = np.array(p.normal)
        if p.extension_length > 0:
            side, cap = _extrude(p.loop, n, p.extension_length, 0.25 * p.hydraulic_diameter)
            files[f"{p.name}_ext"] = side; files[p.name] = cap
        files[f"{p.name}_plug"] = _cap(p.loop, n)
    voxel = 0.02 * dh_min
    dist, lo, vox, vol = _distance_field(det.bore, ports, voxel)
    files["core"] = _core_surface(dist, lo, vox, core_offset)
    assumptions.append(f"Bulk refinement region = the fluid volume eroded by {core_offset*1e3:.1f} mm, so near-wall cells "
                       "(and their prism layers) keep the same size on every mesh level.")
    ijk = np.unravel_index(int(np.argmax(dist)), dist.shape)
    loc = (lo + np.array(ijk) * vox).tolist()
    # part box: the wetted surface's bounds, padded
    pad = 0.1 * dh_min
    box = [(det.bore.bounds[0] - pad).tolist(), (det.bore.bounds[1] + pad).tolist()]
    # overview plane: through the wetted surface's area centroid, normal = direction of least spread
    w = det.bore.area_faces; C = det.bore.triangles_center
    cen = (C * w[:, None]).sum(0) / w.sum()
    cov = ((C - cen) * w[:, None]).T @ (C - cen)
    evals, evecs = np.linalg.eigh(cov)
    overview = {"origin": cen.tolist(), "normal": evecs[:, 0].tolist(), "up": evecs[:, 1].tolist()}
    warnings = _extension_clearance(det.part, ports)

    paths = {}
    for name, m in files.items():
        f = out_dir / f"{name}.stl"
        m.export(str(f), file_type="stl")
        paths[name] = str(f)
    np.savez(out_dir / "port_loops.npz", **{p.name: p.loop for p in ports})
    rep = GeometryReport(stl_path=str(stl_path), units=length_unit(units), scale=det.scale, key=key, input=input,
                         info=det.info, ports=[p.public() for p in ports], location_in_mesh=loc, part_box=box,
                         overview_plane=overview, fluid_volume_m3=vol, max_half_width_m=float(dist.max()),
                         core_offset=float(core_offset), files=paths, warnings=warnings, assumptions=assumptions)
    (out_dir / "geometry_report.json").write_text(json.dumps(asdict(rep), indent=2))
    return rep


def port_loops(geo_dir: str | Path) -> dict[str, np.ndarray]:
    z = np.load(Path(geo_dir) / "port_loops.npz")
    return {k: z[k] for k in z.files}
