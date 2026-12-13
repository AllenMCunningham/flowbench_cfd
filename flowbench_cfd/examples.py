"""Example parts, generated from code so they are exact and free to share (examples/<name>/).

    python -m flowbench_cfd.examples [out_dir]      # (re)writes examples/elbow90, header4into1, ysplit

* elbow90       solid: smooth 90 degree bend, 50 mm bore, 3 mm wall, bend radius 1.5 D. One inlet, one outlet.
                Has a handbook answer to check against (K ~ 0.2-0.3 for a smooth R/D = 1.5 bend, installed).
* header4into1  solid: four 34 mm runners converging into an 80 mm collector, unioned with sharp (unfilleted)
                junctions like a welded header. Four inlets, one outlet; exercises the sharp-edge merge.
* ysplit        fluid volume: a 50 mm pipe splitting into two 36 mm branches at +-30 degrees (the STL is the
                air inside, not the part). One inlet, two outlets; exercises flow-split reporting.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import trimesh

_REPO = Path(__file__).resolve().parent.parent
# in a repo checkout: <repo>/examples; when installed (e.g. in Docker): ./examples in the working directory
ROOT = _REPO / "examples" if (_REPO / "pyproject.toml").exists() else Path.cwd() / "examples"


def _frames(P: np.ndarray):
    """Tangents and a parallel-transport normal/binormal along a polyline."""
    T = np.gradient(P, axis=0); T /= np.linalg.norm(T, axis=1)[:, None]
    a = np.array([1.0, 0, 0]) if abs(T[0, 0]) < 0.9 else np.array([0, 1.0, 0])
    N = [np.cross(T[0], np.cross(a, T[0]))]; N[0] /= np.linalg.norm(N[0])
    for i in range(1, len(P)):
        n = N[-1] - np.dot(N[-1], T[i]) * T[i]
        N.append(n / np.linalg.norm(n))
    N = np.array(N)
    return T, N, np.cross(T, N)


def swept_tube(P: np.ndarray, r_in: float, wall: float, n_theta: int = 72) -> trimesh.Trimesh:
    """Watertight thick-walled tube along polyline P (mm): inner and outer skins and flat annular ends."""
    T, N, B = _frames(P)
    th = np.linspace(0, 2 * np.pi, n_theta, endpoint=False)
    ring = lambda i, r: P[i] + r * (np.cos(th)[:, None] * N[i] + np.sin(th)[:, None] * B[i])
    K, M = len(P), n_theta
    V = np.vstack([np.vstack([ring(i, r_in) for i in range(K)]), np.vstack([ring(i, r_in + wall) for i in range(K)])])
    o = K * M; F = []
    for i in range(K - 1):
        for j in range(M):
            j2 = (j + 1) % M
            a, b, c, d = i * M + j, i * M + j2, (i + 1) * M + j2, (i + 1) * M + j
            F += [[a, c, b], [a, d, c], [o + a, o + b, o + c], [o + a, o + c, o + d]]
    last = (K - 1) * M
    for j in range(M):
        j2 = (j + 1) % M
        F += [[j, j2, o + j2], [j, o + j2, o + j]]
        F += [[last + j, o + last + j2, last + j2], [last + j, o + last + j, o + last + j2]]
    m = trimesh.Trimesh(V, np.array(F), process=True)
    trimesh.repair.fix_normals(m)
    if m.volume < 0:
        m.invert()
    return m


def _cyl(p0, p1, r, n=96):
    """manifold3d cylinder from p0 to p1 (mm)."""
    import manifold3d as mf
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    d = p1 - p0; L = float(np.linalg.norm(d)); z = d / L
    a = np.array([1.0, 0, 0]) if abs(z[0]) < 0.9 else np.array([0, 1.0, 0])
    x = np.cross(a, z); x /= np.linalg.norm(x); y = np.cross(z, x)
    M = np.c_[x, y, z, p0]          # 3x4 affine
    return mf.Manifold.cylinder(L, r, r, n).transform(M.tolist())


def _to_trimesh(m) -> trimesh.Trimesh:
    g = m.to_mesh()
    t = trimesh.Trimesh(np.asarray(g.vert_properties)[:, :3], np.asarray(g.tri_verts), process=True)
    if t.volume < 0:
        t.invert()
    return t


def elbow90() -> trimesh.Trimesh:
    D, R, leg = 50.0, 75.0, 60.0
    s1 = np.c_[np.zeros(13), np.zeros(13), np.linspace(-leg, 0, 13)]
    phi = np.linspace(0, np.pi / 2, 41)[1:]
    arc = np.c_[R - R * np.cos(phi), np.zeros_like(phi), R * np.sin(phi)]
    s2 = np.c_[R + np.linspace(0, leg, 13)[1:], np.zeros(12), np.full(12, R)]
    return swept_tube(np.vstack([s1, arc, s2]), D / 2, 3.0)


def header4into1() -> trimesh.Trimesh:
    r, w, R = 17.0, 2.5, 40.0
    xs = [-75.0, -25.0, 25.0, 75.0]
    starts = [np.array([x, 0, 0]) for x in xs]
    ends = [np.array([0.2 * x, 0, 200.0]) for x in xs]
    col0, col1 = np.array([0, 0, 170.0]), np.array([0, 0, 320.0])
    outer = _cyl(col0 - [0, 0, w], col1, R + w)
    inner = _cyl(col0, col1 + [0, 0, 5], R)
    for s, e in zip(starts, ends):
        d = (e - s) / np.linalg.norm(e - s)
        outer = outer + _cyl(s, e, r + w)
        inner = inner + _cyl(s - 5 * d, e, r)
    return _to_trimesh(outer - inner)


def ysplit() -> trimesh.Trimesh:
    """Fluid volume (the air), not the part."""
    r0, r1, a = 25.0, 18.0, np.radians(30)
    trunk = _cyl([0, 0, 0], [0, 0, 120.0], r0)
    j = np.array([0, 0, 100.0])
    b1 = _cyl(j, j + 160 * np.array([np.sin(a), 0, np.cos(a)]), r1)
    b2 = _cyl(j, j + 160 * np.array([-np.sin(a), 0, np.cos(a)]), r1)
    return _to_trimesh(trunk + b1 + b2)


TOMLS = {
    "elbow90": """# Smooth 90 degree elbow: 50 mm bore, R/D = 1.5. A sanity check with a known answer: a smooth R/D = 1.5
# bend has an installed loss coefficient K of about 0.2-0.3 at these Reynolds numbers (Idelchik / Miller).
name = "90 degree elbow, 50 mm, R/D 1.5"
stl = "elbow90.stl"
units = "mm"
kind = "duct"

[[ports]]
name = "inlet"
role = "inlet"
near = [0, 0, -60]

[[ports]]
name = "outlet"
role = "outlet"
near = [135, 0, 75]

[flow]
unit = "cfm"
values = [60, 100]
mode = "all"
""",
    "header4into1": """# Four runners into one collector, sharp junctions like a welded header. Run each cylinder on its own
# (mode = "each_inlet", like a flow bench) to see which runner path loses the most.
name = "4-into-1 header (synthetic)"
stl = "header4into1.stl"
units = "mm"
kind = "exhaust"

[[ports]]
name = "cyl1"
role = "inlet"
near = [-75, 0, 0]

[[ports]]
name = "cyl2"
role = "inlet"
near = [-25, 0, 0]

[[ports]]
name = "cyl3"
role = "inlet"
near = [25, 0, 0]

[[ports]]
name = "cyl4"
role = "inlet"
near = [75, 0, 0]

[[ports]]
name = "collector"
role = "outlet"
near = [0, 0, 320]

[flow]
unit = "cfm"
values = [100]
mode = "each_inlet"
""",
    "ysplit": """# A Y-split given as the FLUID volume (the air inside), not the part's walls. One inlet, two outlets:
# with every port open the results show how the flow splits between the branches.
name = "Y-split, 50 mm into 2 x 36 mm (fluid volume)"
stl = "ysplit_fluid.stl"
units = "mm"
kind = "intake"

[geometry]
input = "fluid"

[[ports]]
name = "inlet"
role = "inlet"
near = [0, 0, 0]

[[ports]]
name = "left"
role = "outlet"
near = [-80, 0, 238.6]

[[ports]]
name = "right"
role = "outlet"
near = [80, 0, 238.6]

[flow]
unit = "cfm"
values = [80]
mode = "all"
""",
}

BUILDERS = {"elbow90": (elbow90, "elbow90.stl"), "header4into1": (header4into1, "header4into1.stl"),
            "ysplit": (ysplit, "ysplit_fluid.stl")}


def write_examples(root: Path = ROOT) -> list[Path]:
    out = []
    for name, (fn, stl) in BUILDERS.items():
        d = root / name; d.mkdir(parents=True, exist_ok=True)
        fn().export(str(d / stl))
        (d / "part.toml").write_text(TOMLS[name])
        out.append(d)
    return out


if __name__ == "__main__":
    for d in write_examples(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT):
        print(d)
