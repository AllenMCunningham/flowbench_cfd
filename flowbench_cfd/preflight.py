"""Fast checks before a run (seconds instead of minutes into a failed mesh), and helpers to write a new part config.

    flowbench ports my_part.stl --units mm          # what openings does the STL have?
    flowbench init my_part.stl --units mm --kind exhaust --out parts/my_part/part.toml
    flowbench check parts/my_part/part.toml
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import trimesh

from .case import CELL_PER_DH, MESH_LEVELS, plan_layers
from .config import Part
from .geometry import (DEFAULT_EXTENSION_DH, GeometryError, _extension_clearance, _fluid_closed, assign_ports,
                       detect_ports, guess_units, load_scaled)
from .units import from_m3s, length_scale

SPEED_OF_SOUND = 343.0
PREFLIGHT_SEED_SAMPLES = 150


@dataclass
class PreflightReport:
    part: str
    ok: bool = True
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    info: list[str] = field(default_factory=list)
    measured: dict = field(default_factory=dict)

    def error(self, msg: str) -> None:
        self.errors.append(msg); self.ok = False

    def summary(self) -> str:
        L = [f"preflight {self.part}: {'OK' if self.ok else 'FAILED'}"
             + (f", {len(self.warnings)} warning(s)" if self.warnings else "")
             + (f"  [{self.measured['time_s']:.1f} s]" if "time_s" in self.measured else "")]
        L += [f"  {x}" for x in self.info]
        L += [f"  ERROR    {e}" for e in self.errors] + [f"  warning  {w}" for w in self.warnings]
        return "\n".join(L)


def check(part: Part) -> PreflightReport:
    """Every check that does not need OpenFOAM. Never raises on bad geometry: problems are in errors/warnings."""
    t0 = time.time()
    rep = PreflightReport(part=part.key)
    m = rep.measured
    if not part.stl.is_file():
        rep.error(f"STL not found: {part.stl}"); return rep
    try:
        mesh = trimesh.load(str(part.stl), force="mesh")
    except Exception as e:  # noqa: BLE001
        rep.error(f"could not read the STL: {e}"); return rep
    if not isinstance(mesh, trimesh.Trimesh) or len(mesh.faces) == 0:
        rep.error("the STL has no triangles"); return rep
    mesh.merge_vertices()
    g = part.geometry_settings()
    m.update(triangles=int(len(mesh.faces)), watertight=bool(mesh.is_watertight))
    big_raw = float(mesh.extents.max())
    ext_mm = mesh.extents * length_scale(part.units) * 1e3
    rep.info.append(f"STL: {len(mesh.faces):,} triangles, {'closed' if mesh.is_watertight else 'NOT closed'}, "
                    f"size {' x '.join(f'{x:.1f}' for x in ext_mm)} mm (units = {part.units})")
    if not 15 <= ext_mm.max() <= 3000:
        fits = guess_units(big_raw)
        rep.error(f"the part would be {ext_mm.max():,.3g} mm across with units = '{part.units}', which is implausible"
                  + (f"; the file is probably in {' or '.join(fits)}" if fits else ""))
        return rep
    if not mesh.is_watertight:
        (rep.error if g["input"] == "fluid" else rep.warnings.append)(
            "the STL is not closed (open or non-manifold edges); "
            + ("a fluid volume must be closed" if g["input"] == "fluid" else "port detection may find extra openings"))
        if g["input"] == "fluid":
            return rep

    try:
        det = detect_ports(part.stl, part.units, input=g["input"], flood_angle_deg=g["flood_angle_deg"],
                           merge_sharp_edges=g["merge_sharp_edges"], seed_point=g["seed_point"],
                           port_hints=[p["near"] for p in part.ports] if g["input"] == "fluid" else None,
                           seed_samples=PREFLIGHT_SEED_SAMPLES)
    except GeometryError as e:
        rep.error(str(e)); return rep
    m["openings"] = len(det.ports)
    if det.info.get("merged_sharp_edge_regions"):
        rep.info.append(f"merged {det.info['merged_sharp_edge_regions']} internal region(s) across sharp edges")
    try:
        ports = assign_ports(det, part.ports, part.units)
    except GeometryError as e:
        rep.error(str(e)); return rep
    sc = length_scale(part.units)
    for p in ports:
        rep.info.append(f"port {p.name:<12} {p.role:<7} Dh {p.hydraulic_diameter*1e3:6.1f} mm, area {p.area*1e6:8,.0f} mm2, "
                        f"at [{', '.join(f'{x:.4g}' for x in np.array(p.centroid) / sc)}] {part.units}, faces {np.round(p.normal, 2).tolist()}")
    rep.warnings += _extension_clearance(det.part, ports)

    open_ports = [p for p in ports if p.role != "closed"]
    dh_min = min(p.hydraulic_diameter for p in open_ports)
    core = part.core_offset if part.core_offset is not None else 0.25 * dh_min
    narrow = min(0.5 * min(p.extents) for p in open_ports)
    if core >= narrow:
        rep.error(f"core_offset {core*1e3:.1f} mm is not smaller than the narrowest port half-width {narrow*1e3:.1f} mm; "
                  "set [mesh] core_offset_mm smaller")

    # flow sanity on every condition
    byname = {p.name: p for p in ports}
    worst = (0.0, "")
    for cond in part.conditions():
        q = cond.total_q
        pres = cond.ports_of("pressure"); A_p = sum(byname[n].area for n in pres)
        for n, s in cond.states.items():
            if s["type"] == "closed":
                continue
            U = (s["Q"] if s["type"] == "flow" else q * byname[n].area / A_p) / byname[n].area
            if U > worst[0]:
                worst = (U, f"{n} in {cond.name}")
    U, where = worst
    mach = U / SPEED_OF_SOUND
    rep.info.append(f"fastest mean port velocity {U:.1f} m/s (Mach {mach:.2f}) at {where}")
    if mach > 0.5:
        rep.error(f"Mach {mach:.2f} at {where}: far outside the incompressible model this tool uses; lower the flow")
    elif mach > 0.3:
        rep.warnings.append(f"Mach {mach:.2f} at {where}: compressibility starts to matter above about 0.3; losses will be "
                            "under-predicted somewhat")
    Re = U * dh_min / part.fluid.nu
    if Re < 10000:
        rep.warnings.append(f"Reynolds number only ~{Re:,.0f}: near laminar, where the turbulence model is least reliable")

    # mesh size estimate
    vol = abs(_fluid_closed(det.bore, ports).volume)
    ext_vol = sum(p.area * (p.extension_length or DEFAULT_EXTENSION_DH[p.role] * p.hydraulic_diameter) for p in open_ports)
    h = part.cell_size or round(CELL_PER_DH * dh_min, 4)
    dh_mean = float(np.mean([p.hydraulic_diameter for p in open_ports]))
    core_frac = max(0.0, 1 - 2 * core / dh_mean) ** 2
    # part: core at core cells, the near-wall band at wall cells; extensions: wall cells (the refined wall band plus
    # its buffer layers fill most of a pipe ~10 cells across; conservative for larger ones)
    est = {lv: int(vol * core_frac / (h / 2**k) ** 3 + vol * (1 - core_frac) / (h / 2) ** 3 * 1.3 + ext_vol / (h / 2) ** 3)
           for lv, k in MESH_LEVELS.items()}
    m.update(fluid_volume_l=vol * 1e3, cells_estimate=est, cell_size_mm=h * 1e3)
    rep.info.append(f"mesh: background cell {h*1e3:.2f} mm; rough cell counts " + ", ".join(f"{k} {v/1e6:.2f} M" for k, v in est.items()))
    if est["coarse"] > 8e6:
        rep.warnings.append("even the coarse mesh is large (> 8 M cells); expect long runs, or set [mesh] cell_size_mm larger")
    lay = plan_layers(U, dh_min, part.fluid.nu, h / 2)
    if not lay["fits"]:
        rep.warnings.append("the wall-layer stack does not fit the wall cells at this flow; layers may collapse "
                            "(results are usually still usable; see the run's layers_collapsed flag)")
    m["time_s"] = time.time() - t0
    return rep


# -------------------------------------------------------------------------------------------------------------
def describe_openings(stl: str | Path, units: str, *, input: str = "solid", seed_point=None) -> tuple[list[dict], list[dict], dict]:
    """Detected openings (solid input) or flat-face candidates (fluid input) in STL units, for `flowbench ports`."""
    det = detect_ports(stl, units, input=input, seed_point=seed_point, seed_samples=PREFLIGHT_SEED_SAMPLES)
    sc = length_scale(units)
    ports = [{"index": p.index, "centroid": (np.array(p.centroid) / sc).round(3).tolist(), "normal": np.round(p.normal, 3).tolist(),
              "dh": p.hydraulic_diameter / sc, "area": p.area / sc**2, "circularity": p.circularity} for p in det.ports]
    cands = [{**c, "centroid": (np.array(c["centroid"]) / sc).round(3).tolist(), "dh": c["hydraulic_diameter"] / sc}
             for c in det.candidates]
    return ports, cands, det.info


def guess_roles(ports: list[dict], kind: str) -> list[tuple[str, str]]:
    """(name, role) for each opening; a starting point the user must confirm."""
    n = len(ports)
    order = sorted(range(n), key=lambda i: -ports[i]["area"])
    if n == 2:
        a, b = ports
        if abs(a["circularity"] - b["circularity"]) > 0.05:      # an oval head port is the less round end
            inlet = 0 if a["circularity"] < b["circularity"] else 1
        else:
            inlet = order[1] if kind == "exhaust" else order[0]
        return [("inlet", "inlet") if i == inlet else ("outlet", "outlet") for i in range(2)]
    big = order[0]
    many_role = "inlet" if kind == "exhaust" else "outlet"
    one_role = "outlet" if kind == "exhaust" else "inlet"
    # number the many-side ports along the direction they are spread in
    others = [i for i in range(n) if i != big]
    C = np.array([ports[i]["centroid"] for i in others])
    axis = np.linalg.svd(C - C.mean(0))[2][0] if len(others) > 1 else np.array([1.0, 0, 0])
    axis = axis * np.sign(axis[np.argmax(np.abs(axis))])      # deterministic direction: largest component positive
    others.sort(key=lambda i: float(np.array(ports[i]["centroid"]) @ axis))
    prefix = {"exhaust": "cyl", "intake": "runner"}.get(kind, "port")
    names = {big: ("collector" if kind == "exhaust" else "plenum" if kind == "intake" else "main", one_role)}
    for k, i in enumerate(others, 1):
        names[i] = (f"{prefix}{k}", many_role)
    return [names[i] for i in range(n)]


def init_toml(stl: Path, units: str, kind: str, toml_path: Path, *, input: str = "solid", flow_values=(100,),
              flow_unit: str = "cfm") -> str:
    ports, cands, _ = describe_openings(stl, units, input=input)
    if input == "fluid":
        ports = [{"centroid": c["centroid"], "area": c["area"] / length_scale(units)**2, "circularity": c["circularity"],
                  "dh": c["dh"]} for c in cands if c["cap"]]
    roles = guess_roles(ports, kind)
    try:
        rel = stl.resolve().relative_to(toml_path.parent.resolve())
    except ValueError:
        rel = stl.resolve()
    mode = "each_inlet" if kind == "exhaust" and sum(r == "inlet" for _, r in roles) > 1 else \
           "all"
    L = [f'# Generated by `flowbench init`. CHECK every port\'s role (and rename ports freely: letters and digits).',
         f'name = "{stl.stem}"', f'stl = "{rel}"', f'units = "{units}"', f'kind = "{kind}"', ""]
    if input == "fluid":
        L += ["[geometry]", 'input = "fluid"', ""]
    for p, (name, role) in zip(ports, roles):
        L += ["[[ports]]", f'name = "{name}"', f'role = "{role}"        # inlet | outlet | closed',
              f"near = [{', '.join(f'{x:g}' for x in p['centroid'])}]   # {p['dh']:.3g} {units} hydraulic diameter", ""]
    L += ["[flow]", f'unit = "{flow_unit}"', f"values = [{', '.join(f'{v:g}' for v in flow_values)}]",
          f'mode = "{mode}"            # all | each_inlet | each_outlet', 'basis = "total"            # total | per_inlet (for mode = "all")', ""]
    text = "\n".join(L)
    toml_path.parent.mkdir(parents=True, exist_ok=True)
    toml_path.write_text(text)
    return text


def flow_summary(part: Part) -> list[str]:
    return [f"{c.name}: {c.description}; " + ", ".join(f"{n} {s['type']}" + (f" {from_m3s(s['Q'], part.flow_unit):.4g} {part.flow_unit}"
                                                                           if s['type'] == 'flow' else "")
                                                   for n, s in c.states.items()) for c in part.conditions()]
