"""Part configs: one TOML file per part (see examples/*/part.toml and docs/part-config.md).

    from flowbench_cfd.config import load_part
    part = load_part("parts/my_header/part.toml")
    part.conditions()            # every flow condition the config asks for
    part.study_condition()       # the one the mesh study runs on

Paths inside the TOML (stl) are relative to the TOML file. The part key is the TOML file's stem, or its
directory's name when the file is called part.toml.
"""
from __future__ import annotations

import os
import re
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .geometry import RESERVED_NAMES
from .units import from_m3s, flow_unit, fmt_flow, length_unit, to_m3s

ROLES = ("inlet", "outlet", "closed")
MODES = ("all", "each_inlet", "each_outlet")
BASES = ("total", "per_inlet")
NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]{0,23}$")
KINDS = ("exhaust", "intake", "duct")


class ConfigError(ValueError):
    """A part config is missing, malformed, or inconsistent. The message says what to fix."""


@dataclass
class Fluid:
    nu: float = 1.5e-5                  # m^2/s, kinematic viscosity (air at 20 C)
    rho: float = 1.2                    # kg/m^3 (pressure in Pa = kinematic pressure x rho)
    turbulence_intensity: float = 0.05
    mixing_length_factor: float = 0.07  # inlet mixing length = factor x port hydraulic diameter


@dataclass
class Condition:
    """One steady flow case: what every port does."""
    name: str                           # directory-safe, e.g. "150cfm" or "150cfm_cyl2"
    value: float                        # the flow value as configured
    unit: str
    states: dict[str, dict]             # port -> {"type": "flow", "Q": m^3/s in} | {"type": "pressure"} | {"type": "closed"}
    description: str = ""

    @property
    def total_q(self) -> float:
        return sum(s["Q"] for s in self.states.values() if s["type"] == "flow")

    def ports_of(self, kind: str) -> list[str]:
        return [n for n, s in self.states.items() if s["type"] == kind]

    def public(self) -> dict:
        return asdict(self)


@dataclass
class Part:
    key: str
    name: str
    stl: Path
    units: str
    kind: str
    ports: list[dict]                   # [{name, role, near, extension_dh?}]
    flow_values: list[float]
    flow_unit: str
    flow_basis: str = "total"
    flow_mode: str = "all"
    study_value: float | None = None
    weights: dict[str, float] = field(default_factory=dict)
    geometry: dict = field(default_factory=dict)   # input, flood_angle_deg, merge_sharp_edges, seed_point
    fluid: Fluid = field(default_factory=Fluid)
    cell_size: float | None = None      # m; None = automatic from the smallest port
    core_offset: float | None = None    # m; None = automatic
    nprocs: int | None = None
    notes: str = ""
    config_path: Path | None = None

    # ---------------------------------------------------------------------------------------------------
    def port_names(self, role: str) -> list[str]:
        return [p["name"] for p in self.ports if p["role"] == role]

    def geometry_settings(self) -> dict:
        g = {"input": "solid", "flood_angle_deg": 30.0, "merge_sharp_edges": True, "seed_point": None}
        g.update(self.geometry)
        return g

    def conditions(self, value: float | None = None) -> list[Condition]:
        """Flow conditions for one configured flow value (or for all of them)."""
        values = self.flow_values if value is None else [value]
        inlets, outlets = self.port_names("inlet"), self.port_names("outlet")
        closed = {n: {"type": "closed"} for n in self.port_names("closed")}
        out = []
        for v in values:
            q = to_m3s(v, self.flow_unit)
            tag = fmt_flow(v, self.flow_unit)

            def inlet_split(names):
                if self.flow_basis == "per_inlet":
                    return {n: q for n in names}
                w = {n: float(self.weights.get(n, 1.0)) for n in names}
                tot = sum(w.values())
                return {n: q * w[n] / tot for n in names}

            if self.flow_mode == "all":
                st = {**{n: {"type": "flow", "Q": qi} for n, qi in inlet_split(inlets).items()},
                      **{n: {"type": "pressure"} for n in outlets}, **closed}
                desc = (f"all ports open; {v:g} {self.flow_unit} "
                        + ("into each inlet" if self.flow_basis == "per_inlet" and len(inlets) > 1 else "in total"))
                out.append(Condition(tag, v, self.flow_unit, st, desc))
            elif self.flow_mode == "each_inlet":
                for k in inlets:
                    st = {**{n: ({"type": "flow", "Q": q} if n == k else {"type": "closed"}) for n in inlets},
                          **{n: {"type": "pressure"} for n in outlets}, **closed}
                    out.append(Condition(f"{tag}_{k}", v, self.flow_unit, st,
                                         f"{v:g} {self.flow_unit} into {k} only; the other inlets closed"))
            else:  # each_outlet
                for k in outlets:
                    st = {**{n: {"type": "flow", "Q": qi} for n, qi in inlet_split(inlets).items()},
                          **{n: ({"type": "pressure"} if n == k else {"type": "closed"}) for n in outlets}, **closed}
                    out.append(Condition(f"{tag}_{k}", v, self.flow_unit, st,
                                         f"{v:g} {self.flow_unit} through {k} only; the other outlets closed"))
        return out

    def study_condition(self) -> Condition:
        v = self.study_value if self.study_value is not None else self.flow_values[0]
        return self.conditions(v)[0]

    def describe_flow(self, q_m3s: float) -> str:
        return f"{from_m3s(q_m3s, self.flow_unit):.4g} {self.flow_unit}"


# -------------------------------------------------------------------------------------------------------
def _num(v, where, name):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ConfigError(f"{where}: {name} must be a number, got {v!r}")
    return float(v)


def _check_keys(d: dict, allowed: set, where: str):
    bad = set(d) - allowed
    if bad:
        raise ConfigError(f"{where}: unknown key(s) {sorted(bad)}; allowed: {sorted(allowed)}")


def part_key(path: Path) -> str:
    return path.parent.name if path.name == "part.toml" else path.stem


def load_part(path: str | Path, *, require_stl: bool = True) -> Part:
    """Load and validate a part TOML. Raises ConfigError with a message that says what to fix."""
    path = Path(path).expanduser().resolve()
    if path.is_dir():
        path = path / "part.toml"
    if not path.is_file():
        raise ConfigError(f"part config not found: {path}")
    where = str(path)
    try:
        d = tomllib.loads(path.read_text())
    except tomllib.TOMLDecodeError as e:
        raise ConfigError(f"{where}: invalid TOML: {e}") from e
    _check_keys(d, {"name", "stl", "units", "kind", "notes", "geometry", "ports", "flow", "fluid", "mesh"}, where)
    for k in ("stl", "units", "ports", "flow"):
        if k not in d:
            raise ConfigError(f"{where}: missing required `{k}`")
    try:
        units = length_unit(d["units"])
    except ValueError as e:
        raise ConfigError(f"{where}: {e}") from e
    stl = Path(d["stl"]).expanduser()
    stl = stl if stl.is_absolute() else (path.parent / stl).resolve()
    if require_stl and not stl.is_file():
        raise ConfigError(f"{where}: STL not found: {stl}")
    kind = d.get("kind", "duct")
    if kind not in KINDS:
        raise ConfigError(f"{where}: kind must be one of {KINDS}")

    g = d.get("geometry", {})
    _check_keys(g, {"input", "flood_angle_deg", "merge_sharp_edges", "seed_point"}, f"{where} [geometry]")
    if g.get("input", "solid") not in ("solid", "fluid"):
        raise ConfigError(f"{where} [geometry]: input must be \"solid\" (the part's walls) or \"fluid\" (the fluid volume)")

    ports = d["ports"]
    if not isinstance(ports, list) or len(ports) < 2:
        raise ConfigError(f"{where}: need at least two [[ports]] entries (every opening of the part)")
    names = set()
    for i, p in enumerate(ports):
        w = f"{where} [[ports]] #{i + 1}"
        _check_keys(p, {"name", "role", "near", "extension_dh"}, w)
        for k in ("name", "role", "near"):
            if k not in p:
                raise ConfigError(f"{w}: missing `{k}`")
        if not NAME_RE.match(p["name"]) or p["name"] in RESERVED_NAMES:
            raise ConfigError(f"{w}: name {p['name']!r} must be letters and digits only, start with a letter, at most 24 "
                              f"characters, and not one of {sorted(RESERVED_NAMES)}")
        if p["name"] in names:
            raise ConfigError(f"{w}: duplicate port name {p['name']!r}")
        names.add(p["name"])
        if p["role"] not in ROLES:
            raise ConfigError(f"{w}: role must be one of {ROLES}")
        if not (isinstance(p["near"], list) and len(p["near"]) == 3):
            raise ConfigError(f"{w}: near must be [x, y, z] in the STL's units")
        p["near"] = [_num(x, w, "near") for x in p["near"]]
        if "extension_dh" in p:
            p["extension_dh"] = _num(p["extension_dh"], w, "extension_dh")
            if not 0.5 <= p["extension_dh"] <= 30:
                raise ConfigError(f"{w}: extension_dh should be between 0.5 and 30 hydraulic diameters")
    roles = [p["role"] for p in ports]
    if "inlet" not in roles or "outlet" not in roles:
        raise ConfigError(f"{where}: need at least one inlet and one outlet port")

    f = d["flow"]
    _check_keys(f, {"unit", "values", "basis", "mode", "study_value", "weights"}, f"{where} [flow]")
    try:
        unit = flow_unit(f.get("unit", "cfm"))
    except ValueError as e:
        raise ConfigError(f"{where} [flow]: {e}") from e
    values = f.get("values")
    if not isinstance(values, list) or not values:
        raise ConfigError(f"{where} [flow]: values must be a non-empty list of flow rates in {unit}")
    values = [_num(v, f"{where} [flow]", "values") for v in values]
    if any(v <= 0 for v in values):
        raise ConfigError(f"{where} [flow]: flow values must be positive")
    mode = f.get("mode", "all"); basis = f.get("basis", "total")
    if mode not in MODES:
        raise ConfigError(f"{where} [flow]: mode must be one of {MODES}")
    if basis not in BASES:
        raise ConfigError(f"{where} [flow]: basis must be one of {BASES}")
    if mode == "each_inlet" and roles.count("inlet") < 2:
        raise ConfigError(f"{where} [flow]: mode \"each_inlet\" needs two or more inlets")
    if mode == "each_outlet" and roles.count("outlet") < 2:
        raise ConfigError(f"{where} [flow]: mode \"each_outlet\" needs two or more outlets")
    study = f.get("study_value")
    if study is not None:
        study = _num(study, f"{where} [flow]", "study_value")
        if study not in values:
            raise ConfigError(f"{where} [flow]: study_value {study:g} is not one of values {values}")
    weights = f.get("weights", {})
    if set(weights) - {p["name"] for p in ports if p["role"] == "inlet"}:
        raise ConfigError(f"{where} [flow.weights]: keys must be inlet port names")

    fl = d.get("fluid", {})
    _check_keys(fl, {"nu", "rho", "turbulence_intensity"}, f"{where} [fluid]")
    fluid = Fluid(**{k: _num(v, f"{where} [fluid]", k) for k, v in fl.items()})

    m = d.get("mesh", {})
    _check_keys(m, {"cell_size_mm", "core_offset_mm", "nprocs"}, f"{where} [mesh]")
    cell = _num(m["cell_size_mm"], where, "cell_size_mm") * 1e-3 if "cell_size_mm" in m else None
    core = _num(m["core_offset_mm"], where, "core_offset_mm") * 1e-3 if "core_offset_mm" in m else None
    nprocs = int(m["nprocs"]) if "nprocs" in m else None

    return Part(key=part_key(path), name=d.get("name", part_key(path)), stl=stl, units=units, kind=kind, ports=ports,
                flow_values=values, flow_unit=unit, flow_basis=basis, flow_mode=mode, study_value=study,
                weights={k: float(v) for k, v in weights.items()}, geometry=g, fluid=fluid, cell_size=cell,
                core_offset=core, nprocs=nprocs, notes=d.get("notes", ""), config_path=path)


def default_nprocs() -> int:
    """Cores available to this process (respects container CPU limits on Linux), capped at 8: beyond that a
    mesh of this size gains little and memory per process matters more."""
    try:
        n = len(os.sched_getaffinity(0))      # type: ignore[attr-defined]
    except AttributeError:
        n = os.cpu_count() or 1
    return max(1, min(n, 8))
