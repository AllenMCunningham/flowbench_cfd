"""Unit conversions used across the package. Internally everything is SI (m, m^3/s, Pa)."""
from __future__ import annotations

LENGTH_UNITS = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "in": 0.0254}
LENGTH_ALIASES = {"millimeter": "mm", "millimetre": "mm", "meter": "m", "metre": "m", "inch": "in", "inches": "in"}

FLOW_UNITS = {                      # factor to m^3/s
    "cfm": 0.3048**3 / 60.0,        # cubic feet per minute (1 CFM = 4.71947e-4 m^3/s)
    "m3/s": 1.0,
    "m3/h": 1.0 / 3600.0,
    "l/s": 1e-3,
    "l/min": 1e-3 / 60.0,
}
FLOW_ALIASES = {"m^3/s": "m3/s", "m3s": "m3/s", "lps": "l/s", "lpm": "l/min", "m^3/h": "m3/h"}

PA_PER_INH2O = 249.0889             # 1 inH2O (4 C)
PA_PER_PSI = 6894.757


def length_unit(u: str) -> str:
    u = u.strip().lower()
    u = LENGTH_ALIASES.get(u, u)
    if u not in LENGTH_UNITS:
        raise ValueError(f"unknown length unit {u!r}; use one of {sorted(LENGTH_UNITS)}")
    return u


def length_scale(u: str) -> float:
    """Metres per STL unit."""
    return LENGTH_UNITS[length_unit(u)]


def flow_unit(u: str) -> str:
    u = u.strip().lower()
    u = FLOW_ALIASES.get(u, u)
    if u not in FLOW_UNITS:
        raise ValueError(f"unknown flow unit {u!r}; use one of {sorted(FLOW_UNITS)}")
    return u


def to_m3s(value: float, unit: str) -> float:
    return float(value) * FLOW_UNITS[flow_unit(unit)]


def from_m3s(q: float, unit: str) -> float:
    return float(q) / FLOW_UNITS[flow_unit(unit)]


def fmt_flow(value: float, unit: str) -> str:
    """Flow value as a short tag usable in directory names, e.g. 150cfm, 0.07m3s."""
    u = flow_unit(unit).replace("/", "").replace("min", "pm")
    return f"{value:g}{u}"
