"""Plain-language Markdown reports: summary.md per run, REPORT.md per part, and a comparison between parts.
Written for readers without a CFD background: every number says what it means and how far to trust it."""
from __future__ import annotations

import json
import os
from pathlib import Path

from .config import Part
from .units import PA_PER_INH2O, from_m3s

FLAG_TEXT = {
    "layers_collapsed": "The near-wall cell layers did not form on much of the wall, so wall friction is modelled more "
                        "crudely than intended. Losses are usually still within a few percent; set [mesh] core_offset_mm larger "
                        "if it matters.",
    "flow_conservation": "The flow leaving does not match the flow entering within 1 %: the solution is not settled. "
                         "Treat the numbers as rough.",
    "sampling": "The flow measured on a port's cross-section differs from the boundary flow by more than 3 %; the port "
                "pressures (and so the losses) are less certain. Usually a sign of a very coarse mesh at that port.",
    "yplus_out_of_range": "The first cell next to the wall is outside the range the wall model is made for (y+ 15-200), "
                          "usually at very low or very high flow for this mesh. Friction losses may be off by a few percent.",
    "residuals_stalled": "The solver's error measures stopped improving, though the loss itself was steady. Fine for "
                         "the loss; flow details may still move slightly.",
    "backflow": "Air flows back IN through an outlet. The part may be recirculating, or the outlets are at very "
                "different pressures; check the images.",
}
STATUS_TEXT = {
    "ok": "Converged: the solution settled and the loss was steady over the last 200 iterations.",
    "oscillating": "The flow does not settle to one steady state (a separation that flaps, or two flow patterns the part "
                   "switches between). The loss is quoted as the mean, with the band it swings over; use the top of the band "
                   "when comparing designs conservatively.",
    "unconverged": "The solution did not fully settle in the iteration limit. The quoted loss is the average over the last "
                   "iterations, with its band; differences between designs smaller than the band are not meaningful.",
    "mesh_failed": "Meshing failed, so there is no result. See status_detail and case/log.snappyHexMesh / log.checkMesh. "
                   "Common causes: a gap or self-intersection in the STL, or a passage narrower than about 3 cells.",
    "geometry_failed": "The STL could not be turned into a flow domain (ports not found as configured, or an open/broken "
                       "STL). The message says what to change; run `flowbench check` while fixing it.",
    "solver_failed": "The solver crashed (usually a very poor mesh cell). Try the next finer mesh level, or check the mesh "
                     "quality numbers in case/log.checkMesh.",
    "timeout": "The run hit its time limit before finishing.",
}



def _ref_side(r: dict) -> str:
    """Which ports K is referenced to, in words: the faster side (older results used the outlets)."""
    side = r.get("reference_side", "outlets")
    n = sum(1 for p in r["ports"].values() if p["bc"] == ("flow" if side == "inlets" else "pressure"))
    return ("flowing inlet" if side == "inlets" else "outlet") + ("s" if n > 1 else "")

def _pa(x) -> str:
    return "–" if x is None else f"{x:,.1f} Pa ({x / PA_PER_INH2O:.3f} inH2O)"


def _flow(q, unit) -> str:
    return f"{from_m3s(q, unit):.4g} {unit}"


def headline(r: dict) -> str:
    if r.get("dp_installed_Pa") is None:
        return f"No result ({r.get('status')})."
    unit = r["flow_unit"]
    dp = r["dp_installed_Pa"]
    band = r.get("dp_installed_band_Pa")
    s = (f"At {_flow(r['flow_total_m3s'], unit)} ({r.get('condition_description') or r['condition']}) the part costs "
         f"**{dp:,.1f} Pa ({dp / PA_PER_INH2O:.3f} inH2O)** of total pressure, loss coefficient **K = {r['K_installed']:.3f}** "
         f"(loss / dynamic pressure in the {_ref_side(r)}).")
    if r.get("status") in ("oscillating", "unconverged") and band:
        s += f" It swings between {band[0]:,.1f} and {band[1]:,.1f} Pa; mean {r['dp_installed_mean_Pa']:,.1f} Pa."
    return s


def trust(r: dict) -> str:
    st = r.get("status")
    lines = [STATUS_TEXT.get(st, st or "unknown")]
    for f in r.get("quality_flags") or []:
        lines.append(f"- **{f}**: {FLAG_TEXT.get(f, f)}")
    if st == "ok" and not r.get("quality_flags"):
        lines.append("Run the mesh study (`flowbench study`) before trusting small differences between designs: it shows how "
                     "much the answer still depends on the mesh.")
    return "\n".join(lines)


def _rel(p: str | None, base: Path) -> str:
    if not p:
        return ""
    try:
        return os.path.relpath(p, base)
    except ValueError:
        return p


def _viewer_lines(r: dict, base: Path) -> list[str]:
    v = r.get("viewer")
    if isinstance(v, str) and Path(v).exists():
        return ["", f"**3D flow:** open [{_rel(v, base)}]({_rel(v, base)}) in a browser (streamlines, slow regions, ports; "
                "drag to rotate)."]
    if isinstance(v, dict) and v.get("error"):
        return ["", f"The 3D viewer was not made: {v['error']}"]
    return []


def run_summary(r: dict, part: Part) -> str:
    unit = r.get("flow_unit", part.flow_unit)
    base = Path(r.get("run_dir", "."))
    L = [f"# {r.get('part_name', part.name)}: {r.get('condition')}, {r.get('mesh_level')} mesh", ""]
    if r.get("dp_installed_Pa") is None:
        L += [f"**No result: {r.get('status')}.** {STATUS_TEXT.get(r.get('status'), '')}", "", "```", r.get("status_detail", ""), "```"]
        return "\n".join(L) + "\n"
    L += [headline(r), "", "**How far to trust it:** " + trust(r), "", "## Numbers", "", "| Quantity | Value | Meaning |", "|---|---|---|",
          f"| Installed loss | {_pa(r['dp_installed_Pa'])} | Total-pressure loss with straight pipe after the part (the headline number) |",
          f"| Loss coefficient K | {r['K_installed']:.3f} | Installed loss / dynamic pressure in the {_ref_side(r)} ({r['reference_dynamic_pressure_Pa']:.1f} Pa) |",
          f"| Loss at the port faces | {_pa(r['dp_ports_Pa'])} | Flow-weighted, measured at the part's own end faces (as a flow bench with probes at the flanges would) |",
          f"| Total flow | {_flow(r['flow_total_m3s'], unit)} | {r['flow_total_m3s']*1000:.2f} L/s |",
          f"| Outlet velocity | {r.get('outlet_velocity_m_s', r['reference_velocity_m_s']):.1f} m/s | Mean speed through the outlet(s) |", ""]
    if r.get("dp_installed_band_Pa"):
        b = r["dp_installed_band_Pa"]
        L += [f"Over the last {r['dp_band_window_iterations']} iterations the installed loss stayed between {b[0]:,.1f} and {b[1]:,.1f} Pa.", ""]
    L += ["## Ports", "", "| Port | Role | Boundary | Flow | Share | Velocity m/s | Total p (Pa) | Loss to/from the other side (Pa) | Uniformity |",
          "|---|---|---|---|---|---|---|---|---|"]
    for n, p in r["ports"].items():
        if p["bc"] == "closed":
            L.append(f"| {n} | {p['role']} | closed | – | – | – | – | – | – |"); continue
        loss = p.get("dp_to_outlets_Pa", p.get("dp_from_inlets_Pa"))
        share = f"{p['flow_share']*100:.1f} %" if "flow_share" in p else "–"
        ui = f"{p['uniformity']:.3f}" if p.get("uniformity") is not None else "–"
        L.append(f"| {n} | {p['role']} | {'flow in' if p['bc'] == 'flow' else 'outlet (p = 0)'} | {_flow(p['Q_m3s'], unit)} | {share} | "
                 f"{p['velocity_m_s']:.1f} | {p['pT_Pa']:.1f} | {loss:.1f} | {ui} |")
    L += ["", "Uniformity is 1 for a perfectly even velocity across the port; below about 0.9 the flow is visibly lopsided "
          "(a separation or a jet)."]
    if len(r.get("paths", [])) > 1:
        L += ["", "## Path losses", "", "| From | To | Loss (Pa) |", "|---|---|---|"]
        L += [f"| {p['from']} | {p['to']} | {p['dp_Pa']:.1f} |" for p in r["paths"]]
    if r.get("flow_imbalance") is not None:
        L += ["", f"**Flow split:** the outlets' flows differ by {r['flow_imbalance']*100:.1f} % of their mean (max - min)."]
    if r.get("loss_imbalance_inlets") is not None:
        L += ["", f"**Inlet balance:** the inlets' losses differ by {r['loss_imbalance_inlets']*100:.1f} % of their mean (max - min)."]
    imgs = r.get("images") or {}
    if "overview" in imgs:
        L += ["", "## Images", "", f"![overview]({_rel(imgs['overview'], base)})", "", f"![ports]({_rel(imgs.get('ports'), base)})"]
    elif imgs.get("error"):
        L += ["", f"Images were not made: {imgs['error']}"]
    L += _viewer_lines(r, base)
    m = r.get("mesh") or {}
    yp = r.get("yplus_part_wall") or {}
    L += ["", "## Run details", "", f"- Status: {r['status_detail']}",
          f"- Mesh: {m.get('cells', 0):,} cells, background {m.get('cell_size_m', 0)*1e3:.2f} mm, core {m.get('core_cell_m', 0)*1e3:.2f} mm, "
          f"wall layers {r.get('wall_layers_avg')}/{m.get('n_layers')}, max non-orthogonality {m.get('max_non_orthogonality')}",
          f"- Wall y+ (part wall): min {yp.get('min', 0):.0f}, mean {yp.get('avg', 0):.0f}, max {yp.get('max', 0):.0f} (wall functions want 30-100)",
          f"- Flow conservation error {r['flow_conservation_error']*100:.3f} %, port sampling error {r['sampling_error']*100:.2f} %",
          f"- Wall time {r['wall_time_s']['total']/60:.1f} min; OpenFOAM {r['manifest']['openfoam_version']}; run id {r.get('run_id')}",
          "", "## Assumptions", ""] + [f"- {a}" for a in r.get("assumptions", [])] + [
          "- Steady, incompressible flow of air at flow-bench conditions (no engine pulses, no heat); k-omega SST turbulence "
          "model with wall functions. Good for ranking designs and for flow-bench-like numbers, not for tuning effects.",
          "- Straight extensions are added at every open port (inlets 3 diameters, outlets 10) so the flow enters developed "
          "and the outlet condition sits away from the part; their own friction is removed from the installed loss."]
    if r.get("geometry_warnings"):
        L += ["", "## Geometry warnings", ""] + [f"- {w}" for w in r["geometry_warnings"]]
    return "\n".join(L) + "\n"


# -----------------------------------------------------------------------------------------------------------
def _load(run_dir: Path) -> dict | None:
    f = run_dir / "results.json"
    return json.loads(f.read_text()) if f.exists() else None


def part_results(part: Part, runs: Path, level: str) -> list[dict]:
    out = []
    for c in part.conditions():
        r = _load(runs / part.key / level / c.name)
        if r:
            out.append(r)
    return out


def part_report(part: Part, runs: Path) -> Path:
    """runs/<key>/REPORT.md: mesh study, every condition on the selected level, images."""
    root = runs / part.key
    ms = json.loads((root / "mesh_study.json").read_text()) if (root / "mesh_study.json").exists() else None
    level = (ms or {}).get("selected") or next((lv for lv in ("medium", "coarse", "fine") if (root / lv).exists()), None)
    unit = part.flow_unit
    L = [f"# {part.name}", "", f"Part `{part.key}` ({part.kind}), STL `{part.stl.name}` in {part.units}. "
         f"Flow mode `{part.flow_mode}`, flows {', '.join(f'{v:g}' for v in part.flow_values)} {unit}.", ""]
    geo_f = root / "geometry" / "geometry_report.json"
    if geo_f.exists():
        g = json.loads(geo_f.read_text())
        L += ["## Ports", "", "| Port | Role | Hydraulic diameter (mm) | Area (mm²) | Shape (1 = round) |", "|---|---|---|---|---|"]
        L += [f"| {p['name']} | {p['role']} | {p['hydraulic_diameter']*1e3:.1f} | {p['area']*1e6:,.0f} | {p['circularity']:.2f} |" for p in g["ports"]]
        L += [""] + [f"- Warning: {w}" for w in g.get("warnings", [])]
    if ms:
        L += ["", "## Mesh study", "", f"On condition `{ms['condition']}`: the coarsest level within {ms['tolerance']*100:.0f} % of the finest is used.", "",
              "| Level | Cells | Installed loss (Pa) | vs finest | Status | Minutes |", "|---|---|---|---|---|---|"]
        for lv, row in ms["levels"].items():
            rel = row.get("rel_diff_vs_finest")
            L.append(f"| {lv}{' (selected)' if lv == ms['selected'] else ''} | {row.get('cells') or 0:,} | "
                     f"{row['dp_installed_Pa'] if row['dp_installed_Pa'] is None else round(row['dp_installed_Pa'], 1)} | "
                     f"{'–' if rel is None else f'{rel*100:+.1f} %'} | {row['status']} | {row['minutes']:.1f} |")
        L += ["", f"**{'Mesh-independent' if ms['mesh_converged'] else 'Not mesh-independent'}.** {ms.get('note') or ''}"]
    if level:
        rows = part_results(part, runs, level)
        L += ["", f"## Results ({level} mesh)", "", "| Condition | Flow | Installed loss | K | Status | Notes |", "|---|---|---|---|---|---|"]
        for r in rows:
            note = ", ".join(r.get("quality_flags") or [])
            if r.get("flow_imbalance") is not None:
                note = (note + "; " if note else "") + f"flow split spread {r['flow_imbalance']*100:.1f} %"
            dp = r.get("dp_installed_Pa")
            flow = _flow(r["flow_total_m3s"], unit) if dp is not None else "–"
            k = "–" if dp is None else f"{r['K_installed']:.3f}"
            L.append(f"| {r['condition']} | {flow} | {_pa(dp)} | {k} | {r['status']} | {note} |")
        if part.flow_mode in ("each_inlet", "each_outlet") and rows:
            ok = [r for r in rows if r.get("dp_installed_Pa") is not None]
            if ok:
                worst = max(ok, key=lambda r: r["dp_installed_Pa"]); best = min(ok, key=lambda r: r["dp_installed_Pa"])
                L += ["", f"Highest loss: `{worst['condition']}` ({worst['dp_installed_Pa']:.1f} Pa); lowest: `{best['condition']}` "
                      f"({best['dp_installed_Pa']:.1f} Pa); spread {(worst['dp_installed_Pa'] - best['dp_installed_Pa']) / best['dp_installed_Pa'] * 100:.1f} %."]
        for r in rows[:6]:
            imgs = r.get("images") or {}
            if "overview" in imgs:
                L += ["", f"### {r['condition']}", "", f"![overview]({_rel(imgs['overview'], root)})", "", f"![ports]({_rel(imgs['ports'], root)})"]
        views = [r for r in rows if isinstance(r.get("viewer"), str) and Path(r["viewer"]).exists()]
        if views:
            L += ["", "## 3D flow", "", "Open viewer.html in a browser for the 3D flow:", ""]
            L += [f"- [{r['condition']}]({_rel(r['viewer'], root)})" for r in views]
        else:
            L += ["", f"For an interactive 3D view of the flow, run `flowbench viewer <part.toml> --level {level}` "
                  "(or pass --viewer to run/study)."]
        L += ["", "Each run's own `summary.md` (next to its results.json) has the per-port numbers and the run details."]
    f = root / "REPORT.md"
    f.write_text("\n".join(L) + "\n")
    return f


def compare(parts: list[Part], runs: Path, out: Path | None = None) -> str:
    """Markdown table of installed loss per flow value for several parts (first = reference)."""
    data = {}
    for p in parts:
        lvl = None
        ms = runs / p.key / "mesh_study.json"
        if ms.exists():
            lvl = json.loads(ms.read_text()).get("selected")
        lvl = lvl or "medium"
        data[p.key] = {r["condition"]: r for r in part_results(p, runs, lvl) if r.get("dp_installed_Pa") is not None}, lvl
    conds = sorted({c for d, _ in data.values() for c in d}, key=lambda c: (float("".join(ch for ch in c.split("_")[0] if ch.isdigit() or ch == ".") or 0), c))
    ref = parts[0].key
    L = ["| Condition | " + " | ".join(f"{p.name} ({data[p.key][1]})" for p in parts) + " |", "|---|" + "---|" * len(parts)]
    for c in conds:
        cells = []
        for p in parts:
            r = data[p.key][0].get(c)
            if not r:
                cells.append("–"); continue
            s = f"{r['dp_installed_Pa']:.1f} Pa"
            rr = data[ref][0].get(c)
            if p.key != ref and rr:
                s += f" ({(r['dp_installed_Pa'] / rr['dp_installed_Pa'] - 1) * 100:+.1f} %)"
            if r["status"] != "ok":
                s += f" [{r['status']}]"
            cells.append(s)
        L.append(f"| {c} | " + " | ".join(cells) + " |")
    text = ("Installed total-pressure loss; percentages are against the first part. Differences smaller than the mesh "
            "study's level-to-level change, or than an oscillating run's band, are not meaningful.\n\n" + "\n".join(L) + "\n")
    if out:
        out.parent.mkdir(parents=True, exist_ok=True); out.write_text(text)
    return text
