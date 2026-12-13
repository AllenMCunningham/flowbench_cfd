"""flowbench: steady flow-bench CFD for ducts and manifolds (STL in, pressure loss out).

  flowbench doctor [--smoke]                          check the installation (and run a one-minute test case)
  flowbench ports PART.stl --units mm [--input fluid] list the openings OpenFOAM will see
  flowbench init PART.stl --units mm --kind exhaust   write a starting part config (check the roles!)
  flowbench check PART.toml                           fast geometry / config check (seconds)
  flowbench run PART.toml [--flow V] [--mesh coarse]  run one flow value (every condition it implies)
  flowbench study PART.toml [--sweep]                 mesh study, then optionally every configured flow
  flowbench report PART.toml                          write runs/<part>/REPORT.md
  flowbench viewer PART.toml [--level coarse]         interactive 3D flow page (viewer.html) for finished runs
  flowbench results PART.toml                         table of finished runs
  flowbench compare A.toml B.toml ...                 compare parts (first = reference)
  flowbench examples [--out DIR]                      (re)write the example parts
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from .config import ConfigError, load_part

RESULT_KEYS = ("status", "dp_installed_Pa", "dp_installed_inH2O", "K_installed", "dp_installed_band_Pa", "flow_imbalance",
               "quality_flags")


def _part(path):
    try:
        return load_part(path)
    except ConfigError as e:
        sys.exit(f"config error: {e}")


def _preflight(part, skip: bool) -> None:
    if skip:
        return
    from .preflight import check
    rep = check(part)
    print(rep.summary())
    if not rep.ok:
        sys.exit("preflight failed: fix the errors above (or pass --skip-check)")


def _kw(a) -> dict:
    kw = {"render": not a.no_render, "runs": a.runs, "viewer": a.viewer}
    if a.nprocs:
        kw["nprocs"] = a.nprocs
    if a.max_iter:
        kw["max_iter"] = a.max_iter
    if a.timeout_min:
        kw["timeout_s"] = a.timeout_min * 60
    return kw


def cmd_doctor(a):
    from .doctor import run
    sys.exit(run(smoke=a.smoke))


def cmd_ports(a):
    from .preflight import describe_openings
    ports, cands, info = describe_openings(a.stl, a.units, input=a.input)
    print(f"{a.stl}: {info.get('n_triangles', 0):,} triangles, {'closed' if info.get('watertight') else 'NOT closed'}")
    if a.input == "fluid":
        print("Flat faces (port candidates; `cap` = an end face of the volume, the usual kind of port):")
        for c in cands:
            print(f"  near = [{', '.join(f'{x:g}' for x in c['centroid'])}]  Dh {c['dh']:.4g} {a.units}  "
                  f"circularity {c['circularity']:.2f}  {'cap' if c['cap'] else '-'}")
    print("Openings" + (" (using the caps)" if a.input == "fluid" else "") + ":")
    for p in ports:
        print(f"  #{p['index']}: near = [{', '.join(f'{x:g}' for x in p['centroid'])}]  Dh {p['dh']:.4g} {a.units}  "
              f"area {p['area']:.4g} {a.units}^2  circularity {p['circularity']:.2f}  faces {p['normal']}")
    if info.get("merged_sharp_edge_regions"):
        print(f"(merged {info['merged_sharp_edge_regions']} internal region(s) across sharp edges)")


def cmd_init(a):
    from .preflight import init_toml
    stl = Path(a.stl)
    out = Path(a.out or f"parts/{stl.stem}/part.toml")
    if out.exists() and not a.force:
        sys.exit(f"{out} exists; pass --force to overwrite")
    print(init_toml(stl, a.units, a.kind, out, input=a.input, flow_values=a.flow or (100,), flow_unit=a.flow_unit))
    print(f"\nwrote {out}. Check the roles and names above, set the flow values, then: flowbench check {out}")


def cmd_check(a):
    from .preflight import check, flow_summary
    bad = 0
    for p in a.parts:
        part = _part(p)
        rep = check(part)
        print(rep.summary())
        print("  conditions:\n" + "\n".join(f"    {s}" for s in flow_summary(part)))
        bad += not rep.ok
    sys.exit(1 if bad else 0)


def cmd_run(a):
    from .run import run_case
    part = _part(a.part)
    _preflight(part, a.skip_check)
    v = a.flow if a.flow is not None else (part.study_value if part.study_value is not None else part.flow_values[0])
    conds = part.conditions(v)
    if a.condition:
        conds = [c for c in conds if c.name == a.condition]
        if not conds:
            sys.exit(f"no condition {a.condition!r}; available: {[c.name for c in part.conditions()]}")
    for c in conds:
        r = run_case(part, c, mesh_level=a.mesh, **_kw(a))
        print(json.dumps({"condition": c.name, **{k: r.get(k) for k in RESULT_KEYS}, "summary": str(Path(r["run_dir"]) / "summary.md")},
                         indent=2, default=str))


def cmd_study(a):
    from .report import part_report
    from .run import mesh_study, runs_root, sweep
    part = _part(a.part)
    _preflight(part, a.skip_check)
    s = mesh_study(part, levels=tuple(a.levels), tol=a.tol, **_kw(a))
    print(json.dumps({k: s[k] for k in ("selected", "mesh_converged", "note", "failed")}, indent=2, default=str))
    if a.sweep:
        lv = a.level or s["selected"]
        if not lv:
            sys.exit("every mesh level failed; not running the sweep")
        sweep(part, lv, **_kw(a))
    print(f"report: {part_report(part, runs_root(a.runs))}")


def cmd_report(a):
    from .report import part_report
    from .run import runs_root
    print(part_report(_part(a.part), runs_root(a.runs)))


def cmd_results(a):
    from .run import runs_root
    part = _part(a.part)
    root = runs_root(a.runs) / part.key
    rows = []
    for f in sorted(root.glob("*/*/results.json")):
        r = json.loads(f.read_text())
        dp = r.get("dp_installed_Pa")
        rows.append((r.get("mesh_level", "?"), r.get("condition", "?"), r.get("status", "?"),
                     "-" if dp is None else f"{dp:.1f}", "-" if dp is None else f"{r['K_installed']:.3f}",
                     ",".join(r.get("quality_flags") or []) or "-"))
    if not rows:
        sys.exit(f"no runs under {root}")
    head = ("level", "condition", "status", "loss Pa", "K", "flags")
    w = [max(len(str(x[i])) for x in rows + [head]) for i in range(len(head))]
    for row in [head] + rows:
        print("  ".join(str(c).ljust(w[i]) for i, c in enumerate(row)))


def cmd_viewer(a):
    from .run import _write_summary, runs_root, selected_level
    from .viewer import ViewerError, write_viewer
    part = _part(a.part)
    root = runs_root(a.runs) / part.key
    level = a.level or selected_level(part, a.runs) or next((lv for lv in ("medium", "coarse", "fine") if (root / lv).exists()), None)
    if not level or not (root / level).exists():
        sys.exit(f"no finished runs under {root}" + (f"/{level}" if level else ""))
    dirs = sorted(d for d in (root / level).iterdir() if (d / "results.json").exists())
    if a.condition:
        dirs = [d for d in dirs if d.name == a.condition]
    if not dirs:
        sys.exit(f"no finished run {a.condition!r} under {root / level}; available: "
                 f"{sorted(d.name for d in (root / level).iterdir() if d.is_dir())}")
    bad = 0
    for d in dirs:
        try:
            out = write_viewer(d, slow_fraction=a.slow)
            r = json.loads((d / "results.json").read_text())
            r["viewer"] = str(out)
            (d / "results.json").write_text(json.dumps(r, indent=2, default=float))
            _write_summary(d, r, part)
            print(f"{out}  ({out.stat().st_size / 1e6:.1f} MB)")
        except ViewerError as e:
            bad += 1
            print(f"{d.name}: {e}", file=sys.stderr)
    if bad:
        sys.exit(1)


def cmd_compare(a):
    from .report import compare
    from .run import runs_root
    print(compare([_part(p) for p in a.parts], runs_root(a.runs), Path(a.out) if a.out else None))


def cmd_examples(a):
    from .examples import ROOT, write_examples
    for d in write_examples(Path(a.out) if a.out else ROOT):
        print(d)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="flowbench", description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split("\n\n", 1)[1])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("doctor", help="check the installation"); p.add_argument("--smoke", action="store_true", help="also run a tiny case")
    p = sub.add_parser("ports", help="list the openings in an STL")
    p.add_argument("stl"); p.add_argument("--units", required=True); p.add_argument("--input", choices=["solid", "fluid"], default="solid")
    p = sub.add_parser("init", help="write a starting part config")
    p.add_argument("stl"); p.add_argument("--units", required=True)
    p.add_argument("--kind", choices=["exhaust", "intake", "duct"], default="duct")
    p.add_argument("--input", choices=["solid", "fluid"], default="solid")
    p.add_argument("--out"); p.add_argument("--flow", type=float, nargs="+"); p.add_argument("--flow-unit", default="cfm")
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("check", help="geometry and config check"); p.add_argument("parts", nargs="+")

    def runargs(p):
        p.add_argument("part")
        p.add_argument("--runs", help="runs directory (default ./runs or $FLOWBENCH_RUNS)")
        p.add_argument("--nprocs", type=int); p.add_argument("--max-iter", type=int)
        p.add_argument("--timeout-min", type=float, help="give up on a run after this many solver minutes")
        p.add_argument("--no-render", action="store_true"); p.add_argument("--skip-check", action="store_true")
        p.add_argument("--viewer", action="store_true", help="also write viewer.html, an interactive 3D view of the flow")
    p = sub.add_parser("run", help="run one flow value"); runargs(p)
    p.add_argument("--flow", type=float, help="flow value from the config (default: study_value or the first)")
    p.add_argument("--condition", help="only this condition (e.g. 100cfm_cyl2)")
    p.add_argument("--mesh", choices=["coarse", "medium", "fine"], default="medium")
    p = sub.add_parser("study", help="mesh study (+ --sweep for all flows)"); runargs(p)
    p.add_argument("--levels", nargs="+", default=["coarse", "medium", "fine"], choices=["coarse", "medium", "fine"])
    p.add_argument("--tol", type=float, default=0.03, help="mesh-independence tolerance (default 0.03 = 3 %%)")
    p.add_argument("--sweep", action="store_true"); p.add_argument("--level", choices=["coarse", "medium", "fine"])
    for name in ("report", "results"):
        p = sub.add_parser(name); p.add_argument("part"); p.add_argument("--runs")
    p = sub.add_parser("viewer", help="interactive 3D flow page for finished runs"); p.add_argument("part"); p.add_argument("--runs")
    p.add_argument("--level", choices=["coarse", "medium", "fine"], help="mesh level (default: the mesh study's choice, else medium)")
    p.add_argument("--condition", help="only this condition (default: every finished run on the level)")
    p.add_argument("--slow", type=float, default=0.5, help="slow-region threshold as a fraction of the mean outlet speed (default 0.5)")
    p = sub.add_parser("compare", help="compare parts"); p.add_argument("parts", nargs="+"); p.add_argument("--runs"); p.add_argument("--out")
    p = sub.add_parser("examples", help="write the example parts"); p.add_argument("--out")
    a = ap.parse_args(argv)
    {"doctor": cmd_doctor, "ports": cmd_ports, "init": cmd_init, "check": cmd_check, "run": cmd_run, "study": cmd_study,
     "report": cmd_report, "results": cmd_results, "viewer": cmd_viewer, "compare": cmd_compare, "examples": cmd_examples}[a.cmd](a)


if __name__ == "__main__":
    main()
