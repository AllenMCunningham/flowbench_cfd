# flowbench-cfd

A virtual flow bench: give it an STL of a duct, header or manifold, and it tells you how much pressure the part costs
at the flows you care about, how the flow splits between branches, and how far to trust the answer. It drives
[OpenFOAM](https://www.openfoam.com) (steady, incompressible RANS) and needs no CFD background to use, and it is built
to be operated by an AI coding agent: see [AGENTS.md](AGENTS.md).

- **Any number of inlets and outlets**: single tubes, Y-pipes, 4-into-1 headers, intake plenums with runners.
- **Flow-bench modes**: every port flowing at once, or one inlet (or one outlet) at a time with the others closed.
- **Either kind of STL**: the part's walls as exported from CAD, or the fluid volume (the "core").
- **Plain-language output**: `summary.md` per run, `REPORT.md` per part with a mesh study, images, and a
  comparison table across designs. Every number says what it means; every run says whether it converged.
- **Reproducible**: each run directory holds a standalone OpenFOAM case (`case/Allrun`) and full provenance.

![Elbow example: speed on the bend plane](docs/images/elbow_overview.png)

## Quick start (Docker, any OS)

```bash
git clone <this repo> && cd flowbench_cfd
docker build -t flowbench-cfd .                     # once; ~2 GB (OpenFOAM included)
docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd doctor --smoke
docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd study examples/elbow90/part.toml --sweep
```
Then open `runs/elbow90/REPORT.md`. On Linux add `--user "$(id -u):$(id -g)"` so the files are yours. Make an
alias so the commands below read the same either way:
`alias flowbench='docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd'`.

## Quick start (native)

Needs OpenFOAM **v2512** (the ESI/opencfd line, openfoam.com) and Python 3.11+.

- **Ubuntu/Debian**: the opencfd packages,
  [instructions](https://develop.openfoam.com/Development/openfoam/-/wikis/precompiled/debian)
  (`sudo apt install openfoam2512-default`).
- **macOS (Apple Silicon or Intel)**: `brew install gerlero/openfoam/openfoam@2512`.
- **Windows**: use Docker, or WSL2 with the Ubuntu packages.

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -e '.[dev]'
flowbench doctor --smoke          # finds OpenFOAM by itself; nothing needs to be sourced
```

## Your own part, step by step

```bash
mkdir -p parts/my_header && cp ~/Downloads/header.stl parts/my_header/
flowbench ports parts/my_header/header.stl --units mm            # what openings does it have?
flowbench init  parts/my_header/header.stl --units mm --kind exhaust --out parts/my_header/part.toml
#   -> edit part.toml: check each port's role, set the flow values
flowbench check parts/my_header/part.toml                       # seconds; fix anything it reports
flowbench run   parts/my_header/part.toml --mesh coarse          # a first look (minutes)
flowbench study parts/my_header/part.toml --sweep               # mesh study + every flow: the real answer
flowbench viewer  parts/my_header/part.toml                     # interactive 3D flow page for finished runs
flowbench compare parts/stock/part.toml parts/my_header/part.toml
```
Everything under `parts/` and `runs/` is git-ignored: your geometry and results never end up in a commit.

### What makes a good STL

- **Units**: STL files carry none. Say which (`mm`, `in`, `cm`, `m`); `check` tells you when it looks wrong.
- **Closed and clean**: a watertight solid without self-intersections. Most CAD exports are; scans often are not.
- **Open ports**: every inlet and outlet is an opening in the part (or, for a fluid-volume STL, a flat end face).
  Blanked-off ports can stay open in the STL and be given `role = "closed"`.
- **Straight-ish ends**: each port gets a straight extension along its axis (inlets 3 diameters, outlets 10). Ports
  whose extensions would hit the part or each other are reported by `check`; shorten them with `extension_dh`.
- **Sharp internal junctions** (runners welded into a collector) are fine. If port detection still struggles, export
  the fluid volume instead and set `input = "fluid"`.

## Part config (`part.toml`)

```toml
name = "4-into-1 header, 1.75 in primaries"
stl = "header.stl"           # relative to this file
units = "mm"                 # mm | in | cm | m
kind = "exhaust"             # exhaust | intake | duct (wording and defaults only)
notes = "anything you like"

[geometry]                   # optional
input = "solid"              # solid = the part's walls (default); fluid = the air volume inside it
merge_sharp_edges = true     # merge internal regions behind sharp (unfilleted) edges into the wetted surface
# flood_angle_deg = 30       # smooth-surface threshold for finding the wetted surface
# seed_point = [x, y, z]     # a point inside the passage, if automatic detection picks the wrong surface

[[ports]]                    # one per opening; every opening needs one
name = "cyl1"                # letters and digits
role = "inlet"               # inlet | outlet | closed
near = [-75, 0, 0]           # a point near the opening's centre, in the STL's units (`flowbench ports` prints them)
# extension_dh = 3           # straight extension length in hydraulic diameters (inlets 3, outlets 10)

[flow]
unit = "cfm"                 # cfm | l/s | l/min | m3/s | m3/h
values = [100, 150, 200]
mode = "each_inlet"          # all | each_inlet | each_outlet
basis = "total"              # mode "all": values are the total (split over inlets) or per_inlet
study_value = 150            # flow used for the mesh study (default: the first value)
# weights = { cyl1 = 1, cyl2 = 1 }   # mode "all", basis "total": uneven inlet split

[fluid]                      # optional; default air at 20 C
# nu = 1.5e-5                # m^2/s
# rho = 1.2                  # kg/m^3
# turbulence_intensity = 0.05

[mesh]                       # optional
# cell_size_mm = 4.0         # background cell (default 0.09 x the smallest port's hydraulic diameter)
# core_offset_mm = 8         # near-wall band kept at wall-cell size (default 0.25 x that diameter)
# nprocs = 8                 # default: available cores, up to 8
```

**Modes.** `all`: every port open, the given flow enters through the inlets and leaves through whichever outlets it
chooses (outlets all at the same pressure), so a multi-outlet part shows its natural flow split. `each_inlet`: one run
per inlet with the other inlets blocked, like flowing one cylinder's runner at a time on a bench. `each_outlet`: one
run per outlet, the others blocked (an intake runner at a time).

## What you get

`runs/<part>/<mesh level>/<condition>/`:
- `summary.md`: the answer in words, a table per port, images, how far to trust it, the assumptions.
- `results.json`: everything, machine-readable (schema below).
- `images/overview.png`, `images/ports.png`: speed on a plane through the part, and on each port's cross-section.
- `viewer.html` (optional: `--viewer` on `run`/`study`, or `flowbench viewer PART.toml` afterwards): an interactive
  3D view in the browser: streamlines coloured by speed, the slow-flow regions inside the part, labelled ports. One
  self-contained file (well under 2 MB) that loads three.js from a CDN, so it needs a network connection to open.
  It needs the case's last time step, so it cannot be made after a run pruned with `retain="none"`.
- `case/`: a standalone OpenFOAM case; `case/Allrun` reproduces it without Python.

`runs/<part>/REPORT.md` (from `study` or `report`): ports, mesh study, every flow condition, images.

### The numbers

| Key | Meaning |
|---|---|
| `dp_installed_Pa` | **The headline.** Total-pressure loss of the part with straight pipe after it, flow-weighted over all ports: [Σ Q·p_total in − Σ Q·p_total out] / Q. Mixing losses just downstream of the part are included (they are caused by the part); the straight extensions' own friction is removed. |
| `K_installed` | `dp_installed_Pa` / dynamic pressure on the faster side (`reference_side`: the flowing inlets or the outlets, whichever has less area). Size-independent; a smooth 90° bend is ~0.2. |
| `dp_ports_Pa` | The same balance measured at the part's own end faces (flow-weighted), as probes at the flanges would. |
| `ports.<name>` | Per port: flow, share of the total (outlets), velocity, total pressure, loss to/from the other side, uniformity. |
| `paths` | Inlet-to-outlet losses for multi-port parts. |
| `flow_imbalance` | Outlets' flow spread, (max − min) / mean. |
| `status` | `ok`, `oscillating` (unsteady flow: use the band), `unconverged` (use with care), or a failure: `geometry_failed`, `mesh_failed`, `solver_failed`, `timeout`. |
| `quality_flags` | Warnings that do not stop a result: `layers_collapsed`, `flow_conservation`, `sampling`, `yplus_out_of_range`, `residuals_stalled`, `backflow`. `summary.md` explains each. |
| `dp_installed_band_Pa` | Range of the loss over the last iterations: the uncertainty from the solution not being perfectly steady. |

### How the mesh study decides

Each part is solved on three meshes that share the same near-wall cells and refine only the bulk
(coarse/medium/fine: bulk cells 1/2, 1/4, 1/8 of the background cell). The coarsest level whose loss is within 3 % of
the finest is used for the flow sweep. If none is, the report says the result is still mesh-dependent, and
differences between designs smaller than that are noise.

## Scope and limits

Steady, incompressible, isothermal air, as on a flow bench. It ranks designs and predicts flow-bench numbers
well. It does **not** model engine pulses, wave tuning, heat, or compressibility (it warns above Mach 0.3). The
turbulence model (k-ω SST with wall functions) is the industry default; separations that flap or switch between
two states are reported as `oscillating` with a band rather than as one number.

## Layout

```
flowbench_cfd/        the package: config, geometry, case, run, post, render, viewer, report, preflight, cli, doctor
flowbench_cfd/templates/   static OpenFOAM dictionaries (the rest is generated per case)
examples/             three generated example parts (elbow90, header4into1, ysplit) with part.toml files
parts/                your parts (git-ignored)
runs/                 results (git-ignored)
tests/                pytest; `pytest --run-foam` adds an end-to-end OpenFOAM run
AGENTS.md             the operating procedure for AI agents
```

## Development

```bash
pip install -e '.[dev]'
pytest                       # ~30 s, no OpenFOAM needed
pytest --run-foam            # + one short OpenFOAM run (about a minute)
python -m flowbench_cfd.examples   # regenerate the example STLs
```

OpenFOAM is GPL software; this project calls it as an external program and does not include or link it.
