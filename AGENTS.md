# AGENTS.md: operating flowbench-cfd for a user

You are helping someone who has a 3D model of a duct, header or manifold and wants to know its flow losses. Assume
they have **no CFD background**. Your job: get the tool working, turn their model into a correct part config, run it,
and explain the result in plain words with an honest statement of how far to trust it. This file is the procedure.
README.md has the reference (config keys, result keys).

Golden rules:
1. **Never guess a port's role or the units.** Show the user what you found and ask when it is not obvious.
2. **Run `flowbench check` before any OpenFOAM run**, and fix every ERROR it reports.
3. **Quote `dp_installed_Pa` (and K)** as the answer, with the run's `status`. Never present an `unconverged`,
   `oscillating` or flagged result as exact; never compare two designs closer than the mesh study's uncertainty.
4. **Keep the user's files private**: parts go under `parts/` (git-ignored). Do not commit, upload or paste their
   geometry anywhere.
5. Runs take minutes to an hour. Start with `--mesh coarse` for a first look; use `study --sweep` for the real answer.
   Run long commands in the background if you can, and tell the user roughly how long to expect.

## 1. Set up (once)

Pick one:

**Docker** (simplest, any OS; needs Docker Desktop or Docker Engine):
```bash
docker build -t flowbench-cfd .
alias flowbench='docker run --rm --shm-size=1g -v "$PWD":/work flowbench-cfd'   # Linux: add --user "$(id -u):$(id -g)"
flowbench doctor --smoke
```
Paths given to the container must be inside the repo directory (it is mounted at /work), so copy the user's STL
into `parts/<name>/` first.

**Native** (needs OpenFOAM v2512 from openfoam.com; see README for Ubuntu/macOS install commands):
```bash
python3 -m venv .venv && . .venv/bin/activate && pip install -e '.[dev]'
flowbench doctor --smoke
```

`doctor` prints `[FAIL]` lines with the fix for each. The `--smoke` run takes about a minute; if it passes, the
installation is good. Do not continue until it does.

## 2. Get the geometry right

1. Put the model in `parts/<short_name>/`. If it is not an STL (STEP, IGES, Fusion/SolidWorks/Onshape), ask the
   user to export an STL ("high" or "fine" resolution) of either the **part** (walls) or the **fluid volume**. A
   watertight part export is the normal case.
2. Units: ask the user, or infer from the CAD export dialog they used. `check` rejects implausible sizes and suggests
   the likely unit.
3. List the openings:
   ```bash
   flowbench ports parts/<name>/<file>.stl --units mm
   ```
   Each opening is printed with a `near = [x, y, z]` point, its hydraulic diameter, circularity (1 = round, ~0.85 =
   oval head port) and the direction it faces. Check the count against what the user expects (a 4-into-1 header has 5).
   - Fewer openings than expected, or 0-1: the STL may be open, or a port has a large fillet/chamfer that joins the bore
     to the outside. Try `input = "fluid"` with a fluid-volume export, or set `seed_point` to a point inside the passage.
   - More openings than expected: small holes (sensor bungs, EGR ports, drain holes) count too. Make them
     `role = "closed"`, or ask the user to fill them in CAD.
4. Write the config:
   ```bash
   flowbench init parts/<name>/<file>.stl --units mm --kind exhaust --out parts/<name>/part.toml
   ```
   `init` guesses roles: for `exhaust`, the largest opening is the outlet (collector) and the rest are inlets; for
   `intake`, the largest is the inlet (plenum/throttle) and the rest are outlets; with two openings, the less round one
   (an oval head port) is the inlet. **Show the user the ports (name, role, size, position) and confirm the roles**
   before running. Rename ports to something meaningful to them (`cyl1`, `throttle`, `left`).
5. Flow values: ask what flows they care about. Useful defaults:
   - Engine exhaust/intake per cylinder (CFM) ≈ displacement_per_cylinder_ci × rpm × VE / 3456 (VE ≈ 0.85-1.0;
     use the whole engine's displacement for a collector carrying every cylinder).
   - Flow-bench numbers are often quoted at 28 inH2O of test pressure; this tool instead takes a flow and reports the
     pressure drop. To compare with a bench sheet, run at the CFM the sheet lists.
   - Choose `mode`: `each_inlet` for a header or runner-by-runner comparison, `all` for a single tube, a Y-pipe split,
     or "everything flowing" (with `basis = "per_inlet"` if the user's flow is per cylinder).
6. Check:
   ```bash
   flowbench check parts/<name>/part.toml
   ```
   It takes seconds and prints the matched ports, the fastest port velocity (Mach), rough cell counts per mesh level,
   and every flow condition that will be run. Fix every ERROR. Warnings to act on:
   - `extension ... touches the part` / `extensions ... overlap`: set `extension_dh` lower for that port (min 0.5), or
     confirm the port's direction is right.
   - `Mach > 0.3`: losses will be under-predicted; say so when reporting.
   - large cell counts (> 5 M on medium): set `[mesh] cell_size_mm` larger, or plan for long runs.

## 3. Run

```bash
flowbench run   parts/<name>/part.toml --mesh coarse     # first look: minutes per condition
flowbench study parts/<name>/part.toml --sweep           # mesh study at study_value, then every condition
flowbench report parts/<name>/part.toml                  # (re)writes runs/<name>/REPORT.md
flowbench results parts/<name>/part.toml                 # one line per finished run
flowbench viewer parts/<name>/part.toml [--level coarse] # 3D flow page (viewer.html) for every finished run
```
Add `--viewer` to `run` or `study` to write `viewer.html` as each run finishes (a few seconds extra per run).
Rough times on 8 cores: coarse 1-5 min, medium 3-15 min, fine 10-60 min per condition, more for big manifolds.
Finished runs are reused (delete a run directory to redo it). `--timeout-min` caps a single run's solver time.

## 4. Read the results and explain them

Open `runs/<name>/<level>/<condition>/summary.md` (one run) or `runs/<name>/REPORT.md` (the study). Report:

1. **The answer**: "At 150 CFM the header costs 1,240 Pa (5.0 inH2O) of total pressure, K = 0.55." Use the user's
   units. `dp_installed_Pa` is the number; `dp_ports_Pa` is what probes at the flanges would read (useful only when
   comparing with bench data measured that way).
2. **How far to trust it**, from `status` and `quality_flags`:
   | status | say |
   |---|---|
   | `ok` | Converged. Also give the mesh study's verdict (below). |
   | `oscillating` | The flow is unsteady here (a flapping separation, or two flow patterns). Quote mean ± band (`dp_installed_band_Pa`). Comparing designs, use the top of the band. |
   | `unconverged` | Did not settle; quote the band and say it is approximate. Try the next finer mesh or a higher `--max-iter`. |
   | `*_failed`, `timeout` | No result. Read `status_detail` and the matching section of `summary.md`; fix and rerun. |
   Each quality flag has an explanation in `summary.md`; pass it on in one sentence.
3. **Mesh dependence**: in REPORT.md, "Mesh-independent" means the chosen mesh is within 3 % of the finest. Otherwise
   say the absolute numbers are uncertain by about the level-to-level change, and that differences between designs
   smaller than that are not meaningful.
4. **Multi-port specifics**: flow split (`ports.<outlet>.flow_share`, `flow_imbalance`) for parts with several outlets;
   which inlet loses most (`each_inlet` runs, or `loss_imbalance_inlets`) for headers. Point at `images/overview.png`
   (low speed = separation/recirculation) and `images/ports.png` (lopsided outlet = poor uniformity). If the user
   wants to see the flow, point them at `viewer.html` in the run directory (open it in a browser; make it with
   `flowbench viewer` if it is missing): the red "slow region" surface marks where the flow slows or separates.
5. **Scope**: steady flow-bench conditions. It does not capture pulse/wave tuning, heat or compressibility. Say so if
   the user asks about power or tuning.

Comparing designs: `flowbench compare parts/a/part.toml parts/b/part.toml` (first = reference) gives a table of
installed loss per condition with percentage differences.

## 5. When to stop and ask the user

- The number of openings does not match what they described.
- `init` had to guess roles for a part with several similar ports (always confirm).
- `check` reports an ERROR you cannot fix by editing the config (a broken STL needs a new export).
- The same run fails twice with `mesh_failed` or `solver_failed`.
- Results look physically odd: negative loss, K > 10 for a simple bend, `backflow`, or a flow split far from what the
  geometry suggests. Look at the images first; a wrong port role is the usual cause.

## Troubleshooting quick reference

| Symptom | Likely cause | Fix |
|---|---|---|
| `the part config lists N ports but the STL has M openings` | extra holes, or a port merged/missed | `flowbench ports`; add `closed` ports or fix the STL |
| `no opening near [...]` | wrong `near` point or wrong units | copy `near` from `flowbench ports` output |
| `the wetted surface has 0/1 opening(s)` | fill leaked onto the outside via a filleted port edge, or open STL | `input = "fluid"` with a fluid-volume export, or `seed_point` |
| `mesh_failed` in snappyHexMesh | self-intersecting / non-manifold STL, or passage < 3 cells | repair/re-export; or `[mesh] cell_size_mm` smaller |
| `layers_collapsed` flag | wall layers did not form | usually fine; `[mesh] core_offset_mm` larger to fix |
| `oscillating` on every level | genuinely unsteady flow (sharp edge, sudden expansion) | report mean ± band; that *is* the answer for steady RANS |
| OpenFOAM not found | not installed / not sourced | Docker, or install v2512; `FOAM_BASHRC=/path/to/etc/bashrc` |
| MPI errors in Docker | small shared memory | `--shm-size=1g`; or `--nprocs 1` to test |

## Python API (for scripted studies or optimisation)

```python
from flowbench_cfd.config import load_part
from flowbench_cfd.run import run_case, mesh_study, sweep
part = load_part("parts/my_header/part.toml")
r = run_case(part, part.study_condition(), mesh_level="coarse")    # never raises on a failed run; check r["status"]
r["dp_installed_Pa"], r["K_installed"], r["status"], r["quality_flags"]
```
