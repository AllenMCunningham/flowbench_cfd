---
name: flowbench-cfd
description: Run a CFD pressure-loss analysis of a duct, exhaust header, intake manifold or other flow part from an STL with this repo's flowbench tool (OpenFOAM). Use when the user wants flow losses, flow-bench numbers, a flow split, or to compare two part designs.
---

Follow AGENTS.md in the repository root step by step:

1. `flowbench doctor --smoke` until every check passes (Docker or native setup per AGENTS.md section 1).
2. Copy the user's STL into `parts/<name>/`; ask for the units if unknown.
3. `flowbench ports` -> `flowbench init` -> show the user the ports and confirm every role -> set flow values.
4. `flowbench check` and fix every ERROR.
5. `flowbench run --mesh coarse` for a first look, then `flowbench study --sweep` for the answer.
6. Explain `runs/<name>/REPORT.md` / `summary.md` in plain words: the installed loss and K, the status, quality flags,
   the mesh-study verdict, flow split for multi-port parts, and the steady-flow scope.

Stop and ask when the opening count does not match the user's description, roles are ambiguous, or a run fails twice.
