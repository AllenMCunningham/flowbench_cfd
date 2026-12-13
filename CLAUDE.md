# CLAUDE.md

Read [AGENTS.md](AGENTS.md) before helping a user run a part: it is the operating procedure (setup, port roles,
checks, running, how to explain results). The `/flowbench-cfd` skill in `.claude/skills/` loads the same procedure.

Working on the code itself:
- `pytest` (fast, no OpenFOAM) must pass; `pytest --run-foam` runs one short OpenFOAM case.
- User parts live in `parts/` and results in `runs/`; both are git-ignored. Never commit STL/STEP files except the
  generated ones in `examples/` (`python -m flowbench_cfd.examples` regenerates them).
- Keep `results.json` keys stable; README's "The numbers" table documents them.
