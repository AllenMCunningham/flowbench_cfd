"""`flowbench doctor`: is everything needed installed and working? Each failed item says how to fix it."""
from __future__ import annotations

import importlib
import shutil
import sys
import tempfile
from pathlib import Path

PY_MODULES = ["numpy", "scipy", "trimesh", "shapely", "networkx", "rtree", "mapbox_earcut", "skimage", "manifold3d",
              "vtkmodules", "matplotlib"]
FOAM_APPS = ["blockMesh", "surfaceFeatureExtract", "snappyHexMesh", "checkMesh", "decomposePar", "renumberMesh",
             "simpleFoam", "reconstructPar", "reconstructParMesh"]


def run(smoke: bool = False) -> int:
    bad = 0

    def line(ok: bool, what: str, fix: str = ""):
        nonlocal bad
        bad += not ok
        print(f"  [{'ok' if ok else 'FAIL'}] {what}" + ("" if ok or not fix else f"\n         fix: {fix}"))

    print("Python")
    line(sys.version_info >= (3, 11), f"Python {sys.version.split()[0]}", "use Python 3.11 or newer")
    for m in PY_MODULES:
        try:
            importlib.import_module(m); line(True, f"import {m}")
        except Exception as e:  # noqa: BLE001
            line(False, f"import {m}: {e}", "pip install -e .   (from the repo root, inside your virtualenv)")

    print("OpenFOAM")
    try:
        from .foam_env import ensure_openfoam_env, openfoam_version
        src = ensure_openfoam_env()
        line(True, f"OpenFOAM {openfoam_version()} (from {src['source']})")
        for app in FOAM_APPS:
            line(bool(shutil.which(app)), app, "the OpenFOAM install is incomplete; reinstall OpenFOAM v2512")
        line(bool(shutil.which("mpiexec")), "mpiexec (parallel runs)", "install OpenMPI (it comes with the OpenFOAM packages)")
        if not str(openfoam_version()).lstrip("v").startswith("25"):
            print("         note: developed and tested on OpenFOAM v2512 (ESI/opencfd); other versions may need changes")
    except RuntimeError as e:
        line(False, "OpenFOAM environment", str(e))

    from .config import default_nprocs
    print(f"Machine\n  [ok] {default_nprocs()} processes will be used per run (override with [mesh] nprocs or --nprocs)")

    if smoke and not bad:
        print("Smoke test: the elbow example, coarse mesh, 60 iterations (about a minute)")
        from .config import load_part
        from .examples import write_examples
        from .run import run_case
        with tempfile.TemporaryDirectory() as tmp:
            ex = write_examples(Path(tmp) / "examples")[0]
            part = load_part(ex / "part.toml")
            r = run_case(part, part.study_condition(), mesh_level="coarse", runs=Path(tmp) / "runs", max_iter=60,
                         min_iter=60, first_chunk=60, render=True)
            ok = r.get("dp_installed_Pa") is not None
            line(ok, f"OpenFOAM run: status {r.get('status')}, installed loss {r.get('dp_installed_Pa')}",
                 "see the error above; " + str(r.get("status_detail", ""))[:300])
            imgs = r.get("images") or {}
            line("overview" in imgs, "images", str(imgs.get("error", "")))
    print("\n" + ("All checks passed." if not bad else f"{bad} check(s) failed."))
    return 1 if bad else 0
