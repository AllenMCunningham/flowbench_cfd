"""Make OpenFOAM available to the driver when it is not sourced in the current shell.

Order of attempts:
1. Already sourced (WM_PROJECT_DIR set and simpleFoam on PATH): nothing to do. This is the case inside the
   Docker image, whose entrypoint sources OpenFOAM.
2. $FOAM_BASHRC, or a standard install location (/usr/lib/openfoam/openfoam*/etc/bashrc as in the official
   opencfd packages and images, /opt/openfoam*/etc/bashrc, ~/OpenFOAM/OpenFOAM-*/etc/bashrc): sourced in a
   subshell and its environment merged into os.environ.
3. macOS OpenFOAM.app (Homebrew tap gerlero/openfoam): its `openfoam` launcher is asked for its environment.
"""
from __future__ import annotations

import glob
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

SKIP_VARS = {"_", "SHLVL", "PWD", "OLDPWD", "TERM_SESSION_ID"}


def _bashrc_candidates() -> list[str]:
    c = [os.environ.get("FOAM_BASHRC", "")]
    for pat in ("/usr/lib/openfoam/openfoam*/etc/bashrc", "/opt/openfoam*/etc/bashrc",
                str(Path.home() / "OpenFOAM" / "OpenFOAM-*" / "etc" / "bashrc")):
        c += sorted(glob.glob(pat), reverse=True)        # newest version first
    return [p for p in c if p and Path(p).is_file()]


def _merge_env(cmd: list[str]) -> None:
    out = subprocess.run(cmd, capture_output=True, check=True, timeout=120)
    for item in out.stdout.split(b"\0"):
        if b"=" not in item:
            continue
        k, v = item.split(b"=", 1)
        k = k.decode()
        if k in SKIP_VARS:
            continue
        os.environ[k] = v.decode(errors="replace")


@lru_cache(maxsize=1)
def ensure_openfoam_env() -> dict:
    """Load the OpenFOAM environment into this process; returns where it came from. Raises RuntimeError with
    install instructions when no OpenFOAM can be found."""
    if os.environ.get("WM_PROJECT_DIR") and shutil.which("simpleFoam"):
        return {"source": "already sourced", "WM_PROJECT_DIR": os.environ["WM_PROJECT_DIR"]}
    tried = []
    for rc in _bashrc_candidates():
        tried.append(rc)
        try:
            _merge_env(["bash", "-c", f'. "{rc}" >/dev/null 2>&1; env -0'])
        except (OSError, subprocess.SubprocessError):
            continue
        if shutil.which("simpleFoam"):
            return {"source": rc, "WM_PROJECT_DIR": os.environ.get("WM_PROJECT_DIR", "")}
    launcher = shutil.which("openfoam") or shutil.which("openfoam2512")
    if launcher:
        tried.append(launcher)
        _merge_env([launcher, "bash", "-c", "env -0"])
        if shutil.which("simpleFoam"):
            return {"source": launcher, "WM_PROJECT_DIR": os.environ.get("WM_PROJECT_DIR", "")}
    raise RuntimeError(
        "OpenFOAM not found" + (f" (tried: {', '.join(tried)})" if tried else "") + ". Either run inside the Docker "
        "image (see README, 'Docker'), or install OpenFOAM v2512 (ESI/opencfd): Ubuntu/Debian: see "
        "https://develop.openfoam.com/Development/openfoam/-/wikis/precompiled/debian ; macOS: "
        "`brew install gerlero/openfoam/openfoam@2512`. Or point FOAM_BASHRC at an etc/bashrc.")


def openfoam_version() -> str:
    ensure_openfoam_env()
    return os.environ.get("WM_PROJECT_VERSION", "unknown")
