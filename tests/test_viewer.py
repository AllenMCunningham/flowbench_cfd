"""Viewer page assembly (no OpenFOAM needed): embedded JSON round-trips, cannot break out of its <script>, seeds."""
import json

import numpy as np

from flowbench_cfd.viewer import THREE_URL, _meta, _seed_points, build_html, read_embedded


def _data():
    return {
        "units": "mm", "umax": 30.0, "uref": 20.0, "slow_fraction": 0.5, "dh_min_mm": 50.0,
        "wall": {"v": [0, 0, 0, 10, 0, 0, 0, 10, 0], "f": [0, 1, 2]},
        "ext": {"v": [], "f": []}, "iso": None,
        "lines": [[0, 0, 0, 1.5, 1, 0, 0, 2.5, 2, 0, 0, 3.0]],
        "ports": [{"name": "inlet", "role": "inlet", "bc": "flow", "c": [0, 0, 0], "n": [0, 0, -1], "dh": 50.0,
                   "flow_m3s": 0.047, "velocity": 24.0, "loop": []}],
        "counts": {"wall_tris": 1, "streamlines": 1, "seeds": 1, "iso_tris": 0},
    }


def test_page_embeds_data_and_survives_script_breakout():
    results = {"part": "demo", "part_name": "Demo </script><b>x</b>", "condition": "100cfm", "mesh_level": "coarse",
               "status": "ok", "flow_unit": "cfm", "flow_total_m3s": 0.0471947, "dp_installed_Pa": 65.4,
               "dp_installed_inH2O": 0.263, "K_installed": 0.188, "quality_flags": []}
    meta = _meta(results)
    assert meta["flow"].startswith("100") and meta["dp_Pa"] == 65.4
    page = build_html(_data(), meta)
    assert page.startswith("<!DOCTYPE html>") and THREE_URL in page and "@@" not in page
    # the title is escaped in <title> and the JSON cannot close its <script> element early
    assert "<title>Demo &lt;/script&gt;" in page
    body = page.split('<script id="flow-data" type="application/json">', 1)[1].split("</script>", 1)[0]
    json.loads(body)
    d = read_embedded(page)
    assert d["meta"]["title"].startswith("Demo </script>")
    assert d["lines"] == _data()["lines"] and d["ports"][0]["name"] == "inlet"


def test_seed_points_cover_the_port():
    t = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    r = 0.025
    loop = np.c_[r * np.cos(t), r * np.sin(t), np.zeros_like(t)]
    S = _seed_points(loop, np.zeros(3), np.array([0, 0, -1.0]), 0.02, 60, np.random.default_rng(0))
    assert S.shape == (60, 3)
    assert np.allclose(S[:, 2], -0.02)                          # offset into the extension
    rad = np.linalg.norm(S[:, :2], axis=1)
    assert rad.max() < r * 0.9 and rad.max() > r * 0.7          # inside, but reaching out towards the wall
    assert (S[:, 0] > 0).sum() > 20 and (S[:, 0] < 0).sum() > 20  # spread, not clumped
