import json

import pytest

from flowbench_cfd.case import MeshParams, build_case, plan_layers
from flowbench_cfd.config import Fluid


def test_plan_layers_fit():
    lay = plan_layers(25.0, 0.05, 1.5e-5, 2.25e-3)
    assert lay["fits"] and lay["stack"] <= 2.25e-3 / 0.55
    slow = plan_layers(3.0, 0.05, 1.5e-5, 2.25e-3)                    # thick layers at low speed: fewer of them
    assert slow["n_layers"] < 3 or slow["yplus_target"] < 50


def test_build_case_each_inlet(header_geo, tmp_path):
    part, geo = header_geo
    cond = part.conditions()[1]                                       # cyl2 open, others closed
    P = build_case(tmp_path / "case", geo, cond, MeshParams(h=4e-3, core_lvl=1, nprocs=2), Fluid())
    c = tmp_path / "case"
    U = (c / "0.orig" / "U").read_text()
    assert "flowRateInletVelocity" in U and U.count("flowRateInletVelocity") == 1
    assert "cyl1_plug" in U and "cyl2_ext" in U and "cyl2_plug" not in U
    snappy = (c / "system" / "snappyHexMeshDict").read_text()
    assert "cyl1_plug.stl" in snappy and "cyl1_ext.stl" not in snappy and "partBox" in snappy
    sampling = (c / "system" / "sampling").read_text()
    assert "cyl2_pAvg" in sampling and "cyl1_pAvg" not in sampling and "collectorCap_phi" in sampling
    assert (c / "constant" / "triSurface" / "cyl2_sample.stl").exists()
    for f in c.rglob("*"):
        if f.is_file() and f.suffix != ".stl":
            assert "@@" not in f.read_text()
    assert P.ref_port == "cyl2"
    assert json.loads((c / "case_params.json").read_text())["surfaces"]["cyl3_plug"] == "wall"
