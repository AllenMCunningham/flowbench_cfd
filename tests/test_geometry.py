import numpy as np
import pytest

from flowbench_cfd.config import load_part
from flowbench_cfd.geometry import GeometryError, assign_ports, detect_ports, sample_disc


def test_elbow_ports(examples):
    d = detect_ports(load_part(examples["elbow90"]).stl, "mm")
    assert len(d.ports) == 2
    for p in d.ports:
        assert p.hydraulic_diameter == pytest.approx(0.05, rel=0.01) and p.circularity > 0.99
    out = next(p for p in d.ports if p.centroid[0] > 0.1)
    assert np.allclose(out.normal, [1, 0, 0], atol=1e-3)          # outward


def test_header_sharp_edges_merged(examples):
    part = load_part(examples["header4into1"])
    d = detect_ports(part.stl, "mm")
    assert len(d.ports) == 5 and d.info["merged_sharp_edge_regions"] >= 4
    d0 = detect_ports(part.stl, "mm", merge_sharp_edges=False)
    assert len(d0.ports) != 5                                        # without the merge the fill stops at the junctions
    named = assign_ports(d, part.ports, "mm")
    assert {p.name for p in named} == {"cyl1", "cyl2", "cyl3", "cyl4", "collector"}
    coll = next(p for p in named if p.name == "collector")
    assert coll.extension_length == pytest.approx(10 * 0.08, rel=0.01)


def test_fluid_input(examples):
    part = load_part(examples["ysplit"])
    d = detect_ports(part.stl, "mm", input="fluid", port_hints=[p["near"] for p in part.ports])
    assert len(d.ports) == 3
    assert sum(c["cap"] for c in d.candidates) == 3                 # the trunk-top remnants are not caps


def test_assign_errors(examples):
    part = load_part(examples["header4into1"])
    d = detect_ports(part.stl, "mm")
    with pytest.raises(GeometryError, match="lists 4 port"):
        assign_ports(d, part.ports[:4], "mm")
    bad = [dict(p) for p in part.ports]; bad[1]["near"] = bad[0]["near"]
    with pytest.raises(GeometryError, match="both match"):
        assign_ports(d, bad, "mm")
    far = [dict(p) for p in part.ports]; far[0]["near"] = [500, 500, 500]
    with pytest.raises(GeometryError, match="no opening near"):
        assign_ports(d, far, "mm")


def test_prepare_geometry(elbow_geo):
    part, geo = elbow_geo
    for name in ("wall", "inlet", "inlet_ext", "inlet_plug", "outlet", "outlet_ext", "outlet_plug", "core"):
        assert name in geo.files
    assert geo.core_offset == pytest.approx(0.25 * 0.05, rel=0.01)
    assert geo.warnings == []
    assert geo.fluid_volume_m3 == pytest.approx(np.pi * 0.025**2 * (0.12 + np.pi / 2 * 0.075), rel=0.05)
    assert abs(geo.overview_plane["normal"][1]) > 0.99                 # bend plane is y = 0


def test_sample_disc_area(elbow_geo):
    from flowbench_cfd.geometry import port_loops
    from pathlib import Path
    part, geo = elbow_geo
    loops = port_loops(Path(geo.files["wall"]).parent)
    p = geo.port("outlet")
    m = sample_disc({"loop": loops["outlet"], "normal": p["normal"]}, 5e-4, 1e-3)
    assert m.area == pytest.approx(p["area"], rel=0.01)
    assert np.dot(m.face_normals.mean(0), p["normal"]) > 0.99
