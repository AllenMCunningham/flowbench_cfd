import shutil

from flowbench_cfd.config import load_part
from flowbench_cfd.preflight import check, guess_roles, init_toml


def test_examples_pass(examples):
    for f in examples.values():
        rep = check(load_part(f))
        assert rep.ok, rep.summary()


def test_wrong_units(examples, tmp_path):
    src = examples["elbow90"]
    d = tmp_path / "e"; shutil.copytree(src.parent, d)
    t = (d / "part.toml").read_text().replace('units = "mm"', 'units = "m"')
    (d / "part.toml").write_text(t)
    rep = check(load_part(d / "part.toml"))
    assert not rep.ok and "probably in mm" in rep.errors[0]


def test_init_roles(examples, tmp_path):
    stl = load_part(examples["header4into1"]).stl
    out = tmp_path / "h" / "part.toml"
    text = init_toml(stl, "mm", "exhaust", out)
    p = load_part(out)
    assert sorted(p.port_names("inlet")) == ["cyl1", "cyl2", "cyl3", "cyl4"] and p.port_names("outlet") == ["collector"]
    assert p.flow_mode == "each_inlet" and "CHECK" in text
    assert check(p).ok


def test_guess_roles_intake():
    ports = [{"area": 10.0, "circularity": 1, "centroid": [0, 0, 0]}] + \
            [{"area": 2.0, "circularity": 1, "centroid": [x, 0, 5]} for x in (3, 1, 2)]
    roles = guess_roles(ports, "intake")
    assert roles[0] == ("plenum", "inlet") and [r[0] for r in roles[1:]] == ["runner3", "runner1", "runner2"]
