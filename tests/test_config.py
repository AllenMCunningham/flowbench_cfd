import pytest

from flowbench_cfd.config import ConfigError, load_part
from flowbench_cfd.units import to_m3s


def _write(tmp_path, body, stl=True):
    if stl:
        (tmp_path / "x.stl").write_text("solid x\nendsolid x\n")
    f = tmp_path / "part.toml"; f.write_text(body); return f


BASE = """stl = "x.stl"
units = "mm"
[[ports]]
name = "a"
role = "inlet"
near = [0, 0, 0]
[[ports]]
name = "b"
role = "inlet"
near = [1, 0, 0]
[[ports]]
name = "c"
role = "outlet"
near = [2, 0, 0]
"""


def test_examples_load(examples):
    for name, f in examples.items():
        p = load_part(f)
        assert p.key == name and p.stl.is_file() and len(p.conditions()) >= 1


def test_modes(tmp_path):
    p = load_part(_write(tmp_path, BASE + '[flow]\nvalues = [100]\nmode = "all"\n'))
    (c,) = p.conditions()
    assert c.states["a"]["Q"] == pytest.approx(to_m3s(50, "cfm")) and c.states["c"]["type"] == "pressure"
    p = load_part(_write(tmp_path, BASE + '[flow]\nvalues = [100]\nmode = "all"\nbasis = "per_inlet"\n'))
    assert p.conditions()[0].total_q == pytest.approx(to_m3s(200, "cfm"))
    p = load_part(_write(tmp_path, BASE + '[flow]\nvalues = [100, 150]\nmode = "each_inlet"\nstudy_value = 150\n'))
    cs = p.conditions()
    assert [c.name for c in cs] == ["100cfm_a", "100cfm_b", "150cfm_a", "150cfm_b"]
    assert cs[0].states["b"]["type"] == "closed" and cs[0].total_q == pytest.approx(to_m3s(100, "cfm"))
    assert p.study_condition().name == "150cfm_a"
    p = load_part(_write(tmp_path, BASE + '[flow]\nvalues = [100]\nweights = {a = 3, b = 1}\n'))
    assert p.conditions()[0].states["a"]["Q"] == pytest.approx(3 * p.conditions()[0].states["b"]["Q"])


@pytest.mark.parametrize("bad,msg", [
    ('[flow]\nvalues = [100]\nmode = "each_outlet"\n', "two or more outlets"),
    ('[flow]\nvalues = []\n', "non-empty"),
    ('[flow]\nvalues = [100]\nstudy_value = 7\n', "study_value"),
    ('[flow]\nvalues = [100]\nunit = "gpm"\n', "unknown flow unit"),
    ('[flow]\nvalues = [100]\n[mesh]\nfoo = 1\n', "unknown key"),
])
def test_flow_errors(tmp_path, bad, msg):
    with pytest.raises(ConfigError, match=msg):
        load_part(_write(tmp_path, BASE + bad))


def test_port_errors(tmp_path):
    with pytest.raises(ConfigError, match="letters and digits"):
        load_part(_write(tmp_path, BASE.replace('name = "a"', 'name = "a_ext"') + "[flow]\nvalues = [1]\n"))
    with pytest.raises(ConfigError, match="reserved|not one of"):
        load_part(_write(tmp_path, BASE.replace('name = "a"', 'name = "wall"') + "[flow]\nvalues = [1]\n"))
    with pytest.raises(ConfigError, match="duplicate"):
        load_part(_write(tmp_path, BASE.replace('name = "b"', 'name = "a"') + "[flow]\nvalues = [1]\n"))
    with pytest.raises(ConfigError, match="at least one inlet and one outlet"):
        load_part(_write(tmp_path, BASE.replace('role = "outlet"', 'role = "closed"') + "[flow]\nvalues = [1]\n"))
    with pytest.raises(ConfigError, match="STL not found"):
        load_part(_write(tmp_path, BASE.replace("x.stl", "missing.stl") + "[flow]\nvalues = [1]\n"))
