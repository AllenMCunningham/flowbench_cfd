"""Loss bookkeeping on synthetic function-object output (no OpenFOAM)."""
import numpy as np
import pytest

from flowbench_cfd import post

COND = {"states": {"a": {"type": "flow", "Q": 0.02}, "b": {"type": "pressure"}, "c": {"type": "pressure"}}}
GEO = {"ports": [{"name": n, "role": r, "area": 1e-3, "hydraulic_diameter": 0.0357, "extension_length": 0.357 if r == "outlet" else 0.1}
                 for n, r in (("a", "inlet"), ("b", "outlet"), ("c", "outlet"))]}
FLUID = {"rho": 1.2, "nu": 1.5e-5}


def _dat(case, fo, cols, rows):
    d = case / "postProcessing" / fo / "0"; d.mkdir(parents=True)
    (d / "surfaceFieldValue.dat").write_text("# Time " + " ".join(cols) + "\n" + "\n".join(" ".join(map(str, r)) for r in rows) + "\n")


def _fake(case, n=400):
    t = np.arange(1, n + 1)
    vals = {"a": (500.0, 0.02), "b": (100.0, 0.012), "c": (140.0, 0.008)}
    for p, (pt, q) in vals.items():
        _dat(case, f"{p}_pAvg", ["Area", "areaAverage(pStatic)", "areaAverage(pTotal)"], [(i, 1e-3, pt - 50, pt) for i in t])
        _dat(case, f"{p}_pFlowAvg", ["Area", "weightedAreaAverage(pStatic)", "weightedAreaAverage(pTotal)"], [(i, 1e-3, pt - 40, pt + 5) for i in t])
        _dat(case, f"{p}_Q", ["Area", "areaNormalIntegrate(U)"], [(i, 1e-3, -q if p == "a" else q) for i in t])
        _dat(case, f"{p}Cap_pAvg", ["Area", "areaAverage(pStatic)", "areaAverage(pTotal)"], [(i, 1e-3, 0.0, pt - 60) for i in t])
        _dat(case, f"{p}Cap_phi", ["Area", "sum(phi)"], [(i, 1e-3, -q if p == "a" else q) for i in t])
        _dat(case, f"{p}_UI", ["Area", "uniformity(U)"], [(i, 1e-3, 0.95) for i in t])


def test_energy_weighted_loss(tmp_path):
    _fake(tmp_path)
    h = post.port_histories(tmp_path, COND)
    s = post.loss_series(h, COND, GEO, FLUID)
    fb, fc = s["friction"]["b"][-1], s["friction"]["c"][-1]
    expect = (0.02 * 500 - 0.012 * (40 + fb) - 0.008 * (80 + fc)) / 0.02
    assert s["dp_installed"][-1] == pytest.approx(expect)
    assert s["dp_ports"][-1] == pytest.approx((0.02 * 505 - 0.012 * 105 - 0.008 * 145) / 0.02)
    # Blasius friction for the 10 Dh outlet extension
    U = 12.0; Re = U * 0.0357 / 1.5e-5
    assert fb == pytest.approx(0.316 * Re**-0.25 * 10 * 0.5 * 1.2 * U**2, rel=1e-6)


def test_summarize(tmp_path):
    _fake(tmp_path)
    conv = {"all": True, "iterations": 400, "final_residuals": {"p": 1e-5}, "stalled": False}
    r = post.summarize(tmp_path, {"fluid": FLUID}, GEO, COND, conv)
    assert r["status"] == "ok"
    assert r["ports"]["b"]["flow_share"] == pytest.approx(0.6)
    assert r["flow_imbalance"] == pytest.approx((0.012 - 0.008) / 0.01)
    assert r["flow_conservation_error"] == pytest.approx(0, abs=1e-12)
    assert r["sampling_error"] == pytest.approx(0, abs=1e-12)
    assert {(p["from"], p["to"]) for p in r["paths"]} == {("a", "b"), ("a", "c")}
    # one inlet (1e-3 m2) into two outlets (2e-3 m2): K is referenced to the faster side, the inlet at 20 m/s
    assert r["reference_side"] == "inlets" and r["outlet_velocity_m_s"] == pytest.approx(10.0)
    assert r["K_installed"] == pytest.approx(r["dp_installed_Pa"] / (0.5 * 1.2 * 20.0**2))


def test_classify_oscillating():
    x = 100 + 5 * np.sin(np.linspace(0, 40 * np.pi, 1000))
    band = {"window": 1000, "installed": post._band_stats(x)}
    st, _ = post.classify({"all": False, "iterations": 3000, "final_residuals": {"p": 1e-3}}, band)
    assert st == "oscillating"
    st, _ = post.classify({"all": False, "iterations": 3000, "final_residuals": {"p": 1e-3}},
                          {"window": 1000, "installed": post._band_stats(np.linspace(100, 110, 1000))})
    assert st == "unconverged"
