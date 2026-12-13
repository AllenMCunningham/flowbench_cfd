"""End-to-end OpenFOAM run (opt-in: pytest --run-foam). About a minute on 4+ cores."""
import pytest

from flowbench_cfd.config import load_part
from flowbench_cfd.run import run_case


@pytest.mark.foam
def test_elbow_short_run(examples, tmp_path):
    part = load_part(examples["elbow90"])
    r = run_case(part, part.study_condition(), mesh_level="coarse", runs=tmp_path, max_iter=120, min_iter=120,
                 first_chunk=120, render=True, viewer=True)
    assert r["status"] in ("ok", "unconverged", "oscillating"), r.get("status_detail")
    assert 0.05 < r["K_installed"] < 0.6                     # smooth R/D 1.5 bend: K ~ 0.2 once converged
    assert r["sampling_error"] < 0.02 and r["flow_conservation_error"] < 0.01
    assert "overview" in r["images"], r["images"]
    assert (tmp_path / "elbow90" / "coarse" / part.study_condition().name / "summary.md").exists()
    from pathlib import Path
    from flowbench_cfd.viewer import read_embedded
    assert isinstance(r["viewer"], str), r["viewer"]
    page = Path(r["viewer"]).read_text()
    d = read_embedded(page)
    assert d["lines"] and d["wall"]["f"] and {p["name"] for p in d["ports"]} == {"inlet", "outlet"}
    assert len(page) < 3e6
