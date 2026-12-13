"""Fixtures: the example parts are regenerated into a temp dir so tests never depend on files a user changed.
`--run-foam` enables the tests marked `foam` (need OpenFOAM; a minute or two)."""
from __future__ import annotations

from pathlib import Path

import pytest


def pytest_addoption(parser):
    parser.addoption("--run-foam", action="store_true", default=False, help="run the OpenFOAM tests (marker `foam`)")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--run-foam"):
        return
    skip = pytest.mark.skip(reason="needs OpenFOAM; pass --run-foam")
    for item in items:
        if "foam" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(scope="session")
def examples(tmp_path_factory) -> dict[str, Path]:
    from flowbench_cfd.examples import write_examples
    root = tmp_path_factory.mktemp("examples")
    return {d.name: d / "part.toml" for d in write_examples(root)}


@pytest.fixture(scope="session")
def elbow_geo(examples, tmp_path_factory):
    from flowbench_cfd.config import load_part
    from flowbench_cfd.geometry import prepare_geometry
    part = load_part(examples["elbow90"])
    out = tmp_path_factory.mktemp("geo_elbow")
    return part, prepare_geometry(part.stl, part.units, out, part.ports, key="test")


@pytest.fixture(scope="session")
def header_geo(examples, tmp_path_factory):
    from flowbench_cfd.config import load_part
    from flowbench_cfd.geometry import prepare_geometry
    part = load_part(examples["header4into1"])
    out = tmp_path_factory.mktemp("geo_header")
    return part, prepare_geometry(part.stl, part.units, out, part.ports, key="test")
