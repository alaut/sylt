"""Shared pytest configuration: off-screen rendering, CPU trackers, GPU skips."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pytest
import torch
from scipy.constants import eV, giga

from sylt.tracking import Bunch, Ring, Tracker

E_S = 2.938272 * giga * eV  # total energy of the synchronous proton


def pytest_collection_modifyitems(config, items):
    """Skip tests marked gpu when CUDA is absent."""
    if torch.cuda.is_available():
        return
    skip = pytest.mark.skip(reason="CUDA is not available")
    for item in items:
        if "gpu" in item.keywords:
            item.add_marker(skip)


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def make_tracker():
    """Return a factory of trackers on the default ring with a seeded bunch."""

    def make(ring=None, device=None, **bunch):
        bunch = {"E": E_S, "n": 1_000, "seed": 0} | bunch
        return Tracker(Bunch(**bunch), Ring() if ring is None else ring, device)

    return make
