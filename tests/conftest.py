"""Shared pytest configuration: off-screen rendering and figure cleanup."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import pytest
from scipy.constants import eV, giga

from sylt.tracking import Bunch, Ring, Tracker

E_S = 2.938272 * giga * eV  # total energy of the synchronous proton


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


@pytest.fixture
def make_tracker():
    """Return a factory of trackers on the default ring with a seeded bunch."""

    def make(ring=None, **bunch):
        bunch = {"E": E_S, "n": 1_000, "seed": 0} | bunch
        return Tracker(Bunch(**bunch), Ring() if ring is None else ring)

    return make
