"""Tests of the benchmark driver sylt.sylt.benchmark_bunch_profiles."""

import functools

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.constants import micro, milli, nano

import sylt.sylt
from sylt.functions import binomial
from sylt.tracking import Bunch, Tracker

TAU = np.linspace(-150 * nano, 150 * nano, 301)
T = np.linspace(0, 10 * milli, 400)
SIG = 30 * nano + 3 * nano * np.cos(2 * np.pi * 500 * T) * np.exp(-50 * T)
LAM = np.array([binomial(TAU, s, 2e12) for s in SIG])


def test_benchmark_fits_measured_profiles():
    """Without tracking, the driver recovers the synthetic bunch-length oscillation."""
    out = sylt.sylt.benchmark_bunch_profiles(
        TAU, T, LAM, sig_eps=1 * micro, NUM_TURNS=0
    )
    assert set(out) == {"exp"}
    assert out["exp"]["lam"] is LAM
    fit = out["exp"]["fit"]
    assert_allclose(fit["binomial"]["sig"], SIG, rtol=1e-6)
    assert_allclose(fit["oscillator"]["omega"], 2 * np.pi * 500, rtol=1e-6)


@pytest.mark.slow
def test_benchmark_tracks_matched_bunch(monkeypatch):
    """The driver tracks a seeded bunch for 2000 turns and fits its profiles."""
    monkeypatch.setattr(sylt.sylt, "Bunch", functools.partial(Bunch, seed=0))
    out = sylt.sylt.benchmark_bunch_profiles(
        TAU, T, LAM, sig_eps=1 * micro, NUM_TURNS=2_000
    )
    assert set(out) == {"exp", "SC+TM"}
    sim = out["SC+TM"]
    assert sim["lam"].shape == (2_000, sim["tau"].size)
    assert isinstance(sim["tracker"], Tracker)
    fit = sim["fit"]
    assert np.isfinite(fit["binomial"]["sig"]).all()
    assert np.isfinite(fit["oscillator"]["omega"])
