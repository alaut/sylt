"""Smoke test of the benchmark driver sylt.sylt.benchmark_bunch_profiles."""

import numpy as np

from sylt.functions import binomial
from sylt.sylt import benchmark_bunch_profiles


def test_benchmark_bunch_profiles():
    """The driver fits measured profiles and tracks a matched bunch."""
    tau = np.linspace(-150e-9, 150e-9, 301)
    t = np.linspace(0, 10e-3, 400)
    sig = 30e-9 + 3e-9 * np.cos(2 * np.pi * 500 * t) * np.exp(-50 * t)
    lam = np.array([binomial(tau, s, 2e12) for s in sig])
    out = benchmark_bunch_profiles(tau, t, lam, sig_eps=1e-6, show=False, NUM_TURNS=40)
    assert set(out) == {"exp", "SC+TM"}
    assert np.isfinite(out["SC+TM"]["fit"]["binomial"]["sig"]).all()
