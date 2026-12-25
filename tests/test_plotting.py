"""Smoke tests of the plot functions, rendered off-screen."""

import numpy as np

from sylt.analysis import analyze_bunch_profiles
from sylt.functions import binomial
from sylt.plotting import plot_bunch_profiles, plot_phase_space, plot_tune


def test_plot_phase_space():
    """plot_phase_space returns one axes per subplot for any grid shape."""
    rng = np.random.default_rng(0)
    data = {"x": rng.standard_normal(500), "y": rng.standard_normal(500)}
    fig, axes = plot_phase_space(data, [["x", "y"]])
    assert axes.shape == (1,)
    fig, axes = plot_phase_space(data, [["x", "y"], ["y", "x"]], shape=(2, 2))
    assert axes.shape == (4,)
    fig.canvas.draw()


def test_plot_tune(make_tracker):
    """plot_tune draws on the given axes and returns them."""
    import matplotlib.pyplot as plt

    _, ax = plt.subplots()
    data = {"SPM": {"phi_hat": np.linspace(0.1, 3, 20), "mu": np.ones(20)}}
    assert plot_tune(data, ax=ax) is ax
    ax.figure.canvas.draw()


def test_plot_bunch_profiles():
    """plot_bunch_profiles returns the waterfall, contour and decay figures."""
    tau = np.linspace(-150e-9, 150e-9, 301)
    t = np.linspace(0, 10e-3, 400)
    sig = 30e-9 + 3e-9 * np.cos(2 * np.pi * 500 * t) * np.exp(-50 * t)
    lam = np.array([binomial(tau, s, 2e12) for s in sig])
    figs = plot_bunch_profiles(tau, t, lam, analyze_bunch_profiles(tau, t, lam))
    assert set(figs) == {"waterfall", "contour", "decay"}
    for fig in figs.values():
        fig.canvas.draw()


def test_tracker_show(make_tracker):
    """Tracker.show draws four phase-space projections with the separatrix."""
    tracker = make_tracker(sig_eps=1e-6, eps=None)
    fig, axes = tracker.show("test")
    assert axes.shape == (4,)
    fig.canvas.draw()
