"""Tests of the profile fits in sylt.fitting.

Each fit must recover the parameters of noiseless synthetic profiles.

References
[1] A. J. Laut, "Binomial distribution." [Online]. Available:
    https://alexlaut.com/notes/binomial
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose

import sylt.fitting
from sylt.fitting import (
    fit_binomial,
    fit_gaussian,
    fit_oscillator,
    gauss,
    moments,
    oscillator,
)
from sylt.functions import binomial

x = np.linspace(-150e-9, 150e-9, 301)
SIG = np.array([25e-9, 30e-9, 35e-9])
X0 = np.array([-5e-9, 0.0, 4e-9])
AMP = np.array([1e12, 2e12, 3e12])


def test_moments():
    """moments returns the mean and variance of a Gaussian profile."""
    wide = np.linspace(-300e-9, 300e-9, 601)
    mu, var = moments(wide, gauss(wide, 4e-9, (30e-9) ** 2))
    assert_allclose([mu, var], [4e-9, (30e-9) ** 2], rtol=1e-6, atol=1e-15)


def test_fit_gaussian():
    """fit_gaussian recovers mean, variance and area of Gaussian profiles."""
    Y = np.array([gauss(x, m, s**2, a) for m, s, a in zip(X0, SIG, AMP, strict=True)])
    fit = fit_gaussian(x, Y)
    assert_allclose(fit["x0"], X0, rtol=0, atol=1e-13)
    assert_allclose(fit["var"], SIG**2, rtol=1e-6)
    assert_allclose(fit["amp"], AMP, rtol=1e-6)
    with pytest.deprecated_call():
        assert fit["mu"] is fit["x0"]


def test_fit_binomial():
    """fit_binomial recovers rms width, area and center of binomial profiles [1]."""
    Y = np.array([binomial(x, s, a, c) for s, a, c in zip(SIG, AMP, X0, strict=True)])
    fit = fit_binomial(x, Y)
    assert_allclose(fit["sig"], SIG, rtol=1e-6)
    assert_allclose(fit["amp"], AMP, rtol=1e-6)
    assert_allclose(fit["x0"], X0, rtol=0, atol=1e-13)


def test_fit_binomial_failure_yields_nan_row(monkeypatch):
    """A failed fit returns NaN for that profile and keeps the others."""
    original, calls = sylt.fitting.curve_fit, []

    def flaky(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise RuntimeError("Optimal parameters not found")
        return original(*args, **kwargs)

    monkeypatch.setattr(sylt.fitting, "curve_fit", flaky)
    Y = np.array([binomial(x, s, a) for s, a in zip(SIG, AMP, strict=True)])
    fit = fit_binomial(x, Y)
    assert np.isnan(fit["sig"][1])
    assert_allclose(fit["sig"][[0, 2]], SIG[[0, 2]], rtol=1e-6)


def test_fit_oscillator():
    """fit_oscillator recovers all parameters of a damped cosine."""
    t = np.linspace(0, 20e-3, 2_001)
    truth = {
        "A": 3e-9,
        "omega": 2 * np.pi * 400,
        "offset": 30e-9,
        "phi": 0.3,
        "decay_rate": 80,
    }
    fit = fit_oscillator(t, oscillator(t, **truth))
    for key, val in truth.items():
        assert_allclose(fit[key], val, rtol=1e-6, err_msg=key)
    for old, new in (("mu", "offset"), ("lam", "decay_rate")):
        with pytest.deprecated_call():
            assert fit[old] == fit[new]
