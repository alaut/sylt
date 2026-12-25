"""Tests of sylt.analysis.

References
[1] E. D. Courant and H. S. Snyder, "Theory of the alternating-gradient
    synchrotron," Ann. Phys., vol. 3, no. 1, pp. 1-48, 1958.
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.constants import micro, milli, nano

from sylt.analysis import (
    analyze_bunch_profiles,
    compute_synchrotron_frequency,
    covariance_ellipse,
    twiss,
)
from sylt.functions import binomial


def sample_with_covariance(cov, n=10_000, seed=0):
    """Return points whose sample covariance equals cov to rounding."""
    z = np.random.default_rng(seed).standard_normal((2, n))
    z -= z.mean(axis=1, keepdims=True)
    z = np.linalg.solve(np.linalg.cholesky(np.cov(z)), z)
    return np.linalg.cholesky(cov) @ z


def test_twiss():
    """twiss returns eps, alpha, beta, gamma of the covariance eps [[beta, -alpha],
    [-alpha, gamma]] [1]."""
    eps, alpha, beta = 2 * micro, -1.5, 12.0
    gamma = (1 + alpha**2) / beta
    x, xp = sample_with_covariance(eps * np.array([[beta, -alpha], [-alpha, gamma]]))
    params, (ex, ey), _ = twiss(x, xp)
    assert_allclose(
        [params["emittance"], params["alpha"], params["beta"], params["gamma"]],
        [eps, alpha, beta, gamma],
        rtol=1e-10,
    )
    assert callable(ex)
    assert callable(ey)


def test_covariance_ellipse():
    """The semi-axes are the square roots of the covariance eigenvalues."""
    cov = np.array([[4.0, 1.2], [1.2, 1.0]])
    ellipse = covariance_ellipse(cov)
    assert_allclose(
        [ellipse["b"], ellipse["a"]], np.sqrt(np.linalg.eigvalsh(cov)), rtol=1e-12
    )


@pytest.mark.parametrize(
    "signal",
    [
        lambda p: np.cos(p),
        lambda p: np.sin(p),
        lambda p: 5 + np.sin(p),
    ],
    ids=["cos", "sin", "offset"],
)
def test_synchrotron_frequency(signal):
    """The FFT peak recovers a frequency on bin 37 for any phase or offset."""
    T, turns = 1 * micro, 4_096
    f_0 = 37 / (turns * T)
    tau = 1 * nano * signal(2 * np.pi * f_0 * T * np.arange(turns))[:, None]
    tau_hat, f = compute_synchrotron_frequency(tau, T)
    assert_allclose(f, f_0, rtol=1e-12)
    assert_allclose(tau_hat, tau.max(axis=0), rtol=0, atol=0)


def test_analyze_bunch_profiles():
    """analyze_bunch_profiles recovers the oscillation of the bunch length."""
    tau = np.linspace(-150 * nano, 150 * nano, 301)
    t = np.linspace(0, 10 * milli, 400)
    sig = 30 * nano + 3 * nano * np.cos(2 * np.pi * 500 * t) * np.exp(-50 * t)
    lam = np.array([binomial(tau, s, 2e12) for s in sig])
    fit = analyze_bunch_profiles(tau, t, lam)
    assert set(fit) == {"gaussian", "oscillator", "binomial"}
    assert_allclose(fit["binomial"]["sig"], sig, rtol=1e-6)
    assert_allclose(fit["oscillator"]["omega"], 2 * np.pi * 500, rtol=1e-6)
