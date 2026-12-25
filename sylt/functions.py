import warnings

import numpy as np
from scipy.special import gamma


def parabolic(x, L):
    y = 3 / (2 * L) * (1 - 4 * x**2 / L**2)
    y[np.abs(x) > L / 2] = 0
    return y


def gaussian(dev, var):
    return np.exp(-1 / 2 * dev * dev / var) / np.sqrt(2 * np.pi * var)


def _exponent(m, mu):
    """Return the binomial exponent m, accepting the deprecated keyword mu."""
    if mu is None:
        return m
    warnings.warn("keyword 'mu' is deprecated; use 'm'", DeprecationWarning, 3)
    return mu


def binomial(x, sig=1, amp=1, x0=0, m=1.1, *, mu=None):
    """Binomial density of exponent m, rms width sig, integral amp, center x0.

    Equals amp * scipy.stats.beta.pdf(x, m + 1, m + 1, x0 - L/2, L), which is 3x slower.
    """
    m = _exponent(m, mu)
    dev = x - x0
    with np.errstate(divide="ignore", invalid="ignore"):
        L = sig * 2 * np.sqrt(3 + 2 * m)
        y = (
            amp
            * 2
            * gamma(3 / 2 + m)
            / (L * np.sqrt(np.pi) * gamma(1 + m))
            * (1 - 4 * dev * dev / L**2) ** m
        )
    y[np.abs(dev) > L / 2] = 0
    return y.real


def binomial_der(x, sig=1, amp=1, x0=0, m=1.1, *, mu=None):
    """Derivative with respect to x of binomial(x, sig, amp, x0, m)."""
    m = _exponent(m, mu)
    dev = x - x0
    L = sig * 2 * np.sqrt(3 + 2 * m)
    with np.errstate(invalid="ignore"):
        dy = (
            -amp
            * 16
            * m
            * dev
            * gamma(m + 3 / 2)
            * (1 - 4 * dev * dev / L**2) ** (m - 1)
            / np.sqrt(np.pi)
            / L**3
            / gamma(m + 1)
        )
    dy[np.abs(dev) > L / 2] = 0
    return dy
