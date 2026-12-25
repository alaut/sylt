import warnings

import numpy as np
from scipy.optimize import curve_fit

from sylt.functions import binomial


class _Result(dict):
    """Fit result that maps deprecated keys to their new names with a warning."""

    def __init__(self, data, aliases):
        super().__init__(data)
        self._aliases = aliases

    def __missing__(self, key):
        if key not in self._aliases:
            raise KeyError(key)
        new = self._aliases[key]
        warnings.warn(
            f"fit key {key!r} is deprecated; use {new!r}", DeprecationWarning, 2
        )
        return self[new]


def oscillator(t, A, omega=0, offset=0, phi=0, decay_rate=0):
    """Damped oscillation A cos(omega t + phi) exp(-decay_rate t) + offset."""
    return A * np.cos(omega * t + phi) * np.exp(-decay_rate * t) + offset


def gauss(x, x0, var, amp=1):
    """Gaussian density of center x0, variance var and integral amp."""
    dev = x - x0
    f = np.exp(-0.5 * dev * dev / var) / np.sqrt(2 * np.pi * var)
    return amp * f


def moments_array(x, y):
    norm = 1 / np.sum(y, -1)
    mu = norm * np.sum(x * y, -1)
    dev = x - mu[:, np.newaxis]
    var = norm * np.sum(y * dev * dev, -1)
    return mu, var


def moments(x, y):
    """compute first and second moment given x-y profile"""
    norm = 1 / np.sum(y)
    mu = norm * np.sum(x * y)
    dev = x - mu
    var = norm * np.sum(y * dev * dev)
    return mu, var


def fit_gaussian(x, Y):
    """given x-y profile, return fit parameters for a gaussian function"""
    MU, VAR = moments_array(x, Y)
    AMP = np.max(Y, -1)
    fit = []
    for y, mu, var, amp in zip(Y, MU, VAR, AMP, strict=True):
        try:
            popt, _ = curve_fit(gauss, x, y, p0=[mu, var, amp])
        except (RuntimeError, ValueError):
            popt = [np.nan, np.nan, np.nan]
        fit.append(popt)
    fit = np.array(fit)
    return _Result({"x0": fit[:, 0], "var": fit[:, 1], "amp": fit[:, 2]}, {"mu": "x0"})


def fit_binomial(x, Y):
    X0, VAR = moments_array(x, Y)
    AMP = np.max(Y, -1)
    fit = []
    for y, x0, var, amp in zip(Y, X0, VAR, AMP, strict=True):
        try:
            p0 = [var**0.5, amp, x0]
            popt, _ = curve_fit(binomial, x, y, p0=p0)
        except (RuntimeError, ValueError):
            popt = [np.nan, np.nan, np.nan]
        fit.append(popt)
    fit = np.array(fit)
    return {"sig": fit[:, 0], "amp": fit[:, 1], "x0": fit[:, 2]}


def fit_oscillator(x, y, omega=None):
    """given damped oscillation y along x, return signal envelope"""

    y0 = np.mean(y)

    if omega is None:
        amp = np.abs(np.fft.rfft(y - y0))
        freq = np.fft.rfftfreq(x.size, d=np.mean(np.gradient(x)))
        omega = 2 * np.pi * freq[amp == amp.max()][0]

    p0 = [np.max(y - y0), omega, y0, 0, 0]
    (A, omega, offset, phi, decay_rate), _ = curve_fit(oscillator, x, y, p0)

    return _Result(
        {
            "A": A,
            "omega": omega,
            "offset": offset,
            "phi": phi,
            "decay_rate": decay_rate,
        },
        {"mu": "offset", "lam": "decay_rate"},
    )
