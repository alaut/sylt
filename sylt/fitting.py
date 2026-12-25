import warnings

import numpy as np
from numpy.typing import ArrayLike, NDArray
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


def oscillator(
    t: ArrayLike,
    A: float,
    omega: float = 0,
    offset: float = 0,
    phi: float = 0,
    decay_rate: float = 0,
) -> NDArray:
    """Damped oscillation A cos(omega t + phi) exp(-decay_rate t) + offset."""
    return A * np.cos(omega * t + phi) * np.exp(-decay_rate * t) + offset


def gauss(x: ArrayLike, x0: float, var: float, amp: float = 1) -> NDArray:
    """Gaussian density of center x0, variance var and integral amp."""
    dev = x - x0
    f = np.exp(-0.5 * dev * dev / var) / np.sqrt(2 * np.pi * var)
    return amp * f


def moments_array(x: NDArray, y: NDArray) -> tuple[NDArray, NDArray]:
    """Return the mean and the variance of x weighted by each row of y."""
    norm = 1 / np.sum(y, -1)
    x0 = norm * np.sum(x * y, -1)
    dev = x - x0[:, np.newaxis]
    var = norm * np.sum(y * dev * dev, -1)
    return x0, var


def moments(x: NDArray, y: NDArray) -> tuple[float, float]:
    """Return the mean and the variance of x weighted by the profile y."""
    norm = 1 / np.sum(y)
    x0 = norm * np.sum(x * y)
    dev = x - x0
    var = norm * np.sum(y * dev * dev)
    return x0, var


def fit_gaussian(x: NDArray, Y: NDArray) -> dict[str, NDArray]:
    """Fit gauss to each row of Y; return x0, var and amp, NaN where a fit fails."""
    X0, VAR = moments_array(x, Y)
    AMP = np.max(Y, -1)
    fit = []
    for y, x0, var, amp in zip(Y, X0, VAR, AMP, strict=True):
        try:
            popt, _ = curve_fit(gauss, x, y, p0=[x0, var, amp])
        except (RuntimeError, ValueError):
            popt = [np.nan, np.nan, np.nan]
        fit.append(popt)
    fit = np.array(fit)
    return _Result({"x0": fit[:, 0], "var": fit[:, 1], "amp": fit[:, 2]}, {"mu": "x0"})


def fit_binomial(x: NDArray, Y: NDArray) -> dict[str, NDArray]:
    """Fit binomial to each row of Y; return sig, amp and x0, NaN where a fit fails."""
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


def fit_oscillator(
    x: NDArray, y: NDArray, omega: float | None = None
) -> dict[str, float]:
    """Fit oscillator to y(x); the start value of omega is the FFT peak unless given."""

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
