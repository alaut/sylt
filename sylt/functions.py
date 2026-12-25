import math
import warnings

import numpy as np
import torch
from numpy.typing import ArrayLike, NDArray
from scipy.special import gamma


def parabolic(x: NDArray, L: float) -> NDArray:
    """Parabolic density of full length L and unit integral, zero for |x| > L/2."""
    y = 3 / (2 * L) * (1 - 4 * x**2 / L**2)
    y[np.abs(x) > L / 2] = 0
    return y


def gaussian(dev: ArrayLike, var: float) -> NDArray:
    """Normal density of variance var at the deviation dev from the mean."""
    return np.exp(-1 / 2 * dev * dev / var) / np.sqrt(2 * np.pi * var)


def _exponent(m, mu):
    """Return the binomial exponent m, accepting the deprecated keyword mu."""
    if mu is None:
        return m
    warnings.warn("keyword 'mu' is deprecated; use 'm'", DeprecationWarning, 3)
    return mu


def binomial(
    x: NDArray,
    sig: float = 1,
    amp: float = 1,
    x0: float = 0,
    m: float = 1.1,
    *,
    mu: float | None = None,
) -> NDArray:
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


def binomial_der(
    x: ArrayLike | torch.Tensor,
    sig: float | torch.Tensor = 1,
    amp: float = 1,
    x0: float | torch.Tensor = 0,
    m: float = 1.1,
    *,
    mu: float | None = None,
) -> NDArray | torch.Tensor:
    """Derivative with respect to x of binomial(x, sig, amp, x0, m).

    A torch tensor x gives a tensor on its device; any other x gives an ndarray.
    """
    m = _exponent(m, mu)
    if not isinstance(x, torch.Tensor):
        x = np.asarray(x, dtype=float)
    xp = torch if isinstance(x, torch.Tensor) else np
    c_m = float(16 * m * gamma(m + 3 / 2) / (np.sqrt(np.pi) * gamma(m + 1)))
    dev = x - x0
    L = 2 * sig * math.sqrt(3 + 2 * m)
    with np.errstate(divide="ignore", invalid="ignore"):
        dy = (-amp * c_m / L**3) * dev * (1 - (4 / L**2) * dev * dev).clip(0) ** (m - 1)
    if m > 1:  # the clipped base already vanishes outside |dev| <= L/2
        return dy
    return xp.where(xp.abs(dev) > L / 2, 0.0, dy)
