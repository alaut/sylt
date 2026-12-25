import logging
from dataclasses import dataclass
from time import time

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import norm

log = logging.getLogger(__name__)


def limits(x: ArrayLike, n: int = 2) -> NDArray:
    """Return n points evenly spaced from the minimum to the maximum of x."""
    return np.linspace(np.nanmin(x), np.nanmax(x), n)


def centers(x: NDArray) -> NDArray:
    """Return the midpoints of consecutive entries of x, such as bin edges."""
    return (x[1:] + x[:-1]) / 2


def statlim(x: ArrayLike, n: int = 2, N: float = 3) -> NDArray:
    """Return n points evenly spaced over the mean of x plus or minus N rms."""
    mu, sig = norm.fit(x)
    return np.linspace(mu - N * sig, mu + N * sig, n)


@dataclass
class Timer:
    """Context manager that logs the wall time of its block."""

    description: str = ""

    def __enter__(self):
        self.start = time()
        return self

    def __exit__(self, type, value, traceback):
        self.elapsed = time() - self.start
        log.info("%s: %.2f s", self.description, self.elapsed)
