import numpy as np
from numpy.typing import NDArray

from sylt.functions import _exponent


def bivariate_binomial(
    a: float,
    b: float,
    n: int,
    m: float = 1,
    *,
    mu: float | None = None,
    rng: int | np.random.Generator | None = None,
) -> tuple[NDArray, NDArray]:
    """Sample n points whose x and y projections are binomial of exponent m.

    The density is proportional to (1 - rho^2/rho_hat^2)^(m - 1/2) with
    rho^2 = x^2/a^2 + y^2/b^2 and rho_hat^2 = 2m + 3, so the projections have
    rms widths a and b. rho^2/rho_hat^2 follows Beta(1, m + 1/2). rng is a seed
    or a numpy Generator.
    """
    m = _exponent(m, mu)
    rng = np.random.default_rng(rng)
    rho = np.sqrt((2 * m + 3) * rng.beta(1, m + 0.5, n))
    th = rng.uniform(-np.pi, np.pi, n)
    x = a * rho * np.cos(th)
    y = b * rho * np.sin(th)
    return x, y
