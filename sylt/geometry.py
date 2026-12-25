import numpy as np


def bivariate_binomial(a, b, n, mu=1):
    """Sample n points whose x and y projections are binomial of exponent mu.

    The density is proportional to (1 - rho^2/rho_hat^2)^(mu - 1/2) with
    rho^2 = x^2/a^2 + y^2/b^2 and rho_hat^2 = 2 mu + 3, so the projections have
    rms widths a and b. rho^2/rho_hat^2 follows Beta(1, mu + 1/2).
    """
    rho = np.sqrt((2 * mu + 3) * np.random.beta(1, mu + 0.5, n))
    th = np.random.uniform(-np.pi, np.pi, n)
    x = a * rho * np.cos(th)
    y = b * rho * np.sin(th)
    return x, y
