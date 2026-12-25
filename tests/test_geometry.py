"""Tests of the bunch sampler sylt.geometry.bivariate_binomial.

References
[1] F. W. J. Olver et al., Eds., NIST Digital Library of Mathematical Functions,
    sec. 5.12, "Beta function." [Online]. Available: https://dlmf.nist.gov/5.12
[2] A. J. Laut, "Binomial distribution." [Online]. Available:
    https://alexlaut.com/notes/binomial
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy import stats

from sylt.geometry import bivariate_binomial

N_SAMPLES = 400_000


@pytest.mark.parametrize("m", [0.5, 1.0, 1.1, 2.0, 5.0])
def test_projection_rms(m):
    """The projections have rms widths a and b and support a sqrt(2m + 3) [2].

    The tolerance is five standard errors of the sample rms at 4e5 samples.
    """
    a, b = 2.0, 0.5
    x, y = bivariate_binomial(a, b, N_SAMPLES, m=m, rng=1)
    assert_allclose([x.std(), y.std()], [a, b], rtol=5e-3, atol=0)
    assert np.abs(x).max() <= a * np.sqrt(2 * m + 3)
    assert np.abs(y).max() <= b * np.sqrt(2 * m + 3)


@pytest.mark.parametrize("m", [0.5, 1.1, 2.0])
def test_projection_distribution(m):
    """x/L + 1/2 follows Beta(m + 1, m + 1), L = 2a sqrt(2m + 3) [1], [2].

    A Kolmogorov-Smirnov test at 4e5 samples must not reject at p = 0.01.
    """
    a = 2.0
    x, _ = bivariate_binomial(a, 1.0, N_SAMPLES, m=m, rng=2)
    L = 2 * a * np.sqrt(2 * m + 3)
    result = stats.kstest(x, stats.beta(m + 1, m + 1, loc=-L / 2, scale=L).cdf)
    assert result.pvalue > 0.01


def test_seed_reproducible():
    """Equal seeds yield equal samples; different seeds differ."""
    first = bivariate_binomial(1.0, 1.0, 100, rng=7)
    second = bivariate_binomial(1.0, 1.0, 100, rng=7)
    other = bivariate_binomial(1.0, 1.0, 100, rng=8)
    assert_allclose(first, second, rtol=0, atol=0)
    assert not np.allclose(first[0], other[0])
