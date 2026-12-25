"""Tests of the binomial line density in sylt.functions.

References
[1] F. W. J. Olver et al., Eds., NIST Digital Library of Mathematical Functions,
    sec. 5.12, "Beta function." [Online]. Available: https://dlmf.nist.gov/5.12
[2] A. J. Laut, "Binomial distribution." [Online]. Available:
    https://alexlaut.com/notes/binomial
[3] SciPy, "scipy.stats.beta." [Online]. Available:
    https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.beta.html
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy import stats
from scipy.constants import nano

from sylt.functions import binomial, binomial_der

EXPONENTS = [0.5, 1.0, 1.1, 2.0, 5.0]


@pytest.mark.parametrize("m", EXPONENTS)
def test_binomial_moments(m):
    """binomial has integral amp, mean x0 and rms width sig [1], [2]."""
    sig, amp, x0 = 2.0, 3.0, 0.5
    half = sig * np.sqrt(2 * m + 3)
    x = np.linspace(x0 - half, x0 + half, 200_001)
    y = binomial(x, sig=sig, amp=amp, x0=x0, m=m)
    area = np.trapezoid(y, x)
    mean = np.trapezoid(x * y, x) / area
    rms = np.sqrt(np.trapezoid((x - mean) ** 2 * y, x) / area)
    assert_allclose([area, mean, rms], [amp, x0, sig], rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize("m", EXPONENTS)
def test_binomial_equals_scaled_beta(m):
    """binomial is the Beta(m + 1, m + 1) density on [x0 - L/2, x0 + L/2] [2], [3].

    L = 2 sig sqrt(2m + 3) is the full width; scipy.stats.beta is the reference.
    """
    sig, amp, x0 = 30 * nano, 2e12, 1 * nano
    L = 2 * sig * np.sqrt(2 * m + 3)
    x = np.linspace(x0 - 0.6 * L, x0 + 0.6 * L, 1001)
    expected = amp * stats.beta.pdf(x, m + 1, m + 1, loc=x0 - L / 2, scale=L)
    assert_allclose(binomial(x, sig, amp, x0, m), expected, rtol=1e-12, atol=0)


@pytest.mark.parametrize("m", EXPONENTS)
def test_binomial_support(m):
    """binomial vanishes outside |x - x0| <= sig sqrt(2m + 3) [2]."""
    half = np.sqrt(2 * m + 3)
    x = np.array([-1.001, 1.001, -3, 3]) * half
    assert_allclose(binomial(x, m=m), 0, rtol=0, atol=0)
    assert_allclose(binomial_der(x, m=m), 0, rtol=0, atol=0)


@pytest.mark.parametrize("m", [1.1, 2.0, 5.0])
def test_binomial_der(m):
    """binomial_der matches central differences of binomial, error O(h^2)."""
    half = np.sqrt(2 * m + 3)
    x = np.linspace(-half, half, 400_001)
    numeric = np.gradient(binomial(x, m=m), x)
    inside = np.abs(x) < 0.9 * half
    assert_allclose(binomial_der(x, m=m)[inside], numeric[inside], rtol=0, atol=1e-6)


def test_deprecated_exponent_keyword():
    """The keyword mu warns and equals m."""
    x = np.linspace(-3, 3, 11)
    with pytest.warns(DeprecationWarning, match="'mu' is deprecated"):
        old = binomial(x, mu=2.0)
    assert_allclose(old, binomial(x, m=2.0), rtol=0, atol=0)
