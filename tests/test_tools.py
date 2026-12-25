"""Tests of sylt.tools."""

import logging

import numpy as np
from numpy.testing import assert_allclose

from sylt.tools import Timer, centers, limits, statlim


def test_centers_and_limits():
    """centers returns midpoints; limits spans the finite range."""
    assert_allclose(centers(np.array([0.0, 1.0, 3.0])), [0.5, 2.0], rtol=0, atol=0)
    assert_allclose(limits(np.array([2.0, np.nan, -1.0]), 3), [-1, 0.5, 2], rtol=0)


def test_statlim():
    """statlim spans mean -+ N standard deviations."""
    x = np.array([-1.0, 1.0])
    assert_allclose(statlim(x, n=3, N=2), [-2, 0, 2], rtol=0, atol=1e-15)


def test_timer_logs(caplog):
    """Timer stores the duration and logs it at level INFO."""
    with caplog.at_level(logging.INFO, logger="sylt.tools"), Timer("step") as timer:
        pass
    assert timer.elapsed >= 0
    assert "step" in caplog.text
