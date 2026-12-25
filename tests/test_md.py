"""Tests of the machine-development file reader sylt.md."""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.constants import eV, kilo, mega, nano

pytest.importorskip("pandas")

from sylt.md import load_md_data

FIELDS = {  # header line index: (key, value)
    1: ("epoch", 1637000000),
    16: ("n_frames", 3),
    20: ("n_bins", 4),
    22: ("bin_width", 2.5 * nano),
    24: ("turns_frame", 10.0),
    61: ("Vg", 80 * kilo),
    69: ("h", 8),
    75: ("B", 0.5),
    77: ("dBdt", 0.0),
    79: ("R", 100.0),
    81: ("rho", 70.0),
    83: ("gamma_t", 6.1),
    85: ("E0", 938.272 * mega),  # the file states eV
    87: ("q", 1),
    97: ("pickup_sensitivity", 0.25),
}


def test_load_md_data(tmp_path):
    """load_md_data parses the header and reshapes the signal per frame."""
    header = ["0"] * 98
    for line, (_, val) in FIELDS.items():
        header[line] = str(val)
    signal = np.arange(12, dtype=float)
    path = tmp_path / "md.csv"
    path.write_text("\n".join(header + [str(v) for v in signal]) + "\n")

    data = load_md_data(path)
    for key, val in FIELDS.values():
        if key != "E0":
            assert data[key] == val, key
    assert data["E0"] == FIELDS[85][1] * eV  # converted from eV to J at input
    assert_allclose(data["V"], signal.reshape(3, 4), rtol=0, atol=0)
    assert_allclose(data["turns"], [0, 10, 20], rtol=0, atol=0)
    assert_allclose(data["tau"], np.linspace(-0.5, 0.5, 4) * 10 * nano, rtol=1e-12)
