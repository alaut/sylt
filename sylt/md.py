import os
from typing import Any

import numpy as np
from scipy.constants import eV


def load_md_data(filename: str | os.PathLike, skip_rows: int = 98) -> dict[str, Any]:
    """Parse a machine-development profile file: header fields, tau, turns and V.

    V has shape (frames, bins); E0 is in joules and tau in seconds.
    """

    import pandas as pd  # optional dependency: pip install sylt[md]

    with open(filename) as file:
        header = [next(file).strip() for _ in range(skip_rows)]

    V_scope = pd.read_csv(filename, header=skip_rows - 1)
    V_scope = np.array(V_scope)[:, 0]

    data = {
        "epoch": int(header[1]),
        "n_frames": int(header[16]),
        "n_bins": int(header[20]),
        "bin_width": float(header[22]),
        "turns_frame": float(header[24]),
        "Vg": float(header[61]),
        "h": int(header[69]),
        "B": float(header[75]),
        "dBdt": float(header[77]),
        "R": float(header[79]),
        "rho": float(header[81]),
        "gamma_t": float(header[83]),
        "E0": float(header[85]) * eV,  # the file states the rest energy in eV
        "q": int(header[87]),
        "pickup_sensitivity": float(header[97]),
    }

    data["tau"] = (
        np.linspace(-0.5, 0.5, data["n_bins"]) * data["bin_width"] * data["n_bins"]
    )
    data["turns"] = np.arange(data["n_frames"]) * data["turns_frame"]
    data["V"] = np.reshape(V_scope, (data["n_frames"], data["n_bins"]))

    return data
