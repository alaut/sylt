"""Compare synchrotron frequency against amplitude for SPM, SPM+SC and SPM+SC+TM."""

import logging
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from properties import bunch_properties, ring_properties

from sylt.analysis import compute_synchrotron_frequency
from sylt.plotting import plot_tune
from sylt.tracking import Bunch, Ring, Tracker

NUM_TURNS = int(os.environ.get("SYLT_NUM_TURNS", 500_000))  # tracked turns
N = 400e10  # bunch intensity
n = 500  # number of macroparticles
FIGS = Path(__file__).parent / "figs"

logging.basicConfig(level=logging.INFO)
plt.style.use("sylt.sylt")
FIGS.mkdir(exist_ok=True)

ring = Ring(**ring_properties)
trackers = {
    "SPM": Tracker(Bunch(**bunch_properties, n=n), ring),
    "SPM+SC": Tracker(Bunch(**bunch_properties, n=n, N=N), ring),
    "SPM+SC+TM": Tracker(Bunch(**bunch_properties, n=n, N=N, eps=None), ring),
}

results = {}
for key, tracker in trackers.items():
    bunch = tracker.bunch
    bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True

    tau = np.empty((NUM_TURNS, n))
    for turn in range(NUM_TURNS):
        tracker.track()
        tau[turn] = bunch.tau

    tau_hat, f = compute_synchrotron_frequency(tau, tracker.T)
    results[key] = {
        "phi_hat": ring.h * tracker.omega * tau_hat,
        "mu": 2 * np.pi * f / tracker.Omega.real,
    }
    logging.info("%s: tracked %d turns", key, NUM_TURNS)

ax = plot_tune(results)
for ext in ["png", "pdf", "svg"]:
    ax.figure.savefig(FIGS / f"tune.{ext}")
plt.show()
