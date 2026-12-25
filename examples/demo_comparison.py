"""Track ghost particles with SPM, SPM+SC and SPM+SC+TM; store every 20th turn.

Ghost particles start at w = 0 between the bucket center and its edge. The
bunch moments stay frozen at their initial values, so the space-charge voltage
does not depend on where the ghost particles sit.
"""

import logging
import os
from pathlib import Path

import numpy as np
from properties import bunch_properties, ring_properties

from sylt.tracking import Bunch, Ring, Tracker

NUM_TURNS = int(os.environ.get("SYLT_NUM_TURNS", 5_000))  # tracked turns
DEVICE = os.environ.get("SYLT_DEVICE")  # "cpu" or "cuda"; None selects by size
STRIDE = 20  # turns between stored frames
N = 200e10  # bunch intensity
n = 30_000  # number of macroparticles
ng = n - 1_000  # number of ghost particles
DATA = Path(__file__).parent / "data"

ring = Ring(**ring_properties)
trackers = {
    "SPM": Tracker(Bunch(**bunch_properties, n=n), ring, device=DEVICE),
    "SPM+SC": Tracker(Bunch(**bunch_properties, n=n, N=N), ring, device=DEVICE),
    "SPM+SC+TM": Tracker(
        Bunch(**bunch_properties, n=n, N=N, eps=None), ring, device=DEVICE
    ),
}

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    DATA.mkdir(exist_ok=True)
    rng = np.random.default_rng()
    stops = range(1, NUM_TURNS + 1, STRIDE)  # turn count at each stored frame

    for key, tracker in trackers.items():
        bunch = tracker.bunch
        bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True
        bunch.w[:ng] = 0
        bunch.tau[:ng] = rng.choice(np.linspace(0, 1, 300) * tracker.tau_hat, ng)

        data = np.empty((2, len(stops), n))
        turn = 0
        for frame, stop in enumerate(stops):
            tracker.track(turns=stop - turn)
            turn = stop
            data[:, frame] = bunch.tau, bunch.w
        if NUM_TURNS > turn:
            tracker.track(turns=NUM_TURNS - turn)

        data[:, :, tracker.clean(bunch.tau, bunch.w)] = np.nan

        np.savez(
            DATA / key,
            tau=data[0],
            w=data[1],
            N=bunch.N,
            eps=bunch.eps,
            stride=STRIDE,
            ng=ng,
            **ring_properties,
            **bunch_properties,
        )
        logging.info("%s: wrote %s.npz", key, DATA / key)
