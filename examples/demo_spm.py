"""Track a mismatched bunch and plot its phase space before and after."""

import logging
import os
from pathlib import Path

import matplotlib.pyplot as plt
from properties import bunch_properties, ring_properties

from sylt.tracking import Bunch, Ring, Tracker

NUM_TURNS = int(os.environ.get("SYLT_NUM_TURNS", 1_000))  # tracked turns
FIGS = Path(__file__).parent / "figs"

logging.basicConfig(level=logging.INFO)
plt.style.use("sylt.sylt")
FIGS.mkdir(exist_ok=True)

ring = Ring(**ring_properties)
bunch = Bunch(
    **bunch_properties,
    n=50_000,  # number of macroparticles
    # N=200e10,  # include intensity effects
    eps=None,  # draw the transverse invariants
)
tracker = Tracker(bunch, ring)
tracker.show("start")

tracker.match(k=0.5)
tracker.show("mismatched")

for _ in range(NUM_TURNS):
    tracker.track()

tracker.clean()
fig, _ = tracker.show("stop")
fig.savefig(FIGS / "demo.png")
