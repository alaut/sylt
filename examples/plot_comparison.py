"""Plot and animate the ghost particles stored by demo_comparison.py."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from demo_comparison import DATA, trackers
from matplotlib.animation import FuncAnimation
from scipy.constants import eV, mega, nano

FIGS = Path(__file__).parent / "figs"
plt.style.use("sylt.sylt")
FIGS.mkdir(exist_ok=True)

data = {}
for key in trackers:
    with np.load(DATA / f"{key}.npz") as f:
        data[key] = {"tau": f["tau"] / nano, "w": f["w"] / (mega * eV)}
        stride, ng = int(f["stride"]), int(f["ng"])
num_frames = data["SPM"]["tau"].shape[0]

fig, ax = plt.subplots(num="comparison")
artists = []


def init(frame):
    for i, (key, tracker) in enumerate(trackers.items()):
        ax.plot([], [], f"C{i}", label=key)
        tau, w = data[key]["tau"][frame], data[key]["w"][frame]
        artists.append(
            [
                ax.plot(tau[:ng], w[:ng], f"C{i}.", zorder=5 - i)[0],
                ax.plot(tau[ng:], w[ng:], f"C{i},", zorder=2 - i)[0],
            ]
        )
        ts, ws = tracker.separatrix()
        ax.plot(ts / nano, +ws / (mega * eV), "m-")
        ax.plot(ts / nano, -ws / (mega * eV), "m-")

    ax.set_xlabel(r"$\tau$ (ns)")
    ax.set_ylabel(r"$w$ (MeV)")
    ax.legend()


def update(frame):
    for key, (ghost, bulk) in zip(trackers, artists, strict=True):
        tau, w = data[key]["tau"][frame], data[key]["w"][frame]
        ghost.set_data(tau[:ng], w[:ng])
        bulk.set_data(tau[ng:], w[ng:])
    return [line for pair in artists for line in pair]


init(min(2_500 // stride, num_frames - 1))
fig.savefig(FIGS / "comparison.png")

ani = FuncAnimation(fig, update, frames=range(num_frames), blit=True, interval=0)
ani.save(FIGS / "comparison.gif", writer="pillow", fps=60)
plt.show()
