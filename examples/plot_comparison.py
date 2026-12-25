"""Plot and animate the ghost particles stored by demo_comparison.py.

One worker process per CPU core draws a share of the animation frames.
"""

import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PIL import Image
from scipy.constants import eV, mega, nano

FIGS = Path(__file__).parent / "figs"
KEYS = ("SPM", "SPM+SC", "SPM+SC+TM")
FPS = 60  # frames per second of the GIF
plt.style.use("sylt.sylt")


def load(data_dir):
    """Return tau (ns) and w (MeV) of each run, the ghost count and the stride."""
    data = {}
    for key in KEYS:
        with np.load(data_dir / f"{key}.npz") as f:
            data[key] = (f["tau"] / nano, f["w"] / (mega * eV))
            ng, stride = int(f["ng"]), int(f["stride"])
    return data, ng, stride


def draw(data, ng, separatrices, frame):
    """Plot one frame of each run with its separatrix; return the figure and lines."""
    fig = Figure(dpi=plt.rcParams["savefig.dpi"])
    FigureCanvasAgg(fig)
    ax = fig.subplots()
    lines = []
    for i, key in enumerate(KEYS):
        ax.plot([], [], f"C{i}", label=key)
        tau, w = data[key][0][frame], data[key][1][frame]
        lines.append(
            [
                ax.plot(tau[:ng], w[:ng], f"C{i}.", zorder=5 - i)[0],
                ax.plot(tau[ng:], w[ng:], f"C{i},", zorder=2 - i)[0],
            ]
        )
        ts, ws = separatrices[key]
        ax.plot(ts / nano, +ws / (mega * eV), "m-")
        ax.plot(ts / nano, -ws / (mega * eV), "m-")

    ax.set_xlabel(r"$\tau$ (ns)")
    ax.set_ylabel(r"$w$ (MeV)")
    ax.legend()
    return fig, lines


def render(data_dir, separatrices, still, frames):
    """Draw the given frames on the axes of the still frame; return GIF frames."""
    data, ng, _ = load(data_dir)
    fig, lines = draw(data, ng, separatrices, still)
    fig.canvas.draw()
    fig.set_layout_engine("none")  # every frame keeps the layout of the still frame
    images = []
    for frame in frames:
        for key, (ghost, bulk) in zip(KEYS, lines, strict=True):
            tau, w = data[key][0][frame], data[key][1][frame]
            ghost.set_data(tau[:ng], w[:ng])
            bulk.set_data(tau[ng:], w[ng:])
        fig.canvas.draw()
        size = fig.canvas.get_width_height()
        image = Image.frombuffer("RGBA", size, fig.canvas.buffer_rgba()).convert("RGB")
        images.append(image.convert("P", palette=Image.Palette.ADAPTIVE))
    return images


if __name__ == "__main__":
    from demo_comparison import DATA, trackers

    separatrices = {key: tracker.separatrix() for key, tracker in trackers.items()}
    data, ng, stride = load(DATA)
    num_frames = data[KEYS[0]][0].shape[0]
    still = min(2_500 // stride, num_frames - 1)

    FIGS.mkdir(exist_ok=True)
    fig, _ = draw(data, ng, separatrices, still)
    fig.savefig(FIGS / "comparison.png")

    workers = os.cpu_count() or 1
    chunks = np.array_split(np.arange(num_frames), workers)
    with ProcessPoolExecutor(workers) as pool:
        parts = pool.map(partial(render, DATA, separatrices, still), chunks)
        images = [image for part in parts for image in part]
    images[0].save(
        FIGS / "comparison.gif",
        save_all=True,
        append_images=images[1:],
        duration=int(1000 / FPS),
        loop=0,
    )
