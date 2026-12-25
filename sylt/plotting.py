from collections.abc import Mapping, Sequence

import matplotlib.pyplot as plt
import numpy as np
import scipy.special as sp
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from numpy.typing import ArrayLike, NDArray
from scipy.constants import kilo, milli, nano

from sylt.analysis import project, twiss
from sylt.fitting import oscillator
from sylt.functions import binomial


def plot_projections(
    x: ArrayLike,
    y: ArrayLike,
    ax: Axes | None = None,
    bins: int = 100,
    hist_height: float = 5,
) -> tuple[Axes, Axes]:
    """Draw the histograms of x and y on twin axes of ax; return the twins."""

    if ax is None:
        _, ax = plt.subplots(constrained_layout=True)

    axh, axv = ax.twinx(), ax.twiny()

    xc, xh = project(x, bins)
    yc, yh = project(y, bins)

    axh.plot(xc, xh, "k")
    axv.plot(yh, yc, "k")

    axh.set_ylim(0, hist_height * xh.max())
    axv.set_xlim(0, hist_height * yh.max())

    axh.set_axis_off()
    axv.set_axis_off()

    return axh, axv


def plot_phase_space(
    data: Mapping[str, NDArray],
    keys: Sequence[Sequence[str]],
    shape: Sequence[int] | None = None,
    title: str | None = None,
    axes: NDArray | Sequence[Axes] | None = None,
) -> tuple[Figure, NDArray]:
    """Scatter each key pair of data with its rms ellipse; return figure and axes."""
    if axes is None:
        if shape is None:
            shape = [1, len(keys)]
        fig, axes = plt.subplots(*shape, constrained_layout=True, num=title)
    axes = np.atleast_1d(axes).ravel()
    fig = axes[0].figure

    t = np.linspace(0, 2 * np.pi, 50)

    for ax, (k1, k2) in zip(axes, keys, strict=False):
        x1, x2 = data[k1], data[k2]
        ind = np.isfinite(x1) * np.isfinite(x2)

        _, (xr, yr), caption = twiss(x1[ind], x2[ind])

        ax.plot(x1[ind], x2[ind], ",")
        ax.plot(xr(t), yr(t))

        ax.annotate(caption, (0, 0), xycoords="axes fraction")
        ax.annotate(
            k1, (0.5, 0), xycoords="axes fraction", horizontalalignment="center"
        )
        ax.annotate(
            k2,
            (0, 0.5),
            xycoords="axes fraction",
            rotation=90,
            verticalalignment="center",
        )

        plot_projections(x1[ind], x2[ind], ax)

        stats = "\n".join(
            [
                f"mean = ({np.mean(x1[ind]):0.2g}, {np.mean(x2[ind]):0.2g})",
                f"rms = ({np.std(x1[ind]):0.2g}, {np.std(x2[ind]):0.2g})",
            ]
        )

        ax.annotate(stats, (0, 1), xycoords="axes fraction", va="top")

    return fig, axes


def plot_tune(
    DATA: Mapping[str, Mapping[str, NDArray]], ax: Axes | None = None
) -> Axes:
    """Plot mu = Omega/Omega_s against phi_hat, with the single-particle curves."""
    if ax is None:
        _, ax = plt.subplots(num="tune", constrained_layout=True)

    ax.set_ylabel(r"$\mu = \Omega/\Omega_s$")
    ax.set_xlabel(r"$\hat{\phi}$ (rad)")
    ax.set_xlim(0, np.pi)
    ax.set_ylim(0.5, 1.1)

    phi_hat_q = np.linspace(0, np.pi, 300)
    ax.plot(phi_hat_q, 1 - phi_hat_q**2 / 16, "k:")
    ax.plot(phi_hat_q, np.pi / (2 * sp.ellipk(np.sin(phi_hat_q / 2) ** 2)), "k-")

    for i, (key, data) in enumerate(DATA.items()):
        ax.plot(data["phi_hat"], data["mu"], ".", alpha=0.33)
        ax.plot([], [], f"C{i}.", label=key)

    ax.legend(loc="upper right")
    return ax


def plot_waterfall(
    tau: NDArray, t: NDArray, lam: NDArray, fit: Mapping, ax: Axes | None = None
) -> Axes:
    """Plot the measured profiles and their binomial fits, offset by time t."""
    if ax is None:
        _, ax = plt.subplots(constrained_layout=True)
    series = (
        (r"$\lambda(\tau)$", lam.T, "-"),
        ("binomial", binomial(tau[:, np.newaxis], **fit["binomial"]), ":"),
    )
    k = t.max() / (3 * lam.max())
    ind = np.arange(0, t.size, int(t.size / 20))
    for key, y, linespec in series:
        ax.plot(tau / nano, (t + k * y)[:, ind] / milli, linespec)
        ax.plot([], [], f"k{linespec}", label=key)
    ax.set_xlabel(r"$\tau$ (ns)")
    ax.set_ylabel(r"$t$ (ms)")
    ax.set_xlim(np.mean(4 * fit["binomial"]["sig"]) / nano * np.array([-0.75, 0.75]))
    ax.legend(loc="upper right")
    return ax


def plot_contour(
    tau: NDArray, t: NDArray, lam: NDArray, fit: Mapping, ax: Axes | None = None
) -> Axes:
    """Plot the profiles lam(t, tau) as a color map with the centroid <tau>(t)."""
    if ax is None:
        _, ax = plt.subplots(constrained_layout=True)
    pcm = ax.pcolormesh(t / milli, tau / nano, lam.T, cmap="Blues", shading="auto")
    ax.figure.colorbar(pcm, ax=ax, label=r"$\lambda(\tau)$")
    ax.plot(
        t / milli, fit["gaussian"]["x0"] / nano, "k-", label=r"$\langle\tau\rangle(t)$"
    )
    N_b = np.mean(np.sum(np.gradient(tau) * lam, -1))
    ax.annotate(
        rf"$\langle N_b\rangle$ = {N_b:0.2e}", xy=(0, 0), xycoords="axes fraction"
    )
    x0, sig = fit["gaussian"]["x0"], fit["gaussian"]["var"] ** 0.5
    ax.set_ylim(np.mean(x0 + 3 * sig) / nano, np.mean(x0 - 3 * sig) / nano)
    ax.set_xlabel(r"$t$ (ms)")
    ax.set_ylabel(r"$\tau$ (ns)")
    return ax


def plot_decay(t: NDArray, fit: Mapping, ax: Axes | None = None) -> Axes:
    """Plot the fitted rms bunch length sigma_tau(t) and its damped oscillation."""
    if ax is None:
        _, ax = plt.subplots(constrained_layout=True)
    osc = fit["oscillator"]
    A, omega, phi = osc["A"], osc["omega"], osc["phi"]
    offset, decay_time = osc["offset"], 1 / osc["decay_rate"]
    signal = oscillator(t, **osc)
    env = oscillator(t, A=A, decay_rate=osc["decay_rate"])

    base, amp = f"{offset / nano:0.3g}", f"{A / nano:0.3g}"
    envelope = rf"\exp(-t/{decay_time / milli:0.3g})"
    carrier = rf"\cos({omega / kilo:0.3g}t{phi:+0.3g})"
    series = (
        (r"$\sigma_\tau(t)$", fit["binomial"]["sig"], "."),
        (f"${base}+{amp}{envelope}{carrier}$", signal, "-"),
        (f"${base}+{amp}{envelope}$", offset + env, ":"),
        (f"${base}-{amp}{envelope}$", offset - env, ":"),
    )
    for key, y, linespec in series:
        ax.plot(t / milli, y / nano, linespec, label=key)
    ax.set_xlim(t.min() / milli, t.max() / milli)
    ax.set_xlabel(r"$t$ (ms)")
    ax.set_ylabel(r"$\sigma_\tau$ (ns)")
    ax.legend(loc="upper right")
    return ax


def plot_bunch_profiles(
    tau: NDArray,
    t: NDArray,
    lam: NDArray,
    fit: Mapping,
    waterfall: bool = True,
    contour: bool = True,
    decay: bool = True,
) -> dict[str, Figure]:
    """Return a dict of new figures from plot_waterfall, plot_contour, plot_decay."""
    figs = {}
    if waterfall:
        figs["waterfall"] = plot_waterfall(tau, t, lam, fit).figure
    if contour:
        figs["contour"] = plot_contour(tau, t, lam, fit).figure
    if decay:
        figs["decay"] = plot_decay(t, fit).figure

    return figs
