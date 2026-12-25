import matplotlib.pyplot as plt
import numpy as np
import scipy.special as sp
from scipy.constants import kilo, milli, nano

from sylt.analysis import project, twiss
from sylt.fitting import oscillator
from sylt.functions import binomial


def plot_projections(x, y, ax=None, bins=100, hist_height=5):
    """plot projections of x, y distribution on a given axes"""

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


def plot_phase_space(data, keys, shape=None, title=None):
    """plots phase space distributions given data and keys"""

    if shape is None:
        shape = [1, len(keys)]

    fig, axes = plt.subplots(*shape, constrained_layout=True, num=title)

    axes = np.atleast_1d(axes).ravel()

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
                rf"$\mu$=({np.mean(x1[ind]):0.2g}, {np.mean(x2[ind]):0.2g})",
                rf"$\sigma$=({np.std(x1[ind]):0.2g}, {np.std(x2[ind]):0.2g})",
            ]
        )

        ax.annotate(stats, (0, 1), xycoords="axes fraction", va="top")

    return fig, axes


def plot_tune(DATA, ax=None):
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


def plot_bunch_profiles(tau, t, lam, fit, waterfall=True, contour=True, decay=True):
    """plot bunch length oscillations from longitudinal profile evolution"""

    signal = oscillator(t, **fit["oscillator"])
    env = oscillator(
        t, A=fit["oscillator"]["A"], decay_rate=fit["oscillator"]["decay_rate"]
    )
    N = np.sum(np.gradient(tau) * lam, -1)

    figs = {}

    if waterfall:
        series = (
            (r"$\lambda(\tau)$", lam.T, "-"),
            ("binomial", binomial(tau[:, np.newaxis], **fit["binomial"]), ":"),
        )

        k = t.max() / (3 * lam.max())
        ind = np.arange(0, t.size, int(t.size / 20))

        figs["waterfall"], ax1 = plt.subplots(constrained_layout=True)
        for key, y, linespec in series:
            ax1.plot(tau / nano, (t + k * y)[:, ind] / milli, linespec)
            ax1.plot([], [], f"k{linespec}", label=key)
        ax1.set_xlabel(r"$\tau$ (ns)")
        ax1.set_ylabel(r"$t$ (ms)")
        ax1.set_xlim(
            np.mean(4 * fit["binomial"]["sig"]) / nano * np.array([-0.75, 0.75])
        )
        ax1.legend(loc="upper right")

    if contour:
        figs["contour"], ax2 = plt.subplots(constrained_layout=True)
        pcm = ax2.pcolormesh(t / milli, tau / nano, lam.T, cmap="Blues", shading="auto")
        ax2.set_ylabel(r"$\tau$ (ns)")
        ax2.set_xlabel(r"$t$ (ms)")
        figs["contour"].colorbar(pcm, ax=ax2, label=r"$\lambda(\tau)$ (ns$^{-1}$)")
        ax2.plot(
            t / milli,
            fit["gaussian"]["x0"] / nano,
            "k-",
            label=r"$\langle\tau\rangle(t)$",
        )
        ax2.annotate(f"$<N>$:{np.mean(N):0.2e}", xy=(0, 0), xycoords="axes fraction")

        ax2.set_ylim(
            np.mean(fit["gaussian"]["x0"] + 3 * fit["gaussian"]["var"] ** 0.5) / nano,
            np.mean(fit["gaussian"]["x0"] - 3 * fit["gaussian"]["var"] ** 0.5) / nano,
        )

    if decay:
        osc = fit["oscillator"]
        A, omega, phi = osc["A"], osc["omega"], osc["phi"]
        offset, decay_time = osc["offset"], 1 / osc["decay_rate"]

        base, amp = f"{offset / nano:0.3g}", f"{A / nano:0.3g}"
        envelope = rf"\exp(-t/{decay_time / milli:0.3g})"
        carrier = rf"\cos({omega / kilo:0.3g}t{phi:+0.3g})"
        series = (
            (r"$L_\tau(t)/4$", fit["binomial"]["sig"], "."),
            (f"${base}+{amp}{envelope}{carrier}$", signal, "-"),
            (f"${base}+{amp}{envelope}$", offset + env, ":"),
            (f"${base}-{amp}{envelope}$", offset - env, ":"),
        )

        figs["decay"], ax3 = plt.subplots(constrained_layout=True)
        for key, y, linespec in series:
            ax3.plot(t / milli, y / nano, linespec, label=key)

        ax3.set_xlim(t.min() / milli, t.max() / milli)
        ax3.set_xlabel(r"$t$ (ms)")
        ax3.set_ylabel(r"$\sigma_\tau$ (ns)")
        ax3.legend(loc="upper right")

    return figs
