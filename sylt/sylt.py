import logging

import numpy as np
from numpy.typing import NDArray
from scipy.constants import eV, giga, mega

from sylt.analysis import analyze_bunch_profiles
from sylt.tools import centers
from sylt.tracking import Bunch, Ring, Tracker

log = logging.getLogger(__name__)


def benchmark_bunch_profiles(
    tau: NDArray, t: NDArray, lam: NDArray, sig_eps: float, NUM_TURNS: int = 12_000
) -> dict[str, dict]:
    """Fit measured profiles and, for NUM_TURNS > 0, track and fit a matched bunch.

    Each entry of the result holds the profiles tau, t, lam and their fit; the
    simulated entry also holds its Tracker, for plotting by the caller.
    """
    out = {"exp": {"tau": tau, "t": t, "lam": lam}}
    out["exp"]["fit"] = analyze_bunch_profiles(tau, t, lam)

    if NUM_TURNS > 0:
        for mode in ["SC+TM"]:
            out[mode] = {}
            eps = None if mode == "SC+TM" else 0

            N = np.max(out["exp"]["fit"]["binomial"]["amp"])
            log.info("N = %.3e", N)

            mean_sig_tau = out["exp"]["fit"]["oscillator"]["offset"]

            bunch = Bunch(
                E=2.938272 * giga * eV,
                sig_w=4 * mega * eV,
                sig_tau=mean_sig_tau,
                n=40_000,
                N=N,
                sig_eps=sig_eps,
                eps=eps,
                FROZEN_MEAN=True,
            )

            tracker = Tracker(bunch, Ring())

            tracker.estimate_voltage(Omega=out["exp"]["fit"]["oscillator"]["omega"] / 2)

            tracker.match(
                sig_tau=mean_sig_tau,
                k=out["exp"]["fit"]["oscillator"]["A"] / mean_sig_tau,
            )

            turns = np.arange(NUM_TURNS)
            t = turns * tracker.T
            tau = np.linspace(-1, 1, 99) * bunch.sig_tau * 3
            dt = np.mean(np.diff(tau))

            LAM = []
            for turn in range(NUM_TURNS):
                tracker.track()

                if turn % 1_000 == 0:
                    tracker.clean()
                    log.info("%s: turn %d of %d", mode, turn, NUM_TURNS)

                lam, _ = np.histogram(tracker.bunch.tau, tau)
                LAM.append(lam / dt / tracker.bunch.n * N)
            LAM = np.array(LAM)

            out[mode] |= {"tau": centers(tau), "t": t, "lam": LAM, "tracker": tracker}
            out[mode]["fit"] = analyze_bunch_profiles(centers(tau), t, LAM)

    return out
