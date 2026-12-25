"""Time one turn of Tracker.track for SPM+SC+TM bunches of n macroparticles.

Usage: python benchmarks/turn.py [--device cpu|cuda] [--per-call] [n ...]
"""

import argparse
import time

from scipy.constants import eV, giga, mega, micro, milli, nano

from sylt.tracking import Bunch, Ring, Tracker


def run(tracker, turns, per_call):
    """Advance tracker by turns, in one call or one call per turn."""
    if per_call:
        for _ in range(turns):
            tracker.track()
    else:
        try:
            tracker.track(turns=turns)
        except TypeError:  # NumPy tracker before 0.2.0 tracks one turn per call
            for _ in range(turns):
                tracker.track()


def time_per_turn(n, device=None, per_call=False):
    """Return the wall time of one turn (s), averaged over about 2 s of tracking."""
    bunch = Bunch(
        E=2.938272 * giga * eV,
        sig_tau=30 * nano,
        sig_w=5 * mega * eV,
        n=n,
        N=2e12,
        sig_eps=1 * micro,
        eps=None,
        seed=0,
    )
    kwargs = {} if device is None else {"device": device}
    tracker = Tracker(bunch, Ring(), **kwargs)
    run(tracker, 5, per_call)
    turns, elapsed = 5, 0.0
    while elapsed < 0.5:
        turns *= 4
        start = time.perf_counter()
        run(tracker, turns, per_call)
        elapsed = time.perf_counter() - start
    return elapsed / turns


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("n", type=int, nargs="*", default=[500, 30_000, 1_000_000])
    parser.add_argument("--device", default=None)
    parser.add_argument("--per-call", action="store_true")
    args = parser.parse_args()
    for n in args.n:
        dt = time_per_turn(n, args.device, args.per_call)
        mode = "per call" if args.per_call else "batched"
        device = args.device or "default"
        print(f"n = {n:>9,d}  {device:>7s}  {mode}  {dt / milli:8.3f} ms")


if __name__ == "__main__":
    main()
