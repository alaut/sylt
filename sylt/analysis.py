import logging
from collections.abc import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray

from sylt.fitting import fit_binomial, fit_gaussian, fit_oscillator
from sylt.tools import centers

log = logging.getLogger(__name__)


Curve = Callable[[ArrayLike], NDArray]


def twiss(
    x: ArrayLike, y: ArrayLike
) -> tuple[dict[str, float], tuple[Curve, Curve], str]:
    """Return the Twiss parameters of the sample (x, y), its rms ellipse and a caption.

    The emittance is sqrt(det C) of the covariance matrix C.
    """

    cov = np.cov(x, y)
    eps = np.sqrt(np.linalg.det(cov))

    with np.errstate(divide="ignore", invalid="ignore"):
        twiss_parameters = {
            "emittance": eps,
            "alpha": -cov[0, 1] / eps,
            "beta": cov[0, 0] / eps,
            "gamma": cov[1, 1] / eps,
        }

    ellipse_params = covariance_ellipse(cov)

    ellipse = rotated_ellipse(
        **ellipse_params,
        dx=np.nanmean(x),
        dy=np.nanmean(y),
    )

    caption = "\n".join(
        [
            f"$\\epsilon$={twiss_parameters['emittance']:0.3g}",
            f"$\\alpha$={twiss_parameters['alpha']:0.3g}",
            f"$\\beta$={twiss_parameters['beta']:0.3g}",
            f"$\\gamma$={twiss_parameters['gamma']:0.3g}",
        ]
    )

    return twiss_parameters, ellipse, caption


def covariance_ellipse(cov: NDArray) -> dict[str, float]:
    """Return the semi-axes a, b and the tilt theta of the 1-sigma ellipse of cov.

    a^2 and b^2 are the eigenvalues of the 2x2 covariance matrix cov.
    """

    a, b, c = cov[0, 0], cov[0, 1], cov[1, 1]

    lam_1 = (a + c) / 2 + np.sqrt(((a - c) / 2) ** 2 + b**2)
    lam_2 = (a + c) / 2 - np.sqrt(((a - c) / 2) ** 2 + b**2)

    theta = (np.pi / 2 if a < c else 0) if b == 0 else np.arctan2(lam_1 - a, b)

    return {"a": lam_1**0.5, "b": lam_2**0.5, "theta": theta}


def rotated_ellipse(
    a: float = 1,
    b: float = 1,
    theta: float = 0,
    verbose: bool = False,
    dx: float = 0,
    dy: float = 0,
) -> tuple[Curve, Curve]:
    """Return x(t), y(t) of the ellipse (a, b, theta) centered on (dx, dy)."""

    if verbose:
        log.info(
            "a = %g, b = %g, theta = %g deg, dx = %g, dy = %g",
            a,
            b,
            np.degrees(theta),
            dx,
            dy,
        )

    def x(t):
        return a * np.cos(theta) * np.cos(t) - b * np.sin(theta) * np.sin(t) + dx

    def y(t):
        return a * np.sin(theta) * np.cos(t) + b * np.cos(theta) * np.sin(t) + dy

    return x, y


def project(x: ArrayLike, bins: int = 100) -> tuple[NDArray, NDArray]:
    """Return bin centers and normalized histogram of x."""
    h, xe = np.histogram(x, bins, density=True)
    xc = centers(xe)
    return xc, h


def compute_synchrotron_frequency(tau: NDArray, T: float) -> tuple[NDArray, NDArray]:
    """Return the amplitude and the frequency of the largest FFT peak of tau.

    tau has shape (turns, particles) and T is the revolution period. The peak
    search uses the FFT magnitude and excludes the zero-frequency bin.
    """
    amp = np.abs(np.fft.rfft(tau, axis=0))
    freq = np.fft.rfftfreq(n=tau.shape[0], d=T)
    f = freq[1 + np.argmax(amp[1:], axis=0)]
    tau_hat = np.max(tau, axis=0)
    return tau_hat, f


def analyze_bunch_profiles(
    tau: NDArray, t: NDArray, lam: NDArray
) -> dict[str, dict[str, NDArray]]:
    """Fit each profile and the oscillation of its binomial rms length."""
    params_g = fit_gaussian(tau, lam)
    params_b = fit_binomial(tau, lam)
    params_o = fit_oscillator(t, params_b["sig"])
    return {"gaussian": params_g, "oscillator": params_o, "binomial": params_b}
