import logging
import warnings
from dataclasses import InitVar, dataclass, replace
from typing import ClassVar

import numpy as np
from scipy.constants import c, e, eV, kilo, mega, milli, nano, physical_constants, value
from scipy.optimize import brentq

from sylt.functions import binomial_der
from sylt.geometry import bivariate_binomial
from sylt.plotting import plot_phase_space

log = logging.getLogger(__name__)

Z_0 = value("characteristic impedance of vacuum")


@dataclass
class Bunch:
    E: float  # total energy E_s of the synchronous particle (J)
    sig_tau: float = 30 * nano  # rms bunch length (s)
    sig_w: float = 4 * mega * eV  # rms energy spread (J)
    n: int = 40_000  # macroparticle number (~0.5% error)

    N: float = 0  # bunch intensity
    sig_eps: float = np.nan  # width emittance

    eps: float = 0  # assume particle emittance is zero

    mean_w: float = 0  # centroid <w> of the energy deviation
    mean_tau: float = 0  # centroid <tau> of the time deviation

    q: int = 1  # charge number
    E_0: ClassVar[float] = physical_constants["proton mass energy equivalent"][0]

    m: float = 1.1  # binomial exponent of the line density

    FROZEN_MEAN: bool = False
    FROZEN_WIDTH: bool = False

    FUDGE_FACTOR: float = 1  # used to artificially change bunch length

    seed: int | np.random.Generator | None = None  # random number source

    mu_l: InitVar[float | None] = None  # deprecated name of m

    def __post_init__(self, mu_l):

        if mu_l is not None:
            warnings.warn(
                "Bunch(mu_l=...) is deprecated; use Bunch(m=...)", DeprecationWarning, 3
            )
            self.m = mu_l

        self.rng = np.random.default_rng(self.seed)
        self.sample()

        self.gamma = self.E / self.E_0
        self.beta = np.sqrt(1 - self.gamma**-2)

    @property
    def mu_w(self):
        """Deprecated name of mean_w."""
        warnings.warn("Bunch.mu_w is deprecated; use mean_w", DeprecationWarning, 2)
        return self.mean_w

    @mu_w.setter
    def mu_w(self, value):
        warnings.warn("Bunch.mu_w is deprecated; use mean_w", DeprecationWarning, 2)
        self.mean_w = value

    @property
    def mu_tau(self):
        """Deprecated name of mean_tau."""
        warnings.warn("Bunch.mu_tau is deprecated; use mean_tau", DeprecationWarning, 2)
        return self.mean_tau

    @mu_tau.setter
    def mu_tau(self, value):
        warnings.warn("Bunch.mu_tau is deprecated; use mean_tau", DeprecationWarning, 2)
        self.mean_tau = value

    def sample(self):
        """Draw tau and w from the binomial distribution of widths sig_tau, sig_w."""
        self.tau, self.w = bivariate_binomial(
            a=self.sig_tau,
            b=self.sig_w,
            n=self.n,
            m=self.m,
            rng=self.rng,
        )

    def delta(self):
        """return particle momentum spread"""
        return self.w / (self.beta**2 * self.E)

    def sig_delta(self):
        """return rms momentum spread"""
        return self.sig_w / (self.beta**2 * self.E)

    def derivative(self):
        """compute analytic particle distribution derivative"""
        dev = self.tau - self.mean_tau
        sig = self.sig_tau * self.FUDGE_FACTOR
        amp = self.N / self.FUDGE_FACTOR
        dlam = binomial_der(dev, sig=sig, amp=amp, m=self.m)
        return dlam

    def update(self):
        """update representative bunch statistics"""

        if not self.FROZEN_MEAN:
            self.mean_w = np.nanmean(self.w)
            self.mean_tau = np.nanmean(self.tau)

        if not self.FROZEN_WIDTH:
            self.sig_w = np.nanstd(self.w)
            self.sig_tau = np.nanstd(self.tau)


def _column(value):
    """Return value as a float column vector, one row per transverse plane."""
    return np.reshape(np.asarray(value, dtype=float), (-1, 1))


@dataclass(frozen=True, eq=False)
class Ring:
    R: float = 100
    h: int = 8
    Vg: float = 80 * kilo  # RF voltage (V)
    gamma_t: float = 6.1

    beta: float | tuple[float, float] = (17, 17)  # average beta functions (m)
    beta_p: float | tuple[float, float] = (0, 0)  # beta function slopes
    D: float | tuple[float, float] = (2.66, 0)  # average dispersion (m)
    b: float | tuple[float, float] = (73 * milli, 35 * milli)  # half-apertures (m)

    vphi_s: float = 0

    def __post_init__(self):
        for name in ("beta", "beta_p", "D", "b"):
            object.__setattr__(self, name, _column(getattr(self, name)))

    @property
    def alpha(self):
        """Twiss alpha = -beta'/2 per plane."""
        return -0.5 * self.beta_p

    @property
    def gamma(self):
        """Twiss gamma = (1 + alpha^2)/beta per plane."""
        return (1 + self.alpha**2) / self.beta

    def G(self, phi):
        return (
            np.cos(self.vphi_s) - np.cos(phi + self.vphi_s) - phi * np.sin(self.vphi_s)
        )

    def U(self, phi):
        """Normalized potential U = G/cos(vphi_s)."""
        return self.G(phi) / np.cos(self.vphi_s)

    def W(self, phi):
        """Deprecated name of U."""
        warnings.warn("Ring.W is deprecated; use Ring.U", DeprecationWarning, 2)
        return self.U(phi)

    def _saddles(self):
        """Maxima of U on either side of phi = 0, at pi - 2 vphi_s modulo 2 pi."""
        phi_p = np.mod(np.pi - 2 * self.vphi_s, 2 * np.pi)
        return phi_p, phi_p - 2 * np.pi

    def phi_u(self):
        """Unstable fixed point phi_u that bounds the bucket, the lower maximum of U."""
        phi_p, phi_m = self._saddles()
        return phi_p if self.U(phi_p) <= self.U(phi_m) else phi_m

    def turning_point(self, phi_hat):
        """Phase on the other side of phi = 0 where U equals U(phi_hat)."""
        phi_p, phi_m = self._saddles()
        end = phi_m if phi_hat > 0 else phi_p

        def f(phi):
            return self.U(phi) - self.U(phi_hat)

        if f(end) <= 0:  # open trajectory or the separatrix of a stationary bucket
            return end
        return brentq(f, min(0, end), max(0, end), xtol=1e-15)


@dataclass
class Tracker:
    bunch: object
    ring: object

    def __post_init__(self):
        self.eta = -(1 / self.bunch.gamma**2 - 1 / self.ring.gamma_t**2)
        self.omega = self.bunch.beta * c / self.ring.R
        self.T = 2 * np.pi / self.omega
        self.Omega = np.sqrt(
            0j
            - self.eta
            / (self.bunch.beta**2 * self.bunch.E)
            * self.bunch.q
            * e
            * self.ring.Vg
            / self.T
            * self.ring.h
            * self.omega
            * np.cos(self.ring.vphi_s)
        )
        self.kappa = self.eta / (self.bunch.beta**2 * self.bunch.E)
        self.nu = self.Omega / self.omega

        self.tau_hat = self.T / self.ring.h / 2

        sig_eps = self.bunch.sig_eps
        if self.bunch.N > 0 and not (np.isfinite(sig_eps) and sig_eps > 0):
            raise ValueError(
                f"space charge (N > 0) requires a positive, finite Bunch.sig_eps; "
                f"got sig_eps = {sig_eps}"
            )

        if self.bunch.eps is None:
            self.populate_emittance()

    def populate_emittance(self):
        """Draw eps_x and eps_y per particle, exponential with mean 2 sig_eps."""
        bunch = self.bunch
        bunch.eps = np.array(
            [
                bunch.rng.rayleigh(bunch.sig_eps**0.5, bunch.n) ** 2,
                bunch.rng.rayleigh(bunch.sig_eps**0.5, bunch.n) ** 2,
            ]
        )

    def H(self, tau, w):
        """return particle hamiltonion"""
        phi = self.ring.h * self.omega * tau
        return 0.5 * self.kappa * w * w - self.bunch.q * e * self.ring.Vg / (
            2 * np.pi * self.ring.h
        ) * self.ring.G(phi)

    def V_RF(self):
        """compute RF voltage"""
        vphi = self.ring.h * self.omega * self.bunch.tau + self.ring.vphi_s
        return self.ring.Vg * (np.sin(vphi) - np.sin(self.ring.vphi_s))

    def V_W(self, ImZ_n):
        """Voltage -(q e / omega_s) Im(Z/n) dlambda/dtau of the bunch charge."""
        return -self.bunch.q * e / self.omega * ImZ_n * self.bunch.derivative()

    def V_SC(self):
        """compute space-charge voltage"""
        bunch = self.bunch
        ring = self.ring

        a = self.a()
        a = np.prod(a) ** (1 / a.size)
        b = np.prod(ring.b) ** (1 / ring.b.size)

        r2 = np.mean(ring.beta * bunch.eps, 0) + np.sum(
            ring.D**2 * bunch.delta() ** 2, 0
        )

        g = 0.5 + np.log(b / a) - 0.5 * r2 / a**2

        ImZ_n = -g * Z_0 / (bunch.beta * bunch.gamma**2)
        return self.V_W(ImZ_n)

    def track(self):

        self.bunch.update()

        if self.bunch.N > 0:
            V = self.V_RF() + self.V_SC()
        else:
            V = self.V_RF()

        self.bunch.w = self.bunch.w + self.bunch.q * e * V
        self.bunch.tau = self.bunch.tau + self.T * self.kappa * self.bunch.w

    def clean(self, tau=None, w=None):
        """Set tau and w to NaN for particles outside the separatrix or the bucket."""
        tau = self.bunch.tau if tau is None else tau
        w = self.bunch.w if w is None else w

        lost = ((self.H(self.tau_hat, 0) - self.H(tau, w)) > 0) + (
            np.abs(tau) > self.tau_hat
        )

        self.bunch.tau[lost] = np.nan
        self.bunch.w[lost] = np.nan

        return lost

    def a(self):
        """Per-plane radii 2 sigma_u of the equivalent uniform beam, (5) in README."""
        bunch = self.bunch
        ring = self.ring
        sig_u2 = ring.beta * bunch.sig_eps + ring.D**2 * bunch.sig_delta() ** 2
        return 2 * np.sqrt(sig_u2)

    def separatrix(self, phi_hat=None, phi=None):
        """Return tau and w on the trajectory through (phi_hat, 0), by default phi_u."""
        if phi_hat is None:
            phi_hat = self.ring.phi_u()
        if phi is None:
            ends = sorted([phi_hat, self.ring.turning_point(phi_hat)])
            phi = np.linspace(*ends, 299)

        phi_dot = self.Omega * np.sqrt(
            0j + 2 * (self.ring.U(phi_hat) - self.ring.U(phi))
        )
        tau_dot = phi_dot / (self.ring.h * self.omega)
        w = tau_dot / self.kappa
        return phi / (self.ring.h * self.omega), w.real

    def show(self, title="distribution", alpha=0):
        """show distribution assuming stable transverse optics"""

        ring = self.ring
        bunch = self.bunch

        psi = np.array(
            [
                bunch.rng.uniform(0, 2 * np.pi, bunch.n),
                bunch.rng.uniform(0, 2 * np.pi, bunch.n),
            ]
        )

        u = np.sqrt(ring.beta * bunch.eps) * np.cos(psi) + ring.D * bunch.delta()
        up = -np.sqrt(bunch.eps / ring.beta) * (alpha * np.cos(psi) + np.sin(psi))

        MeV = mega * eV
        data = {
            "x (mm)": u[0] / milli,
            "x' (mrad)": up[0] / milli,
            "y (mm)": u[1] / milli,
            "y' (mrad)": up[1] / milli,
            "tau (ns)": bunch.tau / nano,
            "w (MeV)": bunch.w / MeV,
        }

        keys = [
            ["x (mm)", "x' (mrad)"],
            ["y (mm)", "y' (mrad)"],
            ["x (mm)", "y (mm)"],
            ["tau (ns)", "w (MeV)"],
        ]

        fig, axes = plot_phase_space(data, keys, (2, 2), f"{title}")

        ax = axes.flatten()[-1]
        for phi_hat in [ring.h * self.omega * bunch.sig_tau, None]:
            xs, ys = self.separatrix(phi_hat)
            ax.plot(xs / nano, +ys.real / MeV, "m-")
            ax.plot(xs / nano, -ys.real / MeV, "m-")

        # x = (R / gamma_t^2) delta, with delta = w / (beta_s^2 E_s)
        x_per_w = ring.R / (ring.gamma_t**2 * bunch.beta**2 * bunch.E)
        ax.secondary_yaxis(
            "right",
            functions=(
                lambda w: w * MeV * x_per_w / milli,
                lambda x: x * milli / x_per_w / MeV,
            ),
        )
        ax.annotate(
            r"$x$ (mm)",
            (1, 0.5),
            xycoords="axes fraction",
            rotation=90,
            horizontalalignment="right",
            verticalalignment="center",
        )

        return fig, axes

    def match(self, sig_tau=None, k=0):
        ring = self.ring
        bunch = self.bunch

        if sig_tau is not None:
            bunch.sig_tau = sig_tau
            sig_phi = ring.h * self.omega * sig_tau
            bunch.sig_w = np.sqrt(
                bunch.q
                * e
                * ring.Vg
                / (np.abs(self.kappa) * np.pi * ring.h)
                * (1 - np.cos(sig_phi))
            )

        bunch.sig_tau = bunch.sig_tau * (1 + k)
        bunch.sig_w = bunch.sig_w * (1 - k)
        bunch.sample()

        log.info(
            "matched with k = %.2f: sig_tau = %.2f ns, sig_w = %.2f MeV",
            k,
            bunch.sig_tau / nano,
            bunch.sig_w / (mega * eV),
        )

    def estimate_voltage(self, Omega):
        """estimate effective voltage given observed synchrotron frequency"""
        ring = self.ring
        bunch = self.bunch
        V_eff = -((Omega * self.T) ** 2) / (
            self.kappa * bunch.q * e * 2 * np.pi * ring.h * np.cos(ring.vphi_s)
        )
        mu_eff = 1 - (ring.h * self.omega * bunch.sig_tau) ** 2 / 16
        Vg = V_eff / mu_eff**2
        log.info(
            "Omega = %.3g krad/s gives V_eff = %.3g kV, mu_eff = %.3g, Vg = %.3g kV",
            Omega / kilo,
            V_eff / kilo,
            mu_eff,
            Vg / kilo,
        )

        self.ring = replace(self.ring, Vg=Vg)
        self.__post_init__()
        return Vg
