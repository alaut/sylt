import logging
import math
import warnings
from dataclasses import InitVar, dataclass, replace
from typing import ClassVar

import numpy as np
import torch
from matplotlib.figure import Figure
from numpy.typing import ArrayLike, NDArray
from scipy.constants import c, e, eV, kilo, mega, milli, nano, physical_constants, value
from scipy.optimize import brentq

from sylt.device import TORCH_MIN_PARTICLES, select_device
from sylt.functions import binomial_der
from sylt.geometry import bivariate_binomial
from sylt.plotting import plot_phase_space

log = logging.getLogger(__name__)

Z_0 = value("characteristic impedance of vacuum")


@dataclass
class Bunch:
    """Macroparticles (tau, w) of one bunch, its moments and betatron invariants."""

    E: float  # total energy E_s of the synchronous particle (J)
    sig_tau: float = 30 * nano  # rms bunch length (s)
    sig_w: float = 4 * mega * eV  # rms energy spread (J)
    n: int = 40_000  # macroparticle number (~0.5% error)

    N: float = 0  # bunch population N_b
    sig_eps: float = np.nan  # rms transverse emittance eps_rms (m rad)

    eps: NDArray | float | None = 0  # betatron invariants (m rad); None: draw them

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
    def mu_w(self) -> float:
        """Deprecated name of mean_w."""
        warnings.warn("Bunch.mu_w is deprecated; use mean_w", DeprecationWarning, 2)
        return self.mean_w

    @mu_w.setter
    def mu_w(self, value: float) -> None:
        warnings.warn("Bunch.mu_w is deprecated; use mean_w", DeprecationWarning, 2)
        self.mean_w = value

    @property
    def mu_tau(self) -> float:
        """Deprecated name of mean_tau."""
        warnings.warn("Bunch.mu_tau is deprecated; use mean_tau", DeprecationWarning, 2)
        return self.mean_tau

    @mu_tau.setter
    def mu_tau(self, value: float) -> None:
        warnings.warn("Bunch.mu_tau is deprecated; use mean_tau", DeprecationWarning, 2)
        self.mean_tau = value

    def sample(self) -> None:
        """Draw tau and w from the binomial distribution of widths sig_tau, sig_w."""
        self.tau, self.w = bivariate_binomial(
            a=self.sig_tau,
            b=self.sig_w,
            n=self.n,
            m=self.m,
            rng=self.rng,
        )

    def delta(self) -> NDArray:
        """Momentum deviation delta = w/(beta^2 E) of each particle."""
        return self.w / (self.beta**2 * self.E)

    def sig_delta(self) -> float:
        """Rms momentum deviation sigma_delta = sigma_w/(beta^2 E)."""
        return self.sig_w / (self.beta**2 * self.E)

    def derivative(
        self,
        tau: NDArray | torch.Tensor | None = None,
        mean_tau: float | torch.Tensor | None = None,
        sig_tau: float | torch.Tensor | None = None,
    ) -> NDArray | torch.Tensor:
        """Slope dN/dtau of the binomial profile of N_b particles at tau.

        The arguments default to the bunch state; tensors give a tensor.
        """
        tau = self.tau if tau is None else tau
        mean_tau = self.mean_tau if mean_tau is None else mean_tau
        sig_tau = self.sig_tau if sig_tau is None else sig_tau
        sig = sig_tau * self.FUDGE_FACTOR
        amp = self.N / self.FUDGE_FACTOR
        return binomial_der(tau - mean_tau, sig=sig, amp=amp, m=self.m)

    def update(self) -> None:
        """Set the centroids and rms widths from the particles not lost."""
        alive = _alive(self.tau, self.w)
        tau, w = self.tau[alive], self.w[alive]
        moments = _update_moments(self, tau, w, self._moments())
        self.mean_tau, self.sig_tau, self.mean_w, self.sig_w = map(float, moments)

    def _moments(self):
        return self.mean_tau, self.sig_tau, self.mean_w, self.sig_w


def _alive(tau, w):
    """Mask of the particles that clean() has not marked lost with NaN."""
    return ~(np.isnan(tau) | np.isnan(w))


def _update_moments(bunch, tau, w, moments):
    """Return (<tau>, sigma_tau, <w>, sigma_w) of tau and w, keeping frozen ones."""
    if bunch.FROZEN_MEAN and bunch.FROZEN_WIDTH:
        return moments
    mean_tau, sig_tau, mean_w, sig_w = moments
    std_tau, avg_tau = _std_mean(tau)
    std_w, avg_w = _std_mean(w)
    if not bunch.FROZEN_MEAN:
        mean_tau, mean_w = avg_tau, avg_w
    if not bunch.FROZEN_WIDTH:
        sig_tau, sig_w = std_tau, std_w
    return mean_tau, sig_tau, mean_w, sig_w


def _std_mean(x):
    """Population standard deviation and mean of an ndarray or a tensor."""
    if isinstance(x, torch.Tensor):
        return torch.std_mean(x, correction=0)
    return x.std(), x.mean()


def _xp(x):
    """Array namespace of x: torch for a tensor, numpy otherwise."""
    return torch if isinstance(x, torch.Tensor) else np


def _numpy(x):
    """Return x as an ndarray, copying a tensor to the host."""
    return x.numpy(force=True) if isinstance(x, torch.Tensor) else np.asarray(x)


def _to_host(tau, w, moments):
    """Return tau and w as ndarrays and the moments as floats, in one device copy."""
    if not isinstance(tau, torch.Tensor):
        return tau, w, [float(x) for x in moments]
    moments = [
        x if isinstance(x, torch.Tensor) else tau.new_full((), x) for x in moments
    ]
    host = torch.cat([tau, w, torch.stack(moments)]).numpy(force=True)
    n = tau.shape[0]
    return host[:n], host[n : 2 * n], host[2 * n :].tolist()


def _radii(beta, D, sig_eps, sig_delta):
    """Per-plane radii 2 sigma_u of the equivalent uniform beam, (5) in README."""
    return 2 * (beta * sig_eps + D**2 * sig_delta**2) ** 0.5


def _column(value):
    """Return value as a float column vector, one row per transverse plane."""
    return np.reshape(np.asarray(value, dtype=float), (-1, 1))


@dataclass(frozen=True, eq=False)
class Ring:
    """Machine parameters; the optics become column vectors, one row per plane."""

    R: float = 100  # mean radius (m)
    h: int = 8  # harmonic number
    Vg: float = 80 * kilo  # RF voltage (V)
    gamma_t: float = 6.1  # transition Lorentz factor

    beta: float | tuple[float, float] = (17, 17)  # average beta functions (m)
    beta_p: float | tuple[float, float] = (0, 0)  # beta function slopes
    D: float | tuple[float, float] = (2.66, 0)  # average dispersion (m)
    b: float | tuple[float, float] = (73 * milli, 35 * milli)  # half-apertures (m)

    vphi_s: float = 0  # synchronous phase (rad)

    def __post_init__(self):
        for name in ("beta", "beta_p", "D", "b"):
            object.__setattr__(self, name, _column(getattr(self, name)))

    @property
    def alpha(self) -> NDArray:
        """Twiss alpha = -beta'/2 per plane."""
        return -0.5 * self.beta_p

    @property
    def gamma(self) -> NDArray:
        """Twiss gamma = (1 + alpha^2)/beta per plane."""
        return (1 + self.alpha**2) / self.beta

    def G(self, phi: ArrayLike) -> NDArray:
        """Potential cos(vphi_s) - cos(phi + vphi_s) - phi sin(vphi_s) of (2)."""
        return (
            np.cos(self.vphi_s) - np.cos(phi + self.vphi_s) - phi * np.sin(self.vphi_s)
        )

    def U(self, phi: ArrayLike) -> NDArray:
        """Normalized potential U = G/cos(vphi_s)."""
        return self.G(phi) / np.cos(self.vphi_s)

    def W(self, phi: ArrayLike) -> NDArray:
        """Deprecated name of U."""
        warnings.warn("Ring.W is deprecated; use Ring.U", DeprecationWarning, 2)
        return self.U(phi)

    def _saddles(self):
        """Maxima of U on either side of phi = 0, at pi - 2 vphi_s modulo 2 pi."""
        phi_p = np.mod(np.pi - 2 * self.vphi_s, 2 * np.pi)
        return phi_p, phi_p - 2 * np.pi

    def phi_u(self) -> float:
        """Unstable fixed point phi_u that bounds the bucket, the lower maximum of U."""
        phi_p, phi_m = self._saddles()
        return phi_p if self.U(phi_p) <= self.U(phi_m) else phi_m

    def turning_point(self, phi_hat: float) -> float:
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
    """One-turn map (1) of a bunch in a ring, with space charge (3) when N > 0."""

    bunch: Bunch
    ring: Ring
    device: torch.device | str | None = None  # None: NumPy for small bunches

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

        if self.device is not None or self.bunch.n >= TORCH_MIN_PARTICLES:
            self.device = select_device(self.bunch.n, self.device)
        self._beta = self._array(self.ring.beta.ravel())
        self._D = self._array(self.ring.D.ravel())
        self._D2 = float(np.sum(self.ring.D**2))
        self._b = float(np.prod(self.ring.b) ** (1 / self.ring.b.size))

    def _array(self, x):
        """Return x as float64 on self.device, or as an ndarray when device is None."""
        if self.device is None:
            return np.asarray(x, dtype=float)
        return torch.as_tensor(x, dtype=torch.float64, device=self.device)

    def populate_emittance(self) -> None:
        """Draw eps_x and eps_y per particle, exponential with mean 2 sig_eps."""
        bunch = self.bunch
        bunch.eps = np.array(
            [
                bunch.rng.rayleigh(bunch.sig_eps**0.5, bunch.n) ** 2,
                bunch.rng.rayleigh(bunch.sig_eps**0.5, bunch.n) ** 2,
            ]
        )

    def H(self, tau: ArrayLike, w: ArrayLike) -> NDArray:
        """Hamiltonian of the one-turn map (1) without space charge."""
        phi = self.ring.h * self.omega * tau
        return 0.5 * self.kappa * w * w - self.bunch.q * e * self.ring.Vg / (
            2 * np.pi * self.ring.h
        ) * self.ring.G(phi)

    def V_RF(self) -> NDArray:
        """RF voltage (2) at the particle delays, as an ndarray."""
        return _numpy(self._v_rf(self._array(self.bunch.tau)))

    def V_W(
        self,
        ImZ_n: ArrayLike | torch.Tensor,
        dlam: NDArray | torch.Tensor | None = None,
    ) -> NDArray | torch.Tensor:
        """Voltage -(q e / omega_s) Im(Z/n) dN/dtau of the bunch charge."""
        dlam = self.bunch.derivative() if dlam is None else dlam
        return -self.bunch.q * e / self.omega * ImZ_n * dlam

    def V_SC(self) -> NDArray:
        """Space-charge voltage (3) at the particle delays, as an ndarray."""
        bunch = self.bunch
        tau, w = self._array(bunch.tau), self._array(bunch.w)
        r2_beta = self._array(np.mean(self.ring.beta * bunch.eps, 0))
        moments = map(self._array, bunch._moments())
        return _numpy(self._v_sc(tau, w, r2_beta, *moments))

    def _v_rf(self, tau):
        ring = self.ring
        phase = ring.h * self.omega * tau + ring.vphi_s
        return ring.Vg * (_xp(tau).sin(phase) - math.sin(ring.vphi_s))

    def _v_sc(self, tau, w, r2_beta, mean_tau, sig_tau, mean_w, sig_w):
        """Space-charge voltage (3) with the geometry factor (4) of each particle.

        r2_beta is the betatron part (beta_x eps_x + beta_y eps_y)/2 of r^2.
        """
        bunch = self.bunch
        beta_E = bunch.beta**2 * bunch.E
        a = _radii(self._beta, self._D, bunch.sig_eps, sig_w / beta_E)
        a = a.prod() ** (1 / len(a))
        r2 = r2_beta + self._D2 * (w / beta_E) ** 2
        g = 0.5 + _xp(tau).log(self._b / a) - 0.5 * r2 / a**2
        ImZ_n = -g * Z_0 / (bunch.beta * bunch.gamma**2)
        return self.V_W(ImZ_n, bunch.derivative(tau, mean_tau, sig_tau))

    def track(self, turns: int = 1) -> None:
        """Apply the one-turn map (1) turns times on self.device.

        The bunch moments update at the start of each turn unless frozen. Lost
        particles stay NaN; the others return to the bunch once, after the last turn.
        """
        bunch, ring = self.bunch, self.ring
        lost = math.isnan(bunch.tau.sum() + bunch.w.sum())
        part = _alive(bunch.tau, bunch.w) if lost else slice(None)
        rows = [bunch.tau[part], bunch.w[part]]
        if bunch.N > 0:
            eps = np.asarray(bunch.eps, dtype=float)
            eps = eps[:, part] if eps.ndim == 2 else eps
            rows.append(np.broadcast_to(np.mean(ring.beta * eps, 0), rows[0].shape))
        if self.device is not None:
            rows = self._array(np.stack(rows))  # one copy to the device
        tau, w = rows[0], rows[1]
        r2_beta = rows[2] if bunch.N > 0 else None
        moments = bunch._moments()
        kick, drift = bunch.q * e, self.T * self.kappa
        for _ in range(turns):
            moments = _update_moments(bunch, tau, w, moments)
            V = self._v_rf(tau)
            if bunch.N > 0:
                V = V + self._v_sc(tau, w, r2_beta, *moments)
            w = w + kick * V
            tau = tau + drift * w
        tau, w, moments = _to_host(tau, w, moments)
        if isinstance(part, slice):
            bunch.tau, bunch.w = tau, w
        else:
            bunch.tau, bunch.w = np.array(bunch.tau, float), np.array(bunch.w, float)
            bunch.tau[part], bunch.w[part] = tau, w
        bunch.mean_tau, bunch.sig_tau, bunch.mean_w, bunch.sig_w = moments

    def clean(self, tau: NDArray | None = None, w: NDArray | None = None) -> NDArray:
        """Set tau and w to NaN for particles outside the separatrix or the bucket."""
        tau = self.bunch.tau if tau is None else tau
        w = self.bunch.w if w is None else w

        lost = ((self.H(self.tau_hat, 0) - self.H(tau, w)) > 0) + (
            np.abs(tau) > self.tau_hat
        )

        self.bunch.tau[lost] = np.nan
        self.bunch.w[lost] = np.nan

        return lost

    def a(self) -> NDArray:
        """Per-plane radii 2 sigma_u of the equivalent uniform beam, (5) in README."""
        return _radii(
            self.ring.beta, self.ring.D, self.bunch.sig_eps, self.bunch.sig_delta()
        )

    def separatrix(
        self, phi_hat: float | None = None, phi: NDArray | None = None
    ) -> tuple[NDArray, NDArray]:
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

    def show(
        self, title: str = "distribution", alpha: float = 0, axes: NDArray | None = None
    ) -> tuple[Figure, NDArray]:
        """Plot x-x', y-y', x-y and tau-w with the separatrix; return fig, axes."""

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
        x, xp, y, yp = "$x$ (mm)", "$x'$ (mrad)", "$y$ (mm)", "$y'$ (mrad)"
        tau, w = r"$\tau$ (ns)", "$w$ (MeV)"
        data = {
            x: u[0] / milli,
            xp: up[0] / milli,
            y: u[1] / milli,
            yp: up[1] / milli,
            tau: bunch.tau / nano,
            w: bunch.w / MeV,
        }
        keys = [[x, xp], [y, yp], [x, y], [tau, w]]
        fig, axes = plot_phase_space(data, keys, (2, 2), title, axes=axes)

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

    def match(self, sig_tau: float | None = None, k: float = 0) -> None:
        """Match sigma_w to sig_tau in the RF bucket [3], then resample the bunch.

        The mismatch k scales sigma_tau by 1 + k and sigma_w by 1 - k.
        """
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

    def estimate_voltage(self, Omega: float) -> None:
        """Set Ring.Vg to the voltage whose small-amplitude Omega_s equals Omega."""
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
