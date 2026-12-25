"""Tests of Bunch, Ring and Tracker in sylt.tracking.

References
[1] S. Y. Lee, Accelerator Physics, 4th ed. Singapore: World Scientific, 2019,
    ch. 3.
[2] A. J. Laut, "sylt: Longitudinal tracking." [Online]. Available:
    https://alexlaut.com/sylt/spm
[3] A. J. Laut, "sylt: Space-charge voltage." [Online]. Available:
    https://alexlaut.com/sylt/sc
[4] A. J. Laut, "sylt: Transverse motion." [Online]. Available:
    https://alexlaut.com/sylt/tm
[5] A. J. Laut and A. Lasheen, "Influence of transverse motion on longitudinal
    space charge in the CERN PS," in Proc. HB2021, Batavia, IL, USA, 2021,
    pp. 83-88, doi: 10.18429/JACoW-HB2021-MOP13.
"""

from dataclasses import FrozenInstanceError, replace

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy import stats
from scipy.constants import e, eV, femto, kilo, mega, micro, milli, nano, pico, value

from sylt.functions import binomial_der
from sylt.tracking import Ring

Z_0 = value("characteristic impedance of vacuum")


def oscillation_period(tau, T):
    """Return the oscillation period of tau(turn) from its zero crossings."""
    s = np.sign(tau)
    i = np.flatnonzero(s[:-1] * s[1:] < 0)
    crossings = i + tau[i] / (tau[i] - tau[i + 1])
    return 2 * np.mean(np.diff(crossings)) * T


def small_amplitude_frequency(tracker, tau_0=1 * nano, turns=4_000):
    """Track one particle from (tau_0, 0) and return its angular frequency."""
    bunch = tracker.bunch
    bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True
    bunch.tau = np.array([tau_0])
    bunch.w = np.zeros(1)
    history = np.empty(turns)
    for turn in range(turns):
        tracker.track()
        history[turn] = bunch.tau[0]
    return 2 * np.pi / oscillation_period(history, tracker.T)


def test_ring_accepts_optics():
    """Ring takes scalar or per-plane optics and stores column vectors."""
    ring = Ring(beta=17, beta_p=(0.2, -0.4), D=(2.66, 0), b=(73 * milli, 35 * milli))
    assert ring.beta.shape == (1, 1)
    assert ring.D.shape == ring.b.shape == (2, 1)
    assert_allclose(ring.alpha.ravel(), [-0.1, 0.2], rtol=1e-15)
    assert_allclose(ring.gamma.ravel(), (1 + np.array([0.01, 0.04])) / 17, rtol=1e-15)
    assert replace(ring, Vg=1 * kilo).D.shape == (2, 1)


def test_ring_is_frozen():
    """Ring parameters cannot change after construction; replace() copies."""
    ring = Ring()
    with pytest.raises(FrozenInstanceError):
        ring.Vg = 1 * kilo
    assert (replace(ring, Vg=1 * kilo).Vg, ring.Vg) == (1 * kilo, Ring().Vg)


def test_ring_potential():
    """U(phi) = 1 - cos(phi) for vphi_s = 0 [1]; Ring.W warns and equals U."""
    ring = Ring()
    phi = np.linspace(-np.pi, np.pi, 101)
    assert_allclose(ring.U(phi), 1 - np.cos(phi), rtol=0, atol=1e-15)
    with pytest.warns(DeprecationWarning, match="Ring.W"):
        assert_allclose(ring.W(phi), ring.U(phi), rtol=0, atol=0)


def test_one_turn_map_is_area_preserving(make_tracker):
    """The kick-drift map has unit Jacobian determinant [2, eq. (1)]."""
    tracker = make_tracker(n=3)
    bunch = tracker.bunch
    bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True
    tau_0, w_0, d_tau, d_w = 40 * nano, 2 * mega * eV, 1 * femto, 1 * milli * eV
    bunch.tau = np.array([tau_0, tau_0 + d_tau, tau_0])
    bunch.w = np.array([w_0, w_0, w_0 + d_w])
    tracker.track()
    jacobian = np.array(
        [
            [
                (bunch.tau[1] - bunch.tau[0]) / d_tau,
                (bunch.tau[2] - bunch.tau[0]) / d_w,
            ],
            [(bunch.w[1] - bunch.w[0]) / d_tau, (bunch.w[2] - bunch.w[0]) / d_w],
        ]
    )
    assert_allclose(np.linalg.det(jacobian), 1, rtol=0, atol=1e-6)


def test_small_amplitude_synchrotron_frequency(make_tracker):
    """A small oscillation advances 2 arcsin(Omega_s T_s / 2) per turn [1], [2].

    The amplitude correction 1 - phi_hat^2/16 [1] enters the expected value.
    """
    tracker = make_tracker()
    tau_0 = 1 * nano
    phi_hat = tracker.ring.h * tracker.omega * tau_0
    Omega_s, T = tracker.Omega.real, tracker.T
    expected = 2 * np.arcsin(Omega_s * T / 2) / T * (1 - phi_hat**2 / 16)
    assert_allclose(small_amplitude_frequency(tracker, tau_0), expected, rtol=1e-6)


def test_kick_in_joules(make_tracker):
    """One turn adds q e V_rf(tau) to w and drifts tau by T_s kappa w [2, eq. (1)]."""
    for q in (1, 2):
        tracker = make_tracker(n=2, q=q)
        bunch = tracker.bunch
        bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True
        tau_0 = np.array([5, -20]) * nano
        bunch.tau, bunch.w = tau_0.copy(), np.zeros(2)
        tracker.track()
        phi = tracker.ring.h * tracker.omega * tau_0
        w_1 = q * e * tracker.ring.Vg * np.sin(phi)
        assert_allclose(bunch.w, w_1, rtol=1e-14)
        assert_allclose(bunch.tau, tau_0 + tracker.T * tracker.kappa * w_1, rtol=1e-14)


def test_space_charge_voltage_scales_with_charge(make_tracker):
    """V_sc carries the charge q e per particle [3, eq. (1)], so it doubles with q."""
    voltages = []
    for q in (1, 2):
        tracker = make_tracker(N=1e12, sig_eps=1 * micro, q=q)
        voltages.append(tracker.V_SC())
    assert_allclose(voltages[1], 2 * voltages[0], rtol=1e-14)


def test_space_charge_frequency_shift(make_tracker):
    """Below transition, space charge lowers the small-amplitude frequency [3], [5].

    The ratio follows mu^2 = 1 + V_sc'/V_rf' [3], with V_sc' from the curvature
    of the binomial line density at its center (central difference of its
    derivative), g = 1/2 + ln(b/a) and the radius a = 2 sqrt(sig_x sig_y) [5].
    """
    bunch = {"sig_tau": 30 * nano, "sig_w": 5 * mega * eV, "sig_eps": 1 * micro}
    spm = make_tracker(**bunch)
    sc = make_tracker(**bunch, N=2e12)

    b_ = sc.bunch
    sig_x = np.sqrt(17 * micro + (2.66 * b_.sig_delta()) ** 2)
    sig_y = np.sqrt(17 * micro)
    a = 2 * np.sqrt(sig_x * sig_y)
    b = np.sqrt(np.prod(sc.ring.b))
    g = 0.5 + np.log(b / a)
    h = 1 * pico
    slope = binomial_der(np.array([-h, h]), sig=b_.sig_tau, m=b_.m)
    curvature = (slope[1] - slope[0]) / (2 * h)
    dV_sc = g * Z_0 * e * b_.N / (b_.beta * b_.gamma**2 * sc.omega) * curvature
    dV_rf = sc.ring.Vg * sc.ring.h * sc.omega * np.cos(sc.ring.vphi_s)  # q = 1
    expected = np.sqrt(1 + dV_sc / dV_rf)

    ratio = small_amplitude_frequency(sc) / small_amplitude_frequency(spm)
    assert ratio < 1
    assert_allclose(ratio, expected, rtol=1e-5)


PHI = 0.3  # |vphi_s| of the accelerating and decelerating buckets
Y2 = np.cos(PHI) - (np.pi / 2 - PHI) * np.sin(PHI)  # bucket height factor [1]


@pytest.mark.parametrize(
    ("vphi_s", "gamma_t", "phi_u", "y2"),
    [
        (0, 6.1, np.pi, 1),
        (PHI, 6.1, np.pi - 2 * PHI, Y2),
        (-PHI, 6.1, -np.pi + 2 * PHI, Y2),
        (np.pi - PHI, 2.0, -np.pi + 2 * PHI, Y2),
        (np.pi + PHI, 2.0, np.pi - 2 * PHI, Y2),
    ],
    ids=["stationary", "acc-below", "dec-below", "acc-above", "dec-above"],
)
def test_separatrix(make_tracker, vphi_s, gamma_t, phi_u, y2):
    """The separatrix runs from phi_u = pi - 2 vphi_s (mod 2 pi) to the far turning
    point at constant H [1, ch. 3], [2], and its height at phi = 0 is
    w_b^2 = 2 q e V_g Y^2 / (pi h |kappa|), with
    Y^2 = cos vphi_s - (pi/2 - vphi_s) sin vphi_s
    for the accelerating bucket below transition [1, ch. 3]. The other buckets
    mirror it and share Y.
    """
    tracker = make_tracker(ring=Ring(vphi_s=vphi_s, gamma_t=gamma_t))
    ring, k = tracker.ring, tracker.ring.h * tracker.omega
    assert_allclose(ring.phi_u(), phi_u, rtol=1e-12)

    tau, w = tracker.separatrix()
    phi = k * tau
    assert_allclose(np.abs(phi[[0, -1]] - phi_u).min(), 0, atol=1e-12)
    assert phi[0] < 0 < phi[-1]
    assert_allclose(ring.U(phi[[0, -1]]), ring.U(phi_u), rtol=1e-12)
    H_u = tracker.H(phi_u / k, 0)
    assert_allclose(tracker.H(tau, w), H_u, rtol=1e-9)

    _, w_0 = tracker.separatrix(phi=np.array([0.0]))
    w_b = np.sqrt(2 * e * ring.Vg * y2 / (np.pi * ring.h * abs(tracker.kappa)))
    assert_allclose(np.abs(w_0), w_b, rtol=1e-12)

    tau, _ = tracker.separatrix(0.5)
    assert_allclose(ring.U(k * tau[[0, -1]]), ring.U(0.5), rtol=1e-12)


def test_clean_removes_particles_outside_separatrix(make_tracker):
    """clean() keeps |w| < w_sep at tau = 0 and drops |tau| > T_s/(2h) [1], [2].

    w_sep^2 = 2 q e V_g / (pi h |kappa|) for vphi_s = 0 below transition.
    """
    tracker = make_tracker(n=5)
    ring, kappa = tracker.ring, tracker.kappa
    w_sep = np.sqrt(2 * e * ring.Vg / (np.pi * ring.h * abs(kappa)))
    tau_b = tracker.tau_hat
    tracker.bunch.tau = np.array([0, 0, 0, 0.5 * tau_b, 1.01 * tau_b])
    tracker.bunch.w = np.array([0, 0.99 * w_sep, 1.01 * w_sep, 0, 0])
    lost = tracker.clean()
    assert lost.tolist() == [False, False, True, False, True]
    assert np.isnan(tracker.bunch.tau[lost]).all()


def test_match_energy_spread(make_tracker):
    """match() sets sig_w^2 = q e V_g (1 - cos sig_phi) / (pi h |kappa|) [2, eq. (5)].

    match(sig_tau) also assigns sig_tau and resamples the bunch. For sig_phi << 1
    the result approaches Omega_s sig_tau / |kappa|.
    """
    tracker = make_tracker(sig_tau=30 * nano, n=20_000)
    ring = tracker.ring
    for sig_tau in (50 * nano, 1 * nano):
        tracker.match(sig_tau=sig_tau)
        assert tracker.bunch.sig_tau == sig_tau
        assert_allclose(tracker.bunch.tau.std(), sig_tau, rtol=2e-2)
        sig_phi = ring.h * tracker.omega * sig_tau
        expected = np.sqrt(
            e * ring.Vg * (1 - np.cos(sig_phi)) / (np.pi * ring.h * abs(tracker.kappa))
        )
        assert_allclose(tracker.bunch.sig_w, expected, rtol=1e-12)
    linear = tracker.Omega.real * sig_tau / abs(tracker.kappa)
    assert_allclose(tracker.bunch.sig_w, linear, rtol=1e-3)


def test_match_mismatch_factor(make_tracker):
    """match(k) scales sig_tau by 1 + k and sig_w by 1 - k and resamples."""
    tracker = make_tracker(sig_tau=30 * nano, sig_w=5 * mega * eV, n=200_000)
    tracker.match(k=0.2)
    bunch = tracker.bunch
    sig_w = 4 * mega * eV
    assert_allclose([bunch.sig_tau, bunch.sig_w], [36 * nano, sig_w], rtol=1e-12)
    assert_allclose([bunch.tau.std(), bunch.w.std()], [36 * nano, sig_w], rtol=1e-2)


def test_estimate_voltage_inverts_synchrotron_frequency(make_tracker):
    """estimate_voltage(Omega_s) returns V_g / mu_eff^2 [3, eq. (5)]."""
    ring = Ring()
    tracker = make_tracker(ring=ring, sig_tau=30 * nano)
    Vg, Omega_s = ring.Vg, tracker.Omega.real
    sig_phi = ring.h * tracker.omega * 30 * nano
    estimate = tracker.estimate_voltage(Omega_s)
    assert_allclose(estimate, Vg / (1 - sig_phi**2 / 16) ** 2, rtol=1e-12)
    assert tracker.ring.Vg == estimate
    assert ring.Vg == Vg  # the shared Ring is unchanged
    assert_allclose(tracker.Omega.real**2, Omega_s**2 * estimate / Vg, rtol=1e-12)


def test_transverse_invariants(make_tracker):
    """eps_x and eps_y are exponential with mean 2 sig_eps [4, eq. (2)].

    The mean agrees within five standard errors at 1e5 samples, and a
    Kolmogorov-Smirnov test must not reject at p = 0.01.
    """
    sig_eps = 1 * micro
    tracker = make_tracker(n=100_000, sig_eps=sig_eps, eps=None)
    eps = tracker.bunch.eps
    assert eps.shape == (2, 100_000)
    assert_allclose(eps.mean(axis=1), 2 * sig_eps, rtol=5 / np.sqrt(1e5))
    for plane in eps:
        assert stats.kstest(plane, stats.expon(scale=2 * sig_eps).cdf).pvalue > 0.01


def test_beam_radius_without_dispersion(make_tracker):
    """With D = 0, a_i = 2 sqrt(beta_i sig_eps), the round-beam radius [4, eq. (4)]."""
    tracker = make_tracker(ring=Ring(D=0), sig_eps=1 * micro)
    assert_allclose(tracker.a().ravel(), 2 * np.sqrt(17 * micro), rtol=1e-12)


@pytest.mark.parametrize("sig_eps", [np.nan, 0.0, -1 * micro])
def test_space_charge_requires_emittance(make_tracker, sig_eps):
    """With N > 0, Tracker rejects an rms emittance that is not positive and finite.

    Without space charge (N = 0) the emittance is unused and any value passes.
    """
    with pytest.raises(ValueError, match="sig_eps"):
        make_tracker(N=1e12, sig_eps=sig_eps)
    make_tracker(N=0, sig_eps=sig_eps)


def test_beam_radius_with_dispersion(make_tracker):
    """The geometric mean of a_x and a_y is the equal-area radius 2 sqrt(sig_x sig_y).

    sig_u^2 = beta_u sig_eps + D_u^2 sig_delta^2 [4], [5]; for the default ring
    and sig_w = 5 MeV the radius is 10.36 mm.
    """
    tracker = make_tracker(sig_w=5 * mega * eV, sig_eps=1 * micro)
    sig_x = np.sqrt(17 * micro + (2.66 * tracker.bunch.sig_delta()) ** 2)
    sig_y = np.sqrt(17 * micro)
    assert_allclose(tracker.a().ravel(), [2 * sig_x, 2 * sig_y], rtol=1e-12)
    a = np.sqrt(np.prod(tracker.a()))
    assert_allclose(a, 2 * np.sqrt(sig_x * sig_y), rtol=1e-12)
    assert_allclose(a, 10.36 * milli, atol=5 * micro)


def test_frozen_moments(make_tracker):
    """FROZEN_MEAN and FROZEN_WIDTH hold the moments; otherwise update() sets them."""
    tracker = make_tracker(sig_tau=30 * nano, sig_w=5 * mega * eV)
    bunch = tracker.bunch
    bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = True
    bunch.tau = bunch.tau + 5 * nano
    bunch.update()
    assert (bunch.mean_tau, bunch.sig_tau) == (0, 30 * nano)
    bunch.FROZEN_MEAN = bunch.FROZEN_WIDTH = False
    bunch.update()
    assert_allclose(
        [bunch.mean_tau, bunch.sig_tau], [bunch.tau.mean(), bunch.tau.std()], rtol=1e-12
    )


def test_seed_reproducible(make_tracker):
    """Bunches with equal seeds track to identical coordinates."""
    runs = []
    for _ in range(2):
        tracker = make_tracker(N=1e12, sig_eps=1 * micro, eps=None, seed=3)
        for _ in range(20):
            tracker.track()
        runs.append((tracker.bunch.tau, tracker.bunch.w, tracker.bunch.eps))
    for first, second in zip(*runs, strict=True):
        assert_allclose(first, second, rtol=0, atol=0)


def test_deprecated_bunch_exponent(make_tracker):
    """Bunch(mu_l=...) warns and sets Bunch.m."""
    with pytest.warns(DeprecationWarning, match="mu_l"):
        tracker = make_tracker(mu_l=1.5)
    assert tracker.bunch.m == 1.5


def test_deprecated_centroid_names(make_tracker):
    """Bunch.mu_tau and Bunch.mu_w warn and alias mean_tau and mean_w."""
    bunch = make_tracker().bunch
    with pytest.warns(DeprecationWarning, match="mu_tau"):
        bunch.mu_tau = 1 * nano
    with pytest.warns(DeprecationWarning, match="mu_w"):
        bunch.mu_w = 2 * kilo * eV
    assert (bunch.mean_tau, bunch.mean_w) == (1 * nano, 2 * kilo * eV)
    with pytest.warns(DeprecationWarning, match="mu_tau"):
        assert bunch.mu_tau == 1 * nano
