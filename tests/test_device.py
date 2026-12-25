"""Tests of device selection and of the batched torch turn loop."""

import numpy as np
import pytest
import torch
from numpy.testing import assert_allclose, assert_array_equal
from scipy.constants import eV, mega, micro, nano

from sylt import device as sylt_device
from sylt.device import select_device
from sylt.functions import binomial_der
from sylt.tracking import _numpy

SC_TM = {"N": 2e12, "sig_eps": 1 * micro, "eps": None, "sig_tau": 30 * nano}


def test_select_device_explicit():
    """An explicit device passes through unchanged."""
    assert select_device(10**9, "cpu") == torch.device("cpu")


def test_small_bunch_tracks_with_numpy(make_tracker):
    """Below TORCH_MIN_PARTICLES and without a device, the tracker uses NumPy."""
    assert make_tracker(n=sylt_device.TORCH_MIN_PARTICLES - 1).device is None
    assert make_tracker(n=100, device="cpu").device == torch.device("cpu")


def test_select_device_below_gpu_size(monkeypatch):
    """A bunch below GPU_MIN_PARTICLES stays on the CPU even with CUDA."""
    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    assert select_device(sylt_device.GPU_MIN_PARTICLES - 1) == torch.device("cpu")


def test_select_device_without_cuda(monkeypatch):
    """Without CUDA every bunch runs on the CPU."""
    monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
    assert select_device(10**7) == torch.device("cpu")


def test_select_device_memory_fallback(monkeypatch):
    """A bunch larger than the free CUDA memory falls back to the CPU."""
    monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
    monkeypatch.setattr(torch.cuda, "mem_get_info", lambda: (2**20, 2**30))
    assert select_device(10**7) == torch.device("cpu")


def test_binomial_der_tensor_matches_ndarray():
    """The tensor and ndarray forms of binomial_der agree to roundoff."""
    x = np.linspace(-3, 3, 601)
    for m in (0.5, 1.0, 1.5, 3.0):
        ref = binomial_der(x, sig=1.0, amp=2.0, m=m)
        out = binomial_der(torch.as_tensor(x), sig=1.0, amp=2.0, m=m)
        assert isinstance(ref, np.ndarray)
        assert isinstance(out, torch.Tensor)
        assert_allclose(out.numpy(), ref, rtol=1e-14, atol=0)


def assert_same_bunch(actual, desired, rtol=1e-12):
    """Assert equal coordinates to rtol, with atol at rtol times their rms."""
    for x, y in [(actual.tau, desired.tau), (actual.w, desired.w)]:
        assert_allclose(_numpy(x), y, rtol=rtol, atol=rtol * np.nanstd(y))
    assert_allclose(actual.sig_tau, desired.sig_tau, rtol=rtol)


@pytest.mark.parametrize("device", [None, "cpu"])
def test_batched_turns_match_single_turns(make_tracker, device):
    """track(turns=k) equals k calls of track() to roundoff."""
    batched = make_tracker(device=device, **SC_TM)
    single = make_tracker(device=device, **SC_TM)
    batched.track(turns=50)
    for _ in range(50):
        single.track()
    assert_same_bunch(batched.bunch, single.bunch)


def test_torch_matches_numpy(make_tracker):
    """The torch CPU kernel reproduces the NumPy kernel over 200 turns."""
    ref, out = make_tracker(**SC_TM), make_tracker(device="cpu", **SC_TM)
    assert ref.device is None
    ref.track(turns=200)
    out.track(turns=200)
    assert_same_bunch(out.bunch, ref.bunch)


@pytest.mark.parametrize("device", [None, "cpu"])
def test_lost_particles_stay_lost(make_tracker, device):
    """Particles set to NaN stay NaN and do not enter the moments of the next turn."""
    tracker = make_tracker(device=device, **SC_TM)
    lost = np.zeros(tracker.bunch.n, bool)
    lost[::10] = True
    tracker.bunch.tau[lost] = np.nan
    tracker.bunch.w[lost] = np.nan
    tracker.track(turns=10)
    tau = tracker.bunch.tau.copy()
    tracker.track()
    assert_array_equal(np.isnan(tracker.bunch.tau), lost)
    assert_array_equal(np.isnan(tracker.bunch.w), lost)
    assert_allclose(tracker.bunch.sig_tau, np.std(tau[~lost]), rtol=1e-12)


@pytest.mark.parametrize("device", [None, "cpu"])
def test_track_returns_new_arrays(make_tracker, device):
    """track() rebinds bunch.tau and bunch.w instead of writing into caller arrays."""
    tracker = make_tracker(device=device)
    tau, w = tracker.bunch.tau, tracker.bunch.w
    tau0, w0 = tau.copy(), w.copy()
    tracker.track()
    assert_array_equal(tau, tau0)
    assert_array_equal(w, w0)


@pytest.mark.gpu
def test_cuda_matches_cpu(make_tracker):
    """A CUDA tracker reproduces the float64 CPU tracker over 200 turns."""
    bunch = SC_TM | {"sig_w": 5 * mega * eV, "n": 20_000}
    cpu, cuda = (
        make_tracker(device="cpu", **bunch),
        make_tracker(device="cuda", **bunch),
    )
    cpu.track(turns=200)
    cuda.track(turns=200)
    assert_same_bunch(cuda.bunch, cpu.bunch)
