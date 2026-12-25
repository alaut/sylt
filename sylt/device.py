"""Selection of the torch device for the tracking kernels."""

import logging

import torch

log = logging.getLogger(__name__)

TORCH_MIN_PARTICLES = 20_000  # NumPy tracks fewer particles faster (benchmarks/turn.py)
GPU_MIN_PARTICLES = 100_000  # below this size CUDA gains less than 1.5x over the CPU
BYTES_PER_PARTICLE = 8 * 32  # float64 arrays alive during one turn, upper bound


def select_device(n: int, device: torch.device | str | None = None) -> torch.device:
    """Return the torch device for a bunch of n particles.

    An explicit device passes through. Otherwise CUDA serves a bunch of at least
    GPU_MIN_PARTICLES that fits in free memory, and the CPU serves the rest.
    """
    if device is not None:
        return torch.device(device)
    if n < GPU_MIN_PARTICLES or not torch.cuda.is_available():
        return torch.device("cpu")
    free, _ = torch.cuda.mem_get_info()
    if n * BYTES_PER_PARTICLE > free:
        log.info("%d particles exceed the free CUDA memory; using the CPU", n)
        return torch.device("cpu")
    return torch.device("cuda")
