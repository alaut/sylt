# sylt

sylt (**SY**nchrotron **L**ongitudinal **T**racker) tracks macroparticles turn by turn in longitudinal phase space $(\tau, w)$ through a single-harmonic RF system, with longitudinal space charge and its dependence on the betatron amplitude of each particle [1], [2].

## Model

Each call of `Tracker.track()` applies the one-turn map (1), an energy kick at the RF gap followed by a drift around the ring [3]:

$$
\begin{aligned}
w_{i+1} &= w_i + qe\left[V_{rf}(\tau_i) + V_{sc}(\tau_i)\right]\\
\tau_{i+1} &= \tau_i + \kappa T_s w_{i+1}
\end{aligned}
\tag{1}
$$

where $i$ counts turns, $\kappa = \eta/(\beta_s^2E_s)$, $\eta = 1/\gamma_t^2 - 1/\gamma_s^2$ and $T_s = 2\pi R/(\beta_sc)$. Energies are in joules, $q$ is the charge number and $e$ the elementary charge. Equation (2) gives the RF voltage relative to the synchronous particle:

$$
V_{rf}(\tau) = V_g\left[\sin(h\omega_s\tau + \varphi_s) - \sin\varphi_s\right] .
\tag{2}
$$

Equation (3) gives the space-charge voltage of the line density $\lambda(\tau) = qeN_bf(\tau)$, where $N_b$ is the bunch population and $f$ the binomial density of exponent $m$, centroid $\langle\tau\rangle$ and rms length $\sigma_\tau$ [4]:

$$
V_{sc}(\tau) = \frac{\bar{g}Z_0}{\beta_s\gamma_s^2\omega_s}\,\frac{d\lambda}{d\tau} .
\tag{3}
$$

Equation (4) gives the geometry factor in (3), averaged over the betatron motion of each particle [5]:

$$
\bar{g} = \frac{1}{2} + \ln\frac{b}{a} - \frac{\overline{r^2}}{2a^2}, \qquad
\overline{r^2} = \frac{\beta_x\epsilon_x + \beta_y\epsilon_y}{2} + \left(D_x^2 + D_y^2\right)\delta^2
\tag{4}
$$

where $\epsilon_x$ and $\epsilon_y$ are the betatron invariants of the particle, $\delta$ its momentum deviation and $b$ the geometric mean of the two pipe half-apertures. Equation (5) gives the radius of the equivalent uniform beam [1]:

$$
a = 2\sqrt{\sigma_x\sigma_y}, \qquad
\sigma_u^2 = \beta_u\epsilon_{rms} + D_u^2\sigma_\delta^2, \quad u \in \{x, y\}
\tag{5}
$$

with $\epsilon_{rms}$ the rms emittance and $\sigma_\delta$ the rms momentum spread. Pages [3] to [5] document each term against the code; the symbols follow [6].

## Installation

sylt requires Python 3.12 or later, NumPy, SciPy, Matplotlib and PyTorch. Without an explicit device, the tracker uses NumPy below `sylt.device.TORCH_MIN_PARTICLES` macroparticles, CUDA from `sylt.device.GPU_MIN_PARTICLES` when present, and torch on the CPU otherwise. Install torch first, from the CUDA 12.6 index for a GPU or from the CPU index otherwise:

```bash
pip install "torch>=2.7,<2.15" --index-url https://download.pytorch.org/whl/cu126
pip install "sylt @ git+https://github.com/alaut/sylt"
```

The CPU index is `https://download.pytorch.org/whl/cpu`. `Tracker(bunch, ring, device="cpu")` fixes the device.

The optional extra `md` adds pandas for `sylt.md.load_md_data`. A development install from a clone adds pytest and ruff:

```bash
git clone https://github.com/alaut/sylt
cd sylt
pip install -e ".[md]" --group dev
```

## Example

```python
from scipy.constants import eV, giga, kilo, mega, micro, nano

from sylt.tracking import Bunch, Ring, Tracker

ring = Ring(R=100, h=8, Vg=80 * kilo, gamma_t=6.1)
bunch = Bunch(
    E=2.938272 * giga * eV,  # total energy (J)
    sig_tau=30 * nano,  # rms bunch length (s)
    sig_w=5 * mega * eV,  # rms energy spread (J)
    n=50_000,  # macroparticles
    N=2e12,  # bunch population
    sig_eps=1 * micro,  # rms transverse emittance (m rad)
    eps=None,  # draw the betatron invariants of each particle
    seed=0,
)
tracker = Tracker(bunch, ring)

tracker.track(turns=1_000)
tracker.clean()
fig, axes = tracker.show()
fig.savefig("phase_space.png")
```

The scripts in `examples/` write their figures to `examples/figs/` and their data to `examples/data/`:

| Script | Output |
|---|---|
| `bunch_generation.py` | sampled bunches for exponents $m$ from 0.5 to 5 |
| `demo_spm.py` | phase space of a mismatched bunch before and after 1000 turns |
| `demo_comparison.py` | ghost-particle tracks with SPM, SPM+SC and SPM+SC+TM |
| `plot_comparison.py` | still frame and animation of the `demo_comparison.py` data |
| `demo_tune_blur.py` | synchrotron frequency ratio $\mu = \Omega/\Omega_s$ against amplitude $\hat{\phi}$ |

The environment variable `SYLT_NUM_TURNS` overrides the number of tracked turns, and `SYLT_DEVICE` (`cpu` or `cuda`) sets the device of `demo_comparison.py`. `plot_comparison.py` draws the animation frames in one process per CPU core.

## Tests

```bash
pytest -m "not slow and not gpu"
ruff check .
ruff format --check .
```

The marker `slow` selects the full-length validation runs and `gpu` the comparison of the CUDA and CPU trackers; tests marked `gpu` skip without CUDA. `python benchmarks/turn.py --device cuda` times one turn.

## References

1. A. J. Laut and A. Lasheen, "Influence of transverse motion on longitudinal space charge in the CERN PS," in *Proc. 64th ICFA Adv. Beam Dyn. Workshop High-Intensity High-Brightness Hadron Beams (HB2021)*, Batavia, IL, USA, 2021, pp. 83–88, doi: [10.18429/JACoW-HB2021-MOP13](https://doi.org/10.18429/JACoW-HB2021-MOP13).
2. A. J. Laut, "Longitudinal space charge modeling in the CERN PS," M.S. thesis, Université Paris-Saclay, France, 2021, CERN-THESIS-2021-276.
3. A. J. Laut, "sylt: Longitudinal tracking." [Online]. Available: https://alexlaut.com/sylt/spm
4. A. J. Laut, "sylt: Space-charge voltage." [Online]. Available: https://alexlaut.com/sylt/sc
5. A. J. Laut, "sylt: Transverse motion." [Online]. Available: https://alexlaut.com/sylt/tm
6. A. J. Laut, "Notation and conventions." [Online]. Available: https://alexlaut.com/notes/notation
