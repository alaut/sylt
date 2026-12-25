"""Plot bunches sampled by bivariate_binomial for several binomial exponents m."""

import matplotlib.pyplot as plt

from sylt.geometry import bivariate_binomial
from sylt.plotting import plot_phase_space

plt.style.use("sylt.sylt")

for m in [0.5, 1, 1.12, 1.5, 2, 5]:
    x, y = bivariate_binomial(2, 1, 1_000_000, m=m)
    plot_phase_space({"x": x, "y": y}, [["x", "y"]], title=f"m = {m}")

plt.show()
