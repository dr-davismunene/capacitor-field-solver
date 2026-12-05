"""Produce docs/capacitor_demo.png: potential, field lines and fringing."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from fieldsolver import capacitance_per_length, field, parallel_plates, solve_laplace
from fieldsolver.laplace import EPS0

h, gap = 0.005, 0.08
grid = parallel_plates(0.3, gap, box=1.0, h=h)
phi = solve_laplace(grid, tol=1e-9).phi
ex, ey = field(phi, h)
x = np.linspace(0, 1, phi.shape[1])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
cs = ax1.contourf(x, x, phi, levels=31, cmap="RdBu_r")
ax1.streamplot(x, x, ex, ey, color="k", linewidth=0.5, density=1.1, arrowsize=0.6)
ax1.set(xlim=(0.25, 0.75), ylim=(0.3, 0.7), aspect="equal", title="Potential and field lines")
ax1.set(xlabel="x (m)", ylabel="y (m)")
fig.colorbar(cs, ax=ax1, label="φ (V)")

widths = np.array([0.08, 0.12, 0.2, 0.3, 0.4])
ratios = []
for w in widths:
    g = parallel_plates(w, 0.04, box=1.0, h=h)
    p = solve_laplace(g, tol=1e-9).phi
    ratios.append(capacitance_per_length(p, h, 1.0) / (EPS0 * w / 0.04))
ax2.plot(widths / 0.04, ratios, "o-", color="#2f5fb3")
ax2.axhline(1, color="grey", ls=":")
ax2.set(xlabel="plate width / gap", ylabel="C / C_ideal", title="Fringing raises capacitance above εw/d")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "capacitor_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
