"""Finite-difference Laplace solver with fixed-potential conductors.

Solves  d2phi/dx2 + d2phi/dy2 = 0  on a uniform grid. Points marked as fixed
(conductors and the outer boundary) keep their potential. Interior points are
updated by red-black successive over-relaxation (SOR) or by Jacobi iteration.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

EPS0 = 8.8541878128e-12  # F/m


@dataclass
class Grid:
    phi: np.ndarray      # potential, V
    fixed: np.ndarray    # True where the potential is held fixed
    h: float             # grid spacing, m


@dataclass
class Result:
    phi: np.ndarray
    iterations: int
    residual: float


def _optimal_omega(nx, ny):
    rho = 0.5 * (np.cos(np.pi / nx) + np.cos(np.pi / ny))
    return 2.0 / (1.0 + np.sqrt(1.0 - rho**2))


def solve_laplace(grid: Grid, method="sor", tol=1e-8, max_iter=200_000, omega=None) -> Result:
    """Iterate until the largest update falls below ``tol`` times the potential range."""
    phi = grid.phi.astype(float).copy()
    free = ~grid.fixed
    free[0, :] = free[-1, :] = free[:, 0] = free[:, -1] = False
    scale = max(np.ptp(phi), 1e-30)
    ny, nx = phi.shape
    if method == "sor":
        w = omega if omega is not None else _optimal_omega(nx, ny)
        ii, jj = np.indices(phi.shape)
        colours = [free & ((ii + jj) % 2 == c) for c in (0, 1)]
    elif method != "jacobi":
        raise ValueError("method must be 'sor' or 'jacobi'")

    for it in range(1, max_iter + 1):
        if method == "jacobi":
            avg = np.zeros_like(phi)
            avg[1:-1, 1:-1] = 0.25 * (phi[2:, 1:-1] + phi[:-2, 1:-1] + phi[1:-1, 2:] + phi[1:-1, :-2])
            delta = np.where(free, avg - phi, 0.0)
            phi += delta
            change = np.max(np.abs(delta))
        else:
            change = 0.0
            for mask in colours:
                avg = np.zeros_like(phi)
                avg[1:-1, 1:-1] = 0.25 * (phi[2:, 1:-1] + phi[:-2, 1:-1] + phi[1:-1, 2:] + phi[1:-1, :-2])
                delta = np.where(mask, w * (avg - phi), 0.0)
                phi += delta
                change = max(change, np.max(np.abs(delta)))
        if change < tol * scale:
            return Result(phi, it, change)
    raise RuntimeError(f"no convergence after {max_iter} iterations (last change {change:.3e})")


def field(phi, h):
    """Electric field E = -grad(phi), returned as (Ex, Ey) in V/m."""
    dphidy, dphidx = np.gradient(phi, h)
    return -dphidx, -dphidy


def capacitance_per_length(phi, h, delta_v):
    """Capacitance per unit length from stored energy, C = 2W / dV^2 (F/m)."""
    ex, ey = field(phi, h)
    energy = 0.5 * EPS0 * np.sum(ex**2 + ey**2) * h * h
    return 2.0 * energy / delta_v**2


def parallel_plates(width, gap, box, h, voltage=1.0):
    """Two plates at +V/2 and -V/2, centred in a grounded square box of side ``box``."""
    n = int(round(box / h)) + 1
    phi = np.zeros((n, n))
    fixed = np.zeros((n, n), bool)
    fixed[0, :] = fixed[-1, :] = fixed[:, 0] = fixed[:, -1] = True
    c = n // 2
    half_w = int(round(width / (2 * h)))
    half_g = int(round(gap / (2 * h)))
    cols = slice(c - half_w, c + half_w + 1)
    for row, v in ((c - half_g, voltage / 2), (c + half_g, -voltage / 2)):
        phi[row, cols] = v
        fixed[row, cols] = True
    return Grid(phi, fixed, h)
