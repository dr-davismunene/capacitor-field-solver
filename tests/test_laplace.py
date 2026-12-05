import numpy as np
import pytest

from fieldsolver import Grid, capacitance_per_length, field, parallel_plates, solve_laplace
from fieldsolver.laplace import EPS0


def sine_box(n, a=1.0, b=1.0, v=1.0):
    """Box with phi = V sin(pi x/a) on the top edge and zero elsewhere."""
    h = a / (n - 1)
    x = np.linspace(0, a, n)
    y = np.linspace(0, b, int(round(b / h)) + 1)
    phi = np.zeros((y.size, x.size))
    phi[-1, :] = v * np.sin(np.pi * x / a)
    fixed = np.zeros_like(phi, bool)
    fixed[0, :] = fixed[-1, :] = fixed[:, 0] = fixed[:, -1] = True
    X, Y = np.meshgrid(x, y)
    exact = v * np.sin(np.pi * X / a) * np.sinh(np.pi * Y / a) / np.sinh(np.pi * b / a)
    return Grid(phi, fixed, h), exact


@pytest.mark.parametrize("method", ["sor", "jacobi"])
def test_matches_analytic_solution(method):
    grid, exact = sine_box(21)
    res = solve_laplace(grid, method=method, tol=1e-10)
    assert np.max(np.abs(res.phi - exact)) < 2e-3


def test_second_order_convergence():
    errs = []
    for n in (11, 21, 41):
        grid, exact = sine_box(n)
        errs.append(np.max(np.abs(solve_laplace(grid, tol=1e-12).phi - exact)))
    orders = np.log2(np.array(errs[:-1]) / np.array(errs[1:]))
    assert np.all((orders > 1.8) & (orders < 2.2)), orders


def test_sor_needs_far_fewer_iterations_than_jacobi():
    grid, _ = sine_box(31)
    sor = solve_laplace(grid, "sor", tol=1e-8).iterations
    jac = solve_laplace(grid, "jacobi", tol=1e-8).iterations
    assert sor * 10 < jac


def test_uniform_field_between_wide_plates():
    width, gap = 0.4, 0.04
    grid = parallel_plates(width, gap, box=1.0, h=0.005)
    phi = solve_laplace(grid, tol=1e-9).phi
    ex, ey = field(phi, grid.h)
    c = phi.shape[0] // 2
    # centre of the gap: field is vertical and close to dV / d
    assert abs(ey[c, c]) == pytest.approx(1.0 / gap, rel=0.03)
    assert abs(ex[c, c]) < 1e-6 * abs(ey[c, c])


def test_potential_is_antisymmetric():
    grid = parallel_plates(0.3, 0.06, box=1.0, h=0.01)
    phi = solve_laplace(grid, tol=1e-10).phi
    assert np.allclose(phi, -phi[::-1, :], atol=1e-7)


def test_capacitance_exceeds_ideal_and_fringing_shrinks_with_aspect_ratio():
    gap, h = 0.04, 0.005
    ratios = []
    for width in (0.12, 0.4):
        grid = parallel_plates(width, gap, box=1.0, h=h)
        phi = solve_laplace(grid, tol=1e-9).phi
        ratios.append(capacitance_per_length(phi, h, 1.0) / (EPS0 * width / gap))
    assert all(r > 1.0 for r in ratios)
    assert ratios[1] < ratios[0]
