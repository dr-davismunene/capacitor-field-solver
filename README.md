# Capacitor Field Solver

[![tests](https://github.com/dr-davismunene/capacitor-field-solver/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/capacitor-field-solver/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863350.svg)](https://doi.org/10.5281/zenodo.24863350)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Code style: ruff](https://img.shields.io/badge/lint-ruff-informational)

A finite-difference Laplace solver for electrostatic potential, electric field and capacitance, with every result checked against theory.

**Origin.** This is an open reference implementation of field-modelling material from my teaching of *Electricity and Magnetism* and *Engineering Physics* at the Technical University of Kenya (2023–2025). The code here was written in 2026 as a clean, tested version.

![Potential, field lines and fringing](docs/capacitor_demo.png)

## What it does

- Solves Laplace's equation on a uniform grid with fixed-potential conductors.
- Uses **red-black successive over-relaxation (SOR)** with the optimal relaxation factor, or Jacobi iteration for comparison.
- Computes the electric field `E = −∇φ` and the capacitance per unit length from the stored field energy, `C = 2W/ΔV²`.

## What the tests check

| Test | Expectation |
|---|---|
| Analytic box (`φ = V sin(πx/a)` on one edge) | Agrees with the exact `sinh` series solution |
| Grid refinement | Observed convergence order between 1.8 and 2.2 |
| SOR versus Jacobi | SOR needs at least ten times fewer iterations |
| Wide parallel plates | Mid-gap field equals `ΔV/d` within 3 %, with no horizontal component |
| Symmetry | Potential is antisymmetric about the mid-plane |
| Fringing | `C > ε₀w/d`, and the excess shrinks as the plate aspect ratio grows |

## Installation

```bash
git clone https://github.com/dr-davismunene/capacitor-field-solver.git
cd capacitor-field-solver
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
from fieldsolver import parallel_plates, solve_laplace, capacitance_per_length

grid = parallel_plates(width=0.3, gap=0.04, box=1.0, h=0.005)
result = solve_laplace(grid)
print(result.iterations, "SOR iterations")
print(capacitance_per_length(result.phi, grid.h, delta_v=1.0), "F/m")
```

## Project structure

```
capacitor-field-solver/
├── src/fieldsolver/laplace.py   SOR and Jacobi solvers, field and capacitance
├── tests/test_laplace.py        analytic, convergence, symmetry and fringing checks
├── examples/demo.py             regenerates docs/capacitor_demo.png
├── docs/capacitor_demo.png
└── .github/workflows/           runs lint and tests on every push
```

## Scope and limitations

- Two-dimensional (per unit length) electrostatics in a uniform medium.
- Conductors are thin and aligned with the grid; the grounded box also stores field energy, which slightly raises the computed capacitance.
- Uniform grids only; no adaptive refinement or dielectric interfaces.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
