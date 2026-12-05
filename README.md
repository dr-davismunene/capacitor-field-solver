# Capacitor Field Solver

![tests](https://github.com/dr-davismunene/capacitor-field-solver/actions/workflows/tests.yml/badge.svg)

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

## Run it

```bash
pip install -r requirements.txt
pytest -q
PYTHONPATH=src python examples/demo.py     # regenerate docs/capacitor_demo.png
```

## Example

```python
from fieldsolver import parallel_plates, solve_laplace, capacitance_per_length

grid = parallel_plates(width=0.3, gap=0.04, box=1.0, h=0.005)
result = solve_laplace(grid)
print(result.iterations, "SOR iterations")
print(capacitance_per_length(result.phi, grid.h, delta_v=1.0), "F/m")
```

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
