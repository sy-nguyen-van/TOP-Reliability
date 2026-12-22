# Julia FEM with Tri3, Quad4, Tet4, and Hex8 Elements

This repository provides a Finite Element Method (FEM) implementation in Julia, adapted from the original **MATLAB code** [MRF by jnorato](https://github.com/jnorato/MRF). While the MATLAB version did not include support for Tri3 and Tet4 elements, this Julia version extends the functionality to handle multiple element types for 2D and 3D linear elasticity problems.

## Features

* Translated from MATLAB to Julia for improved performance and readability
* Supports the following element types:

  * **Tri3**: Linear triangular element (2D)
  * **Quad4**: Linear quadrilateral element (2D)
  * **Tet4**: Linear tetrahedral element (3D)
  * **Hex8**: Linear hexahedral element (3D)
* Modular and extensible design for experimenting with new elements
* Original MRF functionality retained

* Reliability-based topology optimization (RBTO) with the first-order reliability method (FORM), see below

## Reliability-based topology optimization (RBTO-FORM)

The `RBTO/` folder minimizes the structural volume under a reliability constraint, with random loads and a random Young's modulus:

```
min V(ρ)   subject to   β_j(ρ) ≥ β_t     (equivalently  Pf_j ≈ Φ(-β_j) ≤ Φ(-β_t))
```

* Random variables: normal, lognormal and Gumbel, optionally correlated
* Limit states: compliance and displacement, one or several at a time
* Reliability analysis: reliability index approach (RIA, improved HL-RF) or performance measure approach (PMA)
* Analytical (adjoint) sensitivity `dβ/dρ = (∂G/∂ρ) / |∇u G|` at the most probable point, used by MMA
* One stiffness factorization per design iteration: the FORM iterations need no additional FE solution

The formulation, derivation and limitations are in [RBTO/README.md](RBTO/README.md) (in Vietnamese).

Requirements: Julia 1.10 with `NearestNeighbors`, `Kronecker` and `LazyGrids`, plus `CairoMakie` for the example's figures.

Verify the sensitivities (finite differences) and FORM (exact solutions, Monte Carlo):

```
julia --startup-file=no RBTO/verify_rbto.jl
```

Run the 2D cantilever example. It compares deterministic (DTO) and reliability-based designs, and writes to `outputs/RBTO_cantilever2d/`:

```
julia --startup-file=no -t 5 --gcthreads=5 run_RBTO_cantilever2d.jl
```

### Example results

Cantilever of 100 × 50 mm, 80 × 40 Quad4 elements, clamped on the left and loaded at the middle of the right edge. Random variables (mean, standard deviation):

| Variable | Distribution | Mean | Std |
|---|---|---|---|
| Vertical load P1 (N) | Gumbel | 1000 | 150 |
| Axial load P2 (N) | Normal | 200 | 80 |
| Young's modulus E (MPa) | Lognormal | 119 000 | 11 900 |

P1 and P2 have a correlation of 0.3 in standard-normal space. The compliance limit is 6 times, and the displacement limit 3.8 times, the mean response of the fully solid domain. Monte Carlo uses 5 million samples.

| Design | Limit state | Volume fraction | β (FORM) | Pf (FORM) | Pf (Monte Carlo) | Iterations |
|---|---|---|---|---|---|---|
| DTO, mean values | Compliance | 0.142 | 0.15 | 4.40e-1 | 4.46e-1 | 99 |
| RBTO-RIA, β_t = 2 | Compliance | 0.250 | 2.00 | 2.27e-2 | 2.32e-2 | 88 |
| RBTO-RIA, β_t = 3 | Compliance | 0.390 | 3.00 | 1.35e-3 | 1.34e-3 | 91 |
| RBTO-PMA, β_t = 3 | Compliance | 0.391 | 3.00 | 1.35e-3 | 1.39e-3 | 90 |
| RBTO-RIA, β_t = 3, two constraints | Compliance | 0.390 | 3.00 | 1.35e-3 | 1.36e-3 | 92 |
| | Displacement | | 3.18 | 7.42e-4 | 7.48e-4 | |

* The deterministic design satisfies the limit at the mean values but fails with a probability of about 45%. Reaching β = 3 takes about 2.7 times its volume.
* RIA and PMA lead to nearly the same design, and FORM agrees with Monte Carlo to within about 3%.
* With two constraints, compliance governs. The displacement constraint is satisfied with a small margin.

![Optimized designs](outputs/RBTO_cantilever2d/designs.png)

![Convergence history](outputs/RBTO_cantilever2d/convergence.png)

## RBDO examples

The `RBDO/` folder has three small problems to start with: a mathematical benchmark, a cantilever beam and a ten-bar truss. Each one compares the deterministic design with RBDO by RIA and PMA, including accuracy against Monte Carlo and the number of limit state calls. Formulation and results are in [RBDO/README.md](RBDO/README.md) (in Vietnamese).

```
julia --startup-file=no run_RBDO_examples.jl
julia --startup-file=no RBDO/verify_rbdo.jl
```

## Verifying the FEM code

Checks the Abaqus mesh reader, patch tests (Tri3, Quad4, Hex8), beam theory, analytical gradients and the MMA loop:

```
julia --startup-file=no verify_FEM.jl
```

## Notes

* Linear element formulations are implemented for all supported types; higher-order elements are not yet included
* Meshes can be imported as node and element arrays
* This Julia version provides better performance and readability compared to the original MATLAB code

## References

* Original MATLAB MRF code: [https://github.com/jnorato/MRF](https://github.com/jnorato/MRF)
* FEM theory: standard textbooks on linear elasticity and finite elements
