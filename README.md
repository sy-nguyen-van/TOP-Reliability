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

## Notes

* Linear element formulations are implemented for all supported types; higher-order elements are not yet included
* Meshes can be imported as node and element arrays
* This Julia version provides better performance and readability compared to the original MATLAB code

## References

* Original MATLAB MRF code: [https://github.com/jnorato/MRF](https://github.com/jnorato/MRF)
* FEM theory: standard textbooks on linear elasticity and finite elements
