# qplex

A linear algebra library, based on complex numbers, aimed at quantum physics.

Header only, C++20, fixed-size matrices (`Matrix<FloatType, N>`, `FloatType` = `float`, `double` or `long double`).
Add this directory to the include path.

| Header | What it provides |
|---|---|
| `qplex.hpp` | `Complex`, `ComplexView`, `Matrix<T, N>` (zero-initialized, `std::regular`; `Identity`, `Diagonal`, `Adjoint`, `Conj`, `Data`, `Size`, `==`, `+ - *`), `MaxAbsDiff`, `UnitarityDefect`, `HermiticityDefect`, raw-buffer `backend` kernels |
| `concepts.hpp` | `RealScalar`, `HermitianMatrix` |
| `jacobi.hpp` | Complex Hermitian Jacobi eigensolver (Valdiviesso 2024, §3): `JacobiOptions`, `Eigensystem`, `Jacobi`, `SortAscending` |
| `sequential.hpp` | Sequential diagonalization (Valdiviesso 2024, §4): eigenpair `Match`/`Relabel`, `SequentialDiagonalizer`, adaptive path `Transport`, flag bits |

Tests live in [qplex-testsuite](https://github.com/gustavogx/qplex-testsuite) (GoogleTest).

## Path transport step control

`Transport` accepts a step only when the match is clear **and** the step is adiabatic:
`||dH||_F <= gap_fraction * g`, with dH the traceless part of `H(t+h) - H(t)` (a multiple of I moves no gap and
no eigenvector) and g the smallest eigenvalue gap of the current eigensystem. By Weyl's inequality no level can
be jumped when `gap_fraction < 1/2`, and Davis-Kahan bounds the eigenvector rotation by `sin θ <= f/(1-f)`;
the default `gap_fraction = 0.25` keeps every overlap `>= 8/9`. Overlap matching alone cannot see an avoided
crossing that one step jumps cleanly (Valdiviesso 2024 Appendix B, straight 0 -> ±50 with a 2.5-wide first step).

The bound costs about 1/gap steps. Its resolution is `adiabatic_min_step` (default 1e-5 of the span): a pair
whose gap would need a shorter step is left out of g, flagged `kNearDegenerate`, and carried by overlap matching
alone, as an exact crossing. This caps the cost at about 1/adiabatic_min_step steps per call, keeps exact and
persistent degeneracies from stalling, and makes the bound scale invariant; an avoided crossing narrower than the
resolution is crossed diabatically. When refinement runs out (`min_step`/`max_halvings`), the best attempt
(lowest ratio among those meeting the bound, else the smallest step) is committed with `kMaxRefinement`, plus
`kAmbiguousOrdering` only if its match was not clear.
