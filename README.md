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
`||H(t+h) - H(t)||_F <= gap_fraction * g`, with g the smallest eigenvalue gap of the current eigensystem
(pairs already below `degeneracy_tol`, flagged `kNearDegenerate`, excluded). By Weyl's inequality no level can
be jumped when `gap_fraction < 1/2`, and Davis-Kahan bounds the eigenvector rotation by `sin θ <= f/(1-f)`;
the default `gap_fraction = 0.25` keeps every overlap `>= 8/9`. Overlap matching alone cannot see an avoided
crossing that one step jumps cleanly (Valdiviesso 2024 Appendix B, straight 0 -> ±50 with a 2.5-wide first step).

At an exact crossing (gap -> 0) the bound cannot be met: refinement runs out at `min_step`/`max_halvings`, the best
attempt (lowest ratio among those meeting the bound, else the smallest step) is committed with
`kAmbiguousOrdering | kMaxRefinement`, and transport continues; overlap matching keeps a decoupled vector through it.
