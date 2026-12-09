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
