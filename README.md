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

## Known limitations

- `Transport` cannot see an avoided crossing that one step jumps over cleanly: `max_step` is a fraction of the span,
  so for Valdiviesso 2024 Appendix B, a straight 0 → ±50 path takes a first step of 2.5, crosses the avoided
  crossings at |x| < 1 with overlap ratio ≈ 0.13 and returns the labels out of order with `flags == 0`.
  0 → ±3 → ±50 is correct. Keep segments short near crossings (or lower `max_step`).
  qplex-testsuite `Regression.R1_DirectTransport` reports this as a skipped known failure.
