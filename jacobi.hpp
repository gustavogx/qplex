#pragma once
// Complex Hermitian Jacobi eigensolver (Valdiviesso 2024, Symmetry 16, 1617, Sec. 3).
#include "concepts.hpp"
#include "qplex.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>

namespace qplex {

	enum class Pivot { LargestElement, Cyclic };
	enum class EpsilonMode { Absolute, RelativeToNorm };

	struct JacobiOptions {
		double      epsilon         = 1e-13;
		EpsilonMode epsilon_mode    = EpsilonMode::RelativeToNorm;
		Pivot       pivot           = Pivot::LargestElement;
		std::size_t max_rotations   = 0;      // 0 -> 60 n^2
		bool        compute_vectors = true;
	};

	template <RealScalar T, uint32_t N>
	struct Eigensystem {
		std::array<T, N> values{};   // lambda_i = A_ii at exit, index order (not sorted)
		Matrix<T, N>     vectors;    // column i is the eigenvector of values[i]
		std::size_t      rotations = 0;
		double           final_d2  = 0;
		bool             converged = false;
	};

	namespace detail {
		// sum_{i>j} |a_ij|^2
		template <RealScalar T, uint32_t N>
		T OffDiagonalSum(const std::array<std::complex<T>, N*N>& a) {
			T sum{};
			for (uint32_t i = 1; i < N; ++i)
				for (uint32_t j = 0; j < i; ++j) sum += std::norm(a[i*N+j]);
			return sum;
		}
	}

	template <RealScalar T, uint32_t N>
	Eigensystem<T, N> Jacobi(const Matrix<T, N>& A, const JacobiOptions& opt = {}) {
		using C = std::complex<T>;
		std::array<C, N*N> a, s{};
		for (uint32_t i = 0; i < N*N; ++i) a[i] = C(A[i]);
		if (opt.compute_vectors)
			for (uint32_t i = 0; i < N; ++i) s[i*N+i] = T{1};

		T scale{1};
		if (opt.epsilon_mode == EpsilonMode::RelativeToNorm) {
			T frob2{};
			for (const C& x : a) frob2 += std::norm(x);
			scale = std::max(T{1}, std::sqrt(frob2 / T(N)));
		}
		const T tol = T(opt.epsilon) * scale;
		const T tol2 = tol * tol;
		const std::size_t maxRotations = opt.max_rotations ? opt.max_rotations : std::size_t{60} * N * N;
		const T d2Factor = N > 1 ? T{2} / (T(N) * T(N - 1)) : T{};
		constexpr uint32_t kPairs = N * (N - 1) / 2;

		Eigensystem<T, N> es;
		T off = detail::OffDiagonalSum<T, N>(a);
		// off - q^2 carries an absolute error ~eps_machine * initial sum; below a margin of that, use the exact sum.
		const T offFloor = T{100} * std::numeric_limits<T>::epsilon() * off;
		uint32_t cr = 0, cc = 0;   // cyclic cursor; first advance gives (0, 1)
		uint32_t skipped = 0;

		while (true) {
			// The incremental sum may be inexact: confirm with the full sum before stopping.
			if (d2Factor * off <= tol2 && d2Factor * (off = detail::OffDiagonalSum<T, N>(a)) <= tol2) { es.converged = true; break; }
			if (es.rotations == maxRotations) break;

			uint32_t r = 0, c = 1;
			if (opt.pivot == Pivot::LargestElement) {
				T best{-1};
				for (uint32_t i = 0; i < N; ++i)
					for (uint32_t j = i + 1; j < N; ++j) {
						const T m = std::norm(a[i*N+j]);
						if (m > best) { best = m; r = i; c = j; }
					}
				// Upper triangle is zero (or NaN, which never wins): stop rather than spin, judging by the full sum.
				if (best == T{}) { es.converged = d2Factor * detail::OffDiagonalSum<T, N>(a) <= tol2; break; }
			} else {
				if (++cc >= N) { if (++cr >= N - 1) cr = 0; cc = cr + 1; }
				r = cr; c = cc;
				if (a[r*N+c] == C{}) {
					if (++skipped >= kPairs) { es.converged = d2Factor * detail::OffDiagonalSum<T, N>(a) <= tol2; break; }
					continue;
				}
				skipped = 0;
			}

			// Step 1: diagonal phase rotation, makes A_rc = |A_rc| (A_cc unchanged).
			const T q = std::abs(a[r*N+c]);
			const C z = std::conj(a[r*N+c]) / q;
			for (uint32_t k = 0; k < N; ++k) a[k*N+c] *= z;
			for (uint32_t k = 0; k < N; ++k) a[c*N+k] *= std::conj(z);
			if (opt.compute_vectors)
				for (uint32_t k = 0; k < N; ++k) s[k*N+c] *= z;

			// Step 2: real Givens rotation; atan2 avoids overflow of the ratio.
			const T p = a[r*N+r].real();
			const T sc = a[c*N+c].real();
			const T theta = std::atan2(T{2} * q, sc - p) / T{2};
			const T cs = std::cos(theta), sn = std::sin(theta);
			for (uint32_t k = 0; k < N; ++k) {
				if (k == r || k == c) continue;
				const C akr = a[k*N+r], akc = a[k*N+c];
				a[k*N+r] = cs * akr - sn * akc;
				a[k*N+c] = sn * akr + cs * akc;
				a[r*N+k] = std::conj(a[k*N+r]);
				a[c*N+k] = std::conj(a[k*N+c]);
			}
			a[r*N+r] = cs*cs*p - T{2}*cs*sn*q + sn*sn*sc;
			a[c*N+c] = sn*sn*p + T{2}*cs*sn*q + cs*cs*sc;
			a[r*N+c] = a[c*N+r] = C{};
			if (opt.compute_vectors)
				for (uint32_t k = 0; k < N; ++k) {
					const C skr = s[k*N+r], skc = s[k*N+c];
					s[k*N+r] = cs * skr - sn * skc;
					s[k*N+c] = sn * skr + cs * skc;
				}

			++es.rotations;
			// The rotation removes exactly |A_rc|^2 from the off-diagonal sum; recompute periodically against drift,
			// and every rotation once the incremental value is down in its own round-off (spec 02.3 stop on true d^2).
			off -= q * q;
			if (es.rotations % (N * N) == 0 || off <= offFloor) off = detail::OffDiagonalSum<T, N>(a);
		}

		for (uint32_t i = 0; i < N; ++i) es.values[i] = a[i*N+i].real();
		for (uint32_t i = 0; i < N*N; ++i) es.vectors[i] = s[i];
		es.final_d2 = static_cast<double>(d2Factor * detail::OffDiagonalSum<T, N>(a));
		return es;
	}

	// For a user-defined HermitianMatrix of runtime size N: copied into Matrix<T, N> first.
	template <uint32_t N, HermitianMatrix M>
	Eigensystem<typename M::real_type, N> Jacobi(const M& A, const JacobiOptions& opt = {}) {
		using T = typename M::real_type;
		assert(A.Size() == N);
		Matrix<T, N> m;
		for (uint32_t i = 0; i < N; ++i)
			for (uint32_t j = 0; j < N; ++j) m(i, j) = std::complex<T>(A(i, j));
		return Jacobi(m, opt);
	}

	// Utility only: Jacobi itself returns values in index order.
	template <RealScalar T, uint32_t N>
	void SortAscending(Eigensystem<T, N>& es) {
		std::array<uint32_t, N> order;
		std::iota(order.begin(), order.end(), 0u);
		std::stable_sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) { return es.values[x] < es.values[y]; });
		const Eigensystem<T, N> old = es;
		for (uint32_t k = 0; k < N; ++k) {
			es.values[k] = old.values[order[k]];
			for (uint32_t i = 0; i < N; ++i) es.vectors(i, k) = old.vectors(i, order[k]);
		}
	}

}
