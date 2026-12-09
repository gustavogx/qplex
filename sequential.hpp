#pragma once
// Sequential Diagonalization Strategy (Valdiviesso 2024, Sec. 4): eigenpair matching,
// step-wise diagonalizer and adaptive path transport.
#include "jacobi.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <type_traits>

namespace qplex {

	// Flag bits shared with consumers (bits 3 and 5 are reserved for msw physics).
	inline constexpr std::uint16_t kNotConverged      = 1u << 0;
	inline constexpr std::uint16_t kAmbiguousOrdering = 1u << 1;
	inline constexpr std::uint16_t kNearDegenerate    = 1u << 2;
	inline constexpr std::uint16_t kMaxRefinement     = 1u << 4;

	enum class MatchMode { Eigenvalue, Overlap, Combined };

	template <uint32_t N>
	struct MatchResult {
		std::array<uint32_t, N> perm{};   // previous index k is matched to new index perm[k]
		double ratio       = 0;           // best cost / second-best cost (0 clear, 1 ambiguous)
		double min_overlap = 1;           // min_k |<v_old,k|v_new,perm[k]>|^2
		bool   consistent  = true;        // Combined: eigenvalue cost of perm <= eigen_slack x best eigenvalue cost
	};

	namespace detail {
		template <uint32_t N>
		struct Assignment {
			std::array<uint32_t, N> perm{};
			double best   = std::numeric_limits<double>::infinity();
			double second = std::numeric_limits<double>::infinity();
		};

		// cost[k*N + j]: cost of assigning row k to column j.
		template <uint32_t N>
		double PermutationCost(const std::array<double, N*N>& cost, const std::array<uint32_t, N>& perm) {
			double sum = 0;
			for (uint32_t k = 0; k < N; ++k) sum += cost[k*N+perm[k]];
			return sum;
		}

		// Hungarian algorithm with potentials, O(N^3); 1-based, index 0 is a sentinel.
		template <uint32_t N>
		std::array<uint32_t, N> Hungarian(const std::array<double, N*N>& cost) {
			constexpr double kInf = std::numeric_limits<double>::infinity();
			std::array<double, N+1> u{}, v{};
			std::array<uint32_t, N+1> p{}, way{};
			for (uint32_t i = 1; i <= N; ++i) {
				p[0] = i;
				uint32_t j0 = 0;
				std::array<double, N+1> minv;
				minv.fill(kInf);
				std::array<bool, N+1> used{};
				do {
					used[j0] = true;
					const uint32_t i0 = p[j0];
					uint32_t j1 = 0;
					double delta = kInf;
					for (uint32_t j = 1; j <= N; ++j) {
						if (used[j]) continue;
						const double cur = cost[(i0-1)*N + (j-1)] - u[i0] - v[j];
						if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
						if (minv[j] < delta) { delta = minv[j]; j1 = j; }
					}
					for (uint32_t j = 0; j <= N; ++j) {
						if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
						else minv[j] -= delta;
					}
					j0 = j1;
				} while (p[j0] != 0);
				do { const uint32_t j1 = way[j0]; p[j0] = p[j1]; j0 = j1; } while (j0 != 0);
			}
			std::array<uint32_t, N> perm;
			for (uint32_t j = 1; j <= N; ++j) perm[p[j]-1] = j - 1;
			return perm;
		}

		template <uint32_t N>
		Assignment<N> Assign(const std::array<double, N*N>& cost, bool wantSecond = true) {
			Assignment<N> res;
			if constexpr (N <= 6) {
				std::array<uint32_t, N> perm;
				std::iota(perm.begin(), perm.end(), 0u);
				do {
					const double c = PermutationCost<N>(cost, perm);
					if (c < res.best) { res.second = res.best; res.best = c; res.perm = perm; }
					else if (c < res.second) res.second = c;
				} while (std::next_permutation(perm.begin(), perm.end()));
			} else {
				res.perm = Hungarian<N>(cost);
				res.best = PermutationCost<N>(cost, res.perm);
				if (!wantSecond) return res;
				// Exact second best: it avoids at least one optimal edge, so forbid each in turn (N more solves).
				double maxCost = 0;
				for (const double c : cost) maxCost = std::max(maxCost, std::abs(c));
				const double forbidden = 2 * N * maxCost + 1;   // dearer than any assignment avoiding it
				for (uint32_t k = 0; k < N; ++k) {
					auto c = cost;
					c[k*N+res.perm[k]] = forbidden;
					res.second = std::min(res.second, PermutationCost<N>(cost, Hungarian<N>(c)));
				}
			}
			return res;
		}

		template <RealScalar T, uint32_t N>
		bool NearDegenerate(const std::array<T, N>& values, double tol) {
			T scale{1};
			for (const T x : values) scale = std::max(scale, std::abs(x));
			for (uint32_t i = 0; i < N; ++i)
				for (uint32_t j = i + 1; j < N; ++j)
					if (std::abs(values[i] - values[j]) < T(tol) * scale) return true;
			return false;
		}

		// Modified Gram-Schmidt on the columns.
		template <RealScalar T, uint32_t N>
		void Orthonormalize(Matrix<T, N>& v) {
			using C = std::complex<T>;
			for (uint32_t k = 0; k < N; ++k) {
				for (uint32_t j = 0; j < k; ++j) {
					C proj{};
					for (uint32_t i = 0; i < N; ++i) proj += std::conj(C(v(i, j))) * C(v(i, k));
					for (uint32_t i = 0; i < N; ++i) v(i, k) = C(v(i, k)) - proj * C(v(i, j));
				}
				T norm2{};
				for (uint32_t i = 0; i < N; ++i) norm2 += std::norm(C(v(i, k)));
				const T inv = T{1} / std::sqrt(norm2);
				for (uint32_t i = 0; i < N; ++i) v(i, k) = C(v(i, k)) * inv;
			}
		}
	}

	template <RealScalar T, uint32_t N>
	MatchResult<N> Match(const Eigensystem<T, N>& prev, const Eigensystem<T, N>& next,
	                     MatchMode mode = MatchMode::Combined, double eigen_slack = 2.0) {
		const Matrix<T, N> overlaps = prev.vectors.Adjoint() * next.vectors;   // (k, j) = <v_old,k|v_new,j>
		std::array<double, N*N> overlapCost, eigenCost;
		for (uint32_t k = 0; k < N; ++k)
			for (uint32_t j = 0; j < N; ++j) {
				overlapCost[k*N+j] = std::max(0.0, 1.0 - static_cast<double>(overlaps(k, j).Mag2()));
				eigenCost[k*N+j] = static_cast<double>(std::abs(next.values[j] - prev.values[k]));
			}

		const auto chosen = detail::Assign<N>(mode == MatchMode::Eigenvalue ? eigenCost : overlapCost);
		MatchResult<N> res;
		res.perm = chosen.perm;
		res.ratio = chosen.second > 0 ? chosen.best / chosen.second : 1.0;   // all costs zero: fully ambiguous
		for (uint32_t k = 0; k < N; ++k)
			res.min_overlap = std::min(res.min_overlap, 1.0 - overlapCost[k*N+res.perm[k]]);
		if (mode == MatchMode::Combined)
			res.consistent = detail::PermutationCost<N>(eigenCost, res.perm) <= eigen_slack * detail::Assign<N>(eigenCost, false).best;
		return res;
	}

	// Reorders next by perm and fixes each column's phase so that <v_old,k|v_new,k> is real and >= 0.
	template <RealScalar T, uint32_t N>
	void Relabel(Eigensystem<T, N>& next, const std::type_identity_t<std::array<uint32_t, N>>& perm, const Eigensystem<T, N>& prev) {
		using C = std::complex<T>;
		const Eigensystem<T, N> src = next;
		for (uint32_t k = 0; k < N; ++k) {
			next.values[k] = src.values[perm[k]];
			C ip{};
			for (uint32_t i = 0; i < N; ++i) ip += std::conj(C(prev.vectors(i, k))) * C(src.vectors(i, perm[k]));
			const T mag = std::abs(ip);
			const C phase = mag > T{} ? std::conj(ip) / mag : C{1};
			for (uint32_t i = 0; i < N; ++i) next.vectors(i, k) = C(src.vectors(i, perm[k])) * phase;
		}
	}

	struct SdsOptions {
		JacobiOptions jacobi{};
		MatchMode     match = MatchMode::Combined;
		double        ambiguity_threshold = 0.25;
		double        overlap_threshold   = 0.5;
		double        eigen_slack         = 2.0;
		double        degeneracy_tol      = 1e-10;   // relative to max(1, max|lambda|)
		bool          warm_start          = false;
		std::size_t   reorthonormalize_every = 64;   // warm start only
	};

	template <RealScalar T, uint32_t N>
	class SequentialDiagonalizer {
	public:
		struct StepResult {
			bool          accepted    = false;
			double        ratio       = 0;
			double        min_overlap = 1;
			std::size_t   rotations   = 0;
			std::uint16_t flags       = 0;   // kAmbiguousOrdering is set when !accepted (i.e. if it were committed)
		};

		SequentialDiagonalizer(Eigensystem<T, N> reference, SdsOptions opt = {})
			: mCurrent(reference), mTrial(reference), mOptions(opt) {}

		// Diagonalizes nextMatrix and matches it to Current(); does not commit.
		StepResult TryStep(const Matrix<T, N>& nextMatrix) {
			if (mOptions.warm_start) {
				const Matrix<T, N>& v = mCurrent.vectors;
				mTrial = Jacobi(v.Adjoint() * nextMatrix * v, mOptions.jacobi);
				mTrial.vectors = v * mTrial.vectors;
				if (mOptions.reorthonormalize_every && (mCommitted + 1) % mOptions.reorthonormalize_every == 0)
					detail::Orthonormalize(mTrial.vectors);
			} else {
				mTrial = Jacobi(nextMatrix, mOptions.jacobi);
			}
			const auto match = Match(mCurrent, mTrial, mOptions.match, mOptions.eigen_slack);
			Relabel(mTrial, match.perm, mCurrent);

			StepResult res;
			res.ratio = match.ratio;
			res.min_overlap = match.min_overlap;
			res.rotations = mTrial.rotations;
			res.accepted = match.consistent && match.ratio <= mOptions.ambiguity_threshold
			            && match.min_overlap >= mOptions.overlap_threshold;
			if (!mTrial.converged) res.flags |= kNotConverged;
			if (!res.accepted) res.flags |= kAmbiguousOrdering;
			if (detail::NearDegenerate<T, N>(mTrial.values, mOptions.degeneracy_tol)) res.flags |= kNearDegenerate;
			return res;
		}

		// Adopts the last tried result.
		void Commit() { mCurrent = mTrial; ++mCommitted; }

		const Eigensystem<T, N>& Current() const { return mCurrent; }

	private:
		Eigensystem<T, N> mCurrent, mTrial;
		SdsOptions        mOptions;
		std::size_t       mCommitted = 0;
	};

	struct PathOptions {
		double      max_step = 0.05;   // fraction of |t1 - t0|
		double      min_step = 1e-9;   // fraction of |t1 - t0|
		double      grow     = 1.5;    // after an accepted step
		std::size_t max_halvings = 30;
	};

	struct TransportResult {
		std::size_t   steps     = 0;   // committed steps
		std::size_t   rotations = 0;   // Jacobi rotations of committed steps
		double        max_ratio = 0;
		std::uint16_t flags     = 0;   // OR of committed step flags (+ kMaxRefinement)
	};

	// Carries sds from t0 to t1 along H_of_t (double t -> Matrix<T, N>) with adaptive step halving.
	template <RealScalar T, uint32_t N, class F>
	TransportResult Transport(F&& H_of_t, double t0, double t1, SequentialDiagonalizer<T, N>& sds, const PathOptions& opt = {}) {
		TransportResult out;
		const double span = std::abs(t1 - t0);
		const double dir = t1 > t0 ? 1.0 : -1.0;
		const double hMax = opt.max_step * span;
		const double hMin = opt.min_step * span;
		double t = t0;
		double h = hMax;
		while (t != t1) {
			for (std::size_t halvings = 0;; ++halvings) {
				h = std::min(h, std::abs(t1 - t));
				const double tn = h == std::abs(t1 - t) ? t1 : t + dir * h;
				const auto res = sds.TryStep(H_of_t(tn));
				if (res.accepted || halvings == opt.max_halvings || h / 2 < hMin) {
					// Rejected attempts are committed at the smallest step reached; their flags carry kAmbiguousOrdering.
					sds.Commit();
					++out.steps;
					out.rotations += res.rotations;
					out.max_ratio = std::max(out.max_ratio, res.ratio);
					out.flags |= res.flags;
					if (!res.accepted) out.flags |= kMaxRefinement;   // refinement ran out (max_halvings or min_step)
					if (res.accepted) h = std::min(h * opt.grow, hMax);
					t = tn;
					break;
				}
				h /= 2;
			}
		}
		return out;
	}

}
