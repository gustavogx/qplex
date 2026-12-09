#pragma once
#include <complex>
#include <concepts>
#include <cstddef>

namespace qplex {

	template <class T>
	concept RealScalar = std::floating_point<T>;

	// Any square complex matrix with element access; qplex::Matrix satisfies it.
	template <class M>
	concept HermitianMatrix = requires(M m, const M cm, std::size_t i, std::size_t j) {
		typename M::real_type;
		requires RealScalar<typename M::real_type>;
		{ cm.Size() } -> std::convertible_to<std::size_t>;
		{ cm(i, j) } -> std::convertible_to<std::complex<typename M::real_type>>;
		m(i, j) = std::complex<typename M::real_type>{};
	};

}
