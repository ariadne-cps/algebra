/***************************************************************************
 *            algebra/spectrum.hpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Algebra.
 *
 *  Ariadne Algebra is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Algebra is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file algebra/spectrum.hpp
 *  @brief Complete real-matrix spectra in complex coordinates where established.
 */
#ifndef ARIADNE_SPECTRUM_HPP
#define ARIADNE_SPECTRUM_HPP

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/determinant.hpp"
#include "algebra/matrix.hpp"
#include "algebra/schur_decomposition.hpp"
#include "numeric/complex.hpp"

namespace Ariadne {

//! \brief Whether a complete spectrum was obtained.
enum class SpectralStatus {
    SUCCESS,              //!< All eigenvalues, counted with algebraic multiplicity.
    INCONCLUSIVE,         //!< No complete spectrum established, not a nonexistence proof.
    UNSUPPORTED_DIMENSION //!< Zero-order matrix.
};

//! \brief A complete complex spectrum of a real matrix, including repetitions.
//! \details No eigenvector basis is implied. Ordering is implementation-
//! dependent; triangular inputs of order greater than two retain coordinate
//! order. In ValidatedTag,
//! for each matrix in the input interval family, a labeling of its entire
//! spectrum exists within the corresponding complex rectangular enclosures.
template<class P, class PR>
struct SpectrumData {
    using RealType = FloatType<P, PR>;
    std::vector<Complex<RealType>> eigenvalues;
};

//! \brief Status plus optional spectral data (only on success).
template<class P, class PR>
struct SpectrumResult {
    SpectralStatus status;
    std::optional<SpectrumData<P, PR>> data;
};

namespace detail {

template<class X>
bool finite_binary64_entry(const X& value) {
    if constexpr (std::is_same_v<X, FloatDPBounds>) {
        return finite_ordered_interval(value);
    } else {
        return is_finite(value.raw());
    }
}

template<class X>
struct NormalizedBinary64Block {
    Matrix<X> matrix;
    X inverse_scale;
    X translation;
};

//! \brief Move a dense binary64 block with small spectral offsets into range.
template<class X>
std::optional<NormalizedBinary64Block<X>> normalize_small_binary64_block(
    const Matrix<X>& matrix, DoublePrecision precision) {
    if (matrix.row_size() != 2u || matrix.column_size() != 2u) {
        return std::nullopt;
    }
    const FloatDP zero(0u, precision);
    const FloatDP limit(ExactDouble(0x1p-511), precision);
    const auto magnitude = [](const X& value) {
        if constexpr (std::is_same_v<X, FloatDPBounds>) {
            return abs(value).upper_raw();
        } else {
            return abs(value).raw();
        }
    };
    const X& b = matrix[0u][1u];
    const X& c = matrix[1u][0u];
    if (!finite_binary64_entry(b) || !finite_binary64_entry(c)) {
        return std::nullopt;
    }
    const FloatDP b_magnitude = magnitude(b);
    const FloatDP c_magnitude = magnitude(c);
    if (b_magnitude == zero || c_magnitude == zero) {
        return std::nullopt;
    }
    if (b_magnitude > limit || c_magnitude > limit) {
        // A highly asymmetric pair can still lose its product to underflow.
        const int product_exponent = std::ilogb(b_magnitude.get_d()) + std::ilogb(c_magnitude.get_d());
        if (product_exponent >= std::numeric_limits<double>::min_exponent - 1) {
            return std::nullopt;
        }
    }
    const X& a = matrix[0u][0u];
    const X& d = matrix[1u][1u];
    if (!finite_binary64_entry(a) || !finite_binary64_entry(d)) {
        return std::nullopt;
    }
    const bool translate = magnitude(a) > limit || magnitude(d) > limit;
    const auto same_point = [&] {
        if constexpr (std::is_same_v<X, FloatDPBounds>) {
            return a.lower_raw() == a.upper_raw() && d.lower_raw() == d.upper_raw() &&
                   a.lower_raw() == d.lower_raw();
        } else {
            return a.raw() == d.raw();
        }
    };
    if (translate && !same_point()) {
        return std::nullopt;
    }
    const X scalar_zero(0u, precision);
    Matrix<X> centered(matrix);
    if (translate) {
        // A common exact diagonal translates the spectrum and preserves
        // the eigenvectors. Remove it before squaring the small offsets.
        centered[0u][0u] = centered[1u][1u] = scalar_zero;
    }

    int smallest_exponent = std::numeric_limits<int>::max();
    int largest_exponent = std::numeric_limits<int>::min();
    const auto include_exponent = [&](const FloatDP& absolute) {
        if (absolute != zero) {
            const int exponent = std::ilogb(absolute.get_d());
            smallest_exponent = std::min(smallest_exponent, exponent);
            largest_exponent = std::max(largest_exponent, exponent);
        }
    };
    for (SizeType i = 0u; i != 2u; ++i) {
        for (SizeType j = 0u; j != 2u; ++j) {
            const X& value = centered[i][j];
            if constexpr (std::is_same_v<X, FloatDPBounds>) {
                include_exponent(abs(value.lower_raw()));
                include_exponent(abs(value.upper_raw()));
            } else {
                include_exponent(abs(value.raw()));
            }
        }
    }
    // Aim for unit scale while raising the smallest endpoint toward 2^-510.
    // Bound the largest scaled magnitude so its square stays in range.
    // The power of two used for scaling must also be representable.
    const int shift = std::min({1023, 510 - largest_exponent,
                                std::max(-largest_exponent, -510 - smallest_exponent)});
    const X up_scale(ExactDouble(std::ldexp(1.0, shift)), precision);
    const X down_scale(ExactDouble(std::ldexp(1.0, -shift)), precision);
    return NormalizedBinary64Block<X>{centered * up_scale, down_scale, translate ? a : scalar_zero};
}

//! \brief Restore eigenvalues to the original scale and require finite output.
template<class Roots, class X>
bool restore_binary64_eigenvalues(Roots& values, const NormalizedBinary64Block<X>& block) {
    for (SizeType i = 0u; i != values.size(); ++i) {
        auto& root = values[i];
        root = root * block.inverse_scale + block.translation;
        if constexpr (std::is_same_v<std::remove_cvref_t<decltype(root)>, Complex<X>>) {
            // Scaling by a finite factor below one preserves the finite
            // imaginary part. Translation affects only the real part.
            if (!finite_binary64_entry(root.real_part())) {
                return false;
            }
        } else if (!finite_binary64_entry(std::as_const(values)[i])) {
            return false;
        }
    }
    return true;
}

//! \brief Ordered roots of a 2-by-2 matrix with strictly positive discriminant.
//! \details Recover the small root from the product when the trace has a
//! definite sign. If the determinant or trace overflow, the direct formula
//! still works when the center and the two roots are representable.
template<class P, class PR>
std::pair<FloatType<P, PR>, FloatType<P, PR>>
    real_two_by_two_roots(const FloatType<P, PR>& a, const FloatType<P, PR>& b,
                          const FloatType<P, PR>& c, const FloatType<P, PR>& d,
                          const FloatType<P, PR>& root, PR precision) {
    using X = FloatType<P, PR>;
    const X two_value(2u, precision);
    const auto finite = [](const X& value) {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return finite_ordered_interval(value);
        } else {
            return is_finite(value.raw());
        }
    };
    const X trace = a + d;
    const bool finite_trace = finite(trace);
    const X determinant = a * d - b * c;
    if (!finite_trace || !finite(determinant)) {
        const X center = finite_trace ? trace / two_value : a / two_value + d / two_value;
        const X offset = root / two_value;
        return {center - offset, center + offset};
    }
    const auto [lower_trace, upper_trace] = [&] {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return std::pair{trace.lower_raw(), trace.upper_raw()};
        } else {
            return std::pair{trace.raw(), trace.raw()};
        }
    }();
    const typename X::RawType raw_zero(0u, precision);
    if (lower_trace > raw_zero) {
        const X upper = (trace + root) / two_value;
        return {determinant / upper, upper};
    }
    if (upper_trace < raw_zero) {
        const X lower = (trace - root) / two_value;
        return {lower, determinant / lower};
    }
    return {(trace - root) / two_value, (trace + root) / two_value};
}

//! \brief Enclose the coefficients of p(center+w), in ascending order.
//! \details In-place Horner translation updates coefficients from high
//! to low, so each right-hand side uses the preceding stage exactly
//! as in the two-buffer recurrence. One reserved vector suffices.
template<class PR>
std::vector<Complex<FloatBounds<PR>>>
    shifted_spectral_coefficients(const std::vector<FloatBounds<PR>>& coefficients,
                                  const Complex<FloatBounds<PR>>& center,
                                  PR precision) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    if (coefficients.empty()) {
        return {};
    }
    const X zero(0u, precision);
    std::vector<CX> shifted;
    shifted.reserve(coefficients.size());
    shifted.emplace_back(coefficients.back(), zero);
    for (SizeType j = coefficients.size() - 1u; j != 0u; --j) {
        const SizeType previous_count = shifted.size();
        const CX leading = shifted.back();
        shifted.push_back(leading);
        for (SizeType k = previous_count - 1u; k != 0u; --k) {
            shifted[k] = shifted[k - 1u] + shifted[k] * center;
        }
        shifted[0u] = shifted[0u] * center + CX(coefficients[j - 1u], zero);
    }
    return shifted;
}

//! \brief Certify Taylor-monomial dominance using outward interval arithmetic.
//! \details Magnitudes must enclose the nonnegative absolute coefficients;
//! the radius is a strictly positive singleton. Try the original direct
//! test first. If it is inconclusive, divide the entire strict inequality
//! by the positive r^count analytically, without forming that power:
//! lower = sum_(j<count) m_j/r^(count-j),
//! upper = sum_(j>count) m_j*r^(j-count).
//! Two directed Horner recurrences avoid a common over/underflowing scale.
//! Neither a rounded equality nor a nonfinite intermediate proves a count.
template<class PR>
bool certifies_rouche_monomial(const std::vector<FloatBounds<PR>>& magnitudes,
                               const FloatBounds<PR>& radius, SizeType count,
                               PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    if (count >= magnitudes.size() || !finite(radius) ||
        radius.lower_raw() != radius.upper_raw() ||
        !(radius.lower_raw() > zero.upper_raw())) {
        return false;
    }
    for (const X& magnitude: magnitudes) {
        if (!finite(magnitude) || magnitude.lower_raw() < zero.lower_raw()) {
            return false;
        }
    }
    if (!(magnitudes[count].lower_raw() > zero.upper_raw())) {
        return false;
    }

    // Preserve all successful counts from the existing direct test.
    X power(one), dominant(zero), remainder(zero);
    bool direct_finite = true;
    for (SizeType j = 0u; j != magnitudes.size(); ++j) {
        const X term = magnitudes[j] * power;
        if (!finite(term)) {
            direct_finite = false;
            break;
        }
        if (j == count) {
            dominant = term;
        } else {
            remainder += term;
        }
        if (j + 1u != magnitudes.size()) {
            power *= radius;
            if (!finite(power)) {
                direct_finite = false;
                break;
            }
        }
    }
    if (direct_finite && finite(remainder) &&
        dominant.lower_raw() > remainder.upper_raw()) {
        return true;
    }

    // Divide before adding on the lower side when r >= 1, and
    // multiply before adding on the upper side when r <= 1, so a
    // temporary sum cannot overflow before a contracting operation.
    const bool radius_at_least_one = radius.lower_raw() >= one.upper_raw();
    X lower_terms(zero), upper_terms(zero);
    for (SizeType j = 0u; j != count; ++j) {
        if (radius_at_least_one) {
            lower_terms = lower_terms / radius + magnitudes[j] / radius;
        } else {
            lower_terms = (lower_terms + magnitudes[j]) / radius;
        }
        if (!finite(lower_terms)) {
            return false;
        }
    }
    for (SizeType j = magnitudes.size(); j > count + 1u;) {
        --j;
        if (radius_at_least_one) {
            upper_terms = (upper_terms + magnitudes[j]) * radius;
        } else {
            upper_terms = upper_terms * radius + magnitudes[j] * radius;
        }
        if (!finite(upper_terms)) {
            return false;
        }
    }
    const X relative_remainder = lower_terms + upper_terms;
    return finite(relative_remainder) &&
           magnitudes[count].lower_raw() > relative_remainder.upper_raw();
}

} // namespace detail

//! \brief Calculate all eigenvalues without requiring diagonalizability.
//! \details The zero/nonzero incidence graph of a real matrix defines
//! strongly connected components (SCCs). Transitive closure uses
//! Warshall's Boolean-matrix method; sorting the SCC condensation DAG
//! yields a simultaneous row/column permutation into block upper
//! triangular form (the reducible, or Frobenius, form). Therefore
//! \f[ \det(\lambda I-A)=\prod_j \det(\lambda I-A_{jj}) \f]
//! and the eigenvalue multiset is the union of the diagonal-block
//! spectra, regardless of potentially nonzero off-block couplings.
//! Each diagonal SCC is solved independently: a scalar by inspection,
//! 2x2 by the real quadratic formula, and larger blocks by the
//! approximate real Schur reduction of SchurDecomposition. This avoids
//! subjecting already reducible blocks to unnecessary dense QR.
//! A coefficient is structurally zero only when *provably exactly zero*
//! in the requested paradigm; an interval containing zero is not
//! treated as absent. ValidatedTag uses outward complex enclosures
//! for scalar and 2x2 blocks. For larger blocks, midpoint Schur roots
//! are only candidate centers; interval characteristic polynomial
//! coefficients and Rouche's theorem certify root multiplicities in
//! disjoint disks. A cluster with k roots supplies k copies of its
//! rectangular enclosure; this does not assert equal eigenvalues.
//! Failure to establish all counts is INCONCLUSIVE.
//! Inconclusive never proves that the spectrum or an eigenbasis is absent.
//!
//! \par Mathematical and algorithmic sources
//! - S. Warshall \cite Warshall1962, "A Theorem on Boolean Matrices", Journal of the ACM
//!   9(1), 11-12 (1962), https://doi.org/10.1145/321105.321107.
//! - D. Kressner \cite Kressner2005, Numerical Methods for General and Structured
//!   Eigenvalue Problems, Springer (2005), Section 3.3.1:
//!   irreducible forms and SCC topological ordering.
//!   https://doi.org/10.1007/3-540-28502-4.
//! - See SchurDecomposition for Householder/Hessenberg and the
//!   Francis/Wilkinson QR algorithms and their original references.
template<class P, class PR>
class Spectrum {
  public:
    using X = FloatType<P, PR>;
    using ResultType = SpectrumResult<P, PR>;
    explicit Spectrum(PR precision) : _precision(precision) {}

    ResultType operator()(const Matrix<X>& A) const {
        using Status = SpectralStatus;
        ARIADNE_PRECONDITION(A.row_size() == A.column_size());
        const SizeType n = A.row_size();
        if (n == 0u) {
            return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
        }
        const X zero(0u, _precision);
        const X two_value(2u, _precision);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                if (!this->_finite(A[i][j])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        }
        SpectrumData<P, PR> result;
        if (n == 1u) {
            result.eigenvalues.emplace_back(A[0u][0u], zero);
        } else if (n == 2u) {
            const X& a = A[0u][0u];
            const X& b = A[0u][1u];
            const X& c = A[1u][0u];
            const X& d = A[1u][1u];
            if (this->_zero(b) || this->_zero(c)) {
                // Both diagonal entries are finite. The triangular spectrum
                // is exact even when the quadratic discriminant loses their gap.
                const bool reverse = [&] {
                    if constexpr (std::is_same_v<P, ValidatedTag>) {
                        return d.upper_raw() < a.lower_raw();
                    } else {
                        return d.raw() < a.raw();
                    }
                }();
                result.eigenvalues.emplace_back(reverse ? d : a, zero);
                result.eigenvalues.emplace_back(reverse ? a : d, zero);
                return {Status::SUCCESS, std::move(result)};
            }
            if constexpr (std::is_same_v<PR, DoublePrecision>) {
                if (const auto block = detail::normalize_small_binary64_block(A, _precision)) {
                    auto scaled = (*this)(block->matrix);
                    if (scaled.status == Status::SUCCESS &&
                        !detail::restore_binary64_eigenvalues(scaled.data->eigenvalues, *block)) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    return scaled;
                }
            }
            const X discriminant = detail::two_by_two_discriminant<X>(a, b, c, d, _precision);
            if (!this->_finite(discriminant)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (this->_positive(discriminant)) {
                const auto [lower, upper] = detail::real_two_by_two_roots<P>(
                    a, b, c, d, sqrt(discriminant), _precision);
                result.eigenvalues.emplace_back(lower, zero);
                result.eigenvalues.emplace_back(upper, zero);
            } else {
                const X trace = a + d;
                // The mean of finite diagonal entries is representable
                // even when their sum overflows.
                const X center = this->_finite(trace) ? trace / two_value : a / two_value + d / two_value;
                if (this->_negative(discriminant)) {
                    const X imaginary_part = sqrt(-discriminant) / two_value;
                    result.eigenvalues.emplace_back(center, -imaginary_part);
                    result.eigenvalues.emplace_back(center, imaginary_part);
                } else if (this->_zero(discriminant)) {
                    result.eigenvalues.emplace_back(center, zero);
                    result.eigenvalues.emplace_back(center, zero);
                } else {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
            }
        } else {
            bool upper = true, lower = true;
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    if (i > j && !this->_zero(A[i][j])) {
                        upper = false;
                    }
                    if (i < j && !this->_zero(A[i][j])) {
                        lower = false;
                    }
                }
            }
            if (upper || lower) {
                for (SizeType i = 0u; i != n; ++i) {
                    result.eigenvalues.emplace_back(A[i][i], zero);
                }
            } else {
                // A_ij is a structural edge i -> j unless it is
                // provably exactly zero. A row/column permutation
                // topologically orders the strongly connected components,
                // producing an upper block-triangular matrix. The
                // characteristic polynomial is the product of the
                // characteristic polynomials of its diagonal blocks.
                std::vector<std::vector<bool>> reachable(
                    n, std::vector<bool>(n, false));
                for (SizeType i = 0u; i != n; ++i) {
                    for (SizeType j = 0u; j != n; ++j) {
                        reachable[i][j] = i == j || !this->_zero(A[i][j]);
                    }
                }
                for (SizeType through = 0u; through != n; ++through) {
                    for (SizeType i = 0u; i != n; ++i) {
                        for (SizeType j = 0u; j != n; ++j) {
                            if (reachable[i][through] && reachable[through][j]) {
                                reachable[i][j] = true;
                            }
                        }
                    }
                }

                std::vector<SizeType> component_of(n, n);
                std::vector<std::vector<SizeType>> components;
                for (SizeType i = 0u; i != n; ++i) {
                    if (component_of[i] != n) {
                        continue;
                    }
                    const SizeType id = components.size();
                    std::vector<SizeType> component;
                    for (SizeType j = 0u; j != n; ++j) {
                        if (component_of[j] == n &&
                            reachable[i][j] && reachable[j][i]) {
                            component_of[j] = id;
                            component.push_back(j);
                        }
                    }
                    // A component larger than two is still retained:
                    // solve its principal block by Schur AFTER graph
                    // condensation, not the entire reducible input.
                    components.push_back(std::move(component));
                }

                const SizeType count = components.size();
                std::vector<std::vector<bool>> edges(
                    count, std::vector<bool>(count, false));
                std::vector<SizeType> indegree(count, 0u);
                for (SizeType i = 0u; i != n; ++i) {
                    for (SizeType j = 0u; j != n; ++j) {
                        const SizeType from = component_of[i];
                        const SizeType to = component_of[j];
                        if (from != to && !this->_zero(A[i][j]) &&
                            !edges[from][to]) {
                            edges[from][to] = true;
                            ++indegree[to];
                        }
                    }
                }
                // Kahn's algorithm on the condensation DAG. The ordered
                // ready set preserves the previous smallest-id tie break
                // while avoiding repeated searches through placed nodes.
                std::set<SizeType> ready;
                for (SizeType id = 0u; id != count; ++id) {
                    if (indegree[id] == 0u) {
                        ready.insert(id);
                    }
                }
                for (SizeType k = 0u; k != count; ++k) {
                    // A finite DAG always has a zero-indegree vertex.
                    const SizeType next = *ready.begin();
                    ready.erase(ready.begin());
                    for (SizeType id = 0u; id != count; ++id) {
                        if (edges[next][id]) {
                            --indegree[id];
                            if (indegree[id] == 0u) {
                                ready.insert(id);
                            }
                        }
                    }
                    const auto& indices = components[next];
                    if (indices.size() == 1u) {
                        result.eigenvalues.emplace_back(
                            A[indices[0u]][indices[0u]], zero);
                    } else {
                        const SizeType block_order = indices.size();
                        Matrix<X> block(block_order, block_order, zero);
                        for (SizeType i = 0u; i != block_order; ++i) {
                            for (SizeType j = 0u; j != block_order; ++j) {
                                block[i][j] = A[indices[i]][indices[j]];
                            }
                        }
                        // Small blocks use the exact structural/2x2
                        // path. Higher irreducible blocks use Schur
                        // independently, not on the full input matrix.
                        // ValidatedTag verifies the original family by
                        // polynomial root counting, not floating residuals.
                        const auto solved = block_order == 2u
                                              ? (*this)(block)
                                              : this->_schur_spectrum(block);
                        // Every successful subproblem supplies exactly as many
                        // eigenvalues as its block order, with populated data.
                        if (solved.status != Status::SUCCESS) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        for (const auto& lambda: solved.data->eigenvalues) {
                            result.eigenvalues.push_back(lambda);
                        }
                    }
                }
            }
        }
        for (const auto& lambda: result.eigenvalues) {
            if (!this->_finite(lambda.real_part()) ||
                !this->_finite(lambda.imaginary_part())) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        return {Status::SUCCESS, std::move(result)};
    }

  private:
    //! \brief Extract the eigenvalue multiset from a real Schur form.
    //! \details By the real Schur theorem, orthogonal similarity preserves
    //! characteristic polynomials and an upper block-triangular matrix
    //! has the product of its diagonal blocks' characteristic polynomials.
    //! Thus the complete spectrum is the union, with algebraic
    //! multiplicity, of 1x1 real roots and 2x2 conjugate pairs.
    //! SchurDecomposition supplies approximate Q,T (Householder reduction
    //! followed by shifted QR; see its Doxygen mathematical background).
    //! In ValidatedTag the approximate spectrum only seeds a separate
    //! polynomial root-count certificate on the original input.
    ResultType _schur_spectrum(const Matrix<X>& A) const {
        using Status = SpectralStatus;
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return this->_validated_dense_spectrum(A);
        } else {
            const auto schur = SchurDecomposition<P, PR>(_precision)(A);
            // The Schur SUCCESS path always returns populated factors.
            if (schur.status != SchurStatus::SUCCESS) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const auto& triangular = schur.data->quasi_triangular;
            const X zero(0u, _precision);
            SpectrumData<P, PR> result;
            SizeType offset = 0u;
            for (const auto block_size: schur.data->block_sizes) {
                if (block_size == 1u) {
                    result.eigenvalues.emplace_back(triangular[offset][offset], zero);
                } else {
                    // A successful real Schur partition consists solely of
                    // complete blocks of order one or two.
                    Matrix<X> block(2u, 2u, zero);
                    for (SizeType row = 0u; row != 2u; ++row) {
                        for (SizeType col = 0u; col != 2u; ++col) {
                            block[row][col] =
                                triangular[offset + row][offset + col];
                        }
                    }
                    const auto roots = (*this)(block);
                    // On success the 2x2 solver always returns both roots.
                    if (roots.status != Status::SUCCESS) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    for (const auto& root: roots.data->eigenvalues) {
                        result.eigenvalues.push_back(root);
                    }
                }
                offset += block_size;
            }
            return {Status::SUCCESS, std::move(result)};
        }
    }

    //! \brief Magnitude enclosure of a rectangular complex interval.
    X _magnitude(const Complex<X>& z) const {
        const X direct = sqrt(sqr(z.real_part()) + sqr(z.imaginary_part()));
        if (this->_finite(direct)) {
            return direct;
        }
        // A squared component may overflow although its modulus is
        // representable. Scale both components by a common positive
        // singleton so the squared sum is at most two.
        const X re = abs(z.real_part());
        const X im = abs(z.imaginary_part());
        const auto upper = std::max(re.upper_raw(), im.upper_raw());
        if (!is_finite(upper)) {
            return direct;
        }
        const X scale(upper);
        return scale * sqrt(sqr(re / scale) + sqr(im / scale));
    }

    //! \brief Count roots in a disk by dominance of one Taylor monomial.
    //! \details For p(c+w)=sum_j a_j w^j and |w|=r, the strict
    //! inequality |a_k| r^k > sum_{j!=k} |a_j| r^j implies exactly
    //! k roots, counted with multiplicity, by Rouche's theorem.
    //! The supplied magnitudes enclose the shifted coefficients for
    //! every original interval matrix. Radius is a positive point.
    bool _certifies_disk_count(const std::vector<X>& magnitudes,
                               const X& radius, SizeType count) const {
        return detail::certifies_rouche_monomial(magnitudes, radius, count, _precision);
    }

    //! \brief Enclose magnitudes of coefficients of p(center+w).
    std::optional<std::vector<X>> _shifted_magnitudes(
        const std::vector<X>& coefficients, const Complex<X>& center) const {
        using CX = Complex<X>;
        const auto shifted = detail::shifted_spectral_coefficients(
            coefficients, center, _precision);
        std::vector<X> magnitudes;
        magnitudes.reserve(shifted.size());
        for (const CX& coefficient: shifted) {
            const X magnitude = this->_magnitude(coefficient);
            if (!this->_finite(magnitude)) {
                return std::nullopt;
            }
            magnitudes.push_back(magnitude);
        }
        return magnitudes;
    }

    //! \brief Certify a complete separated spectrum of a dense real family.
    //! \details Use midpoint Schur only to seed disk centers. The
    //! characteristic polynomial is enclosed independently on A.
    //! Taylor shift by complex Horner recurrence encloses p(c+w).
    //! Each radius is at most one quarter of every center separation,
    //! so the disks are disjoint. n one-root certificates establish
    //! completeness, without requiring an eigenvector basis.
    //! Wide coefficient intervals or unresolved clusters are inconclusive.
    ResultType _validated_separated_spectrum(const std::vector<X>& coefficients,
                                             const std::vector<Complex<X>>& centers) const {
        using Status = SpectralStatus;
        using AX = FloatApproximation<PR>;
        using Raw = typename AX::RawType;
        using CX = Complex<X>;
        const SizeType n = centers.size();
        const X zero(0u, _precision), one(1u, _precision);
        SpectrumData<P, PR> result;
        result.eigenvalues.reserve(n);
        for (SizeType i = 0u; i != n; ++i) {
            const CX& center = centers[i];
            X limit(zero);
            for (SizeType j = 0u; j != n; ++j) {
                if (i == j) {
                    continue;
                }
                const X gap = this->_magnitude(center - centers[j]) /
                              X(4u, _precision);
                if (!this->_finite(gap) || !this->_positive(gap)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                if (this->_zero(limit) || gap.lower_raw() < limit.lower_raw()) {
                    limit = X(gap.lower_raw());
                }
            }

            const auto magnitudes = this->_shifted_magnitudes(coefficients, center);
            if (!magnitudes) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (!this->_positive((*magnitudes)[1u])) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }

            // Heuristic initial radius from |p(c)|/|p'(c)| and
            // precision-relative slack. Only the strict root count
            // inequality below is a proof.
            const X scale = one + abs(center.real_part()) + abs(center.imaginary_part());
            const X slack = X(4096u, _precision) * X(Raw::eps(_precision)) * scale;
            const X estimate = (X(9u, _precision) / X(8u, _precision)) *
                               ((*magnitudes)[0u] / (*magnitudes)[1u]);
            if (!this->_finite(slack) || !this->_finite(estimate)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            X radius(slack.upper_raw() > estimate.upper_raw()
                         ? slack.upper_raw()
                         : estimate.upper_raw());
            if (radius.upper_raw() > limit.upper_raw()) {
                radius = limit;
            }
            bool certified = false;
            // The positive slack and positive separation limit give
            // a positive starting radius, even if the estimate is zero.
            for (SizeType attempt = 0u; attempt != 64u; ++attempt) {
                if (this->_certifies_disk_count(*magnitudes, radius, 1u)) {
                    certified = true;
                    break;
                }
                if (radius.upper_raw() == limit.upper_raw()) {
                    break;
                }
                // The radius is at most a quarter of a finite gap.
                const X grown = radius + radius / X(2u, _precision);
                radius = X(std::min(grown.upper_raw(), limit.upper_raw()));
            }
            if (!certified) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            const X displacement(-radius.upper_raw(), radius.upper_raw());
            // A disk centered on the real axis containing exactly one
            // root of a real polynomial contains a real root: otherwise
            // its conjugate would also lie in the same disk.
            result.eigenvalues.emplace_back(
                center.real_part() + displacement,
                this->_zero(center.imaginary_part())
                    ? zero
                    : center.imaginary_part() + displacement);
        }
        return {Status::SUCCESS, std::move(result)};
    }

    //! \brief Search bounded radii for a uniform k-root disk certificate.
    //! \details Seed spread and precision slack only guide the search.
    //! A candidate need not contain the approximate roots: the strict
    //! Rouche inequality alone establishes the count for the family.
    std::optional<X> _cluster_radius(const std::vector<X>& coefficients,
                                     const Complex<X>& center, SizeType count,
                                     const X& spread, const X& limit,
                                     std::optional<std::vector<X>>& magnitudes) const {
        using AX = FloatApproximation<PR>;
        using Raw = typename AX::RawType;
        const X one(1u, _precision);
        if (!this->_positive(limit)) {
            return std::nullopt;
        }
        // A surviving group has identical seed indices and center. Its
        // translated coefficients are independent of the radius limit.
        if (!magnitudes) {
            magnitudes = this->_shifted_magnitudes(coefficients, center);
        }
        // Each group contains at most the degree of the polynomial;
        // its translated coefficients include the leading term.
        if (!magnitudes || !this->_positive((*magnitudes)[count])) {
            return std::nullopt;
        }
        const X scale = one + abs(center.real_part()) + abs(center.imaginary_part());
        const X slack = X(4096u, _precision) * X(Raw::eps(_precision)) * scale;
        if (!this->_finite(slack) || !this->_finite(spread)) {
            return std::nullopt;
        }
        X radius(slack.upper_raw() > spread.upper_raw()
                     ? slack.upper_raw()
                     : spread.upper_raw());
        if (radius.upper_raw() > limit.upper_raw()) {
            radius = limit;
        }
        for (SizeType attempt = 0u; attempt != 128u; ++attempt) {
            if (this->_certifies_disk_count(*magnitudes, radius, count)) {
                return radius;
            }
            if (radius.upper_raw() == limit.upper_raw()) {
                return std::nullopt;
            }
            // As in the separated search, the finite limit is at most
            // a quarter of the relevant scale. The positive half-step
            // increases the rounded upper endpoint even near underflow.
            const X grown = radius + radius / X(2u, _precision);
            radius = X(std::min(grown.upper_raw(), limit.upper_raw()));
        }
        if (this->_certifies_disk_count(*magnitudes, limit, count)) {
            return limit;
        }
        return std::nullopt;
    }

    //! \brief Append k root labels sharing the certified disk's rectangular hull.
    //! \details Only a single-root disk centered on the real axis implies
    //! a real root by conjugation symmetry. A multiple-root disk may
    //! contain nonreal conjugate pairs even when its center is real.
    void _append_cluster(SpectrumData<P, PR>& result, const Complex<X>& center,
                         const X& radius, SizeType count) const {
        const X zero(0u, _precision);
        const X displacement(-radius.upper_raw(), radius.upper_raw());
        const X re = center.real_part() + displacement;
        const X im = count == 1u && this->_zero(center.imaginary_part())
                       ? zero
                       : center.imaginary_part() + displacement;
        for (SizeType k = 0u; k != count; ++k) {
            result.eigenvalues.emplace_back(re, im);
        }
    }

    //! \brief Attempt a localized disk containing the entire spectrum.
    //! \details The trace coefficient supplies a center even if QR fails.
    //! Limit the radius to a quarter of the center's scale: this fallback
    //! is intended for unresolved nearby roots, not an arbitrarily large
    //! enclosure of every spectrum. The limit is a heuristic, not a proof.
    ResultType _single_cluster(const std::vector<X>& coefficients) const {
        using Status = SpectralStatus;
        using AX = FloatApproximation<PR>;
        using CX = Complex<X>;
        const SizeType n = coefficients.size() - 1u;
        const X zero(0u, _precision), one(1u, _precision);
        const AX candidate(-coefficients[n - 1u] / X(static_cast<unsigned>(n), _precision));
        // This dense path has degree >= 3 and checked finite trace
        // coefficients. Division precedes rounding the midpoint, so
        // even adding the endpoints of the mean stays in range.
        const CX center(X(candidate.raw()), zero);
        const X bound = (one + abs(center.real_part())) / X(4u, _precision);
        std::optional<std::vector<X>> magnitudes;
        const auto radius = this->_cluster_radius(
            coefficients, center, n, zero, X(bound.lower_raw()), magnitudes);
        if (!radius) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        SpectrumData<P, PR> result;
        this->_append_cluster(result, center, *radius, n);
        return {Status::SUCCESS, std::move(result)};
    }

    //! \brief Merge unresolved nearby seeds and certify disjoint root counts.
    //! \details Candidate partitions are heuristic. Each group has a
    //! singleton mean center and a radius at most one quarter of every
    //! inter-center distance. Successful counts sum to n. If a group
    //! cannot be certified, merge it with its nearest other group and
    //! retry the entire partition. At most n-1 merges are performed.
    ResultType _validated_cluster_spectrum(const std::vector<X>& coefficients,
                                           const std::vector<Complex<X>>& seeds) const {
        using Status = SpectralStatus;
        using AX = FloatApproximation<PR>;
        using CX = Complex<X>;
        const SizeType n = seeds.size();
        const X zero(0u, _precision);
        struct RootGroup {
            std::vector<SizeType> indices;
            std::optional<std::vector<X>> magnitudes;
        };
        std::vector<RootGroup> groups;
        groups.reserve(n);
        for (SizeType i = 0u; i != n; ++i) {
            groups.push_back({{i}, std::nullopt});
        }
        while (groups.size() > 1u) {
            std::vector<CX> centers;
            centers.reserve(groups.size());
            for (const auto& group: groups) {
                X re(zero), im(zero);
                const X divisor(static_cast<unsigned>(group.indices.size()), _precision);
                for (const SizeType i: group.indices) {
                    re += seeds[i].real_part() / divisor;
                    im += seeds[i].imaginary_part() / divisor;
                }
                if (!this->_finite(re) || !this->_finite(im)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                const AX ar(re), ai(im);
                if (!is_finite(ar.raw()) || !is_finite(ai.raw())) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                centers.emplace_back(X(ar.raw()), X(ai.raw()));
            }

            SpectrumData<P, PR> result;
            result.eigenvalues.reserve(n);
            SizeType failed = groups.size();
            SizeType neighbor = groups.size();
            for (SizeType i = 0u; i != groups.size(); ++i) {
                X limit(zero), nearest_gap(zero);
                SizeType nearest = groups.size();
                for (SizeType j = 0u; j != groups.size(); ++j) {
                    if (i == j) {
                        continue;
                    }
                    const X gap = this->_magnitude(centers[i] - centers[j]);
                    if (!this->_finite(gap)) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    if (nearest == groups.size() || gap.lower_raw() < nearest_gap.lower_raw()) {
                        nearest = j;
                        nearest_gap = gap;
                    }
                }
                const X bound = nearest_gap / X(4u, _precision);
                limit = X(bound.lower_raw());
                X spread(zero);
                for (const SizeType index: groups[i].indices) {
                    const X distance = this->_magnitude(seeds[index] - centers[i]);
                    if (!this->_finite(distance)) {
                        return {Status::INCONCLUSIVE, std::nullopt};
                    }
                    if (distance.upper_raw() > spread.upper_raw()) {
                        spread = X(distance.upper_raw());
                    }
                }
                const auto radius = this->_cluster_radius(
                    coefficients, centers[i], groups[i].indices.size(),
                    spread * X(5u, _precision) / X(4u, _precision), limit,
                    groups[i].magnitudes);
                if (!radius) {
                    failed = i;
                    neighbor = nearest;
                    break;
                }
                this->_append_cluster(result, centers[i], *radius, groups[i].indices.size());
            }
            if (failed == groups.size()) {
                return {Status::SUCCESS, std::move(result)};
            }
            auto& merged = groups[failed];
            merged.indices.insert(merged.indices.end(),
                                  groups[neighbor].indices.begin(),
                                  groups[neighbor].indices.end());
            // Only the merged group's center changes. Never reuse its
            // old Taylor coefficients; the other groups keep theirs.
            merged.magnitudes.reset();
            groups.erase(groups.begin() + static_cast<typename decltype(groups)::difference_type>(neighbor));
        }
        return this->_single_cluster(coefficients);
    }

    //! \brief Certify dense spectra without requiring diagonalizability.
    ResultType _validated_dense_spectrum(const Matrix<X>& A) const {
        using Status = SpectralStatus;
        using AX = FloatApproximation<PR>;
        using CX = Complex<X>;
        const SizeType n = A.row_size();
        const auto coefficients = detail::characteristic_polynomial_coefficients(A);
        for (const X& coefficient: coefficients) {
            if (!this->_finite(coefficient)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        Matrix<AX> midpoint(n, n, AX(0u, _precision));
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                midpoint[i][j] = detail::finite_interval_midpoint(A[i][j]);
            }
        }
        const auto approximate = Spectrum<ApproximateTag, PR>(_precision)(midpoint);
        if (approximate.status != Status::SUCCESS) {
            return this->_single_cluster(coefficients);
        }
        std::vector<CX> seeds;
        seeds.reserve(n);
        for (const auto& root: approximate.data->eigenvalues) {
            seeds.emplace_back(X(root.real_part().raw()), X(root.imaginary_part().raw()));
        }
        auto separated = this->_validated_separated_spectrum(coefficients, seeds);
        if (separated.status == Status::SUCCESS) {
            return separated;
        }
        return this->_validated_cluster_spectrum(coefficients, seeds);
    }

    bool _finite(const X& x) const {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return detail::finite_ordered_interval(x);
        } else {
            return is_finite(x.raw());
        }
    }
    bool _positive(const X& x) const {
        const X z(0u, _precision);
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return x.lower_raw() > z.lower_raw();
        } else {
            return x.raw() > z.raw();
        }
    }
    bool _negative(const X& x) const {
        const X z(0u, _precision);
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return x.upper_raw() < z.upper_raw();
        } else {
            return x.raw() < z.raw();
        }
    }
    bool _zero(const X& x) const {
        const X z(0u, _precision);
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return x.lower_raw() == z.lower_raw() &&
                   x.upper_raw() == z.upper_raw();
        } else {
            return x.raw() == z.raw();
        }
    }
    PR _precision;
};

} // namespace Ariadne

#endif // ARIADNE_SPECTRUM_HPP
