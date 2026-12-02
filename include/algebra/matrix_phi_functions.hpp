/***************************************************************************
 *            algebra/matrix_phi_functions.hpp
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

/** @file algebra/matrix_phi_functions.hpp
 *  @brief Approximate and validated matrix phi functions via direct scaling and squaring or augmentation.
 */
#ifndef ARIADNE_MATRIX_PHI_FUNCTIONS_HPP
#define ARIADNE_MATRIX_PHI_FUNCTIONS_HPP

#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/matrix_exponential.hpp"

namespace Ariadne {

//! \brief Algorithm for simultaneous matrix phi functions.
enum class MatrixPhiFunctionsMethod {
    AUGMENTED, //!< Reference backend using one larger matrix exponential.
    DIRECT     //!< Shared Taylor powers and phi-specific doubling.
};

//! \brief Result of a simultaneous computation of matrix phi functions.
//! \details On SUCCESS, data contains phi_0(A), ..., phi_p(A), in
//! ascending order. For ValidatedTag, all matrices enclose the
//! corresponding function of every coherent point matrix in the input.
//! No joint dependency representation across entries or orders is implied.
template<class P, class PR>
struct MatrixPhiFunctionsResult {
    MatrixExponentialStatus status;                            //!< Computation outcome.
    std::optional<std::vector<Matrix<FloatType<P, PR>>>> data; //!< Matrices indexed by order.
};

//! \brief Compute matrix phi functions without inverting the argument.
//! \details The entire functions used by exponential integrators are
//! \f[
//! \varphi_k(A)=\sum_{j=0}^{\infty}\frac{A^j}{(j+k)!},
//! \qquad k\geq0.
//! \f]
//! In particular, phi_0(A)=exp(A) and phi_k(0)=I/k!.
//! Form the block matrix M of order (p+1)n with M_00=A,
//! M_(i,i+1)=I for i=0,...,p-1, and all other blocks zero.
//! The (0,k) block of M^j equals A^(j-k) for j>=k and is zero
//! otherwise (including the identity term for k=0).
//! Summing the exponential series therefore gives
//! \f[ (\exp M)_{0k}=\varphi_k(A),\quad 0\leq k\leq p. \f]
//! This identity is valid for singular, defective, and nonnormal A.
//! MatrixExponential supplies the approximate or outward-rounded
//! exponential of the augmented matrix; block extraction preserves
//! its entrywise enclosure guarantee. Order zero delegates directly
//! to MatrixExponential. The input is converted to the requested
//! precision, outward in ValidatedTag.
//!
//! The direct backend instead scales B=A/2^s until its infinity norm
//! is at most 1/2. All Taylor polynomials share powers B^j/j!, and their
//! certified tails are bounded by
//! \f[
//! \left\|\varphi_k(B)-\sum_{j=0}^m B^j/(j+k)!\right\|_\infty
//! \leq 2r^{m+1}/(m+1+k)!,\qquad r\geq\|B\|_\infty.
//! \f]
//! Then use the doubling identities
//! \f[
//! \varphi_0(2B)=\varphi_0(B)^2,\quad
//! \varphi_k(2B)=2^{-k}\left(\varphi_0(B)\varphi_k(B)
//! +\sum_{j=1}^k\frac{\varphi_j(B)}{(k-j)!}\right),\ k\geq1.
//! \f]
//! The second identity follows by splitting the defining integral
//! of phi_k at 1/2 and expanding the polynomial weight on the second
//! half. Every update uses values at the old scale. In ValidatedTag
//! the tail inflation and recurrence use outward arithmetic, so
//! induction proves enclosure at each scale. Exact triangular zeros
//! are retained in every phi function; the exponential diagonal is
//! restored independently at each scale.
//!
//! The direct backend is the default based on comparative benchmarks.
//! The augmented backend is retained as a reference. Its dense
//! products cost O(((p+1)n)^3); direct products cost O(n^3) each,
//! with one shared product per Taylor degree and p+1 per doubling.
//! Direct storage is O((p+1)n^2), plus scalar coefficients.
//! Both backends are full-matrix algorithms, not action methods.
//! SUCCESS promises finite data, not final accuracy or enclosure
//! width. Allocation failures propagate.
//!
//! \par Mathematical and algorithmic reference
//! - A. H. Al-Mohy and N. J. Higham, "Computing the Action of the
//!   Matrix Exponential, with an Application to Exponential Integrators",
//!   SIAM J. Sci. Comput. 33(2), 488-511 (2011), Section 2,
//!   https://doi.org/10.1137/100788860.
//!   The block identity above is the full-matrix analogue of their
//!   augmented exponential for linear combinations of phi actions;
//!   their action algorithm and backward-error selection are not used.
//! - M. Hochbruck and A. Ostermann, "Exponential integrators",
//!   Acta Numerica 19, 209-286 (2010), for the phi functions and
//!   their integral representations, https://doi.org/10.1017/S0962492910000048.
//!   The direct doubling formula above is derived from that integral;
//!   no particular time integration scheme is implemented here.
//! \see MatrixExponential for the validated exponential backend.
template<class P, class PR>
class MatrixPhiFunctions {
  public:
    using X = FloatType<P, PR>;                         //!< Scalar arithmetic type.
    using ResultType = MatrixPhiFunctionsResult<P, PR>; //!< Result and status.

    //! \brief Select arithmetic precision and computational backend.
    explicit MatrixPhiFunctions(PR precision,
                                MatrixPhiFunctionsMethod method = MatrixPhiFunctionsMethod::DIRECT)
        : _precision(precision), _method(method) {}

    //! \brief Return the selected computational backend.
    MatrixPhiFunctionsMethod method() const { return _method; }

    //! \brief Compute all phi functions from order zero to maximum_order.
    //! \param A Square real matrix.
    //! \param maximum_order Largest requested phi index, inclusive.
    //! \return All requested matrices on success, otherwise no data.
    //! \pre A is square. Zero dimension is unsupported.
    ResultType operator()(const Matrix<X>& A, unsigned maximum_order) const {
        static_assert(std::is_same_v<P, ApproximateTag> ||
                      std::is_same_v<P, ValidatedTag>);
        ARIADNE_PRECONDITION(A.row_size() == A.column_size());
        const SizeType n = A.row_size();
        if (n == 0u) {
            return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
        }
        // Check the augmented dimension and its entry count before
        // allocating, including the addition of the phi_0 block.
        const SizeType limit = std::numeric_limits<SizeType>::max();
        if (maximum_order >= limit / n) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const SizeType block_count = static_cast<SizeType>(maximum_order) + 1u;
        if (n > limit / n || block_count > limit / (n * n)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const MatrixExponential<P, PR> exponential(_precision);
        if (maximum_order == 0u) {
            auto result = exponential(A);
            if (result.status != Status::SUCCESS || !result.data) {
                return {result.status, std::nullopt};
            }
            std::vector<Matrix<X>> matrices;
            matrices.push_back(std::move(*result.data));
            return {Status::SUCCESS, std::move(matrices)};
        }

        try {
            switch (_method) {
                case MatrixPhiFunctionsMethod::DIRECT:
                    return this->_direct(A, block_count, exponential);
                case MatrixPhiFunctionsMethod::AUGMENTED:
                    return this->_augmented(A, block_count, exponential);
                default:
                    throw std::invalid_argument("unknown matrix phi method");
            }
        } catch (const std::overflow_error&) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
    }

  private:
    using Exponential = MatrixExponential<P, PR>;
    using Raw = typename X::RawType;
    using Status = MatrixExponentialStatus;

    //! \brief Reference backend via the exponential of a block matrix.
    ResultType _augmented(const Matrix<X>& A, SizeType block_count,
                          const Exponential& exponential) const {
        const SizeType n = A.row_size();
        const SizeType dimension = n * block_count;
        if (dimension > std::numeric_limits<SizeType>::max() / dimension) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const X zero(0u, _precision);
        const X one(1u, _precision);
        Matrix<X> augmented(dimension, dimension, zero);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                augmented[i][j] = X(A[i][j], _precision);
            }
        }
        for (SizeType k = 1u; k != block_count; ++k) {
            for (SizeType i = 0u; i != n; ++i) {
                augmented[(k - 1u) * n + i][k * n + i] = one;
            }
        }
        const auto result = exponential(augmented);
        if (result.status != Status::SUCCESS || !result.data) {
            return {result.status, std::nullopt};
        }
        std::vector<Matrix<X>> matrices;
        matrices.reserve(block_count);
        for (SizeType k = 0u; k != block_count; ++k) {
            Matrix<X> phi(n, n, zero);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    phi[i][j] = (*result.data)[i][k * n + j];
                }
            }
            matrices.push_back(std::move(phi));
        }
        return {Status::SUCCESS, std::move(matrices)};
    }

    //! \brief Restore the triangular structure of every phi function.
    //! \details Every entire matrix function of a triangular matrix
    //! remains triangular; a zero diagonal entry maps to 1/k!.
    static void _restore_structure(std::vector<Matrix<X>>& matrices,
                                   const Matrix<X>& B,
                                   const std::vector<X>& inverse_factorials,
                                   bool upper, bool lower, const X& zero) {
        if (!upper && !lower) {
            return;
        }
        Exponential::_restore_triangular(matrices[0u], B, upper, lower, zero);
        for (SizeType k = 1u; k != matrices.size(); ++k) {
            for (SizeType i = 0u; i != B.row_size(); ++i) {
                if (Exponential::_zero(B[i][i])) {
                    matrices[k][i][i] = inverse_factorials[k];
                }
                for (SizeType j = 0u; j != B.column_size(); ++j) {
                    if ((upper && i > j) || (lower && i < j)) {
                        matrices[k][i][j] = zero;
                    }
                }
            }
        }
    }

    //! \brief Check all returned matrices for finite ordered entries.
    static bool _finite_matrices(const std::vector<Matrix<X>>& matrices) {
        for (const auto& matrix: matrices) {
            if (!Exponential::_finite_matrix(matrix)) {
                return false;
            }
        }
        return true;
    }

    //! \brief Direct scaled Taylor series and simultaneous doubling.
    //! \details The common term T_j=B^j/j! is computed once per degree.
    //! Multiplying by the scalar j!/(j+k)! yields the term for order k.
    //! Scalar weights are generated by divisions, not integer factorials.
    ResultType _direct(const Matrix<X>& A, SizeType block_count,
                       const Exponential& exponential) const {
        const SizeType n = A.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const X two_value(2u, _precision);
        const X half = one / two_value;
        const X target = X(Raw::eps(_precision)) / X(16u, _precision);
        constexpr unsigned maximum_scalings = 2048u;
        constexpr unsigned maximum_degree = 4096u;

        Matrix<X> B(n, n, zero);
        bool upper = true;
        bool lower = true;
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                if (!Exponential::_finite(A[i][j])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                B[i][j] = X(A[i][j], _precision);
                if (!Exponential::_zero(B[i][j])) {
                    if (i > j) {
                        upper = false;
                    }
                    if (i < j) {
                        lower = false;
                    }
                }
            }
        }
        if (!Exponential::_finite_matrix(B)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        unsigned scalings = 0u;
        auto radius = exponential._radius(B);
        while (!radius || Exponential::_upper(*radius) > Exponential::_upper(half)) {
            if (scalings == maximum_scalings) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    B[i][j] /= two_value;
                }
            }
            ++scalings;
            if (!Exponential::_finite_matrix(B)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            radius = exponential._radius(B);
        }

        std::vector<X> inverse_factorials;
        std::vector<X> inverse_powers;
        std::vector<Matrix<X>> matrices;
        inverse_factorials.reserve(block_count);
        inverse_powers.reserve(block_count);
        matrices.reserve(block_count);
        X inverse_factorial(one);
        X inverse_power(one);
        for (SizeType k = 0u; k != block_count; ++k) {
            if (k != 0u) {
                inverse_factorial /= X(static_cast<unsigned>(k), _precision);
                inverse_power /= two_value;
            }
            inverse_factorials.push_back(inverse_factorial);
            inverse_powers.push_back(inverse_power);
            Matrix<X> phi(n, n, zero);
            for (SizeType i = 0u; i != n; ++i) {
                phi[i][i] = inverse_factorial;
            }
            matrices.push_back(std::move(phi));
        }

        Matrix<X> term = Matrix<X>::identity(n, _precision);
        X bound(one);
        bool converged = false;
        for (unsigned m = 0u; m <= maximum_degree; ++m) {
            const X divisor(m + 1u, _precision);
            const X next_bound = bound * (*radius) / divisor;
            const X tail = two_value * next_bound;
            if (!Exponential::_finite(tail)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (Exponential::_upper(tail) <= Exponential::_upper(target)) {
                if constexpr (std::is_same_v<P, ValidatedTag>) {
                    // For order k the first omitted denominator is
                    // (m+1+k)!, not (m+1)!. Divide successively to
                    // obtain a tighter rigorous tail for each order.
                    X order_tail(tail);
                    for (SizeType k = 0u; k != block_count; ++k) {
                        if (k != 0u) {
                            order_tail /= divisor + X(static_cast<unsigned>(k), _precision);
                        }
                        if (!Exponential::_finite(order_tail)) {
                            return {Status::INCONCLUSIVE, std::nullopt};
                        }
                        const Raw error = order_tail.upper_raw();
                        const X inflation(neg(error), error);
                        for (SizeType i = 0u; i != n; ++i) {
                            for (SizeType j = 0u; j != n; ++j) {
                                matrices[k][i][j] += inflation;
                            }
                        }
                    }
                }
                converged = true;
                break;
            }
            if (m == maximum_degree) {
                break;
            }
            term = term * B;
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    term[i][j] /= divisor;
                    matrices[0u][i][j] += term[i][j];
                }
            }
            X weight(one);
            for (SizeType k = 1u; k != block_count; ++k) {
                weight /= divisor + X(static_cast<unsigned>(k), _precision);
                for (SizeType i = 0u; i != n; ++i) {
                    for (SizeType j = 0u; j != n; ++j) {
                        matrices[k][i][j] += term[i][j] * weight;
                    }
                }
            }
            bound = next_bound;
            if (!Exponential::_finite_matrix(term) || !_finite_matrices(matrices)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        if (!converged || !_finite_matrices(matrices)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        _restore_structure(matrices, B, inverse_factorials, upper, lower, zero);
        if (!_finite_matrices(matrices)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }

        for (unsigned s = 0u; s != scalings; ++s) {
            // Descending order is essential: the formula uses only
            // phi_0,...,phi_k at the old scale. Update phi_0 last.
            for (SizeType k = block_count - 1u; k != 0u; --k) {
                Matrix<X> next = matrices[0u] * matrices[k];
                for (SizeType j = 1u; j != k; ++j) {
                    const X& coefficient = inverse_factorials[k - j];
                    for (SizeType row = 0u; row != n; ++row) {
                        for (SizeType col = 0u; col != n; ++col) {
                            next[row][col] += coefficient * matrices[j][row][col];
                        }
                    }
                }
                for (SizeType row = 0u; row != n; ++row) {
                    for (SizeType col = 0u; col != n; ++col) {
                        next[row][col] += matrices[k][row][col];
                        next[row][col] *= inverse_powers[k];
                    }
                }
                if (!Exponential::_finite_matrix(next)) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                matrices[k] = std::move(next);
            }
            matrices[0u] = matrices[0u] * matrices[0u];
            if (!_finite_matrices(matrices)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (upper || lower) {
                for (SizeType i = 0u; i != n; ++i) {
                    B[i][i] *= two_value;
                }
                _restore_structure(matrices, B, inverse_factorials, upper, lower, zero);
            }
            if (!_finite_matrices(matrices)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        return {Status::SUCCESS, std::move(matrices)};
    }

    PR _precision;
    MatrixPhiFunctionsMethod _method;
};

} // namespace Ariadne

#endif // ARIADNE_MATRIX_PHI_FUNCTIONS_HPP
