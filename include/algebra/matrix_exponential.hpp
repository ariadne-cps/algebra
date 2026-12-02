/***************************************************************************
 *            algebra/matrix_exponential.hpp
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

/** @file algebra/matrix_exponential.hpp
 *  @brief Approximate and validated real matrix exponential by scaling and squaring.
 */
#ifndef ARIADNE_MATRIX_EXPONENTIAL_HPP
#define ARIADNE_MATRIX_EXPONENTIAL_HPP

#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "algebra/matrix.hpp"

namespace Ariadne {

// Matrix phi functions share the precision-aware arithmetic helpers.
template<class P, class PR>
class MatrixPhiFunctions;

//! \brief Outcome of a matrix exponential computation.
enum class MatrixExponentialStatus {
    SUCCESS,               //!< A finite approximation or enclosure was obtained.
    INCONCLUSIVE,          //!< No finite result established within the numerical limits.
    UNSUPPORTED_DIMENSION  //!< Zero-order matrix.
};

//! \brief Matrix exponential result; data is present only on success.
//! \details For ValidatedTag, every point matrix represented by the input
//! has its exponential enclosed entrywise by data. For ApproximateTag,
//! data is a numerical approximation without an accuracy certificate.
template<class P, class PR>
struct MatrixExponentialResult {
    MatrixExponentialStatus status;                 //!< Computation outcome.
    std::optional<Matrix<FloatType<P, PR>>> data;     //!< Exponential matrix on success.
};

//! \brief Compute the exponential of a real square matrix.
//! \details Diagonal inputs use the scalar exponential. Other inputs use
//! scaling and squaring: choose s so that B=A/2^s has infinity norm at most
//! 1/2, approximate exp(B) by a Taylor polynomial, then square s times.
//! For r >= ||B||_infinity and r <= 1/2, the series tail after degree m obeys
//! \f[
//! \left\|\exp(B)-\sum_{k=0}^m B^k/k!\right\|_\infty
//! \leq \sum_{k=m+1}^\infty \frac{r^k}{k!}
//! \leq 2\frac{r^{m+1}}{(m+1)!}.
//! \f]
//! The last inequality follows by bounding each successive term ratio by
//! 1/2. In ValidatedTag the norm bound, polynomial, tail inflation, and
//! all squarings use outward-rounded arithmetic. This proves inclusion
//! for every input point matrix; it does not assert that every output
//! interval matrix is an exponential. In ApproximateTag the same
//! polynomial selection is heuristic, without outward tail inflation.
//! Triangular inputs preserve their exact structural zeros; their
//! diagonal is evaluated by the scalar exponential at every squaring
//! stage, rather than losing accuracy through repeated multiplication.
//! No inverse, eigenbasis, or diagonalizability assumption is needed.
//!
//! The series-tail target is a working-precision criterion at the scaled
//! argument, not a promised final error tolerance. Interval dependency
//! during squaring can produce wide enclosures, particularly for broad
//! interval families or highly nonnormal matrices. SUCCESS does not
//! imply a narrow enclosure. A nonfinite result, exhausted scale/degree
//! budget, or arithmetic overflow returns INCONCLUSIVE.
//!
//! \par Mathematical and algorithmic references
//! - N. J. Higham, Functions of Matrices: Theory and Computation,
//!   SIAM (2008), Chapter 10, matrix exponential and scaling/squaring.
//! - N. J. Higham, "The Scaling and Squaring Method for the Matrix
//!   Exponential Revisited", SIAM J. Matrix Anal. Appl. 26(4),
//!   1179-1193 (2005), https://doi.org/10.1137/04061101X.
//!   The present backend uses Taylor polynomials and the explicit
//!   norm tail bound above, not Higham's Pade parameter selection.
template<class P, class PR>
class MatrixExponential {
  public:
    using X = FloatType<P, PR>;                          //!< Scalar arithmetic type.
    using Raw = typename X::RawType;                     //!< Underlying floating type.
    using ResultType = MatrixExponentialResult<P, PR>;    //!< Result and status.

    //! \brief Select the arithmetic precision used by the computation.
    explicit MatrixExponential(PR precision) : _precision(precision) {}

    //! \brief Evaluate the matrix exponential.
    //! \param A Square real matrix; interval entries represent independent ranges.
    //! \return Finite exponential approximation or enclosure on SUCCESS.
    //! \pre A is square. Zero order is unsupported.
    ResultType operator()(const Matrix<X>& A) const {
        static_assert(std::is_same_v<P, ApproximateTag> ||
                      std::is_same_v<P, ValidatedTag>);
        ARIADNE_PRECONDITION(A.row_size() == A.column_size());
        if (A.row_size() == 0u) {
            return {MatrixExponentialStatus::UNSUPPORTED_DIMENSION, std::nullopt};
        }
        try {
            return this->_compute(A);
        } catch (const std::overflow_error&) {
            return {MatrixExponentialStatus::INCONCLUSIVE, std::nullopt};
        }
    }

  private:
    friend class MatrixPhiFunctions<P, PR>;

    //! \brief Upper endpoint, or approximate value in the approximate paradigm.
    static Raw _upper(const X& x) {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return x.upper_raw();
        } else {
            return x.raw();
        }
    }

    //! \brief Check that an entry is finite and, for bounds, ordered.
    static bool _finite(const X& x) {
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return is_finite(x.lower_raw()) && is_finite(x.upper_raw()) &&
                   x.lower_raw() <= x.upper_raw();
        } else {
            return is_finite(x.raw());
        }
    }

    //! \brief Test an exact structural zero, not merely an interval containing zero.
    static bool _zero(const X& x) {
        const Raw zero(0u, x.precision());
        if constexpr (std::is_same_v<P, ValidatedTag>) {
            return x.lower_raw() == zero && x.upper_raw() == zero;
        } else {
            return x.raw() == zero;
        }
    }

    //! \brief Check all entries of a matrix for finite arithmetic.
    static bool _finite_matrix(const Matrix<X>& A) {
        for (SizeType i = 0u; i != A.row_size(); ++i) {
            for (SizeType j = 0u; j != A.column_size(); ++j) {
                if (!_finite(A[i][j])) {
                    return false;
                }
            }
        }
        return true;
    }

    //! \brief Bound the maximum absolute row sum using the selected arithmetic.
    //! \details For ValidatedTag the returned singleton is a rigorous upper
    //! bound, computed by summing interval absolute values and taking upper
    //! endpoints. The approximate paradigm uses the rounded row sums.
    std::optional<X> _radius(const Matrix<X>& A) const {
        const X zero(0u, _precision);
        Raw result = _upper(zero);
        for (SizeType i = 0u; i != A.row_size(); ++i) {
            X row(zero);
            for (SizeType j = 0u; j != A.column_size(); ++j) {
                row += abs(A[i][j]);
            }
            if (!_finite(row)) {
                return std::nullopt;
            }
            if (_upper(row) > result) {
                result = _upper(row);
            }
        }
        return X(result);
    }

    //! \brief Restore exact triangular zeros and independently enclose the diagonal.
    //! \details For a triangular B, exp(B) has the same triangular structure
    //! and diagonal exp(B_ii). Applying these identities does not require
    //! independent choices of the entries of the interval input.
    static void _restore_triangular(Matrix<X>& E, const Matrix<X>& B,
                                    bool upper, bool lower, const X& zero) {
        if (!upper && !lower) {
            return;
        }
        for (SizeType i = 0u; i != E.row_size(); ++i) {
            E[i][i] = _zero(B[i][i]) ? X(1u, B[i][i].precision()) : exp(B[i][i]);
            for (SizeType j = 0u; j != E.column_size(); ++j) {
                if ((upper && i > j) || (lower && i < j)) {
                    E[i][j] = zero;
                }
            }
        }
    }

    //! \brief Scaling, Taylor summation with certified truncation, and squaring.
    ResultType _compute(const Matrix<X>& A) const {
        using Status = MatrixExponentialStatus;
        const SizeType n = A.row_size();
        const X zero(0u, _precision);
        const X one(1u, _precision);
        const X two_value(2u, _precision);
        const X half = one / two_value;
        const X target = X(Raw::eps(_precision)) / X(16u, _precision);
        constexpr unsigned maximum_scalings = 2048u;
        constexpr unsigned maximum_degree = 4096u;

        // Convert to the requested precision explicitly. In the validated
        // paradigm this conversion encloses the input even at lower precision.
        Matrix<X> B(n, n, zero);
        bool upper = true;
        bool lower = true;
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                if (!_finite(A[i][j])) {
                    return {Status::INCONCLUSIVE, std::nullopt};
                }
                B[i][j] = X(A[i][j], _precision);
                if (!_zero(B[i][j])) {
                    if (i > j) {
                        upper = false;
                    }
                    if (i < j) {
                        lower = false;
                    }
                }
            }
        }
        if (!_finite_matrix(B)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        Matrix<X> E = Matrix<X>::identity(n, _precision);
        if (upper && lower) {
            _restore_triangular(E, B, upper, lower, zero);
            if (!_finite_matrix(E)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            return {Status::SUCCESS, std::move(E)};
        }

        // Scale by exact powers of two, recomputing a rigorous norm bound
        // after each division so any underflow is also covered by the bound.
        unsigned scalings = 0u;
        auto radius = this->_radius(B);
        while (!radius || _upper(*radius) > _upper(half)) {
            if (scalings == maximum_scalings) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    B[i][j] /= two_value;
                }
            }
            ++scalings;
            if (!_finite_matrix(B)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            radius = this->_radius(B);
        }

        Matrix<X> term(E);
        // bound >= r^m/m! at the beginning of each iteration.
        X bound(one);
        bool converged = false;
        for (unsigned m = 0u; m <= maximum_degree; ++m) {
            const X divisor(m + 1u, _precision);
            const X next_bound = bound * (*radius) / divisor;
            const X tail = two_value * next_bound;
            if (!_finite(tail)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
            if (_upper(tail) <= _upper(target)) {
                if constexpr (std::is_same_v<P, ValidatedTag>) {
                    const Raw error = tail.upper_raw();
                    const X inflation(neg(error), error);
                    for (SizeType i = 0u; i != n; ++i) {
                        for (SizeType j = 0u; j != n; ++j) {
                            E[i][j] += inflation;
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
                    E[i][j] += term[i][j];
                }
            }
            bound = next_bound;
            if (!_finite_matrix(term) || !_finite_matrix(E)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        if (!converged || !_finite_matrix(E)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        _restore_triangular(E, B, upper, lower, zero);
        if (!_finite_matrix(E)) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        for (unsigned i = 0u; i != scalings; ++i) {
            E = E * E;
            if (upper || lower) {
                // B encloses the argument at this scale. Doubling its
                // diagonal is exact in real arithmetic, outward in bounds.
                for (SizeType j = 0u; j != n; ++j) {
                    B[j][j] *= two_value;
                }
                _restore_triangular(E, B, upper, lower, zero);
            }
            if (!_finite_matrix(E)) {
                return {Status::INCONCLUSIVE, std::nullopt};
            }
        }
        return {Status::SUCCESS, std::move(E)};
    }

    PR _precision;
};

} // namespace Ariadne

#endif // ARIADNE_MATRIX_EXPONENTIAL_HPP
