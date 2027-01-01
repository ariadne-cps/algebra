/***************************************************************************
 *            algebra/matrix_semigroup.hpp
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

/** @file algebra/matrix_semigroup.hpp
 *  @brief Logarithmic norms and validated bounds for linear semigroups.
 */
#ifndef ARIADNE_MATRIX_SEMIGROUP_HPP
#define ARIADNE_MATRIX_SEMIGROUP_HPP

#include <algorithm>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include "algebra/matrix.hpp"
#include "algebra/symmetric_matrix.hpp"
#include "numeric/rational.hpp"

namespace Ariadne {

//! \brief Logarithmic norm induced by the vector 1-norm.
//! \details max_j (a_jj + sum_(i!=j) |a_ij|), equivalently
//! the infinity logarithmic norm of the transpose.
//! For bounds the result is an upper bound for the entire input family.
//! \pre A is square.
//! \see log_norm
template<class X>
auto log_norm_1(const Matrix<X>& A) -> decltype(log_norm(A)) {
    return log_norm(Matrix<X>(transpose(A)));
}

namespace detail {

//! \brief Scale an off-diagonal entry without losing an extreme weight ratio.
template<class X>
X weighted_norm_entry(const X& entry, const typename X::RawType& numerator,
                      const typename X::RawType& denominator) {
    const X ratio = X(numerator) / X(denominator);
    // A subnormal ratio can lose significant bits before multiplication,
    // even when the final product is normal. Positive weights preserve
    // endpoint order in the exact fallback for underflow or overflow.
    if constexpr (std::is_same_v<X, FloatDPBounds>) {
        const FloatDP minimum_normal = FloatDP::min(entry.precision());
        if ((!is_finite(ratio.upper_raw()) || ratio.lower_raw() < minimum_normal) &&
            is_finite(entry.lower_raw()) && is_finite(entry.upper_raw())) {
            const Rational factor = Rational(numerator) / Rational(denominator);
            return X(Rational(entry.lower_raw()) * factor,
                     Rational(entry.upper_raw()) * factor, entry.precision());
        }
    } else if constexpr (std::is_same_v<X, FloatDPApproximation>) {
        const FloatDP minimum_normal = FloatDP::min(entry.precision());
        if ((!is_finite(ratio.raw()) || ratio.raw() < minimum_normal) && is_finite(entry.raw())) {
            const Rational factor = Rational(numerator) / Rational(denominator);
            return X(FloatDP(Rational(entry.raw()) * factor, near, entry.precision()));
        }
    }
    return entry * ratio;
}

} // namespace detail

//! \brief Logarithmic norm in a weighted vector infinity norm.
//! \param A Square real matrix.
//! \param weights Strictly positive finite point weights at A's precision.
//! \details For D=diag(weights), the vector norm is ||D^-1 x||_inf,
//! and the matrix measure equals mu_inf(D^-1 A D). In particular,
//! row i contributes a_ii + sum_(j!=i) |a_ij| w_j/w_i.
//! The weights are fixed, not uncertain. A validated result bounds
//! every represented point matrix in this same weighted norm.
//! \pre The weights have the matrix dimension and precision.
//! \see log_norm
template<class X>
auto weighted_log_norm(const Matrix<X>& A,
                       const Vector<typename X::RawType>& weights)
    -> decltype(log_norm(A)) {
    const SizeType n = A.row_size();
    ARIADNE_PRECONDITION(n == A.column_size());
    ARIADNE_PRECONDITION(n == weights.size());
    const X zero = A.zero_element();
    using Raw = typename X::RawType;
    const Raw raw_zero(0u, zero.precision());
    for (SizeType i = 0u; i != n; ++i) {
        ARIADNE_PRECONDITION(weights[i].precision() == zero.precision());
        ARIADNE_PRECONDITION(is_finite(weights[i]) && weights[i] > raw_zero);
    }
    Matrix<X> scaled(A);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (i != j) {
                scaled[i][j] = detail::weighted_norm_entry(A[i][j], weights[j], weights[i]);
            }
        }
    }
    return log_norm(scaled);
}

//! \brief Certified upper bound for the Euclidean logarithmic norm.
//! \param A Nonempty square real interval matrix with finite entries.
//! \param refinement_steps Maximum number of interval LDL^T tests.
//! \details The Euclidean matrix measure is
//! \f[ \mu_2(A)=\lambda_{\max}((A+A^T)/2). \f]
//! Let S enclose the symmetric part, with a coherent symmetric entry
//! in each off-diagonal pair. The initial bound is the maximum upper
//! Gershgorin endpoint, log_norm(S). Refine by testing whether
//! b I-S is positive definite for every represented symmetric matrix,
//! using the existing interval LDL^T kernel. Only a certified positive
//! result can decrease the upper bound. An inconclusive test advances
//! the search floor, not the certified bound. The floor is a search
//! parameter, not a returned spectral lower bound.
//! With zero refinement steps the result is the Gershgorin bound.
//! This method does not require validated eigenvectors or an exact
//! eigendecomposition. It may be conservative for interval families;
//! no specified final tolerance is promised.
//! \pre A is square, nonempty, and has finite ordered bounds.
//! \par References
//! - G. Dahlquist \cite Dahlquist1959, Stability and Error Bounds in the Numerical
//!   Integration of Ordinary Differential Equations, 1959.
//! - G. H. Golub and C. F. Van Loan \cite GolubVanLoan2013, Matrix Computations, 4th ed.,
//!   Johns Hopkins University Press, 2013 (symmetric eigenvalues,
//!   Gershgorin bounds and LDL^T).
template<class PR>
FloatUpperBound<PR> log_norm_2_upper(const Matrix<FloatBounds<PR>>& A,
                                     unsigned refinement_steps = 24u) {
    using X = FloatBounds<PR>;
    using Raw = typename X::RawType;
    const SizeType n = A.row_size();
    ARIADNE_PRECONDITION(n == A.column_size() && n != 0u);
    const PR precision = A.zero_element().precision();
    const X zero(0u, precision);
    const auto half = [&](const X& value) {
        if constexpr (std::is_same_v<PR, MultiplePrecision>) {
            // A binary shift preserves the significand at extreme
            // exponents. Binary64 division instead rounds subnormals outwards.
            return hlf(value);
        } else {
            return value / X(2u, precision);
        }
    };
    Matrix<X> symmetric(n, n, zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            ARIADNE_PRECONDITION(is_finite(A[i][j].lower_raw()) &&
                                 is_finite(A[i][j].upper_raw()) &&
                                 A[i][j].lower_raw() <= A[i][j].upper_raw());
        }
        symmetric[i][i] = A[i][i];
        for (SizeType j = 0u; j != i; ++j) {
            const X entry = half(A[i][j]) + half(A[j][i]);
            symmetric[i][j] = entry;
            symmetric[j][i] = entry;
        }
    }

    Raw upper = Raw::inf(precision);
    try {
        upper = log_norm(symmetric).raw();
    } catch (const std::overflow_error&) {
        // An exponent overflow in a Gershgorin sum leaves +infinity
        // as a valid upper bound.
    }
    if (!is_finite(upper)) {
        return FloatUpperBound<PR>(upper);
    }
    Raw floor = symmetric[0u][0u].upper_raw();
    for (SizeType i = 1u; i != n; ++i) {
        if (symmetric[i][i].upper_raw() > floor) {
            floor = symmetric[i][i].upper_raw();
        }
    }
    for (unsigned step = 0u; step != refinement_steps; ++step) {
        if (!(floor < upper)) {
            break;
        }
        // Halve before adding to avoid overflow at large endpoints.
        // This is only a trial point, so rounding of the midpoint
        // does not affect the certificate.
        const Raw candidate = (half(X(floor)) + half(X(upper))).upper_raw();
        // Outward rounding keeps the upper endpoint above the floor.
        if (!(candidate < upper)) {
            break;
        }
        Matrix<X> shifted(n, n, zero);
        for (SizeType i = 0u; i != n; ++i) {
            shifted[i][i] = X(candidate) - symmetric[i][i];
            for (SizeType j = 0u; j != i; ++j) {
                shifted[i][j] = -symmetric[i][j];
                shifted[j][i] = shifted[i][j];
            }
        }
        if (detail::interval_positive_definiteness(std::move(shifted)) ==
            PositiveDefinitenessStatus::POSITIVE_DEFINITE) {
            upper = candidate;
        } else {
            floor = candidate;
        }
    }
    return FloatUpperBound<PR>(upper);
}

//! \brief Bound the operator norm of exp(t A) from a logarithmic norm bound.
//! \param mu Finite certified upper bound on the matrix measure in a fixed norm.
//! \param time Finite nonnegative time interval.
//! \return Upper bound on ||exp(t A)|| for every allowed A and t.
//! \details The logarithmic norm inequality gives exp(t mu).
//! Evaluating with interval arithmetic also handles a negative mu
//! and uncertain t without replacing t by its upper endpoint incorrectly.
//! A positive overflow may yield an infinite (uninformative) bound.
//! \see semigroup_integral_bound
template<class PR>
FloatUpperBound<PR> semigroup_bound(const FloatUpperBound<PR>& mu,
                                    const FloatBounds<PR>& time) {
    using X = FloatBounds<PR>;
    const X zero(0u, time.precision());
    ARIADNE_PRECONDITION(mu.raw().precision() == time.precision());
    ARIADNE_PRECONDITION(is_finite(mu.raw()) && is_finite(time.lower_raw()) &&
                         is_finite(time.upper_raw()) &&
                         time.lower_raw() >= zero.lower_raw() &&
                         time.lower_raw() <= time.upper_raw());
    if (time.upper_raw() == zero.upper_raw()) {
        return FloatUpperBound<PR>(X(1u, time.precision()).upper_raw());
    }
    return FloatUpperBound<PR>(exp(X(mu.raw()) * time).upper_raw());
}

//! \brief Bound the integral of a linear semigroup's operator norm.
//! \param mu Finite certified upper bound on the matrix measure in a fixed norm.
//! \param time Finite nonnegative interval of integration horizons.
//! \return Upper bound on integral_0^h ||exp(t A)|| dt for every h in time.
//! \details The integral is increasing with h, so use its upper endpoint H.
//! For mu=0 the bound is H. Otherwise the scalar integral equals
//! (exp(H mu)-1)/mu. For |H mu| <= 1/2, avoid cancellation by using
//! the convex trapezoidal upper bound H*(1+exp(H mu))/2.
//! In the dissipative case also cap by H and -1/mu, using outward
//! arithmetic. The bound is certified but may be conservative near
//! zero; the trapezoidal excess is second order in H mu relative to H.
//! \pre mu and time have the same precision and satisfy the contract above.
//! \par Reference
//! G. Dahlquist \cite Dahlquist1959, Stability and Error Bounds in the Numerical Integration
//! of Ordinary Differential Equations, 1959 (logarithmic norm bound).
template<class PR>
FloatUpperBound<PR> semigroup_integral_bound(const FloatUpperBound<PR>& mu,
                                             const FloatBounds<PR>& time) {
    using X = FloatBounds<PR>;
    using Raw = typename X::RawType;
    const PR precision = time.precision();
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    ARIADNE_PRECONDITION(mu.raw().precision() == precision);
    ARIADNE_PRECONDITION(is_finite(mu.raw()) && is_finite(time.lower_raw()) &&
                         is_finite(time.upper_raw()) &&
                         time.lower_raw() >= zero.lower_raw() &&
                         time.lower_raw() <= time.upper_raw());
    const X horizon(time.upper_raw());
    if (horizon.upper_raw() == zero.upper_raw() ||
        mu.raw() == zero.upper_raw()) {
        return FloatUpperBound<PR>(horizon.upper_raw());
    }
    const X rate(mu.raw());
    const X z = rate * horizon;
    const X half = one / two_value;
    Raw bound = zero.upper_raw();
    if (abs(z).upper_raw() <= half.lower_raw()) {
        bound = (horizon * ((one + exp(z)) / two_value)).upper_raw();
    } else {
        bound = ((exp(z) - one) / rate).upper_raw();
    }
    if (mu.raw() < zero.upper_raw()) {
        const Raw saturation = (-one / rate).upper_raw();
        bound = std::min(std::min(bound, horizon.upper_raw()), saturation);
    }
    return FloatUpperBound<PR>(bound);
}

} // namespace Ariadne

#endif // ARIADNE_MATRIX_SEMIGROUP_HPP
