/***************************************************************************
 *            tests/test_matrix_semigroup.cpp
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

/** @file tests/test_matrix_semigroup.cpp
 *  @brief Analytic tests of logarithmic norms and dissipative semigroup bounds.
 */

#include <cmath>

#include "algebra/matrix_semigroup.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

//! \brief Check exact row, column, weighted, and Euclidean measures.
template<class PR>
void test_logarithmic_norms(PR precision) {
    using X = FloatBounds<PR>;
    using Raw = typename X::RawType;
    auto& ctx = AlgebraTesting::context();
    const X zero(0u, precision);
    const X one(1u, precision);
    Matrix<X> A(2u, 2u, zero);
    A[0u][0u] = X(-2, precision);
    A[1u][1u] = X(-3, precision);
    A[0u][1u] = X(4u, precision);
    const auto row = log_norm(A);
    const auto column = log_norm_1(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, row.raw() == Raw(2u, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, column.raw() == Raw(1u, precision));

    // D=diag(4,1) removes the misleading positive row measure.
    Vector<Raw> weights(2u, Raw(1u, precision));
    weights[0u] = Raw(4u, precision);
    const Matrix<X> rectangular(2u, 3u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(rectangular, weights));
    const Vector<Raw> short_weights(1u, Raw(1u, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(A, short_weights));
    const auto weighted = weighted_log_norm(A, weights);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, weighted.raw() == Raw(-1, precision));

    const Matrix<X> empty(0u, 0u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)log_norm_2_upper(rectangular));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)log_norm_2_upper(empty));
    Matrix<X> invalid(A);
    for (const X& invalid_entry: {X(1, 0, precision), X(zero.lower_raw(), Raw::inf(precision)),
                                  X(-Raw::inf(precision), zero.upper_raw())}) {
        invalid[0u][1u] = invalid_entry;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)log_norm_2_upper(invalid));
    }

    // Symmetric part [[-2,2],[2,-3]], lambda_max=(-5+sqrt(17))/2.
    // Exact dyadic brackets: -449/1024 < (-5+sqrt(17))/2 < -7/16.
    // Squaring the shifted endpoints gives (2111/512)^2 < 17 < (33/8)^2.
    const auto coarse = log_norm_2_upper(A, 0u);
    const auto refined = log_norm_2_upper(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, coarse.raw() == zero.upper_raw());
    const X lower_reference = X(-449, precision) / X(1024u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, refined.raw() > lower_reference.lower_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, refined.raw() < (X(-7, precision) / X(16u, precision)).lower_raw());

    // Skew-symmetric rotation has zero Euclidean logarithmic norm,
    // although the infinity measure is positive.
    A[0u][0u] = A[1u][1u] = zero;
    A[0u][1u] = -one;
    A[1u][0u] = one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, log_norm_2_upper(A).raw() == zero.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, log_norm(A).raw() == one.upper_raw());

    // A positive definite shift must cover the whole uncertain family.
    // Every symmetric part is diag(-2,-3) plus an off-diagonal in [-1,1].
    // The worst eigenvalue is (-5+sqrt(5))/2.
    A[0u][0u] = X(-2, precision);
    A[1u][1u] = X(-3, precision);
    A[0u][1u] = A[1u][0u] = X(-1, 1, precision);
    const auto family = log_norm_2_upper(A);
    // (-5+sqrt(5))/2 is strictly above -7/5.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, family.raw() > (X(-7, precision) / X(5u, precision)).lower_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, family.raw() <= Raw(-1, precision));

    // The initial bracket [1,1+eps] has no interior representable trial point.
    const X eps(Raw::eps(precision));
    A[0u][0u] = zero;
    A[1u][1u] = one;
    A[0u][1u] = A[1u][0u] = eps;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, log_norm_2_upper(A).raw() == (one + eps).upper_raw());
    // For the all-h matrix, lambda_max=2h and an infinite upper
    // bound is required even though every matrix entry is finite.
    const X extent(Raw::max(precision));
    const Matrix<X> beyond_range(2u, 2u, extent);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, log_norm_2_upper(beyond_range).raw() == Raw::inf(precision));
}

//! \brief Finite weighted entries can have unrepresentable weight ratios.
template<class PR>
void test_weight_ratio_range(PR precision) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using Raw = typename X::RawType;
    auto& ctx = AlgebraTesting::context();
    const Raw raw_zero(0u, precision);
    const Raw large(ExactDouble(std::ldexp(1.0, 1023)), precision);
    const Raw small(ExactDouble(std::ldexp(1.0, -1023)), precision);
    Vector<Raw> weights(2u, small);
    weights[1u] = large;
    const auto check = [&](SizeType row, SizeType column, const Raw& entry, const Raw& exact) {
        Matrix<X> interval(2u, 2u, X(raw_zero));
        Matrix<AX> point(2u, 2u, AX(raw_zero));
        interval[row][column] = X(entry);
        point[row][column] = AX(entry);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, weighted_log_norm(interval, weights).raw() == exact);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, weighted_log_norm(point, weights).raw() == exact);
    };
    check(0u, 1u, small, large);
    check(1u, 0u, large, small);

    // The small ratio is 1.5 times the least positive binary64
    // subnormal. Rounding it before multiplying loses a third of the
    // relative accuracy even though the final value is normal.
    weights[0u] = Raw(ExactDouble(std::ldexp(1.0, 52)), precision);
    weights[1u] = Raw(ExactDouble(std::ldexp(3.0, -1023)), precision);
    check(0u, 1u, large, Raw(ExactDouble(std::ldexp(3.0, -52)), precision));

    const Matrix<X> interval(2u, 2u, X(raw_zero));
    weights[0u] = raw_zero;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(interval, weights));
    weights[0u] = -small;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(interval, weights));
    weights[0u] = Raw::inf(precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(interval, weights));
}

//! \brief Test zero, uncertain time, growth, and saturation under contraction.
template<class PR>
void test_semigroup_bounds(PR precision) {
    using X = FloatBounds<PR>;
    using U = FloatUpperBound<PR>;
    using Raw = typename X::RawType;
    auto& ctx = AlgebraTesting::context();
    const X zero(0u, precision);
    const X one(1u, precision);
    const X horizon(2u, precision);
    const U neutral(zero.upper_raw());
    const U decay(Raw(-10, precision));
    const U growth(Raw(1u, precision));

    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      semigroup_bound(decay, zero).raw() == one.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      semigroup_integral_bound(decay, zero).raw() == zero.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      semigroup_integral_bound(neutral, horizon).raw() == horizon.upper_raw());
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        const MultiplePrecision other_precision(precision.bits() + 16u);
        const U mismatched(Raw(-10, other_precision));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_bound(mismatched, horizon));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_integral_bound(mismatched, horizon));
        const Matrix<X> scalar(1u, 1u, one);
        const Vector<Raw> mismatched_weight(1u, Raw(1u, other_precision));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)weighted_log_norm(scalar, mismatched_weight));
    }
    const U nonfinite_rate(Raw::inf(precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_bound(nonfinite_rate, horizon));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_integral_bound(nonfinite_rate, horizon));
    for (const X& invalid_time: {X(-1, 1, precision), X(2, 1, precision),
                                 X(zero.lower_raw(), Raw::inf(precision)),
                                 X(-Raw::inf(precision), one.upper_raw())}) {
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_bound(decay, invalid_time));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)semigroup_integral_bound(decay, invalid_time));
    }

    const auto decreasing = semigroup_bound(decay, X(1, 2, precision));
    const X earliest = exp(X(-10, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, decreasing.raw() >= earliest.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, decreasing.raw() < one.upper_raw());

    const auto increasing = semigroup_bound(growth, X(1, 2, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, increasing.raw() >= exp(horizon).upper_raw());
    const auto integrated_growth = semigroup_integral_bound(growth, horizon);
    const X growth_ref = exp(horizon) - one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, integrated_growth.raw() >= growth_ref.lower_raw());
    const auto integrated_decay = semigroup_integral_bound(decay, X(100u, precision));
    const X decay_ref = (one - exp(X(-1000, precision))) / X(10u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, integrated_decay.raw() >= decay_ref.lower_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, integrated_decay.raw() <= (one / X(10u, precision)).upper_raw());

    // Tiny negative mu: no cancellation to zero, and no division by a
    // vanishing quantity. The exact integral is between exp(mu) and 1.
    const X tiny = one / X(1000000000u, precision);
    const U small_decay(neg(tiny.lower_raw()));
    const auto small = semigroup_integral_bound(small_decay, one);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, small.raw() >= exp(X(small_decay.raw())).upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, small.raw() <= one.upper_raw());
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("matrix semigroup bounds");
    suite.add("logarithmic norms", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_logarithmic_norms(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_logarithmic_norms(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_weight_ratio_range(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_weight_ratio_range(MultiplePrecision(80u)));
    });
    suite.add("semigroup and integral bounds", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_semigroup_bounds(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_semigroup_bounds(MultiplePrecision(80u)));
    });
    suite.add("bound edge cases", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using X = FloatBounds<DoublePrecision>;
        using Raw = typename X::RawType;
        const FloatUpperBound<DoublePrecision> mu(FloatDP(1u, dp));
        const X zero_time(0.0_x, dp);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)semigroup_bound(mu, zero_time));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)semigroup_integral_bound(mu, zero_time));
        Matrix<X> A(2u, 2u, X(0u, dp));
        A[0u][1u] = X(1u, dp);
        Vector<Raw> extreme(2u, Raw(1u, dp));
        extreme[0u] = 0x1p1000_x;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)weighted_log_norm(A, extreme));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
