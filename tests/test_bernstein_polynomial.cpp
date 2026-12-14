/***************************************************************************
 *            test_bernstein_polynomial.cpp
 *
 *  Copyright  2026  Luca Geretti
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_bernstein_polynomial.cpp
 *  @brief Analytic and validated tests of the native univariate Bernstein representation.
 */
#include <limits>

#include "algebra/bernstein_polynomial.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

/** @brief Verify dense representation degree and analytic de Casteljau evaluation. */
template<class X>
void test_native(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const X two_value(2u, precision);
    const B zero_polynomial(3u, precision);
    ctx.check([&] { return zero_polynomial.degree() == 3u && zero_polynomial.number_of_terms() == 4u; }, "dense degree of zero");
    ctx.check([&] { return same(zero_polynomial(half), zero_value); }, "zero evaluation");
    const B constant = B::constant(3u, two_value);
    ctx.check([&] { return constant.degree() == 3u && same(constant[2u], two_value); }, "constant control coefficients");
    ctx.check([&] { return same(constant(quarter), two_value); }, "constant evaluation");
    ctx.check([&] { return same(B::constant(0u, two_value)(half), two_value); }, "degree zero");
    ctx.check([&] { return same(B::basis(0u, 0u, precision)(half), one); }, "degree zero basis");
    ctx.check([&] { return same(B::coordinate(precision)(quarter), quarter); }, "coordinate");
    X sum(0u, precision);
    for (SizeType k = 0u; k <= 3u; ++k) {
        sum += B::basis(3u, k, precision)(quarter);
    }
    ctx.check([&] { return same(sum, one); }, "partition of unity");
    const B quadratic = B::basis(2u, 2u, precision);
    ctx.check([&] { return same(quadratic(half), quarter); }, "quadratic basis");
    ctx.check([&] { return same(quadratic(two_value), X(4u, precision)); }, "polynomial extrapolation");
    B p(2u, precision);
    p.set_coefficient(2u, one);
    p.set_coefficient(0u, one);
    p.set_coefficient(1u, -one);
    const B original = p;
    ctx.check([&] { return same(evaluate(p, half), zero_value); }, "interior minimum of (2t-1)^2");
    ctx.check([&] { return same(p(zero_value), one) && same(p(one), one); }, "endpoint interpolation");
    p.set_coefficient(2u, zero_value);
    ctx.check([&] { return p.degree() == 2u && p.number_of_terms() == 3u; }, "zero last coefficient does not reduce degree");
    ctx.check([&] { return same(original[2u], one) && same(p[2u], zero_value); }, "copy independence");
    ctx.check([&] { return p.precision() == precision && same(p.zero_coefficient(), zero_value); }, "coefficient precision");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p[3u]);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.set_coefficient(3u, one));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::basis(2u, 3u, precision));
    if constexpr (std::numeric_limits<SizeType>::max() > std::numeric_limits<DegreeType>::max()) {
        const SizeType excessive_degree = static_cast<SizeType>(std::numeric_limits<DegreeType>::max()) + 1u;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B(excessive_degree, precision));
    }
}

/** @brief Verify a certified coefficient hull and evaluation with uncertain coefficients. */
template<class X>
void test_validated(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X one(1u, precision);
    const X half(0.5_x, precision);
    B p(2u, precision);
    p.set_coefficient(0u, X(2.0_x, 3.0_x, precision));
    p.set_coefficient(1u, X(-1.0_x, 1.0_x, precision));
    p.set_coefficient(2u, X(4.0_x, 5.0_x, precision));
    const X enclosure(-1.0_x, 5.0_x, precision);
    ctx.check([&] { return same(p.range(), enclosure) && same(range(p), enclosure); }, "convex hull of interval coefficients");
    ctx.check([&] { return same(p(half), X(1.0_x, 2.5_x, precision)); }, "analytic uncertain coefficient evaluation");
    for (const X& point : {X(0u, precision), X(0.25_x, precision), half, X(0.75_x, precision), one}) {
        ctx.check([&] { return refines(p(point), enclosure); }, "point inclusion in certified range");
    }
    ctx.check([&] { return same(B::constant(4u, X(-2.0_x, 3.0_x, precision)).range(), X(-2.0_x, 3.0_x, precision)); }, "constant range at positive degree");
    ctx.check([&] { return same(B(0u, precision).range(), X(0u, precision)); }, "zero range");
    B interior(2u, precision);
    interior.set_coefficient(0u, one);
    interior.set_coefficient(1u, -one);
    interior.set_coefficient(2u, one);
    ctx.check([&] { return same(interior.range(), X(-1.0_x, 1.0_x, precision)); }, "hull is conservative, not exact extrema");
    ctx.check([&] { return same(interior(half), X(0u, precision)); }, "interior minimum");
}

/** @brief Exercise degree elevation and both native subdivision pullbacks. */
template<class X>
void test_elevation_subdivision(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B coordinate = B::coordinate(precision);
    const B elevated = coordinate.elevate_degree(2u);
    ctx.check([&] { return elevated.degree() == 2u && elevated.number_of_terms() == 3u; }, "elevated representation degree");
    ctx.check([&] { return same(elevated[0u], zero_value) && same(elevated[1u], half) && same(elevated[2u], one); }, "analytic elevated coordinate coefficients");
    ctx.check([&] { return same(elevated(quarter), quarter); }, "elevated evaluation");
    ctx.check([&] { return coordinate.degree() == 1u && coordinate.number_of_terms() == 2u; }, "elevation leaves source unchanged");
    ctx.check([&] { return same(coordinate.elevate_degree(1u)[1u], one); }, "identity elevation");
    const B elevated_constant = B::constant(0u, one).elevate_degree(2u);
    ctx.check([&] { return same(elevated_constant[0u], one) && same(elevated_constant[1u], one) && same(elevated_constant[2u], one); }, "constant elevation");
    const B elevated_zero = B(0u, precision).elevate_degree(2u);
    ctx.check([&] { return elevated_zero.degree() == 2u && same(elevated_zero(half), zero_value); }, "zero elevation");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.elevate_degree(1u));

    B p(2u, precision);
    p.set_coefficient(0u, one);
    p.set_coefficient(1u, -one);
    p.set_coefficient(2u, one);
    const auto [left, right] = p.subdivide(half);
    ctx.check([&] { return left.degree() == 2u && right.degree() == 2u; }, "child representation degree");
    ctx.check([&] { return same(left[0u], one) && same(left[1u], zero_value) && same(left[2u], zero_value); }, "analytic left coefficients");
    ctx.check([&] { return same(right[0u], zero_value) && same(right[1u], zero_value) && same(right[2u], one); }, "analytic right coefficients");
    for (const X& point : {zero_value, quarter, half, one}) {
        ctx.check([&] { return same(left(point), p(half * point)); }, "left pullback");
        ctx.check([&] { return same(right(point), p(half + half * point)); }, "right pullback");
    }
    const auto [left_zero, right_zero] = p.subdivide(zero_value);
    const auto [left_one, right_one] = p.subdivide(one);
    for (SizeType i = 0u; i <= 2u; ++i) {
        ctx.check([&] { return same(left_zero[i], one) && same(right_zero[i], p[i]); }, "split at zero");
        ctx.check([&] { return same(left_one[i], p[i]) && same(right_one[i], one); }, "split at one");
    }
    const auto [constant_left, constant_right] = B::constant(0u, half).subdivide(quarter);
    ctx.check([&] { return constant_left.degree() == 0u && constant_right.degree() == 0u
                          && same(constant_left[0u], half) && same(constant_right[0u], half); }, "degree zero split");
    ctx.check([&] { return same(p[1u], -one) && left.precision() == precision && right.precision() == precision; }, "source and precision");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(-quarter));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(one + quarter));
}

/** @brief Verify outward elevation and native subdivision certificates. */
template<class X>
void test_validated_elevation_subdivision(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X zero_value(0u, precision);
    const B elevated = B::coordinate(precision).elevate_degree(3u);
    const X third(Rational(1, 3), precision);
    const X two_thirds(Rational(2, 3), precision);
    ctx.check([&] { return refines(third, elevated[1u]) && refines(two_thirds, elevated[2u]); }, "non-dyadic elevation encloses exact coefficients");
    for (const X& point : {zero_value, half, one}) {
        ctx.check([&] { return refines(point, elevated(point)); }, "non-dyadic elevated coordinate");
    }
    B p(2u, precision);
    p.set_coefficient(0u, one);
    p.set_coefficient(1u, -one);
    p.set_coefficient(2u, one);
    const auto [left, right] = p.subdivide(half);
    const X child_range(0.0_x, 1.0_x, precision);
    ctx.check([&] { return same(left.range(), child_range) && same(right.range(), child_range); }, "subdivision sharpens original hull");
    const X uncertain_split(0.25_x, 0.75_x, precision);
    const auto [uncertain_left, uncertain_right] = p.subdivide(uncertain_split);
    for (const X& split_point : {X(0.25_x, precision), half, X(0.75_x, precision)}) {
        const auto [exact_left, exact_right] = p.subdivide(split_point);
        for (SizeType i = 0u; i <= 2u; ++i) {
            ctx.check([&] { return refines(exact_left[i], uncertain_left[i]) && refines(exact_right[i], uncertain_right[i]); }, "interval split coefficient inclusion");
        }
    }
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(X(-0.25_x, 0.5_x, precision)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(X(0.5_x, 1.25_x, precision)));
    B uncertain(1u, precision);
    uncertain.set_coefficient(0u, X(-1.0_x, 1.0_x, precision));
    uncertain.set_coefficient(1u, X(2.0_x, 4.0_x, precision));
    const B higher = uncertain.elevate_degree(2u);
    const X expected_middle(0.5_x, 2.5_x, precision);
    ctx.check([&] { return same(higher[1u], expected_middle); }, "uncertain coefficient elevation");
    const auto [uncertain_l, uncertain_r] = uncertain.subdivide(half);
    ctx.check([&] { return same(uncertain_l[1u], expected_middle) && same(uncertain_r[0u], expected_middle); }, "uncertain child boundary");
}

/** @brief Exercise native additive and scalar arithmetic without basis conversion. */
template<class X>
void test_arithmetic(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(precision);
    const B q = B::basis(2u, 2u, precision);
    const B sum = x + q;
    const B difference = x - q;
    ctx.check([&] { return sum.degree() == 2u && difference.degree() == 2u; }, "common representation degree");
    ctx.check([&] { return same(sum[0u], zero_value) && same(sum[1u], half) && same(sum[2u], two_value); }, "analytic sum coefficients");
    ctx.check([&] { return same(difference[0u], zero_value) && same(difference[1u], half) && same(difference[2u], zero_value); }, "analytic difference coefficients");
    ctx.check([&] { return same(sum(half), X(0.75_x, precision)) && same(difference(half), quarter); }, "mixed-degree arithmetic");
    ctx.check([&] { return same((q + x)(half), sum(half)) && same((q - x)(half), -quarter); }, "reversed mixed degrees");
    ctx.check([&] { return same((x + B::constant(0u, two_value))(half), X(2.5_x, precision)); }, "degree-zero constant addition");
    ctx.check([&] { return same((x + one)(half), X(1.5_x, precision)) && same((one + x)(half), X(1.5_x, precision)); }, "both scalar additions");
    ctx.check([&] { return same((x - one)(half), -half) && same((one - x)(half), half); }, "both scalar subtractions");
    ctx.check([&] { return same((x * two_value)(half), one) && same((two_value * x)(half), one); }, "both scalar products");
    ctx.check([&] { return same((x / two_value)(half), quarter) && same((x / (-two_value))(half), -quarter); }, "scalar division");
    ctx.check([&] { return same((+x)(half), half) && same((-x)(half), -half); }, "unary signs");
    ctx.check([&] { return same(pos(x)(half), half) && same(neg(x)(half), -half) && same(hlf(x)(half), quarter); }, "named signs and halving");
    ctx.check([&] { return nul(q).degree() == 2u && same(nul(q)(half), zero_value); }, "compatible zero");
    ctx.check([&] { return (q - q).degree() == 2u && same((q - q)(half), zero_value); }, "cancellation preserves degree");
    ctx.check([&] { return (q * zero_value).degree() == 2u && same((q * zero_value)(half), zero_value); }, "zero scaling preserves degree");
    B changed = x;
    changed += q;
    ctx.check([&] { return changed.degree() == 2u && same(changed(half), sum(half)); }, "in-place degree elevation");
    changed -= q;
    changed += changed;
    changed -= one;
    changed += half;
    changed *= two_value;
    changed /= two_value;
    ctx.check([&] { return changed.degree() == 2u && same(changed(half), half); }, "in-place arithmetic and alias safety");
    ctx.check([&] { return x.degree() == 1u && same(x(half), half) && same(q(half), quarter); }, "source independence");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed /= zero_value);
    ctx.check([&] { return same(changed(half), half); }, "failed division leaves source unchanged");
}

/** @brief Check analytic interval coefficient arithmetic and rejection of zero-containing divisors. */
template<class X>
void test_validated_arithmetic(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X half(0.5_x, precision);
    B p(1u, precision);
    p.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    p.set_coefficient(1u, X(3.0_x, 4.0_x, precision));
    const B q = B::basis(2u, 2u, precision);
    const B sum = p + q;
    ctx.check([&] { return same(sum[0u], X(1.0_x, 2.0_x, precision)) && same(sum[1u], X(2.0_x, 3.0_x, precision)) && same(sum[2u], X(4.0_x, 5.0_x, precision)); }, "interval sum coefficients");
    ctx.check([&] { return same(sum(half), X(2.25_x, 3.25_x, precision)); }, "analytic interval sum value");
    ctx.check([&] { return same((p - q)(half), X(1.75_x, 2.75_x, precision)); }, "analytic interval difference");
    ctx.check([&] { return same((p * X(-2.0_x, -1.0_x, precision))[0u], X(-4.0_x, -1.0_x, precision)); }, "negative interval scalar product");
    ctx.check([&] { return same((p / X(1.0_x, 2.0_x, precision))[1u], X(1.5_x, 4.0_x, precision)); }, "positive interval divisor");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p / X(-1.0_x, 1.0_x, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p / X(0.0_x, 1.0_x, precision));
}

/** @brief Verify mixed multiple precisions use the minimum precision, including in-place operations. */
template<class X>
void test_mixed_precision_arithmetic(Testing::Context& ctx) {
    using B = UnivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B q = B::basis(2u, 2u, low);
    B p = B::coordinate(high);
    const X half(0.5_x, low);
    const B sum = p + q;
    ctx.check([&] { return sum.precision() == low && same(sum(half), X(0.75_x, low)); }, "mixed polynomial precision");
    ctx.check([&] { return (p * half).precision() == low && same((p * half)(half), X(0.25_x, low)); }, "mixed scalar precision");
    p += q;
    ctx.check([&] { return p.precision() == low && p.degree() == 2u && same(p(half), X(0.75_x, low)); }, "in-place minimum precision");
}

} // namespace

int main(int argc, char** argv) {
    Testing::Suite suite("bernstein_polynomial");
    suite.add("native approximate DP", [](Testing::Context& ctx) {
        test_native<FloatDPApproximation>(ctx, dp);
    });
    suite.add("native approximate MP128", [](Testing::Context& ctx) {
        test_native<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("native validated DP", [](Testing::Context& ctx) {
        test_native<FloatDPBounds>(ctx, dp);
        test_validated<FloatDPBounds>(ctx, dp);
    });
    suite.add("native validated MP128", [](Testing::Context& ctx) {
        test_native<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("elevation and subdivision approximate DP", [](Testing::Context& ctx) {
        test_elevation_subdivision<FloatDPApproximation>(ctx, dp);
    });
    suite.add("elevation and subdivision approximate MP128", [](Testing::Context& ctx) {
        test_elevation_subdivision<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("elevation and subdivision validated DP", [](Testing::Context& ctx) {
        test_elevation_subdivision<FloatDPBounds>(ctx, dp);
        test_validated_elevation_subdivision<FloatDPBounds>(ctx, dp);
    });
    suite.add("elevation and subdivision validated MP128", [](Testing::Context& ctx) {
        test_elevation_subdivision<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_elevation_subdivision<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("additive and scalar arithmetic approximate DP", [](Testing::Context& ctx) {
        test_arithmetic<FloatDPApproximation>(ctx, dp);
    });
    suite.add("additive and scalar arithmetic approximate MP128", [](Testing::Context& ctx) {
        test_arithmetic<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_mixed_precision_arithmetic<FloatMPApproximation>(ctx);
    });
    suite.add("additive and scalar arithmetic validated DP", [](Testing::Context& ctx) {
        test_arithmetic<FloatDPBounds>(ctx, dp);
        test_validated_arithmetic<FloatDPBounds>(ctx, dp);
    });
    suite.add("additive and scalar arithmetic validated MP128", [](Testing::Context& ctx) {
        test_arithmetic<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_arithmetic<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_mixed_precision_arithmetic<FloatMPBounds>(ctx);
    });
    return Testing::run_suite(suite, argc, argv);
}
