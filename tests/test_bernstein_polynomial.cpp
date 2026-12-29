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
#include <cmath>
#include <limits>

#include "algebra/bernstein_polynomial.hpp"
#include "algebra/evaluate.tpl.hpp"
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
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.degree(1u));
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
    for (const X& point: {X(0u, precision), X(0.25_x, precision), half, X(0.75_x, precision), one}) {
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
    using Raw = typename X::RawType;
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
    for (const X& point: {zero_value, quarter, half, one}) {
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
    ctx.check([&] { return constant_left.degree() == 0u && constant_right.degree() == 0u && same(constant_left[0u], half) && same(constant_right[0u], half); }, "degree zero split");
    ctx.check([&] { return same(p[1u], -one) && left.precision() == precision && right.precision() == precision; }, "source and precision");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(-quarter));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(one + quarter));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(X(Raw::nan(precision))));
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
    for (const X& point: {zero_value, half, one}) {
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
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(X(1, 0, precision)));
    const auto [uncertain_left, uncertain_right] = p.subdivide(uncertain_split);
    for (const X& split_point: {X(0.25_x, precision), half, X(0.75_x, precision)}) {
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

/** @brief Verify native products, powers, and exact rational weights beyond machine integers. */
template<class X>
void test_products(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(precision);
    const B square = x * x;
    ctx.check([&] { return square.degree() == 2u && square.number_of_terms() == 3u; }, "product degree");
    ctx.check([&] { return same(square[0u], zero_value) && same(square[1u], zero_value) && same(square[2u], one); }, "coordinate square coefficients");
    ctx.check([&] { return same(square(half), quarter) && same(sqr(x)(half), quarter); }, "coordinate square value");
    const B complement = one - x;
    const B mixed = x * complement;
    ctx.check([&] { return same(mixed[0u], zero_value) && same(mixed[1u], half) && same(mixed[2u], zero_value); }, "mixed basis weight");
    ctx.check([&] { return same(mixed(half), quarter) && same((complement * x)(half), quarter); }, "both product orders");
    const B zero = B(3u, precision) * x;
    ctx.check([&] { return zero.degree() == 4u && same(zero(half), zero_value); }, "zero product preserves degree sum");
    const B c = B::constant(0u, X(2u, precision));
    ctx.check([&] { return (c * x).degree() == 1u && same((c * x)(half), one) && same((x * c)(half), one); }, "constant degree zero product");
    ctx.check([&] { return (c * c).degree() == 0u && same((c * c)[0u], X(4u, precision)); }, "constant product");
    ctx.check([&] { return pow(x, 0u).degree() == 0u && same(pow(x, 0u)(half), one); }, "power zero");
    ctx.check([&] { return pow(zero, 0u).degree() == 0u && same(pow(zero, 0u)(half), one); }, "zero to power zero algebraic identity");
    ctx.check([&] { return pow(x, 1u).degree() == 1u && same(pow(x, 1u)(half), half); }, "power one");
    const B fifth = pow(x, 5u);
    ctx.check([&] { return fifth.degree() == 5u && same(fifth(half), X(0.03125_x, precision)); }, "odd power");
    ctx.check([&] { return pow(x, 4u).degree() == 4u && same(pow(x, 4u)(half), X(0.0625_x, precision)); }, "even power");
    ctx.check([&] { return same(pow(c, 5u)[0u], X(32u, precision)); }, "constant power");
    B changed = complement;
    changed *= changed;
    ctx.check([&] { return changed.degree() == 2u && same(changed(half), quarter) && same(complement(half), half); }, "self-alias product");
    const B high = B::basis(40u, 20u, precision);
    const B high_product = high * high;
    // C(40,20)^2 / C(80,40), reduced exactly; denominator binomial exceeds 64 bits.
    const X expected(Rational(Integer("76638160473191460"), Integer("433601713048867373")), precision);
    ctx.check([&] { return high_product.degree() == 80u && same(high_product[40u], expected); }, "arbitrary precision binomial weight");
    ctx.check([&] { return same(high_product[39u], zero_value) && same(high_product[41u], zero_value); }, "basis product support");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, pow(square, std::numeric_limits<Nat>::max()));
}

/** @brief Verify non-dyadic and uncertain products against analytic coefficient enclosures. */
template<class X>
void test_validated_products(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const B x = B::coordinate(precision);
    const B p = x * B::basis(2u, 0u, precision);
    ctx.check([&] { return p.degree() == 3u && refines(X(Rational(1, 3), precision), p[1u]); }, "one-third weight is outward");
    ctx.check([&] { return refines(X(0.125_x, precision), p(half)); }, "non-dyadic coefficient product evaluation");
    B uncertain(1u, precision);
    uncertain.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    uncertain.set_coefficient(1u, X(3.0_x, 4.0_x, precision));
    const B product = uncertain * (one - x);
    ctx.check([&] { return same(product[0u], X(1.0_x, 2.0_x, precision)) && same(product[1u], X(1.5_x, 2.0_x, precision)) && same(product[2u], X(0u, precision)); }, "uncertain product coefficients");
    ctx.check([&] { return same(product(half), X(1.0_x, 1.5_x, precision)); }, "uncertain product value");
}

/** @brief Verify product uses minimum precision and preserves source operands. */
template<class X>
void test_mixed_precision_products(Testing::Context& ctx) {
    using B = UnivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B x = B::coordinate(high);
    const B y = B::coordinate(low);
    const X half(0.5_x, low);
    const B product = x * y;
    ctx.check([&] { return product.precision() == low && same(product(half), X(0.25_x, low)); }, "mixed precision product");
    B changed = x;
    changed *= y;
    ctx.check([&] { return changed.precision() == low && changed.degree() == 2u && x.precision() == high; }, "mixed precision in-place product");
}

/** @brief Check native calculus, representation degrees and the integration anchor. */
template<class X>
void test_calculus(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X two_value(2u, precision);
    const B x = B::coordinate(precision);
    const B square = x * x;
    const B slope = derivative(square);
    ctx.check([&] { return slope.degree() == 1u && same(slope[0u], zero_value) && same(slope[1u], two_value); }, "square derivative coefficients");
    ctx.check([&] { return same(slope(half), one); }, "square derivative evaluation");
    const B integral = antiderivative(x);
    ctx.check([&] { return integral.degree() == 2u && same(integral[0u], zero_value) && same(integral[1u], zero_value) && same(integral[2u], half); }, "coordinate integral coefficients");
    ctx.check([&] { return same(integral(half), X(0.125_x, precision)) && same(integral(zero_value), zero_value); }, "integral value and anchor");
    const B recovered = derivative(integral);
    ctx.check([&] { return recovered.degree() == 1u && same(recovered[0u], x[0u]) && same(recovered[1u], x[1u]); }, "derivative of integral");
    B p(3u, precision);
    p.set_coefficient(0u, one);
    p.set_coefficient(1u, X(2u, precision));
    p.set_coefficient(2u, X(3u, precision));
    p.set_coefficient(3u, X(4u, precision));
    const B q = antiderivative(derivative(p));
    ctx.check([&] { return q.degree() == 3u && same(q[0u], zero_value) && same(q[1u], one) && same(q[2u], two_value) && same(q[3u], X(3u, precision)); }, "integral of derivative subtracts endpoint");
    const B constant = B::constant(0u, two_value);
    ctx.check([&] { return derivative(constant).degree() == 0u && same(derivative(constant)[0u], zero_value); }, "degree-zero derivative");
    ctx.check([&] { return antiderivative(constant).degree() == 1u && same(antiderivative(constant)[1u], two_value); }, "degree-zero integral");
    const B elevated_constant = B::constant(3u, one);
    ctx.check([&] { return derivative(elevated_constant).degree() == 2u && same(derivative(elevated_constant)(half), zero_value); }, "elevated constant derivative degree");
    const B zero = B(2u, precision);
    ctx.check([&] { return antiderivative(zero).degree() == 3u && same(antiderivative(zero)(half), zero_value); }, "zero integral degree");
    B changed = square;
    ctx.check([&] { return &changed.differentiate() == &changed && changed.degree() == 1u && same(changed[1u], two_value); }, "in-place derivative");
    ctx.check([&] { return &changed.antidifferentiate() == &changed && changed.degree() == 2u && same(changed[2u], one); }, "in-place integral");
    ctx.check([&] { return changed.precision() == precision && square.degree() == 2u && same(square[2u], one); }, "precision and source independence");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed.differentiate(1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed.antidifferentiate(1u));
    ctx.check([&] { return changed.degree() == 2u && same(changed[2u], one); }, "invalid coordinate leaves source unchanged");
}

/** @brief Check analytic interval coefficients and outward non-dyadic integration. */
template<class X>
void test_validated_calculus(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    B p(2u, precision);
    p.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    p.set_coefficient(1u, X(3.0_x, 4.0_x, precision));
    p.set_coefficient(2u, X(-1.0_x, 0.0_x, precision));
    const B slope = derivative(p);
    ctx.check([&] { return same(slope[0u], X(2.0_x, 6.0_x, precision)) && same(slope[1u], X(-10.0_x, -6.0_x, precision)); }, "uncertain derivative coefficients");
    const B integral = antiderivative(p);
    const X first_lower(Rational(1, 3), precision);
    const X first_upper(Rational(2, 3), precision);
    const X last_lower(Rational(1, 1), precision);
    const X last_upper(Rational(2, 1), precision);
    ctx.check([&] { return same(integral[0u], X(0u, precision)) && refines(X(first_lower.lower_raw(), first_upper.upper_raw()), integral[1u]); }, "uncertain integral first coefficient");
    ctx.check([&] { return refines(X(last_lower.lower_raw(), last_upper.upper_raw()), integral[3u]); }, "uncertain integral endpoint");
    const B recovered = derivative(integral);
    for (SizeType i = 0u; i < p.number_of_terms(); ++i) {
        ctx.check([&] { return refines(p[i], recovered[i]); }, "derivative of uncertain integral encloses original coefficient");
    }
    const B x2 = B::basis(2u, 2u, precision);
    const B primitive = antiderivative(x2);
    ctx.check([&] { return refines(first_lower, primitive[3u]); }, "outward one-third coefficient");
    ctx.check([&] { return refines(X(Rational(1, 24), precision), primitive(X(0.5_x, precision))); }, "outward one-twenty-fourth value");
}

/** @brief Check both native conversions from public headers and analytic references. */
template<class X>
void test_basis_conversion(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    using P = UnivariatePolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X two_value(2u, precision);
    Expansion<UniIndex, X> terms(SizeOne(), precision);
    terms.set(UniIndex(0u), one);
    terms.set(UniIndex(1u), -two_value);
    terms.set(UniIndex(2u), two_value);
    const P p(terms);
    const B b = B::from_monomial(p);
    ctx.check([&] { return b.degree() == 2u && b.number_of_terms() == 3u && b.precision() == precision; }, "conversion degree and precision");
    ctx.check([&] { return same(b[0u], one) && same(b[1u], zero_value) && same(b[2u], one); }, "analytic Bernstein coefficients");
    ctx.check([&] { return same(b(half), half) && same(b(half), P::_evaluate(p, half)); }, "same coordinate evaluation");
    const P recovered = b.to_monomial();
    ctx.check([&] { return same(recovered[UniIndex(0u)], one) && same(recovered[UniIndex(1u)], -two_value) && same(recovered[UniIndex(2u)], two_value); }, "round-trip monomial coefficients");
    ctx.check([&] { return same(P::_evaluate(recovered, half), half); }, "descending monomial evaluation");
    const P native = B::basis(3u, 1u, precision).to_monomial();
    ctx.check([&] { return same(native[UniIndex(0u)], zero_value) && same(native[UniIndex(1u)], X(3u, precision)) && same(native[UniIndex(2u)], X(-6, precision)) && same(native[UniIndex(3u)], X(3u, precision)); }, "independent native basis expansion");
    ctx.check([&] { return same(P::_evaluate(native, half), X(0.375_x, precision)); }, "native basis evaluation");
    const P empty(SizeOne(), zero_value);
    const B empty_converted = B::from_monomial(empty);
    ctx.check([&] { return empty_converted.degree() == 0u && same(empty_converted[0u], zero_value); }, "empty expansion becomes dense zero");
    ctx.check([&] { return B::from_monomial(empty, 4u).degree() == 4u && same(B::from_monomial(empty, 4u)[4u], zero_value); }, "explicit degree for empty source");
    ctx.check([&] { return B(4u, precision).to_monomial().number_of_terms() == 0u; }, "dense zero becomes empty expansion");
    const P constant = B::constant(4u, two_value).to_monomial();
    ctx.check([&] { return constant.number_of_terms() == 1u && same(constant[UniIndex(0u)], two_value); }, "exact cancellation of elevated constant");
    const P linear = B::coordinate(precision).to_monomial();
    const B raised = B::from_monomial(linear, 4u);
    ctx.check([&] { return raised.degree() == 4u && same(raised[1u], X(0.25_x, precision)) && same(raised[3u], X(0.75_x, precision)); }, "explicit target degree");
    P square(SizeOne(), zero_value);
    square.expansion().append(UniIndex(2u), one);
    square.expansion().append(UniIndex(1u), zero_value);
    const B square_basis = B::from_monomial(square);
    ctx.check([&] { return square.number_of_terms() == 2u && square_basis.degree() == 2u && same(square_basis[1u], zero_value) && same(square_basis[2u], one) && same(square_basis(half), X(0.25_x, precision)); }, "explicit zero monomial preserves the square");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::from_monomial(p, 1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::from_monomial(empty, std::numeric_limits<SizeType>::max()));
    ctx.check([&] { return same(p[UniIndex(2u)], two_value) && same(b[2u], one); }, "conversion preserves sources");
    // C(80,40) exceeds 64-bit integer capacity. Use an independent exact reference.
    const Integer binomial("107507208733336176461620");
    const P high_power = B::basis(40u, 40u, precision).to_monomial();
    const B high = B::from_monomial(high_power, 80u);
    ctx.check([&] { return high.degree() == 80u && same(high[39u], zero_value) && same(high[40u], X(Rational(Integer(1), binomial), precision)) && same(high[80u], one); }, "arbitrary precision conversion denominator");
    const P high_native = B::basis(80u, 40u, precision).to_monomial();
    ctx.check([&] { return same(high_native[UniIndex(40u)], X(Rational(binomial, Integer(1)), precision)); }, "arbitrary precision conversion numerator");
}

/** @brief Check non-dyadic and uncertain conversions against independent interval coefficients. */
template<class X>
void test_validated_basis_conversion(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    using P = UnivariatePolynomial<X>;
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X zero_value(0u, precision);
    const P linear = B::coordinate(precision).to_monomial();
    const B raised = B::from_monomial(linear, 3u);
    ctx.check([&] { return refines(X(Rational(1, 3), precision), raised[1u]) && refines(X(Rational(2, 3), precision), raised[2u]); }, "outward rational weights");
    Expansion<UniIndex, X> terms(SizeOne(), precision);
    terms.set(UniIndex(0u), X(1.0_x, 2.0_x, precision));
    terms.set(UniIndex(1u), X(-2.0_x, -1.0_x, precision));
    terms.set(UniIndex(2u), X(2.0_x, 3.0_x, precision));
    const P p(terms);
    const B converted = B::from_monomial(p);
    ctx.check([&] { return same(converted[0u], X(1.0_x, 2.0_x, precision)) && same(converted[1u], X(0.0_x, 1.5_x, precision)) && same(converted[2u], X(1.0_x, 4.0_x, precision)); }, "uncertain Bernstein coefficients");
    const P reconstructed = converted.to_monomial();
    for (SizeType k = 0u; k <= 2u; ++k) {
        const UniIndex index(static_cast<DegreeType>(k));
        ctx.check([&] { return refines(p[index], reconstructed[index]); }, "round trip encloses original coefficient");
    }
    B native(2u, precision);
    native.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    native.set_coefficient(1u, X(3.0_x, 4.0_x, precision));
    native.set_coefficient(2u, X(-1.0_x, 0.0_x, precision));
    const P monomial = native.to_monomial();
    ctx.check([&] { return same(monomial[UniIndex(0u)], X(1.0_x, 2.0_x, precision)) && same(monomial[UniIndex(1u)], X(2.0_x, 6.0_x, precision)) && same(monomial[UniIndex(2u)], X(-8.0_x, -4.0_x, precision)); }, "uncertain monomial coefficients");
    for (const X& point: {zero_value, half, one}) {
        ctx.check([&] { return refines(native(point), P::_evaluate(monomial, point)); }, "native point enclosure in converted polynomial");
    }
}

/** @brief Check polynomial composition and affine pullbacks in the native basis. */
template<class X>
void test_composition_restriction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(precision);
    const B square = x * x;
    const B fourth = compose(square, square);
    ctx.check([&] { return fourth.degree() == 4u && same(fourth[4u], one) && same(fourth(half), X(0.0625_x, precision)); }, "quadratic outer and inner");
    for (SizeType i = 0u; i < 4u; ++i) {
        ctx.check([&] { return same(fourth[i], zero_value); }, "fourth power support");
    }
    const B outer = B::constant(2u, one) + square;
    const B restricted = affine_restrict(outer, quarter, half);
    ctx.check([&] { return restricted.degree() == 2u && same(restricted[0u], X(1.0625_x, precision)) && same(restricted[1u], X(1.1875_x, precision)) && same(restricted[2u], X(1.5625_x, precision)); }, "analytic affine coefficients");
    for (const X& point: {zero_value, quarter, half, one}) {
        ctx.check([&] { return same(restricted(point), outer(quarter + half * point)); }, "affine evaluation");
        ctx.check([&] { return same(outer.affine_restrict(one, -one)(point), outer(one - point)); }, "reversed interval");
        ctx.check([&] { return same(outer.affine_restrict(zero_value, one)(point), outer(point)); }, "identity pullback");
        ctx.check([&] { return same(outer.affine_restrict(quarter, zero_value)(point), outer(quarter)); }, "collapsed interval");
        ctx.check([&] { return same(outer.affine_restrict(one, one)(point), outer(one + point)); }, "polynomial extension outside unit interval");
    }
    ctx.check([&] { return outer.affine_restrict(quarter, zero_value).degree() == 2u; }, "collapsed pullback retains representation degree");
    const auto children = square.subdivide(half);
    const B left = square.affine_restrict(zero_value, half);
    const B right = square.affine_restrict(half, half);
    for (SizeType i = 0u; i <= 2u; ++i) {
        ctx.check([&] { return same(left[i], children.first[i]) && same(right[i], children.second[i]); }, "subdivision coefficient equivalence");
    }
    const B scalar_inner = B::constant(0u, half);
    const B scalar_result = outer.compose(scalar_inner);
    ctx.check([&] { return scalar_result.degree() == 0u && same(scalar_result[0u], X(1.25_x, precision)); }, "degree-zero inner");
    const B scalar_outer = B::constant(0u, quarter);
    ctx.check([&] { return scalar_outer.compose(square).degree() == 0u && same(scalar_outer.compose(square)[0u], quarter); }, "degree-zero outer");
    const B dense_zero = B(2u, precision).compose(square);
    ctx.check([&] { return dense_zero.degree() == 4u && same(dense_zero(half), zero_value); }, "dense zero composition degree");
    ctx.check([&] { return restricted.precision() == precision && same(outer[0u], one) && same(square[2u], one); }, "precision and source independence");
    // Exercise overflow without allocating polynomials of maximum possible degree.
    if constexpr (std::numeric_limits<DegreeType>::digits <= 16) {
        const SizeType limit = std::numeric_limits<DegreeType>::max();
        const B high(limit, precision);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, high.compose(square));
    }
}

/** @brief Check uncertain composition and affine maps against analytic enclosures. */
template<class X>
void test_validated_composition_restriction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    B outer(1u, precision);
    outer.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    outer.set_coefficient(1u, X(3.0_x, 4.0_x, precision));
    const B restricted = outer.affine_restrict(quarter, quarter);
    ctx.check([&] { return same(restricted[0u], X(1.5_x, 2.5_x, precision)) && same(restricted[1u], X(2.0_x, 3.0_x, precision)); }, "uncertain outer affine coefficients");
    B inner(1u, precision);
    inner.set_coefficient(0u, X(0.25_x, 0.5_x, precision));
    inner.set_coefficient(1u, X(0.5_x, 0.75_x, precision));
    const B identity = B::coordinate(precision);
    const B preserved = identity.compose(inner);
    ctx.check([&] { return same(preserved[0u], inner[0u]) && same(preserved[1u], inner[1u]); }, "uncertain inner identity");
    const B composed = outer.compose(inner);
    ctx.check([&] { return refines(X(1.5_x, 3.0_x, precision), composed[0u]) && refines(X(2.0_x, 3.5_x, precision), composed[1u]); }, "independent analytic uncertain endpoint enclosures");
    const B uncertain_map = identity.affine_restrict(X(0.0_x, 0.25_x, precision), half);
    ctx.check([&] { return same(uncertain_map[0u], X(0.0_x, 0.25_x, precision)) && same(uncertain_map[1u], X(0.5_x, 0.75_x, precision)); }, "uncertain affine map coefficients");
    const B nonlinear = (one - identity) * identity;
    const B quadratic = identity * identity;
    const B nonlinear_composed = nonlinear.compose(quadratic);
    ctx.check([&] { return nonlinear_composed.degree() == 4u && refines(X(Rational(1, 6), precision), nonlinear_composed[2u]) && same(nonlinear_composed[3u], X(0.5_x, precision)); }, "non-dyadic native composition weights");
    for (const X& point: {zero_value, quarter, half, one}) {
        ctx.check([&] { return refines(nonlinear(quadratic(point)), nonlinear_composed(point)); }, "point evaluation inclusion for dyadic arguments");
    }
}

/** @brief Verify working precision in both composition paths. */
template<class X>
void test_mixed_precision_composition_restriction(Testing::Context& ctx) {
    using B = UnivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B outer = B::coordinate(high) * B::coordinate(high);
    const B inner = B::coordinate(low);
    const X half(0.5_x, low);
    const B result = outer.compose(inner);
    ctx.check([&] { return result.precision() == low && same(result(half), X(0.25_x, low)); }, "mixed precision composition");
    const B restricted = outer.affine_restrict(X(0u, high), half);
    ctx.check([&] { return restricted.precision() == low && same(restricted(half), X(0.0625_x, low)) && outer.precision() == high; }, "mixed precision affine pullback");
    const B high_power = B::basis(8u, 8u, high);
    const B interior = high_power.affine_restrict(X(0.25_x, high), half);
    const X expected(0.00390625_x, low); // (1/2)^8
    ctx.check([&] { return interior.precision() == low && high_power.precision() == high; }, "mixed precision two-cut restriction");
    const X actual = interior(half);
    if constexpr (Same<X, FloatBounds<PrecisionType<X>>>) {
        ctx.check([&] { return refines(expected, actual) && actual.error().raw() <= 0x1p-34_x; }, "mixed precision analytic value enclosure");
    } else {
        ctx.check([&] { return std::abs((actual - expected).get_d()) <= 0x1p-34; }, "mixed precision analytic value accuracy");
    }
}

/** @brief Embed a certified uniform residual in the original coefficient family. */
template<class X>
X bernstein_test_remainder(const MagType<X>& error_bound) {
    if constexpr (Same<X, FloatUpperInterval<PrecisionType<X>>>) {
        return X(-error_bound.raw(), error_bound.raw(), error_bound.raw().precision());
    } else {
        return X(-error_bound.raw(), error_bound.raw());
    }
}

/** @brief Read the outward upper endpoint of a validated reference. */
template<class X>
auto bernstein_test_upper(const X& value) {
    if constexpr (Same<X, FloatUpperInterval<PrecisionType<X>>>) {
        return value.upper_bound().raw();
    } else {
        return value.upper_raw();
    }
}

/** @brief Check degree reduction candidates and analytic residual magnitudes. */
template<class X>
void test_degree_reduction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X two_value(2u, precision);
    const B x = B::coordinate(precision);
    const B elevated = x.elevate_degree(2u);
    const auto identity = elevated.reduce_degree(2u);
    ctx.check([&] { return identity.first.degree() == 2u && same(identity.first[1u], half) && same(identity.second, mag(zero_value)); }, "same degree unchanged");
    const auto linear = elevated.reduce_degree(1u);
    ctx.check([&] { return linear.first.degree() == 1u && same(linear.first[0u], zero_value) && same(linear.first[1u], one) && same(linear.second, mag(zero_value)); }, "exact inverse elevation");
    const auto scalar = x.reduce_degree(0u);
    ctx.check([&] { return scalar.first.degree() == 0u && same(scalar.first[0u], half) && same(scalar.second, mag(half)); }, "linear to constant residual");
    const B bump = B::basis(2u, 1u, precision);
    const auto reduced_bump = bump.reduce_degree(1u);
    ctx.check([&] { return same(reduced_bump.first[0u], zero_value) && same(reduced_bump.first[1u], zero_value) && same(reduced_bump.second, mag(one)); }, "convex-hull bound on nonzero residual");
    ctx.check([&] { return same(bump.sup_norm(), mag(one)) && same(sup_norm(-bump * two_value), mag(two_value)); }, "maximum magnitude not coefficient sum");
    B elevated_quadratic(4u, precision);
    elevated_quadratic.set_coefficient(2u, one);
    elevated_quadratic.set_coefficient(3u, X(3u, precision));
    elevated_quadratic.set_coefficient(4u, X(6u, precision));
    const auto quadratic = elevated_quadratic.reduce_degree(2u);
    ctx.check([&] { return quadratic.first.degree() == 2u && same(quadratic.first[0u], zero_value) && same(quadratic.first[1u], zero_value) && same(quadratic.first[2u], X(6u, precision)); }, "two inverse elevation steps");
    ctx.check([&] { return same(quadratic.first(half), X(1.5_x, precision)) && quadratic.first.precision() == precision && elevated_quadratic.degree() == 4u && same(elevated_quadratic[3u], X(3u, precision)); }, "precision and source independence");
    B odd(5u, precision);
    for (SizeType i = 0u; i < odd.number_of_terms(); ++i) {
        odd.set_coefficient(i, X(static_cast<Nat>(i), precision));
    }
    const auto odd_reduced = odd.reduce_degree(4u);
    ctx.check([&] { return same(odd_reduced.first[1u], X(1.25_x, precision)) && same(odd_reduced.first[2u], X(2.5_x, precision)) && same(odd_reduced.first[3u], X(3.75_x, precision)); }, "two recurrences meet at middle coefficient");
    const auto zero_reduced = B(4u, precision).reduce_degree(0u);
    ctx.check([&] { return zero_reduced.first.degree() == 0u && same(zero_reduced.first[0u], zero_value) && same(zero_reduced.second, mag(zero_value)); }, "dense zero reduction");
    const auto constant_reduced = B::constant(2u, two_value).reduce_degree(0u);
    ctx.check([&] { return same(constant_reduced.first[0u], two_value) && same(constant_reduced.second, mag(zero_value)); }, "constant reduction");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.reduce_degree(3u));
}

/** @brief Verify the residual certificate for uncertain and non-dyadic coefficients. */
template<class X>
void test_validated_degree_reduction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    B uncertain(2u, precision);
    uncertain.set_coefficient(0u, X(1.0_x, 2.0_x, precision));
    uncertain.set_coefficient(1u, X(-1.0_x, 1.0_x, precision));
    uncertain.set_coefficient(2u, X(3.0_x, 4.0_x, precision));
    const auto unchanged = uncertain.reduce_degree(2u);
    ctx.check([&] { return same(unchanged.first[1u], uncertain[1u]) && same(unchanged.second, mag(zero_value)); }, "unchanged uncertain representation");
    const auto reduced = uncertain.reduce_degree(1u);
    ctx.check([&] { return same(reduced.first[0u], uncertain[0u]) && same(reduced.first[1u], uncertain[2u]) && same(reduced.second, mag(X(4u, precision))); }, "independent interval residual coefficient bound");
    ctx.check([&] { return same(sup_norm(uncertain), mag(X(4u, precision))); }, "whole interval coefficient magnitude");
    const X remainder = bernstein_test_remainder<X>(reduced.second);
    for (const X& point: {zero_value, X(0.25_x, precision), half, one}) {
        ctx.check([&] { return refines(uncertain(point), reduced.first(point) + remainder); }, "uncertain residual point inclusion");
    }
    B non_dyadic(3u, precision);
    non_dyadic.set_coefficient(1u, X(Rational(1, 3), precision));
    const auto quadratic = non_dyadic.reduce_degree(2u);
    // Exact candidate coefficients are 0, 1/4, 0; the residual is 0, 1/6, -1/6, 0.
    const X reference_error(Rational(1, 6), precision);
    ctx.check([&] { return refines(X(Rational(1, 4), precision), quadratic.first[1u]) && quadratic.second.raw() >= bernstein_test_upper(reference_error); }, "non-dyadic candidate and outward residual certificate");
}

/** @brief Check dense coefficient sweeping and the maximum discarded magnitude. */
template<class X>
void test_sweeping(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    using Raw = typename X::RawType;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const X eighth(0.125_x, precision);
    B p(4u, precision);
    p.set_coefficient(0u, eighth);
    p.set_coefficient(1u, -quarter);
    p.set_coefficient(2u, one);
    p.set_coefficient(3u, -eighth);
    const B original = p;
    const MagType<X> indeterminate_cutoff(Raw::nan(precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.sweep(indeterminate_cutoff));
    ctx.check([&] { return p.degree() == original.degree() && same(p[1u], original[1u]) && same(p[2u], original[2u]); }, "invalid cutoff preserves the scalar coefficients");
    const auto discarded = p.sweep(mag(quarter));
    ctx.check([&] { return same(discarded, mag(quarter)); }, "maximum discarded magnitude, not sum");
    ctx.check([&] { return p.degree() == 4u && p.number_of_terms() == 5u && p.precision() == precision; }, "dense degree and precision preserved");
    ctx.check([&] { return same(p[0u], zero_value) && same(p[1u], zero_value) && same(p[2u], one) && same(p[3u], zero_value) && same(p[4u], zero_value); }, "inclusive threshold and retained coefficient");
    ctx.check([&] { return same(p(half), X(0.375_x, precision)); }, "swept polynomial evaluation");
    ctx.check([&] { return same(original[0u], eighth) && same(original[1u], -quarter) && same(original[3u], -eighth); }, "independent original copy");
    ctx.check([&] { return same(p.sweep(mag(quarter)), mag(zero_value)); }, "repeated sweep discards nothing");
    ctx.check([&] { return same(p.sweep(mag(zero_value)), mag(zero_value)) && same(p[2u], one); }, "zero cutoff preserves nonzero terms");
    ctx.check([&] { return same(p.sweep(mag(one)), mag(one)) && p.degree() == 4u && same(p(half), zero_value); }, "all coefficients swept, degree retained");
    B constant = B::constant(0u, -eighth);
    ctx.check([&] { return same(constant.sweep(mag(quarter)), mag(eighth)) && constant.degree() == 0u && same(constant[0u], zero_value); }, "degree-zero constant sweep");
    B elevated = B::constant(3u, quarter);
    ctx.check([&] { return same(elevated.sweep(mag(quarter)), mag(quarter)) && elevated.degree() == 3u && same(elevated(half), zero_value); }, "elevated constant sweep");
    B zero_polynomial(2u, precision);
    ctx.check([&] { return same(zero_polynomial.sweep(mag(zero_value)), mag(zero_value)) && zero_polynomial.number_of_terms() == 3u; }, "dense zero sweep");
}

/** @brief Verify interval sweeping uses whole coefficient magnitudes and a uniform certificate. */
template<class X>
void test_validated_sweeping(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    B p(3u, precision);
    p.set_coefficient(0u, X(-0.25_x, 0.125_x, precision));
    p.set_coefficient(1u, X(-2.0_x, 2.0_x, precision));
    p.set_coefficient(2u, X(0.125_x, 0.25_x, precision));
    p.set_coefficient(3u, X(-0.125_x, 0.0_x, precision));
    const B original = p;
    const auto error = p.sweep(mag(quarter));
    ctx.check([&] { return same(error, mag(quarter)) && same(p[1u], original[1u]); }, "whole magnitude retains wide zero-centered interval");
    ctx.check([&] { return same(p[0u], zero_value) && same(p[2u], zero_value) && same(p[3u], zero_value); }, "discard entire small intervals");
    const X remainder = bernstein_test_remainder<X>(error);
    // The independently known residual control coefficients are small, zero, small, small.
    B residual(3u, precision);
    residual.set_coefficient(0u, original[0u]);
    residual.set_coefficient(2u, original[2u]);
    residual.set_coefficient(3u, original[3u]);
    ctx.check([&] { return refines(range(residual), remainder); }, "convex-hull certificate for discarded intervals");
    for (const X& point: {zero_value, quarter, half, one}) {
        ctx.check([&] { return refines(original(point), p(point) + remainder); }, "point inclusion with discarded remainder");
    }
    const X third(Rational(1, 3), precision);
    B non_dyadic = B::constant(1u, third);
    const auto non_dyadic_error = non_dyadic.sweep(mag(third));
    ctx.check([&] { return non_dyadic_error.raw() >= bernstein_test_upper(third) && same(non_dyadic[0u], zero_value) && same(non_dyadic[1u], zero_value); }, "outward non-dyadic discarded magnitude");
}

/** @brief Check raw Float evaluation for both coefficient paradigms. */
template<class X>
void test_mixed_evaluation(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    using F = Float<PrecisionType<X>>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const F raw_point(0.5_x, precision);
    const B square = B::basis(2u, 2u, precision);
    static_assert(Same<decltype(evaluate(square, raw_point)), X>);
    ctx.check([&] { return same(evaluate(square, raw_point), X(0.25_x, precision)); }, "raw quadratic evaluation");
    ctx.check([&] { return same(evaluate(square, F(2u, precision)), X(4u, precision)); }, "raw extrapolation");
    ctx.check([&] { return same(evaluate(square, F(0u, precision)), zero_value) && same(evaluate(square, F(1u, precision)), one); }, "raw endpoints");
    ctx.check([&] { return same(evaluate(square, raw_point), evaluate(square, half)) && evaluate(square, raw_point).precision() == precision; }, "native argument parity");
    ctx.check([&] { return same(evaluate(B(3u, precision), raw_point), zero_value); }, "dense zero");
    ctx.check([&] { return same(evaluate(B::constant(0u, one), raw_point), one); }, "degree-zero constant");
}

/** @brief Ensure mixed arguments preserve interval coefficients and outward rounding. */
template<class X>
void test_validated_mixed_evaluation(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = UnivariateBernsteinPolynomial<X>;
    using F = Float<PrecisionType<X>>;
    B p(2u, precision);
    p.set_coefficient(0u, X(2.0_x, 3.0_x, precision));
    p.set_coefficient(1u, X(-1.0_x, 1.0_x, precision));
    p.set_coefficient(2u, X(4.0_x, 5.0_x, precision));
    const F raw_point(0.5_x, precision);
    ctx.check([&] { return same(evaluate(p, raw_point), X(1.0_x, 2.5_x, precision)); }, "analytic uncertain coefficient enclosure");
    ctx.check([&] { return same(evaluate(p, F(0u, precision)), p[0u]) && same(evaluate(p, F(1u, precision)), p[2u]); }, "uncertain endpoints");
    const X uncertain(-2.0_x, 3.0_x, precision);
    ctx.check([&] { return same(evaluate(B::constant(0u, uncertain), raw_point), uncertain); }, "uncertain degree-zero constant");
    const B non_dyadic = B::constant(0u, X(Rational(1, 3), precision)) * B::coordinate(precision);
    ctx.check([&] { return refines(X(Rational(1, 6), precision), evaluate(non_dyadic, raw_point)); }, "non-dyadic outward result");
}

/** @brief Verify minimum working precision for MP raw arguments in both directions. */
template<class X>
void test_mixed_evaluation_precision(Testing::Context& ctx) {
    using B = UnivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B high_polynomial = B::basis(2u, 2u, high);
    const B low_polynomial = B::basis(2u, 2u, low);
    const FloatMP low_point(0.5_x, low);
    const FloatMP high_point(0.5_x, high);
    const X left = evaluate(high_polynomial, low_point);
    const X right = evaluate(low_polynomial, high_point);
    ctx.check([&] { return left.precision() == low && right.precision() == low && same(left, X(0.25_x, low)) && same(right, left); }, "minimum raw operand precision");
    ctx.check([&] { return high_polynomial.precision() == high && low_polynomial.precision() == low; }, "source precision unchanged");
}

/** @brief Verify the promoted arithmetic type for mixed validated and approximate operands. */
template<class PR>
void test_mixed_paradigm_evaluation(Testing::Context& ctx, PR precision) {
    using A = FloatApproximation<PR>;
    using V = FloatBounds<PR>;
    using BA = UnivariateBernsteinPolynomial<A>;
    using BV = UnivariateBernsteinPolynomial<V>;
    const A approximate_point(0.5_x, precision);
    const V validated_point(0.5_x, precision);
    const BV validated_polynomial = BV::basis(2u, 2u, precision);
    const BA approximate_polynomial = BA::basis(2u, 2u, precision);
    static_assert(Same<decltype(evaluate(validated_polynomial, approximate_point)), ArithmeticType<V, A>>);
    static_assert(Same<decltype(evaluate(approximate_polynomial, validated_point)), ArithmeticType<A, V>>);
    static_assert(Same<ArithmeticType<V, A>, A>);
    static_assert(Same<ArithmeticType<A, V>, A>);
    ctx.check([&] { return same(evaluate(validated_polynomial, approximate_point), A(0.25_x, precision)); }, "validated coefficients with approximate argument");
    ctx.check([&] { return same(evaluate(approximate_polynomial, validated_point), A(0.25_x, precision)); }, "approximate coefficients with validated argument");
    const BV uncertain = BV::constant(0u, V(1.0_x, 3.0_x, precision));
    ctx.check([&] { return same(evaluate(uncertain, approximate_point), A(2u, precision)); }, "approximate result uses approximate coefficient conversion");
}

/** @brief A high precision raw argument must not be rounded to a singleton at lower precision. */
void test_validated_raw_argument_rounding(Testing::Context& ctx) {
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const FloatMP point(Rational(1, 3), near, high);
    const auto identity = UnivariateBernsteinPolynomial<FloatMPBounds>::coordinate(low);
    const FloatMPBounds expected(FloatMPBounds(point), low);
    const auto actual = evaluate(identity, point);
    ctx.check([&] { return actual.precision() == low && refines(expected, actual); }, "outward conversion of raw MP argument");
    ctx.check([&] { return expected.lower_raw() < expected.upper_raw(); }, "raw argument requires rounding at working precision");
}

/** @brief Check dense anisotropic tensors, indexing and fibre evaluation. */
template<class X>
void test_tensor_native(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const MultiIndex degrees{2u, 1u, 0u};
    const Vector<X> point{half, quarter, X(2u, precision)};
    B p(degrees, precision);
    ctx.check([&] { return p.argument_size() == 3u && p.degrees() == degrees && p.degree() == 3u && p.degree(0u) == 2u && p.degree(2u) == 0u && p.number_of_terms() == 6u && p.precision() == precision; }, "anisotropic dense shape");
    ctx.check([&] { return same(p(point), zero_value) && same(p.zero_coefficient(), zero_value); }, "zero tensor");
    // All six distinct control coefficients encode 2*u + 3*v.
    for (DegreeType i = 0u; i <= 2u; ++i) {
        for (DegreeType j = 0u; j <= 1u; ++j) {
            p.set_coefficient(MultiIndex{i, j, 0u}, X(static_cast<Nat>(i + 3u * j), precision));
        }
    }
    ctx.check([&] { return same(evaluate(p, point), X(1.75_x, precision)); }, "anisotropic analytic value");
    for (DegreeType i = 0u; i <= 2u; ++i) {
        for (DegreeType j = 0u; j <= 1u; ++j) {
            ctx.check([&] { return same(p[MultiIndex{i, j, 0u}], X(static_cast<Nat>(i + 3u * j), precision)); }, "independent dense indices");
        }
    }
    const Vector<X> corner{one, zero_value, half};
    ctx.check([&] { return same(p(corner), p[MultiIndex{2u, 0u, 0u}]); }, "vertex interpolation");
    const auto basis_value = B::basis(degrees, MultiIndex{1u, 1u, 0u}, precision);
    ctx.check([&] { return same(basis_value(point), X(0.125_x, precision)); }, "tensor basis product");
    X sum(0u, precision);
    for (DegreeType i = 0u; i <= 2u; ++i) {
        for (DegreeType j = 0u; j <= 1u; ++j) {
            sum += B::basis(degrees, MultiIndex{i, j, 0u}, precision)(point);
        }
    }
    ctx.check([&] { return same(sum, one); }, "tensor partition of unity");
    const B coordinate = B::coordinate(3u, 1u, precision);
    ctx.check([&] { return coordinate.degrees() == MultiIndex{0u, 1u, 0u} && same(coordinate(point), quarter); }, "coordinate on second axis");
    const B middle = B::basis(MultiIndex{1u, 0u, 2u}, MultiIndex{1u, 0u, 2u}, precision);
    ctx.check([&] { return same(middle(Vector<X>{half, one, half}), X(0.125_x, precision)); }, "zero degree between active axes");
    const B constant = B::constant(degrees, X(2u, precision));
    ctx.check([&] { return same(constant(point), X(2u, precision)); }, "dense constant with inactive axis");
    const B scalar = B::constant(MultiIndex::zero(0u), X(3u, precision));
    ctx.check([&] { return scalar.argument_size() == 0u && scalar.degree() == 0u && scalar.number_of_terms() == 1u && same(scalar(Vector<X>(0u, zero_value)), X(3u, precision)); }, "zero-dimensional tensor");
    B copied = p;
    copied.set_coefficient(MultiIndex{2u, 1u, 0u}, zero_value);
    ctx.check([&] { return same(p[MultiIndex{2u, 1u, 0u}], X(5u, precision)) && same(copied[MultiIndex{2u, 1u, 0u}], zero_value); }, "copy independence");
    ctx.check([&] { return same(sup_norm(p), mag(X(5u, precision))); }, "maximum coefficient magnitude");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p[MultiIndex::zero(2u)]);
    const MultiIndex invalid{3u, 0u, 0u};
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.set_coefficient(invalid, one));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::basis(degrees, invalid, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::basis(degrees, MultiIndex::zero(2u), precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.degree(3u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::coordinate(0u, 0u, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p(Vector<X>(2u, zero_value)));
    MultiIndex excessive_total{std::numeric_limits<DegreeType>::max(), 1u};
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B(excessive_total, precision));
    MultiIndex excessive_cardinality(std::numeric_limits<SizeType>::digits + 1u);
    for (SizeType i = 0u; i < excessive_cardinality.size(); ++i) {
        excessive_cardinality[i] = 1u;
    }
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B(excessive_cardinality, precision));
}

/** @brief Verify the tensor hull and independent analytic uncertain evaluations. */
template<class X>
void test_tensor_validated(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X half(0.5_x, precision);
    const X zero_value(0u, precision);
    B p(MultiIndex{1u, 1u}, precision);
    p.set_coefficient(MultiIndex{0u, 0u}, X(-1.0_x, 1.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u}, X(2.0_x, 3.0_x, precision));
    p.set_coefficient(MultiIndex{0u, 1u}, X(4.0_x, 5.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 1u}, X(6.0_x, 7.0_x, precision));
    ctx.check([&] { return same(range(p), X(-1.0_x, 7.0_x, precision)) && same(p.sup_norm(), mag(X(7u, precision))); }, "validated tensor coefficient hull");
    ctx.check([&] { return same(p(Vector<X>{half, half}), X(2.75_x, 4.0_x, precision)); }, "analytic uncertain tensor midpoint");
    const X box(0.25_x, 0.75_x, precision);
    const X enclosure = p(Vector<X>{box, box});
    ctx.check([&] { return refines(p(Vector<X>{half, half}), enclosure); }, "interval argument inclusion");
    const B scalar = B::constant(MultiIndex::zero(0u), X(-1.0_x, 2.0_x, precision));
    ctx.check([&] { return same(scalar.range(), X(-1.0_x, 2.0_x, precision)) && same(scalar(Vector<X>(0u, zero_value)), scalar.range()); }, "zero-dimensional uncertainty");
}

/** @brief Verify minimum working precision including dimension zero. */
template<class X>
void test_tensor_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::basis(MultiIndex{2u, 1u}, MultiIndex{2u, 1u}, high);
    const X half(0.5_x, low);
    const X value = p(Vector<X>{half, half});
    ctx.check([&] { return value.precision() == low && same(value, X(0.125_x, low)) && p.precision() == high; }, "mixed MP working precision");
    const B scalar = B::constant(MultiIndex::zero(0u), X(1u, high));
    const X scalar_value = scalar(Vector<X>(0u, half));
    ctx.check([&] { return scalar_value.precision() == low && same(scalar_value, X(1u, low)); }, "empty argument prototype precision");
}

/** @brief Exercise strided tensor elevation and subdivision on distinct axes. */
template<class X>
void test_tensor_elevation_subdivision(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const X three_quarters(0.75_x, precision);
    const MultiIndex degrees{2u, 1u, 0u};
    B p(degrees, precision);
    // p(u,v,w)=u^2+2*v. Distinct strided fibres on the two active axes.
    for (DegreeType i = 0u; i <= 2u; ++i) {
        for (DegreeType j = 0u; j <= 1u; ++j) {
            p.set_coefficient(MultiIndex{i, j, 0u}, X(static_cast<Nat>((i == 2u ? 1u : 0u) + 2u * j), precision));
        }
    }
    const auto elevated = p.elevate_degree(1u, 2u);
    ctx.check([&] { return elevated.degrees() == MultiIndex{2u, 2u, 0u} && elevated.number_of_terms() == 9u; }, "strided axis elevation shape");
    ctx.check([&] { return same(elevated[MultiIndex{0u, 1u, 0u}], one) && same(elevated[MultiIndex{2u, 1u, 0u}], X(2u, precision)); }, "strided elevation coefficients");
    const auto full = p.elevate_degree(MultiIndex{2u, 2u, 1u});
    ctx.check([&] { return full.number_of_terms() == 18u && full.degrees() == MultiIndex{2u, 2u, 1u} && same(full[MultiIndex{2u, 1u, 1u}], X(2u, precision)); }, "multidegree elevation including inactive axis");
    for (const X& u: {zero_value, quarter, half, one}) {
        const Vector<X> point{u, three_quarters, half};
        ctx.check([&] { return same(elevated(point), p(point)) && same(full(point), p(point)); }, "elevation preserves analytic value");
    }
    const auto split_u = p.subdivide(0u, half);
    const auto split_v = p.subdivide(1u, quarter);
    ctx.check([&] { return split_u.first.degrees() == degrees && split_v.second.degrees() == degrees; }, "split preserves anisotropic degree");
    ctx.check([&] { return same(split_u.first[MultiIndex{2u, 0u, 0u}], quarter) && same(split_u.second[MultiIndex{1u, 1u, 0u}], X(2.5_x, precision)); }, "contiguous split coefficients");
    ctx.check([&] { return same(split_v.first[MultiIndex{2u, 1u, 0u}], X(1.5_x, precision)) && same(split_v.second[MultiIndex{0u, 0u, 0u}], half); }, "strided split coefficients");
    for (const X& u: {zero_value, half, one}) {
        const Vector<X> point{u, half, one};
        ctx.check([&] { return same(split_u.first(point), p(Vector<X>{half * u, half, one})) && same(split_u.second(point), p(Vector<X>{half + half * u, half, one})); }, "first-axis pullback");
        ctx.check([&] { return same(split_v.first(point), p(Vector<X>{u, X(0.125_x, precision), one})) && same(split_v.second(point), p(Vector<X>{u, X(0.625_x, precision), one})); }, "second-axis pullback");
    }
    const Vector<X> point{half, quarter, one};
    const auto inactive = p.subdivide(2u, quarter);
    ctx.check([&] { return same(inactive.first(point), p(point)) && same(inactive.second(point), p(point)); }, "inactive axis split");
    const auto at_zero = p.subdivide(0u, zero_value);
    const auto at_one = p.subdivide(0u, one);
    ctx.check([&] { return same(at_zero.first(point), p(Vector<X>{zero_value, quarter, one})) && same(at_zero.second(point), p(point)) && same(at_one.first(point), p(point)) && same(at_one.second(point), p(Vector<X>{one, quarter, one})); }, "boundary splits");
    auto copied = p.elevate_degree(degrees);
    copied.set_coefficient(MultiIndex{2u, 1u, 0u}, zero_value);
    ctx.check([&] { return same(p[MultiIndex{2u, 1u, 0u}], X(3u, precision)) && same(copied[MultiIndex{2u, 1u, 0u}], zero_value); }, "unchanged degree independent copy");
    const B scalar = B::constant(MultiIndex::zero(0u), one);
    ctx.check([&] { return same(scalar.elevate_degree(MultiIndex::zero(0u))(Vector<X>(0u, zero_value)), one); }, "zero-dimensional elevation");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.elevate_degree(3u, 2u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.elevate_degree(0u, 1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.elevate_degree(MultiIndex::zero(2u)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.elevate_degree(MultiIndex::zero(3u)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.elevate_degree(0u, std::numeric_limits<DegreeType>::max()));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(3u, half));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(1u, -half));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, scalar.subdivide(0u, half));
}

/** @brief Check certified fibre transforms on uncertain coefficients and split parameters. */
template<class X>
void test_tensor_validated_elevation_subdivision(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    B p(MultiIndex{1u, 1u}, precision);
    p.set_coefficient(MultiIndex{0u, 0u}, X(1.0_x, 2.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u}, X(3.0_x, 4.0_x, precision));
    p.set_coefficient(MultiIndex{0u, 1u}, X(5.0_x, 6.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 1u}, X(7.0_x, 8.0_x, precision));
    const auto elevated = p.elevate_degree(1u, 2u);
    ctx.check([&] { return same(elevated[MultiIndex{0u, 1u}], X(3.0_x, 4.0_x, precision)) && same(elevated[MultiIndex{1u, 1u}], X(5.0_x, 6.0_x, precision)); }, "uncertain strided elevation");
    const auto non_dyadic = p.elevate_degree(1u, 3u);
    const X lo(Rational(7, 3), precision);
    const X hi(Rational(10, 3), precision);
    ctx.check([&] { return refines(X(lo.lower_raw(), hi.upper_raw()), non_dyadic[MultiIndex{0u, 1u}]); }, "outward non-dyadic elevation");
    const auto split = p.subdivide(1u, X(0.25_x, 0.5_x, precision));
    const X expected(2.0_x, 4.0_x, precision);
    ctx.check([&] { return refines(expected, split.first[MultiIndex{0u, 1u}]) && same(split.first[MultiIndex{0u, 1u}], split.second[MultiIndex{0u, 0u}]); }, "uncertain split common face");
    const auto exact_split = p.subdivide(1u, half);
    ctx.check([&] { return same(exact_split.first[MultiIndex{1u, 1u}], X(5.0_x, 6.0_x, precision)) && same(exact_split.second[MultiIndex{0u, 0u}], X(3.0_x, 4.0_x, precision)); }, "analytic uncertain split coefficients");
    for (const X& split_point: {quarter, half}) {
        const Vector<X> argument{half, half};
        ctx.check([&] { return refines(p(Vector<X>{half, split_point * half}), split.first(argument)); }, "all admissible splits enclosed");
    }
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.subdivide(1u, X(-0.25_x, 0.5_x, precision)));
}

/** @brief Compare elevation of distinct strided fibres with scalar elevation. */
template<class X>
void test_elevation_arity_parity(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    // Both sides of the elevated axis have nontrivial extents.
    for (DegreeType n = 0u; n <= 3u; ++n) {
        B tensor(MultiIndex{1u, n, 2u}, precision);
        for (DegreeType k = 0u; k <= 2u; ++k) {
            for (DegreeType i = 0u; i <= 1u; ++i) {
                for (DegreeType j = 0u; j <= n; ++j) {
                    const X value = X(static_cast<Nat>(8u * k + 4u * i + j), precision) * X(0.125_x, precision);
                    tensor.set_coefficient(MultiIndex{i, j, k}, value);
                }
            }
        }
        const B original = tensor;
        for (DegreeType target = n; target <= 5u; ++target) {
            const B elevated = tensor.elevate_degree(1u, target);
            ctx.check([&] { return elevated.degrees() == MultiIndex{1u, target, 2u} && elevated.number_of_terms() == 6u * (static_cast<SizeType>(target) + 1u) && elevated.precision() == precision; }, "strided elevation shape and precision");
            for (DegreeType k = 0u; k <= 2u; ++k) {
                for (DegreeType i = 0u; i <= 1u; ++i) {
                    U scalar(n, precision);
                    for (DegreeType j = 0u; j <= n; ++j) {
                        scalar.set_coefficient(j, original[MultiIndex{i, j, k}]);
                        ctx.check([&] { return same(tensor[MultiIndex{i, j, k}], original[MultiIndex{i, j, k}]); },
                                  "source fibre unchanged");
                    }
                    const U reference = scalar.elevate_degree(target);
                    for (DegreeType j = 0u; j <= target; ++j) {
                        ctx.check([&] { return same(elevated[MultiIndex{i, j, k}], reference[j]); },
                                  "all distinct strided fibre coefficients agree");
                    }
                }
            }
        }
    }
}

/** @brief Check outward elevation of uncertain non-dyadic controls on multiple fibres. */
template<class X>
void test_validated_elevation_arity_parity(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    B tensor(MultiIndex{1u, 1u, 1u}, precision);
    const X third(Rational(1, 3), precision);
    const X uncertain(-0.25_x, 0.5_x, precision);
    for (DegreeType k = 0u; k <= 1u; ++k) {
        for (DegreeType i = 0u; i <= 1u; ++i) {
            const X shift(static_cast<Nat>(2u * k + i), precision);
            tensor.set_coefficient(MultiIndex{i, 0u, k}, uncertain + shift);
            tensor.set_coefficient(MultiIndex{i, 1u, k}, third + shift);
        }
    }
    const B elevated = tensor.elevate_degree(1u, 3u);
    for (DegreeType k = 0u; k <= 1u; ++k) {
        for (DegreeType i = 0u; i <= 1u; ++i) {
            U scalar(1u, precision);
            scalar.set_coefficient(0u, tensor[MultiIndex{i, 0u, k}]);
            scalar.set_coefficient(1u, tensor[MultiIndex{i, 1u, k}]);
            const U reference = scalar.elevate_degree(3u);
            for (DegreeType j = 0u; j <= 3u; ++j) {
                ctx.check([&] { return same(elevated[MultiIndex{i, j, k}], reference[j]); },
                          "uncertain strided coefficient parity");
            }
        }
    }
    const X low(Rational(-1, 18), precision);
    const X high(Rational(4, 9), precision);
    ctx.check([&] { return refines(X(low.lower_raw(), high.upper_raw()), elevated[MultiIndex{0u, 1u, 0u}]); },
              "analytic outward uncertain elevation");
}

/** @brief Check tensor subdivision minimum precision, including inactive axes. */
template<class X>
void test_tensor_subdivision_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::basis(MultiIndex{2u, 0u}, MultiIndex{2u, 0u}, high);
    const X half(0.5_x, low);
    const auto active = p.subdivide(0u, half);
    const auto inactive = p.subdivide(1u, half);
    const Vector<X> argument{half, half};
    ctx.check([&] { return active.first.precision() == low && active.second.precision() == low && same(active.first(argument), X(0.0625_x, low)); }, "active mixed precision split");
    ctx.check([&] { return inactive.first.precision() == low && inactive.second.precision() == low && same(inactive.first(argument), X(0.25_x, low)) && p.precision() == high; }, "inactive mixed precision split");
}

/** @brief Check tensor mixed raw evaluation, shape and precision-family promotion. */
template<class X>
void test_tensor_mixed_evaluation(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    using F = Float<PrecisionType<X>>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const F raw_half(0.5_x, precision);
    const F raw_quarter(0.25_x, precision);
    const B p = B::basis(MultiIndex{2u, 0u, 1u}, MultiIndex{2u, 0u, 1u}, precision);
    const Vector<F> argument{raw_half, F(2u, precision), raw_quarter};
    static_assert(Same<decltype(evaluate(p, argument)), X>);
    ctx.check([&] { return same(evaluate(p, argument), X(0.0625_x, precision)); }, "raw anisotropic tensor value");
    ctx.check([&] { return same(evaluate(p, argument), p(Vector<X>{half, X(2u, precision), quarter})); }, "homogeneous parity with inactive axis");
    ctx.check([&] { return same(evaluate(p, Vector<F>{F(2u, precision), raw_half, raw_half}), X(2u, precision)); }, "raw tensor extrapolation");
    ctx.check([&] { return same(evaluate(B(MultiIndex{2u, 0u, 1u}, precision), argument), zero_value); }, "raw tensor zero");
    const B scalar = B::constant(MultiIndex::zero(0u), one);
    const Vector<F> empty(0u, raw_half);
    ctx.check([&] { return same(evaluate(scalar, empty), one) && evaluate(scalar, empty).precision() == precision; }, "raw zero-dimensional prototype");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, evaluate(p, empty));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, evaluate(scalar, argument));
}

/** @brief Check mixed validated/approximate tensor evaluation and interval enclosures. */
template<class PR>
void test_tensor_mixed_paradigm(Testing::Context& ctx, PR precision) {
    using V = FloatBounds<PR>;
    using A = FloatApproximation<PR>;
    using F = Float<PR>;
    using BV = MultivariateBernsteinPolynomial<V>;
    using BA = MultivariateBernsteinPolynomial<A>;
    const Vector<F> raw_point{F(0.5_x, precision), F(0.5_x, precision)};
    const Vector<V> validated_point{V(0.5_x, precision), V(0.5_x, precision)};
    const Vector<A> approximate_point{A(0.5_x, precision), A(0.5_x, precision)};
    BV p(MultiIndex{1u, 1u}, precision);
    p.set_coefficient(MultiIndex{0u, 0u}, V(-1.0_x, 1.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u}, V(2.0_x, 3.0_x, precision));
    p.set_coefficient(MultiIndex{0u, 1u}, V(4.0_x, 5.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 1u}, V(6.0_x, 7.0_x, precision));
    ctx.check([&] { return same(evaluate(p, raw_point), V(2.75_x, 4.0_x, precision)); }, "raw uncertain tensor enclosure");
    static_assert(Same<decltype(evaluate(p, approximate_point)), A>);
    ctx.check([&] { return same(evaluate(p, approximate_point), A(3.375_x, precision)); }, "approximate argument uses coefficient approximations");
    const BA q = BA::basis(MultiIndex{1u, 1u}, MultiIndex{1u, 1u}, precision);
    static_assert(Same<decltype(evaluate(q, validated_point)), A>);
    ctx.check([&] { return same(evaluate(q, validated_point), A(0.25_x, precision)); }, "approximate tensor with validated argument");
    const BV non_dyadic = BV::constant(MultiIndex{1u, 1u}, V(Rational(1, 3), precision));
    ctx.check([&] { return refines(V(Rational(1, 3), precision), evaluate(non_dyadic, raw_point)); }, "outward non-dyadic tensor value");
    const BV uncertain_scalar = BV::constant(MultiIndex::zero(0u), V(1.0_x, 3.0_x, precision));
    ctx.check([&] { return same(evaluate(uncertain_scalar, Vector<A>(0u, A(0u, precision))), A(2u, precision)); }, "zero-dimensional mixed paradigm");
}

/** @brief Preserve minimum MP precision and enclose a raw argument before rounding. */
template<class X>
void test_tensor_mixed_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::basis(MultiIndex{1u, 1u}, MultiIndex{1u, 1u}, high);
    const B q = B::basis(MultiIndex{1u, 1u}, MultiIndex{1u, 1u}, low);
    const Vector<FloatMP> lo{FloatMP(0.5_x, low), FloatMP(0.5_x, low)};
    const Vector<FloatMP> hi{FloatMP(0.5_x, high), FloatMP(0.5_x, high)};
    const X left = evaluate(p, lo);
    const X right = evaluate(q, hi);
    ctx.check([&] { return left.precision() == low && right.precision() == low && same(left, X(0.25_x, low)) && same(left, right); }, "minimum tensor precision in both operand directions");
    const B scalar = B::constant(MultiIndex::zero(0u), X(1u, high));
    const X value = evaluate(scalar, Vector<FloatMP>(0u, FloatMP(0u, low)));
    ctx.check([&] { return value.precision() == low && same(value, X(1u, low)); }, "empty raw vector precision");
    if constexpr (Same<X, FloatMPBounds>) {
        const FloatMP third(Rational(1, 3), near, high);
        const B identity = B::coordinate(2u, 1u, low);
        const X expected(X(third), low);
        const X actual = evaluate(identity, Vector<FloatMP>{FloatMP(0u, high), third});
        ctx.check([&] { return actual.precision() == low && refines(expected, actual); }, "outward high-precision raw tensor point");
    }
}

/** @brief Native tensor addition and scalar arithmetic with independent axis degrees. */
template<class X>
void test_tensor_additive_arithmetic(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B p = B::basis(MultiIndex{2u, 0u, 0u}, MultiIndex{2u, 0u, 0u}, precision);
    const B q = B::coordinate(3u, 1u, precision) * two_value;
    const Vector<X> point{half, quarter, one};
    const B sum = p + q;
    const B difference = p - q;
    ctx.check([&] { return sum.degrees() == MultiIndex{2u, 1u, 0u} && sum.number_of_terms() == 6u && difference.degrees() == sum.degrees(); }, "componentwise maximum degree");
    ctx.check([&] { return same(sum[MultiIndex{0u, 0u, 0u}], zero_value) && same(sum[MultiIndex{1u, 1u, 0u}], two_value) && same(sum[MultiIndex{2u, 1u, 0u}], X(3u, precision)); }, "analytic sum control coefficients");
    ctx.check([&] { return same(difference[MultiIndex{0u, 1u, 0u}], -two_value) && same(difference[MultiIndex{2u, 1u, 0u}], -one); }, "analytic difference control coefficients");
    ctx.check([&] { return same(sum(point), X(0.75_x, precision)) && same(difference(point), -quarter) && same((q + p)(point), sum(point)); }, "analytic additive values");
    ctx.check([&] { return same((p - p)(point), zero_value) && (p - p).degrees() == p.degrees(); }, "cancellation preserves dense degrees");
    ctx.check([&] { return same((p + one)(point), X(1.25_x, precision)) && same((one + p)(point), X(1.25_x, precision)) && same((p - one)(point), X(-0.75_x, precision)) && same((one - p)(point), X(0.75_x, precision)); }, "scalar shifts in both orders");
    ctx.check([&] { return same((p * two_value)(point), half) && same((two_value * p)(point), half) && same((p / two_value)(point), X(0.125_x, precision)) && same((p / (-two_value))(point), X(-0.125_x, precision)); }, "scalar scaling and nonzero division");
    ctx.check([&] { return (sum + one).degrees() == sum.degrees() && (sum * zero_value).number_of_terms() == sum.number_of_terms() && same((sum * zero_value)(point), zero_value); }, "scalar operations preserve shape");
    ctx.check([&] { return same((+p)(point), quarter) && same((-p)(point), -quarter) && same(pos(p)(point), quarter) && same(neg(p)(point), -quarter) && same(hlf(p)(point), X(0.125_x, precision)) && same(nul(p)(point), zero_value) && nul(p).degrees() == p.degrees(); }, "unary operations");
    B changed = p;
    ctx.check([&] { return &(changed += q) == &changed && changed.degrees() == sum.degrees() && same(changed(point), X(0.75_x, precision)); }, "in-place tensor sum");
    ctx.check([&] { return &(changed -= q) == &changed && changed.degrees() == sum.degrees() && same(changed(point), quarter); }, "in-place tensor difference");
    changed += one;
    changed -= half;
    changed *= two_value;
    changed /= two_value;
    ctx.check([&] { return same(changed(point), X(0.75_x, precision)) && same(p(point), quarter); }, "in-place scalars and independent source");
    changed += changed;
    ctx.check([&] { return same(changed(point), X(1.5_x, precision)); }, "self-alias addition");
    const B scalar = B::constant(MultiIndex::zero(0u), two_value);
    const Vector<X> empty(0u, zero_value);
    ctx.check([&] { return same((scalar + scalar)(empty), X(4u, precision)) && same((one - scalar)(empty), -one) && (scalar + scalar).number_of_terms() == 1u; }, "zero-dimensional arithmetic");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p + scalar);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p - scalar);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed /= zero_value);
    ctx.check([&] { return same(changed(point), X(1.5_x, precision)); }, "rejected scalar division preserves source");
}

/** @brief Verify interval arithmetic against independent coefficient enclosures. */
template<class X>
void test_tensor_validated_additive_arithmetic(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    B p(MultiIndex{1u, 0u}, precision);
    p.set_coefficient(MultiIndex{0u, 0u}, X(-1.0_x, 1.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u}, X(2.0_x, 3.0_x, precision));
    B q(MultiIndex{0u, 1u}, precision);
    q.set_coefficient(MultiIndex{0u, 0u}, X(1.0_x, 2.0_x, precision));
    q.set_coefficient(MultiIndex{0u, 1u}, X(4.0_x, 5.0_x, precision));
    const B sum = p + q;
    const B difference = p - q;
    ctx.check([&] { return same(sum[MultiIndex{0u, 0u}], X(0.0_x, 3.0_x, precision)) && same(sum[MultiIndex{1u, 1u}], X(6.0_x, 8.0_x, precision)) && same(difference[MultiIndex{0u, 1u}], X(-6.0_x, -3.0_x, precision)); }, "uncertain common-degree coefficients");
    const X half(0.5_x, precision);
    const Vector<X> point{half, half};
    ctx.check([&] { return same(sum(point), X(3.0_x, 5.5_x, precision)); }, "uncertain tensor sum value");
    const B shifted = p + X(-1.0_x, 2.0_x, precision);
    ctx.check([&] { return same(shifted[MultiIndex{0u, 0u}], X(-2.0_x, 3.0_x, precision)); }, "uncertain scalar shift");
    const B scaled = p * X(-2.0_x, -1.0_x, precision);
    ctx.check([&] { return same(scaled[MultiIndex{1u, 0u}], X(-6.0_x, -2.0_x, precision)); }, "negative interval scalar");
    const B divided = B::constant(MultiIndex{1u, 0u}, X(1u, precision)) / X(3u, precision);
    ctx.check([&] { return refines(X(Rational(1, 3), precision), divided[MultiIndex{1u, 0u}]); }, "outward non-dyadic division");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p / X(-1.0_x, 1.0_x, precision));
}

/** @brief Check minimum MP precision and unchanged operand characteristics. */
template<class X>
void test_tensor_additive_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::coordinate(2u, 0u, high);
    const B q = B::coordinate(2u, 1u, low);
    const X half(0.5_x, low);
    const Vector<X> point{half, half};
    const B left = p + q;
    const B right = q + p;
    ctx.check([&] { return left.precision() == low && right.precision() == low && same(left(point), X(1u, low)) && same(right(point), left(point)); }, "minimum tensor addition precision");
    const B scaled = p * X(2u, low);
    ctx.check([&] { return scaled.precision() == low && same(scaled(point), X(1u, low)); }, "minimum scalar precision");
    B changed = p;
    changed += q;
    ctx.check([&] { return changed.precision() == low && changed.degrees() == MultiIndex{1u, 1u} && p.precision() == high && q.precision() == low; }, "in-place characteristics change");
}

/** @brief Check tensor products, exact binomial weights and power characteristics. */
template<class X>
void test_tensor_products(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(3u, 0u, precision);
    const B y = B::coordinate(3u, 2u, precision);
    const Vector<X> point{half, one, quarter};
    const B xy = x * y;
    ctx.check([&] { return xy.degrees() == MultiIndex{1u, 0u, 1u} && xy.number_of_terms() == 4u && same(xy[MultiIndex{1u, 0u, 1u}], one) && same(xy(point), X(0.125_x, precision)); }, "disjoint axes product");
    const B p = B::basis(MultiIndex{1u, 0u, 1u}, MultiIndex{1u, 0u, 0u}, precision);
    const B q = B::basis(MultiIndex{1u, 0u, 1u}, MultiIndex{0u, 0u, 1u}, precision);
    const B product = p * q;
    ctx.check([&] { return product.degrees() == MultiIndex{2u, 0u, 2u} && product.number_of_terms() == 9u && same(product[MultiIndex{1u, 0u, 1u}], quarter) && same(product[MultiIndex{1u, 0u, 0u}], zero_value) && same(product[MultiIndex{2u, 0u, 1u}], zero_value); }, "two nontrivial axis weights");
    ctx.check([&] { return same(product(point), X(0.046875_x, precision)) && same((q * p)(point), product(point)); }, "analytic tensor basis product value");
    const B a = x + y;
    const B b = one - x;
    const B dense = a * b;
    ctx.check([&] { return dense.degrees() == MultiIndex{2u, 0u, 1u} && same(dense[MultiIndex{0u, 0u, 1u}], one) && same(dense[MultiIndex{1u, 0u, 1u}], one) && same(dense[MultiIndex{1u, 0u, 0u}], half) && same(dense[MultiIndex{2u, 0u, 1u}], zero_value) && same(dense(point), X(0.375_x, precision)); }, "dense overlapping contributions");
    const B c = B::constant(MultiIndex::zero(3u), X(2u, precision));
    ctx.check([&] { return (c * xy).degrees() == xy.degrees() && same((c * xy)(point), quarter) && same((xy * c)(point), quarter); }, "degree-zero tensor scalar product");
    const B zero = B(MultiIndex{1u, 0u, 2u}, precision) * xy;
    ctx.check([&] { return zero.degrees() == MultiIndex{2u, 0u, 3u} && same(zero(point), zero_value); }, "zero product keeps degree sum");
    const B unity = pow(zero, 0u);
    ctx.check([&] { return unity.degrees() == MultiIndex::zero(3u) && unity.number_of_terms() == 1u && same(unity(point), one); }, "power zero identity");
    ctx.check([&] { return same(pow(xy, 1u)(point), xy(point)) && pow(xy, 1u).degrees() == xy.degrees() && same(sqr(xy)(point), X(0.015625_x, precision)); }, "power one and square");
    const B cube = pow(xy, 3u);
    ctx.check([&] { return cube.degrees() == MultiIndex{3u, 0u, 3u} && same(cube(point), X(0.001953125_x, precision)) && same(xy.power(4u)(point), X(0.000244140625_x, precision)); }, "odd and even tensor powers");
    B changed = xy;
    ctx.check([&] { return &(changed *= changed) == &changed && changed.degrees() == MultiIndex{2u, 0u, 2u} && same(changed(point), X(0.015625_x, precision)) && same(xy(point), X(0.125_x, precision)); }, "self-alias tensor product");
    const B scalar = B::constant(MultiIndex::zero(0u), X(2u, precision));
    const Vector<X> empty(0u, zero_value);
    ctx.check([&] { return (scalar * scalar).number_of_terms() == 1u && same((scalar * scalar)(empty), X(4u, precision)) && same(pow(scalar, 5u)(empty), X(32u, precision)); }, "zero-dimensional product and power");
    // C(40,20)^2 / C(80,40) multiplied by the independent weight 1/2.
    const B high = B::basis(MultiIndex{40u, 1u}, MultiIndex{20u, 1u}, precision);
    const B high_other = B::basis(MultiIndex{40u, 1u}, MultiIndex{20u, 0u}, precision);
    const B high_product = high * high_other;
    const X expected(Rational(Integer("38319080236595730"), Integer("433601713048867373")), precision);
    ctx.check([&] { return high_product.degrees() == MultiIndex{80u, 2u} && same(high_product[MultiIndex{40u, 1u}], expected) && same(high_product[MultiIndex{39u, 1u}], zero_value); }, "exact tensor rational weight beyond machine integers");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, xy * scalar);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, pow(xy, std::numeric_limits<Nat>::max()));
    // For 64-bit SizeType, 16 axes of degree one fit in memory, but
    // raising to power 16 has 17^16 slots, exceeding the vector limit.
    // Use fewer than 16 axes on smaller platforms.
    const SizeType dim = std::numeric_limits<SizeType>::digits / 4u;
    MultiIndex ones(dim);
    for (SizeType k = 0u; k < dim; ++k) {
        ones[k] = 1u;
    }
    const B small(ones, precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, pow(small, 16u));
    // Reject a total-degree overflow even when each axis degree fits.
    if constexpr (std::numeric_limits<DegreeType>::digits <= 16) {
        const auto limit = std::numeric_limits<DegreeType>::max();
        const B long_axis(MultiIndex{limit, 0u}, precision);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, long_axis * B::coordinate(2u, 1u, precision));
    }
}

/** @brief Check validated tensor products against independent analytic enclosures. */
template<class X>
void test_tensor_validated_products(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const B p = B::basis(MultiIndex{1u, 1u}, MultiIndex{1u, 0u}, precision);
    const B q = B::basis(MultiIndex{1u, 2u}, MultiIndex{0u, 1u}, precision);
    const B product = p * q;
    ctx.check([&] { return product.degrees() == MultiIndex{2u, 3u} && refines(X(Rational(1, 3), precision), product[MultiIndex{1u, 1u}]); }, "outward combined non-dyadic weight");
    ctx.check([&] { return refines(X(0.0625_x, precision), product(Vector<X>{half, half})); }, "outward analytic tensor product");
    B uncertain(MultiIndex{1u, 0u}, precision);
    uncertain.set_coefficient(MultiIndex{0u, 0u}, X(1.0_x, 2.0_x, precision));
    uncertain.set_coefficient(MultiIndex{1u, 0u}, X(3.0_x, 4.0_x, precision));
    const B factor = (one - B::coordinate(2u, 0u, precision)) * B::coordinate(2u, 1u, precision);
    const B result = uncertain * factor;
    ctx.check([&] { return same(result[MultiIndex{0u, 1u}], X(1.0_x, 2.0_x, precision)) && same(result[MultiIndex{1u, 1u}], X(1.5_x, 2.0_x, precision)) && same(result[MultiIndex{2u, 1u}], X(0u, precision)); }, "uncertain tensor product coefficients");
    ctx.check([&] { return same(result(Vector<X>{half, half}), X(0.5_x, 0.75_x, precision)); }, "uncertain tensor product value");
}

/** @brief Check tensor product minimum precision and independent operands. */
template<class X>
void test_tensor_product_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::coordinate(2u, 0u, high);
    const B q = B::coordinate(2u, 1u, low);
    const X half(0.5_x, low);
    const Vector<X> point{half, half};
    const B left = p * q;
    const B right = q * p;
    ctx.check([&] { return left.precision() == low && right.precision() == low && same(left(point), X(0.25_x, low)) && same(left(point), right(point)); }, "minimum tensor product precision");
    B changed = p;
    changed *= q;
    ctx.check([&] { return changed.precision() == low && changed.degrees() == MultiIndex{1u, 1u} && p.precision() == high && q.precision() == low; }, "in-place tensor product precision");
}

/** @brief Check separable tensor conversions, dense degree and sparse monomial order. */
template<class X>
void test_tensor_basis_conversion(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    using M = MultivariatePolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const MultiIndex origin{0u, 0u, 0u};
    const MultiIndex mixed{2u, 1u, 0u};
    const MultiIndex y_index{0u, 1u, 0u};
    const Vector<X> point{half, quarter, one};
    M sparse(3u, zero_value);
    // Unsorted source with a repeated mixed index and an explicit zero: 1 + 2*u^2*v - v.
    sparse.expansion().append(origin, one);
    sparse.expansion().append(mixed, one);
    sparse.expansion().append(y_index, -one);
    sparse.expansion().append(mixed, one);
    sparse.expansion().append(MultiIndex{1u, 0u, 0u}, zero_value);
    const B p = B::from_monomial(sparse);
    ctx.check([&] { return p.degrees() == mixed && p.number_of_terms() == 6u && p.precision() == precision && sparse.number_of_terms() == 5u; }, "componentwise stored degree and source independence");
    ctx.check([&] { return same(p[origin], one) && same(p[y_index], zero_value) && same(p[MultiIndex{1u, 1u, 0u}], zero_value) && same(p[mixed], two_value) && same(p(point), X(0.875_x, precision)); }, "analytic tensor Bernstein coefficients");
    const M restored = p.to_monomial();
    ctx.check([&] { return restored.number_of_terms() == 3u && restored.argument_size() == 3u && same(restored[origin], one) && same(restored[mixed], two_value) && same(restored[y_index], -one); }, "duplicate accumulation and exact zero omission");
    ctx.check([&] { return same(power_evaluate(restored.expansion(), point), X(0.875_x, precision)) && same(M::_evaluate(restored, point), X(0.875_x, precision)); }, "power and Horner evaluation parity");
    const auto explicit_degree = B::from_monomial(sparse, MultiIndex{2u, 2u, 1u});
    ctx.check([&] { return explicit_degree.degrees() == MultiIndex{2u, 2u, 1u} && explicit_degree.number_of_terms() == 18u && same(explicit_degree(point), p(point)); }, "explicit anisotropic target with inactive source axis");
    const B basis = B::basis(MultiIndex{2u, 0u, 1u}, MultiIndex{1u, 0u, 0u}, precision);
    const M monomial = basis.to_monomial(); // 2*u - 2*u^2 - 2*u*w + 2*u^2*w
    ctx.check([&] { return monomial.number_of_terms() == 4u && same(monomial[MultiIndex{1u, 0u, 0u}], two_value) && same(monomial[MultiIndex{2u, 0u, 0u}], -two_value) && same(monomial[MultiIndex{1u, 0u, 1u}], -two_value) && same(monomial[MultiIndex{2u, 0u, 1u}], two_value); }, "analytic reverse transform signs and strided axes");
    MultiIndex previous(3u);
    Bool first = true;
    for (auto term: monomial.expansion()) {
        const MultiIndex current = term.index();
        if (not first) {
            ctx.check([&] { return ReverseLexicographicLess()(previous, current); }, "descending reverse lexicographic output");
        }
        previous = current;
        first = false;
    }
    const B recovered = B::from_monomial(monomial, basis.degrees());
    ctx.check([&] { return same(recovered[MultiIndex{1u, 0u, 0u}], one) && same(recovered[MultiIndex{2u, 0u, 0u}], zero_value) && same(recovered(Vector<X>{half, one, quarter}), X(0.375_x, precision)); }, "exact basis round trip");
    const M empty(3u, zero_value);
    const B dense_zero = B::from_monomial(empty, MultiIndex{2u, 1u, 0u});
    ctx.check([&] { return B::from_monomial(empty).number_of_terms() == 1u && dense_zero.number_of_terms() == 6u && dense_zero.to_monomial().expansion().empty() && dense_zero.to_monomial().argument_size() == 3u; }, "empty sparse and explicit dense zero");
    const B constant = B::constant(MultiIndex{2u, 1u, 0u}, two_value);
    const M compact = constant.to_monomial();
    ctx.check([&] { return compact.number_of_terms() == 1u && same(compact[origin], two_value) && B::from_monomial(compact).degrees() == origin && B::from_monomial(compact, constant.degrees()).degrees() == constant.degrees(); }, "constant loses only optional representation degree");
    const B scalar = B::constant(MultiIndex::zero(0u), -two_value);
    const M scalar_monomial = scalar.to_monomial();
    ctx.check([&] { return scalar_monomial.argument_size() == 0u && scalar_monomial.number_of_terms() == 1u && same(B::from_monomial(scalar_monomial)[MultiIndex::zero(0u)], -two_value); }, "zero-dimensional conversion");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::from_monomial(sparse, MultiIndex{1u, 1u, 0u}));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::from_monomial(sparse, MultiIndex{2u, 1u}));
    M invalid(2u, zero_value);
    invalid.expansion().append(MultiIndex{std::numeric_limits<DegreeType>::max(), 0u}, one);
    invalid.expansion().append(MultiIndex{0u, 1u}, one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, B::from_monomial(invalid));
}

/** @brief Check outward tensor conversions and interval coefficients. */
template<class X>
void test_tensor_validated_basis_conversion(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    using M = MultivariatePolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const MultiIndex origin{0u, 0u};
    const MultiIndex mixed{1u, 1u};
    M p(2u, zero_value);
    p.expansion().append(mixed, X(2.0_x, 3.0_x, precision));
    const B raised = B::from_monomial(p, MultiIndex{2u, 2u});
    ctx.check([&] { return same(raised[mixed], X(0.5_x, 0.75_x, precision)) && same(raised[MultiIndex{2u, 2u}], X(2.0_x, 3.0_x, precision)) && same(raised[origin], zero_value); }, "uncertain forward coefficients");
    ctx.check([&] { return same(raised(Vector<X>{half, half}), X(0.5_x, 0.75_x, precision)); }, "uncertain forward analytic value");
    const M restored = raised.to_monomial();
    ctx.check([&] { return refines(X(2.0_x, 3.0_x, precision), restored[mixed]) && refines(zero_value, restored[MultiIndex{2u, 2u}]); }, "outward reverse cancellation");
    const B uncertain = B::basis(MultiIndex{2u, 1u}, MultiIndex{1u, 0u}, precision) * X(2.0_x, 3.0_x, precision);
    const M expanded = uncertain.to_monomial();
    ctx.check([&] { return same(expanded[MultiIndex{1u, 0u}], X(4.0_x, 6.0_x, precision)) && same(expanded[MultiIndex{2u, 1u}], X(4.0_x, 6.0_x, precision)) && same(expanded[MultiIndex{1u, 1u}], X(-6.0_x, -4.0_x, precision)); }, "uncertain reverse analytic weights");
    const B recovered = B::from_monomial(expanded, uncertain.degrees());
    ctx.check([&] { return refines(uncertain[MultiIndex{1u, 0u}], recovered[MultiIndex{1u, 0u}]); }, "uncertain round-trip coefficient enclosure");
    M uv(2u, zero_value);
    uv.expansion().append(mixed, one);
    const B non_dyadic = B::from_monomial(uv, MultiIndex{3u, 3u});
    ctx.check([&] { return refines(X(Rational(1, 9), precision), non_dyadic[mixed]) && refines(X(Rational(4, 9), precision), non_dyadic[MultiIndex{2u, 2u}]) && refines(X(0.25_x, precision), non_dyadic(Vector<X>{half, half})); }, "outward separable non-dyadic transform");
}

/** @brief Check partial calculus, strided fibres and the selected zero face. */
template<class X>
void test_tensor_calculus(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(3u, 0u, precision);
    const B y = B::coordinate(3u, 2u, precision);
    const B p = sqr(x) * y + two_value * y + one;
    const Vector<X> point{half, quarter, half};
    // p(u,w,v)=1+(u^2+2)*v.
    const B dx = derivative(p, 0u);
    const B dy = derivative(p, 2u);
    ctx.check([&] { return p.degrees() == MultiIndex{2u, 0u, 1u} && dx.degrees() == MultiIndex{1u, 0u, 1u} && dy.degrees() == MultiIndex{2u, 0u, 0u}; }, "partial derivative degree");
    ctx.check([&] { return same(dx[MultiIndex{1u, 0u, 1u}], two_value) && same(dx[MultiIndex{0u, 0u, 1u}], zero_value) && same(dy[MultiIndex{0u, 0u, 0u}], two_value) && same(dy[MultiIndex{2u, 0u, 0u}], X(3u, precision)); }, "analytic partial derivative coefficients");
    ctx.check([&] { return same(dx(point), half) && same(dy(point), X(2.25_x, precision)) && same(derivative(dx, 2u)(point), one) && same(derivative(dy, 0u)(point), one); }, "analytic partials and commuting mixed derivatives");
    const B inactive = derivative(p, 1u);
    ctx.check([&] { return inactive.degrees() == p.degrees() && same(inactive(point), zero_value) && same(inactive[MultiIndex{2u, 0u, 1u}], zero_value); }, "inactive-axis derivative preserves other degrees");
    const B primitive = antiderivative(p, 2u);
    ctx.check([&] { return primitive.degrees() == MultiIndex{2u, 0u, 2u} && same(primitive[MultiIndex{0u, 0u, 0u}], zero_value) && same(primitive[MultiIndex{2u, 0u, 0u}], zero_value) && same(primitive[MultiIndex{2u, 0u, 1u}], half) && same(primitive[MultiIndex{2u, 0u, 2u}], X(2.5_x, precision)); }, "partial primitive control coefficients");
    ctx.check([&] { return same(primitive(point), X(0.78125_x, precision)) && same(primitive(Vector<X>{half, quarter, zero_value}), zero_value) && same(primitive(Vector<X>{one, one, zero_value}), zero_value); }, "analytic primitive and zero face");
    const B recovered = derivative(primitive, 2u);
    ctx.check([&] { return recovered.degrees() == p.degrees() && same(recovered(point), p(point)) && same(recovered[MultiIndex{2u, 0u, 1u}], p[MultiIndex{2u, 0u, 1u}]); }, "derivative of primitive");
    const B anchored = antiderivative(dy, 2u);
    ctx.check([&] { return same(anchored(point), p(point) - one); }, "primitive of derivative subtracts zero face");
    const B inactive_primitive = antiderivative(p, 1u);
    ctx.check([&] { return inactive_primitive.degrees() == MultiIndex{2u, 1u, 1u} && same(inactive_primitive(point), quarter * p(point)) && same(derivative(inactive_primitive, 1u)(point), p(point)); }, "integrate inactive coordinate");
    const B first_primitive = antiderivative(x, 0u);
    ctx.check([&] { return first_primitive.degrees() == MultiIndex{2u, 0u, 0u} && same(first_primitive(point), X(0.125_x, precision)); }, "contiguous first-axis primitive");
    B changed = p;
    ctx.check([&] { return &(changed.antidifferentiate(2u)) == &changed && same(changed(point), primitive(point)); }, "in-place primitive");
    ctx.check([&] { return &(changed.differentiate(2u)) == &changed && same(changed(point), p(point)) && changed.precision() == precision && same(p(point), X(2.125_x, precision)); }, "in-place derivative and source independence");
    const B scalar = B::constant(MultiIndex::zero(0u), one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, derivative(scalar, 0u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, antiderivative(scalar, 0u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed.differentiate(3u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, changed.antidifferentiate(3u));
    if constexpr (std::numeric_limits<DegreeType>::digits <= 16) {
        const B long_axis(MultiIndex{std::numeric_limits<DegreeType>::max(), 0u}, precision);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, antiderivative(long_axis, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, antiderivative(long_axis, 1u));
    }
    ctx.check([&] { return changed.degrees() == p.degrees() && same(changed(point), p(point)); }, "invalid coordinate leaves source unchanged");
}

/** @brief Verify interval calculus and outward non-dyadic primitives. */
template<class X>
void test_tensor_validated_calculus(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X half(0.5_x, precision);
    B p(MultiIndex{1u, 1u}, precision);
    p.set_coefficient(MultiIndex{0u, 0u}, X(1.0_x, 2.0_x, precision));
    p.set_coefficient(MultiIndex{0u, 1u}, X(3.0_x, 4.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u}, X(-2.0_x, -1.0_x, precision));
    p.set_coefficient(MultiIndex{1u, 1u}, X(2.0_x, 3.0_x, precision));
    const B dy = derivative(p, 1u);
    ctx.check([&] { return same(dy[MultiIndex{0u, 0u}], X(1.0_x, 3.0_x, precision)) && same(dy[MultiIndex{1u, 0u}], X(3.0_x, 5.0_x, precision)); }, "uncertain derivative coefficients");
    const B primitive = antiderivative(p, 1u);
    ctx.check([&] { return same(primitive[MultiIndex{0u, 0u}], zero_value) && same(primitive[MultiIndex{1u, 0u}], zero_value) && same(primitive[MultiIndex{0u, 1u}], X(0.5_x, 1.0_x, precision)) && same(primitive[MultiIndex{0u, 2u}], X(2.0_x, 3.0_x, precision)) && same(primitive[MultiIndex{1u, 2u}], X(0.0_x, 1.0_x, precision)); }, "uncertain primitive coefficients");
    const B recovered = derivative(primitive, 1u);
    for (DegreeType i = 0u; i <= 1u; ++i) {
        for (DegreeType j = 0u; j <= 1u; ++j) {
            const MultiIndex index{i, j};
            ctx.check([&] { return refines(p[index], recovered[index]); }, "derivative of interval primitive encloses source");
        }
    }
    const B constant = B::constant(MultiIndex{1u, 2u}, X(1u, precision));
    const B non_dyadic = antiderivative(constant, 1u);
    ctx.check([&] { return refines(X(Rational(1, 3), precision), non_dyadic[MultiIndex{0u, 1u}]) && refines(X(Rational(2, 3), precision), non_dyadic[MultiIndex{1u, 2u}]) && refines(half, non_dyadic(Vector<X>{half, half})); }, "outward non-dyadic strided primitive");
}

/** @brief Native tensor composition and separable affine pullback in the same coordinates. */
template<class X>
void test_tensor_composition(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    using U = UnivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const B x = B::coordinate(2u, 0u, precision);
    const B y = B::coordinate(2u, 1u, precision);
    const B p = sqr(x) + two_value * y + one;
    const B s = B::coordinate(3u, 2u, precision);
    const B t = B::coordinate(3u, 0u, precision);
    const Vector<B> maps{s, sqr(t)};
    const B q = compose(p, maps);
    const Vector<X> point{half, one, quarter};
    ctx.check([&] { return q.degrees() == MultiIndex{2u, 0u, 2u} && q.number_of_terms() == 9u && same(q[MultiIndex{2u, 0u, 2u}], X(4u, precision)); }, "anisotropic composition across dimensions");
    ctx.check([&] { return same(q(point), X(1.5625_x, precision)) && same(q(point), p(Vector<X>{quarter, quarter})); }, "analytic tensor composition");
    const B mixed = compose(x * y, Vector<B>{x, one - x});
    ctx.check([&] { return mixed.degrees() == MultiIndex{2u, 0u} && same(mixed[MultiIndex{1u, 0u}], half) && same(mixed(Vector<X>{half, quarter}), quarter); }, "overlapping inner axis");
    const U u = U::coordinate(precision);
    const U univariate = compose(x * y, Vector<U>{u, one - u});
    ctx.check([&] { return univariate.degree() == 2u && same(univariate[1u], half) && same(univariate(half), quarter); }, "tensor to univariate composition");
    const B lifted = compose(sqr(u), x * y);
    ctx.check([&] { return lifted.degrees() == MultiIndex{2u, 2u} && same(lifted(Vector<X>{half, half}), X(0.0625_x, precision)); }, "univariate to tensor composition");
    const B zero = compose(B(p.degrees(), precision), maps);
    ctx.check([&] { return zero.degrees() == q.degrees() && same(zero(point), zero_value); }, "zero composition retains target shape");
    const B scalar = B::constant(MultiIndex::zero(0u), two_value);
    const Vector<B> empty(0u, B(3u, precision));
    const B constant = compose(scalar, empty);
    ctx.check([&] { return constant.degrees() == MultiIndex::zero(3u) && same(constant(point), two_value) && same(compose(scalar, Vector<U>(0u, U(precision)))(half), two_value); }, "empty outer dimension and prototypes");
    const Vector<B> constants{B::constant(MultiIndex::zero(0u), half), B::constant(MultiIndex::zero(0u), quarter)};
    const B scalar_result = compose(p, constants);
    ctx.check([&] { return scalar_result.argument_size() == 0u && same(scalar_result(Vector<X>(0u, zero_value)), X(1.75_x, precision)); }, "zero-dimensional inner box");
    const Vector<X> arg{half, quarter};
    const Vector<X> offsets{quarter, one};
    const Vector<X> scales{half, -one};
    const B restricted = affine_restrict(p, offsets, scales);
    ctx.check([&] { return restricted.degrees() == p.degrees() && same(restricted(arg), X(2.75_x, precision)) && same(restricted(arg), p(Vector<X>{half, X(0.75_x, precision)})); }, "anisotropic affine restriction and reversed axis");
    const B collapsed = p.affine_restrict(Vector<X>{quarter, zero_value}, Vector<X>{zero_value, one});
    ctx.check([&] { return collapsed.degrees() == p.degrees() && same(collapsed(arg), X(1.5625_x, precision)); }, "collapsed axis retains representation degree");
    const B extended = p.affine_restrict(Vector<X>{one, zero_value}, Vector<X>{one, one});
    ctx.check([&] { return same(extended(arg), X(3.75_x, precision)); }, "affine polynomial extrapolation");
    ctx.check([&] { return same(p.affine_restrict(Vector<X>{zero_value, zero_value}, Vector<X>{one, one})(arg), p(arg)) && same(scalar.affine_restrict(Vector<X>(0u, zero_value), Vector<X>(0u, zero_value))(Vector<X>(0u, zero_value)), two_value); }, "identity and zero-dimensional affine pullback");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compose(p, empty));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compose(p, Vector<U>{u}));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.affine_restrict(Vector<X>{zero_value}, scales));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.affine_restrict(offsets, Vector<X>{one}));
    if constexpr (std::numeric_limits<DegreeType>::digits <= 16) {
        const B high(MultiIndex{std::numeric_limits<DegreeType>::max(), 0u}, precision);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compose(p, Vector<B>{high, y}));
    }
}

/** @brief Check the contained affine fast path against independent analytic coefficients. */
template<class X>
void test_contained_affine_restriction(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X quarter(0.25_x, precision);
    const X half(0.5_x, precision);
    const X three_quarters(0.75_x, precision);
    const auto accurate = [&](const X& actual, const X& expected) {
        if constexpr (Same<X, FloatBounds<PrecisionType<X>>>) {
            return refines(expected, actual) && actual.error().raw() <= 0x1p-34_x;
        } else {
            return std::abs((actual - expected).get_d()) <= 0x1p-34;
        }
    };
    // A degree-eight power has analytic restricted control coefficients
    // a^(n-i)*b^i, not merely point values or a reference to the old algorithm.
    const U power = U::basis(8u, 8u, precision);
    const U interior = power.affine_restrict(quarter, half);
    ctx.check([&] { return interior.degree() == 8u && interior.precision() == precision; }, "two-cut restriction retains degree and precision");
    for (SizeType i = 0u; i <= 8u; ++i) {
        const X expected = pow(quarter, static_cast<Nat>(8u - i)) * pow(three_quarters, static_cast<Nat>(i));
        ctx.check([&] { return accurate(interior[i], expected); }, "independent power blossom coefficient");
    }
    const U identity = power.affine_restrict(zero_value, one);
    const U collapsed = power.affine_restrict(quarter, zero_value);
    const U restricted_constant = U::constant(0u, -one).affine_restrict(quarter, half);
    ctx.check([&] { return restricted_constant.degree() == 0u && restricted_constant.precision() == precision && same(restricted_constant[0u], -one); }, "contained restriction preserves the degree-zero coefficient");
    const auto halves = power.subdivide(half);
    const U prefix = power.affine_restrict(zero_value, half);
    const U suffix = power.affine_restrict(half, half);
    ctx.check([&] { return collapsed.degree() == power.degree(); }, "high-degree collapsed map retains shape");
    for (SizeType i = 0u; i <= 8u; ++i) {
        ctx.check([&] { return same(identity[i], power[i]) && same(collapsed[i], pow(quarter, Nat(8u))); }, "identity and collapsed coefficients");
        ctx.check([&] { return same(prefix[i], halves.first[i]) && same(suffix[i], halves.second[i]); }, "one-cut coefficient equivalence");
    }
    // Degree 128 is the costly case observed in Function. A degree-elevated
    // coordinate has independent exact dyadic coefficients i/128.
    U elevated(128u, precision);
    for (SizeType i = 0u; i <= 128u; ++i) {
        elevated.set_coefficient(i, X(static_cast<Nat>(i), precision) / X(128u, precision));
    }
    const U large = elevated.affine_restrict(quarter, half);
    ctx.check([&] { return large.degree() == 128u && large.number_of_terms() == 129u; }, "large restriction retains dense control net");
    for (SizeType i = 0u; i <= 128u; ++i) {
        const X expected = quarter + X(static_cast<Nat>(i), precision) / X(256u, precision);
        ctx.check([&] { return accurate(large[i], expected); }, "large degree analytic control coefficient");
    }
    // Both active axes use the fast path, with an inactive middle axis.
    const B tensor = B::basis(MultiIndex{4u, 0u, 3u}, MultiIndex{4u, 0u, 3u}, precision);
    const B restricted = tensor.affine_restrict(Vector<X>{quarter, zero_value, quarter},
                                                Vector<X>{half, one, quarter});
    ctx.check([&] { return restricted.degrees() == tensor.degrees() && restricted.number_of_terms() == 20u; }, "anisotropic fibre restriction shape");
    for (DegreeType i = 0u; i <= 4u; ++i) {
        for (DegreeType k = 0u; k <= 3u; ++k) {
            const X expected = pow(quarter, static_cast<Nat>(4u - i)) * pow(three_quarters, static_cast<Nat>(i)) * pow(quarter, static_cast<Nat>(3u - k)) * pow(half, static_cast<Nat>(k));
            const MultiIndex index{i, 0u, k};
            ctx.check([&] { return accurate(restricted[index], expected); }, "independent tensor blossom coefficient");
        }
    }
    // Exercise the preserved fallback at degree > 2, not just affine maps
    // which happen to have a linear or quadratic outer polynomial.
    const auto check_general = [&](const X& offset, const X& scale) {
        U map(1u, precision);
        map.set_coefficient(0u, offset);
        map.set_coefficient(1u, offset + scale);
        const U general = power.compose(map);
        const U actual = power.affine_restrict(offset, scale);
        for (SizeType i = 0u; i <= 8u; ++i) {
            ctx.check([&] { return same(actual[i], general[i]); }, "preserved general affine coefficients");
        }
    };
    check_general(one, -half);
    check_general(three_quarters, half);
    if constexpr (Same<X, FloatBounds<PrecisionType<X>>>) {
        check_general(X(0.25_x, 0.5_x, precision), quarter);
        check_general(quarter, X(0.25_x, 0.5_x, precision));
        const X uncertain_constant(1.0_x, 2.0_x, precision);
        const U restricted_uncertain = U::constant(0u, uncertain_constant).affine_restrict(quarter, half);
        ctx.check([&] { return same(restricted_uncertain[0u], uncertain_constant); }, "constant restriction preserves the full coefficient interval");
        U uncertain(4u, precision);
        for (SizeType i = 0u; i <= 4u; ++i) {
            uncertain.set_coefficient(i, X(1.0_x, 2.0_x, precision));
        }
        const U uncertain_restricted = uncertain.affine_restrict(quarter, half);
        for (SizeType i = 0u; i <= 4u; ++i) {
            ctx.check([&] { return refines(X(1.0_x, 2.0_x, precision), uncertain_restricted[i]); }, "uncertain coefficients remain enclosed by fast restriction");
        }
    }
}

/** @brief Check uncertain composition and outward non-dyadic basis weights. */
template<class X>
void test_tensor_validated_composition(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const B x = B::coordinate(2u, 0u, precision);
    const B y = B::coordinate(2u, 1u, precision);
    const B p = x * y;
    const B q = compose(p, Vector<B>{x * X(1.0_x, 2.0_x, precision), y});
    ctx.check([&] { return refines(X(1.0_x, 2.0_x, precision), q[MultiIndex{1u, 1u}]) && refines(X(0.25_x, 0.5_x, precision), q(Vector<X>{half, half})); }, "uncertain inner tensor enclosure");
    const B cubic = B::basis(MultiIndex{2u, 0u}, MultiIndex{0u, 0u}, precision);
    const B product = compose(p, Vector<B>{x, cubic});
    ctx.check([&] { return product.degrees() == MultiIndex{3u, 0u} && refines(X(Rational(1, 3), precision), product[MultiIndex{1u, 0u}]) && refines(X(0.125_x, precision), product(Vector<X>{half, half})); }, "non-dyadic composition weight");
    const B pulled = p.affine_restrict(Vector<X>{X(0.0_x, 0.25_x, precision), zero_value}, Vector<X>{half, one});
    ctx.check([&] { return refines(X(0.125_x, 0.25_x, precision), pulled(Vector<X>{half, half})); }, "uncertain affine pullback enclosure");
}

/** @brief Check composition and affine pullback minimum MP precision. */
template<class X>
void test_tensor_composition_precision(Testing::Context& ctx) {
    using B = MultivariateBernsteinPolynomial<X>;
    using U = UnivariateBernsteinPolynomial<X>;
    const MultiplePrecision low(64u);
    const MultiplePrecision high(128u);
    const B p = B::coordinate(2u, 0u, high);
    const B x = B::coordinate(2u, 1u, low);
    const X half(0.5_x, low);
    const Vector<X> point{half, half};
    const B q = compose(p, Vector<B>{x, x});
    ctx.check([&] { return q.precision() == low && same(q(point), half) && p.precision() == high; }, "minimum tensor composition precision");
    const U u = U::coordinate(low);
    const U composed = compose(p, Vector<U>{u, u});
    ctx.check([&] { return composed.precision() == low && same(composed(half), half); }, "minimum univariate result precision");
    const B pulled = p.affine_restrict(Vector<X>{X(0u, high), X(0u, high)}, Vector<X>{half, half});
    ctx.check([&] { return pulled.precision() == low && same(pulled(point), X(0.25_x, low)); }, "minimum affine precision");
}

/** @brief Check tensor reduction candidates, shape, and the final residual bound. */
template<class X>
void test_tensor_degree_reduction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const MultiIndex original{2u, 0u, 2u};
    const MultiIndex linear{1u, 0u, 1u};
    const B x = B::coordinate(3u, 0u, precision);
    const B y = B::coordinate(3u, 2u, precision);
    const B p = x * y;
    const B elevated = p.elevate_degree(original);
    const Vector<X> point{half, one, quarter};
    const auto identity = elevated.reduce_degree(original);
    ctx.check([&] { return identity.first.degrees() == original && same(identity.first[MultiIndex{1u, 0u, 1u}], quarter) && same(identity.second, mag(zero_value)); }, "unchanged tensor degree");
    const auto axis = elevated.reduce_degree(2u, 1u);
    ctx.check([&] { return axis.first.degrees() == MultiIndex{2u, 0u, 1u} && same(axis.first[MultiIndex{1u, 0u, 1u}], half) && same(axis.first(point), p(point)) && same(axis.second, mag(zero_value)); }, "exact strided inverse elevation");
    const auto reduced = elevated.reduce_degree(linear);
    ctx.check([&] { return reduced.first.degrees() == linear && reduced.first.number_of_terms() == 4u && same(reduced.first[linear], one) && same(reduced.first(point), p(point)) && same(reduced.second, mag(zero_value)); }, "two-axis exact reduction");
    const auto scalar = p.reduce_degree(MultiIndex::zero(3u));
    ctx.check([&] { return scalar.first.degrees() == MultiIndex::zero(3u) && same(scalar.first(point), quarter) && same(scalar.second, mag(X(0.75_x, precision))); }, "final residual rather than sum of axis bounds");
    const B bump = B::basis(original, MultiIndex{1u, 0u, 1u}, precision);
    const auto lower = bump.reduce_degree(0u, 1u);
    ctx.check([&] { return lower.first.degrees() == MultiIndex{1u, 0u, 2u} && same(lower.first(point), zero_value) && same(lower.second, mag(one)); }, "nonzero tensor residual");
    const auto zero = B(original, precision).reduce_degree(linear);
    ctx.check([&] { return zero.first.degrees() == linear && same(zero.first(point), zero_value) && same(zero.second, mag(zero_value)); }, "dense zero reduction");
    const auto constant = B::constant(original, one).reduce_degree(MultiIndex::zero(3u));
    ctx.check([&] { return same(constant.first(point), one) && same(constant.second, mag(zero_value)); }, "constant tensor reduction");
    const auto inactive = elevated.reduce_degree(1u, 0u);
    ctx.check([&] { return inactive.first.degrees() == original && same(inactive.second, mag(zero_value)); }, "unchanged inactive axis");
    const B dimension_zero = B::constant(MultiIndex::zero(0u), one);
    const auto unchanged = dimension_zero.reduce_degree(MultiIndex::zero(0u));
    ctx.check([&] { return unchanged.first.argument_size() == 0u && same(unchanged.first[MultiIndex::zero(0u)], one) && same(unchanged.second, mag(zero_value)); }, "zero-dimensional reduction");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, dimension_zero.reduce_degree(0u, 0u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.reduce_degree(3u, 0u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.reduce_degree(0u, 3u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.reduce_degree(MultiIndex{1u, 0u}));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, elevated.reduce_degree(MultiIndex{1u, 1u, 1u}));
    ctx.check([&] { return elevated.degrees() == original && elevated.precision() == precision && reduced.first.precision() == precision && same(elevated[MultiIndex{1u, 0u, 1u}], quarter); }, "source and precision preserved");
}

/** @brief Check outward tensor residual certificates for uncertain and non-dyadic coefficients. */
template<class X>
void test_tensor_validated_degree_reduction(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const MultiIndex degrees{0u, 2u};
    B uncertain(degrees, precision);
    uncertain.set_coefficient(MultiIndex{0u, 0u}, X(1.0_x, 2.0_x, precision));
    uncertain.set_coefficient(MultiIndex{0u, 1u}, X(-1.0_x, 1.0_x, precision));
    uncertain.set_coefficient(MultiIndex{0u, 2u}, X(3.0_x, 4.0_x, precision));
    const auto unchanged = uncertain.reduce_degree(degrees);
    ctx.check([&] { return same(unchanged.first[MultiIndex{0u, 1u}], uncertain[MultiIndex{0u, 1u}]) && same(unchanged.second, mag(zero_value)); }, "identity is not independent interval subtraction");
    const auto reduced = uncertain.reduce_degree(1u, 1u);
    ctx.check([&] { return same(reduced.first[MultiIndex{0u, 0u}], uncertain[MultiIndex{0u, 0u}]) && same(reduced.first[MultiIndex{0u, 1u}], uncertain[MultiIndex{0u, 2u}]) && same(reduced.second, mag(X(4u, precision))); }, "analytic uncertain residual certificate");
    const X remainder = bernstein_test_remainder<X>(reduced.second);
    const B residual = uncertain - reduced.first.elevate_degree(degrees);
    ctx.check([&] { return refines(range(residual), remainder); }, "whole-box residual hull included in certificate");
    for (const X& v: {zero_value, half, one}) {
        const Vector<X> point{half, v};
        ctx.check([&] { return refines(uncertain(point), reduced.first(point) + remainder); }, "uncertain reduction point inclusion");
    }
    const B x = B::coordinate(2u, 0u, precision);
    const B non_dyadic = B::basis(MultiIndex{0u, 3u}, MultiIndex{0u, 1u}, precision) * x * X(Rational(1, 3), precision);
    const auto candidate = non_dyadic.reduce_degree(1u, 2u);
    const X reference_error(Rational(1, 6), precision);
    ctx.check([&] { return candidate.first.degrees() == MultiIndex{1u, 2u} && refines(X(Rational(1, 4), precision), candidate.first[MultiIndex{1u, 1u}]) && candidate.second.raw() >= bernstein_test_upper(reference_error); }, "outward non-dyadic tensor residual");
    const auto both = non_dyadic.reduce_degree(MultiIndex{0u, 2u});
    const X both_remainder = bernstein_test_remainder<X>(both.second);
    ctx.check([&] { return refines(range(non_dyadic - both.first), both_remainder); }, "final multi-axis residual certificate");
}

/** @brief Compare native one-axis reductions across public arities. */
template<class X>
void test_reduction_arity_parity(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    for (SizeType n: {1u, 2u, 3u, 4u, 5u}) {
        U scalar(n, precision);
        B tensor(MultiIndex{0u, static_cast<DegreeType>(n)}, precision);
        for (SizeType i = 0u; i <= n; ++i) {
            const X value = X(static_cast<Nat>(i), precision) * X(0.25_x, precision) - X(0.5_x, precision);
            scalar.set_coefficient(i, value);
            tensor.set_coefficient(MultiIndex{0u, static_cast<DegreeType>(i)}, value);
        }
        for (SizeType target = 0u; target <= n; ++target) {
            const auto a = scalar.reduce_degree(target);
            const auto b = tensor.reduce_degree(1u, target);
            ctx.check([&] { return b.first.degrees() == MultiIndex{0u, static_cast<DegreeType>(target)} && a.first.degree() == target && same(a.second, b.second); },
                      "scalar and inactive-axis tensor reduction certificates agree");
            for (SizeType i = 0u; i <= target; ++i) {
                ctx.check([&] { return same(a.first[i], b.first[MultiIndex{0u, static_cast<DegreeType>(i)}]); },
                          "scalar and tensor candidate coefficient parity");
            }
        }
    }
}

/** @brief Compare reduction of non-dyadic uncertain control coefficients. */
template<class X>
void test_validated_reduction_arity_parity(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using B = MultivariateBernsteinPolynomial<X>;
    U scalar(3u, precision);
    B tensor(MultiIndex{0u, 3u}, precision);
    scalar.set_coefficient(0u, X(-1.0_x, 0.0_x, precision));
    scalar.set_coefficient(1u, X(Rational(1, 3), precision));
    scalar.set_coefficient(2u, X(0.25_x, 0.5_x, precision));
    scalar.set_coefficient(3u, X(1.0_x, 2.0_x, precision));
    for (SizeType i = 0u; i <= 3u; ++i) {
        tensor.set_coefficient(MultiIndex{0u, static_cast<DegreeType>(i)}, scalar[i]);
    }
    for (SizeType target = 0u; target <= 3u; ++target) {
        const auto a = scalar.reduce_degree(target);
        const auto b = tensor.reduce_degree(1u, target);
        ctx.check([&] { return same(a.second, b.second); }, "uncertain reduction certificate parity");
        for (SizeType i = 0u; i <= target; ++i) {
            ctx.check([&] { return same(a.first[i], b.first[MultiIndex{0u, static_cast<DegreeType>(i)}]); },
                      "uncertain candidate coefficient parity");
        }
        const X remainder = bernstein_test_remainder<X>(b.second);
        const X half(0.5_x, precision);
        ctx.check([&] { return refines(tensor(Vector<X>{half, half}), b.first(Vector<X>{half, half}) + remainder); },
                  "certified tensor midpoint inclusion");
    }
}

/** @brief Check scalar indexed polynomial invariants after operations that change tensor shape. */
template<class X>
void test_indexed_arity(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateBernsteinPolynomial<X>;
    using M = MultivariateBernsteinPolynomial<X>;
    static_assert(Same<U, BernsteinPolynomial<UniIndex, X>>);
    static_assert(Same<M, BernsteinPolynomial<MultiIndex, X>>);
    static_assert(not Same<U, M>);
    static_assert(Same<typename U::IndexType, UniIndex>);
    static_assert(Same<typename M::IndexType, MultiIndex>);
    static_assert(Same<typename U::template Argument<X>, X>);
    static_assert(Same<typename M::template Argument<X>, Vector<X>>);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    U x = U::coordinate(precision);
    U copied = x;
    copied.set_coefficient(0u, one);
    ctx.check([&] { return same(x(half), half) && same(copied(half), one); }, "indexed polynomial copy owns independent control tensor");
    U p = x.elevate_degree(2u);
    ctx.check([&] { return p.degree() == 2u && p.number_of_terms() == 3u && p.precision() == precision; },
              "indexed polynomial elevation preserves scalar API");
    const auto reduced = p.reduce_degree(1u);
    ctx.check([&] { return reduced.first.degree() == 1u && reduced.first.number_of_terms() == 2u && same(reduced.first(quarter), quarter); }, "indexed polynomial reduction restores scalar shape");
    const auto children = reduced.first.subdivide(half);
    ctx.check([&] { return same(children.first(one), half) && same(children.second(one), one); },
              "indexed polynomial subdivision remains callable");
    U primitive = antiderivative(x);
    ctx.check([&] { return primitive.degree() == 2u && same(primitive(one), half) && same(derivative(primitive)(quarter), quarter); }, "indexed polynomial calculus retains scalar dimension");
    const U shifted = one + x;
    ctx.check([&] { return same(shifted(half), X(1.5_x, precision)); }, "indexed polynomial shared scalar arithmetic");
    const U combined = x + shifted;
    ctx.check([&] { return same(combined(half), X(2u, precision)); }, "indexed polynomial shared binary arithmetic");
    U swept = U::constant(2u, quarter);
    ctx.check([&] { return same(swept.sweep(mag(quarter)), mag(quarter)) && swept.degree() == 2u && same(swept(half), X(0u, precision)); }, "indexed polynomial shared sweep preserves degree");
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, U(static_cast<SizeType>(std::numeric_limits<DegreeType>::max()) + 1u, precision));
}

/** @brief Check native sweeping of an anisotropic tensor control net. */
template<class X>
void test_tensor_sweeping(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    using Raw = typename X::RawType;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const X eighth(0.125_x, precision);
    const MultiIndex degrees{2u, 0u, 1u};
    B p(degrees, precision);
    p.set_coefficient(MultiIndex{0u, 0u, 0u}, eighth);
    p.set_coefficient(MultiIndex{2u, 0u, 0u}, -quarter);
    p.set_coefficient(MultiIndex{1u, 0u, 1u}, one);
    const B original = p;
    const MagType<X> indeterminate_cutoff(Raw::nan(precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.sweep(indeterminate_cutoff));
    ctx.check([&] { return p.degrees() == original.degrees() && same(p[MultiIndex{2u, 0u, 0u}], -quarter) && same(p[MultiIndex{1u, 0u, 1u}], one); }, "invalid cutoff preserves the tensor coefficients");
    const auto discarded = p.sweep(mag(quarter));
    ctx.check([&] { return same(discarded, mag(quarter)); }, "maximum discarded magnitude, not sum");
    ctx.check([&] { return p.degrees() == degrees && p.number_of_terms() == 6u && p.precision() == precision; }, "anisotropic dense shape and precision preserved");
    ctx.check([&] { return same(p[MultiIndex{0u, 0u, 0u}], zero_value) && same(p[MultiIndex{2u, 0u, 0u}], zero_value) && same(p[MultiIndex{1u, 0u, 1u}], one); }, "inclusive cutoff across strided coefficients");
    ctx.check([&] { return same(p(Vector<X>{half, half, half}), quarter); }, "swept tensor evaluation");
    ctx.check([&] { return same(original[MultiIndex{0u, 0u, 0u}], eighth) && same(original[MultiIndex{2u, 0u, 0u}], -quarter); }, "independent original copy");
    ctx.check([&] { return same(p.sweep(mag(quarter)), mag(zero_value)); }, "repeat sweep is idempotent");
    ctx.check([&] { return same(p.sweep(mag(zero_value)), mag(zero_value)) && same(p[MultiIndex{1u, 0u, 1u}], one); }, "zero cutoff preserves nonzero coefficients");
    ctx.check([&] { return same(p.sweep(mag(one)), mag(one)) && p.degrees() == degrees && same(p(Vector<X>{half, half, half}), zero_value); }, "all coefficients swept, shape retained");
    B constant = B::constant(MultiIndex{2u, 0u}, -eighth);
    ctx.check([&] { return same(constant.sweep(mag(quarter)), mag(eighth)) && constant.degrees() == MultiIndex{2u, 0u} && same(constant(Vector<X>{half, half}), zero_value); }, "elevated constant sweep");
    B scalar = B::constant(MultiIndex::zero(0u), quarter);
    ctx.check([&] { return same(scalar.sweep(mag(quarter)), mag(quarter)) && scalar.argument_size() == 0u && scalar.number_of_terms() == 1u && same(scalar[MultiIndex::zero(0u)], zero_value); }, "zero-dimensional constant sweep");
    // A one-axis tensor has the identical coefficient-space sweeping contract.
    using U = UnivariateBernsteinPolynomial<X>;
    U u(2u, precision);
    B v(MultiIndex{2u}, precision);
    for (SizeType i = 0u; i < 3u; ++i) {
        const X coefficient = (i == 1u ? one : -quarter);
        u.set_coefficient(i, coefficient);
        v.set_coefficient(MultiIndex{static_cast<DegreeType>(i)}, coefficient);
    }
    const auto univariate_error = u.sweep(mag(quarter));
    const auto tensor_error = v.sweep(mag(quarter));
    ctx.check([&] { return same(univariate_error, tensor_error); }, "one-axis sweep certificate parity");
    for (SizeType i = 0u; i < 3u; ++i) {
        ctx.check([&] { return same(u[i], v[MultiIndex{static_cast<DegreeType>(i)}]); }, "one-axis control coefficient parity");
    }
}

/** @brief Verify the outward tensor sweeping certificate for uncertain coefficients. */
template<class X>
void test_tensor_validated_sweeping(Testing::Context& ctx, PrecisionType<X> precision) {
    using B = MultivariateBernsteinPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const MultiIndex degrees{1u, 0u, 1u};
    B p(degrees, precision);
    p.set_coefficient(MultiIndex{0u, 0u, 0u}, X(-0.25_x, 0.125_x, precision));
    p.set_coefficient(MultiIndex{1u, 0u, 0u}, X(-2.0_x, 2.0_x, precision));
    p.set_coefficient(MultiIndex{0u, 0u, 1u}, X(0.125_x, 0.25_x, precision));
    const B original = p;
    const auto error = p.sweep(mag(quarter));
    ctx.check([&] { return same(error, mag(quarter)) && same(p[MultiIndex{1u, 0u, 0u}], original[MultiIndex{1u, 0u, 0u}]); }, "whole magnitude retains wide zero-centered interval");
    ctx.check([&] { return same(p[MultiIndex{0u, 0u, 0u}], zero_value) && same(p[MultiIndex{0u, 0u, 1u}], zero_value); }, "discard entire small intervals");
    const X remainder = bernstein_test_remainder<X>(error);
    // Unchanged uncertain coefficients cancel as the same coefficient, not as independent intervals.
    B residual(degrees, precision);
    residual.set_coefficient(MultiIndex{0u, 0u, 0u}, original[MultiIndex{0u, 0u, 0u}]);
    residual.set_coefficient(MultiIndex{0u, 0u, 1u}, original[MultiIndex{0u, 0u, 1u}]);
    ctx.check([&] { return refines(range(residual), remainder); }, "whole-box residual hull included in certificate");
    for (const X& u: {zero_value, half, one}) {
        for (const X& v: {zero_value, half, one}) {
            const Vector<X> point{u, half, v};
            ctx.check([&] { return refines(original(point), p(point) + remainder); }, "tensor point inclusion with discarded remainder");
        }
    }
    const X third(Rational(1, 3), precision);
    B non_dyadic = B::constant(degrees, third);
    const auto non_dyadic_error = non_dyadic.sweep(mag(third));
    ctx.check([&] { return non_dyadic_error.raw() >= bernstein_test_upper(third) && same(non_dyadic[MultiIndex{1u, 0u, 1u}], zero_value); }, "outward non-dyadic discarded magnitude");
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
    suite.add("products and powers approximate DP", [](Testing::Context& ctx) {
        test_products<FloatDPApproximation>(ctx, dp);
    });
    suite.add("products and powers approximate MP128", [](Testing::Context& ctx) {
        test_products<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_mixed_precision_products<FloatMPApproximation>(ctx);
    });
    suite.add("products and powers validated DP", [](Testing::Context& ctx) {
        test_products<FloatDPBounds>(ctx, dp);
        test_validated_products<FloatDPBounds>(ctx, dp);
    });
    suite.add("products and powers validated MP128", [](Testing::Context& ctx) {
        test_products<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_products<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_mixed_precision_products<FloatMPBounds>(ctx);
    });
    suite.add("calculus approximate DP", [](Testing::Context& ctx) {
        test_calculus<FloatDPApproximation>(ctx, dp);
    });
    suite.add("calculus approximate MP128", [](Testing::Context& ctx) {
        test_calculus<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("calculus validated DP", [](Testing::Context& ctx) {
        test_calculus<FloatDPBounds>(ctx, dp);
        test_validated_calculus<FloatDPBounds>(ctx, dp);
    });
    suite.add("calculus validated MP128", [](Testing::Context& ctx) {
        test_calculus<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_calculus<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("basis conversion approximate DP", [](Testing::Context& ctx) {
        test_basis_conversion<FloatDPApproximation>(ctx, dp);
    });
    suite.add("basis conversion approximate MP128", [](Testing::Context& ctx) {
        test_basis_conversion<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("basis conversion validated DP", [](Testing::Context& ctx) {
        test_basis_conversion<FloatDPBounds>(ctx, dp);
        test_validated_basis_conversion<FloatDPBounds>(ctx, dp);
    });
    suite.add("basis conversion validated MP128", [](Testing::Context& ctx) {
        test_basis_conversion<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_basis_conversion<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("composition and affine restriction approximate DP", [](Testing::Context& ctx) {
        test_composition_restriction<FloatDPApproximation>(ctx, dp);
        test_contained_affine_restriction<FloatDPApproximation>(ctx, dp);
    });
    suite.add("composition and affine restriction approximate MP128", [](Testing::Context& ctx) {
        test_composition_restriction<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_contained_affine_restriction<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_mixed_precision_composition_restriction<FloatMPApproximation>(ctx);
    });
    suite.add("composition and affine restriction validated DP", [](Testing::Context& ctx) {
        test_composition_restriction<FloatDPBounds>(ctx, dp);
        test_contained_affine_restriction<FloatDPBounds>(ctx, dp);
        test_validated_composition_restriction<FloatDPBounds>(ctx, dp);
    });
    suite.add("composition and affine restriction validated MP128", [](Testing::Context& ctx) {
        test_composition_restriction<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_contained_affine_restriction<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_composition_restriction<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_mixed_precision_composition_restriction<FloatMPBounds>(ctx);
    });
    suite.add("degree reduction approximate DP", [](Testing::Context& ctx) {
        test_degree_reduction<FloatDPApproximation>(ctx, dp);
    });
    suite.add("degree reduction approximate MP128", [](Testing::Context& ctx) {
        test_degree_reduction<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("degree reduction validated DP", [](Testing::Context& ctx) {
        test_degree_reduction<FloatDPBounds>(ctx, dp);
        test_validated_degree_reduction<FloatDPBounds>(ctx, dp);
    });
    suite.add("degree reduction validated MP128", [](Testing::Context& ctx) {
        test_degree_reduction<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_degree_reduction<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("sweeping approximate DP", [](Testing::Context& ctx) {
        test_sweeping<FloatDPApproximation>(ctx, dp);
    });
    suite.add("sweeping approximate MP128", [](Testing::Context& ctx) {
        test_sweeping<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("sweeping validated DP", [](Testing::Context& ctx) {
        test_sweeping<FloatDPBounds>(ctx, dp);
        test_validated_sweeping<FloatDPBounds>(ctx, dp);
    });
    suite.add("sweeping validated MP128", [](Testing::Context& ctx) {
        test_sweeping<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_sweeping<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("mixed evaluation approximate DP", [](Testing::Context& ctx) {
        test_mixed_evaluation<FloatDPApproximation>(ctx, dp);
    });
    suite.add("mixed evaluation approximate MP128", [](Testing::Context& ctx) {
        test_mixed_evaluation<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_mixed_evaluation_precision<FloatMPApproximation>(ctx);
    });
    suite.add("mixed evaluation validated DP", [](Testing::Context& ctx) {
        test_mixed_evaluation<FloatDPBounds>(ctx, dp);
        test_validated_mixed_evaluation<FloatDPBounds>(ctx, dp);
        test_mixed_paradigm_evaluation(ctx, dp);
    });
    suite.add("mixed evaluation validated MP128", [](Testing::Context& ctx) {
        test_mixed_evaluation<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_mixed_evaluation<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_mixed_evaluation_precision<FloatMPBounds>(ctx);
        test_validated_raw_argument_rounding(ctx);
        test_mixed_paradigm_evaluation(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor native approximate DP", [](Testing::Context& ctx) {
        test_tensor_native<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor native approximate MP128", [](Testing::Context& ctx) {
        test_tensor_native<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor native validated DP", [](Testing::Context& ctx) {
        test_tensor_native<FloatDPBounds>(ctx, dp);
        test_tensor_validated<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor native validated MP128", [](Testing::Context& ctx) {
        test_tensor_native<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor elevation and subdivision approximate DP", [](Testing::Context& ctx) {
        test_tensor_elevation_subdivision<FloatDPApproximation>(ctx, dp);
        test_indexed_arity<FloatDPApproximation>(ctx, dp);
        test_elevation_arity_parity<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor elevation and subdivision approximate MP128", [](Testing::Context& ctx) {
        test_tensor_elevation_subdivision<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_indexed_arity<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_elevation_arity_parity<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_subdivision_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor elevation and subdivision validated DP", [](Testing::Context& ctx) {
        test_tensor_elevation_subdivision<FloatDPBounds>(ctx, dp);
        test_indexed_arity<FloatDPBounds>(ctx, dp);
        test_elevation_arity_parity<FloatDPBounds>(ctx, dp);
        test_validated_elevation_arity_parity<FloatDPBounds>(ctx, dp);
        test_tensor_validated_elevation_subdivision<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor elevation and subdivision validated MP128", [](Testing::Context& ctx) {
        test_tensor_elevation_subdivision<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_indexed_arity<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_elevation_arity_parity<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_elevation_arity_parity<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_elevation_subdivision<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_subdivision_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor mixed evaluation approximate DP", [](Testing::Context& ctx) {
        test_tensor_mixed_evaluation<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor mixed evaluation approximate MP128", [](Testing::Context& ctx) {
        test_tensor_mixed_evaluation<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_mixed_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor mixed evaluation validated DP", [](Testing::Context& ctx) {
        test_tensor_mixed_evaluation<FloatDPBounds>(ctx, dp);
        test_tensor_mixed_paradigm(ctx, dp);
    });
    suite.add("tensor mixed evaluation validated MP128", [](Testing::Context& ctx) {
        test_tensor_mixed_evaluation<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_mixed_paradigm(ctx, MultiplePrecision(128u));
        test_tensor_mixed_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor additive arithmetic approximate DP", [](Testing::Context& ctx) {
        test_tensor_additive_arithmetic<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor additive arithmetic approximate MP128", [](Testing::Context& ctx) {
        test_tensor_additive_arithmetic<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_additive_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor additive arithmetic validated DP", [](Testing::Context& ctx) {
        test_tensor_additive_arithmetic<FloatDPBounds>(ctx, dp);
        test_tensor_validated_additive_arithmetic<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor additive arithmetic validated MP128", [](Testing::Context& ctx) {
        test_tensor_additive_arithmetic<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_additive_arithmetic<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_additive_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor products approximate DP", [](Testing::Context& ctx) {
        test_tensor_products<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor products approximate MP128", [](Testing::Context& ctx) {
        test_tensor_products<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_product_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor products validated DP", [](Testing::Context& ctx) {
        test_tensor_products<FloatDPBounds>(ctx, dp);
        test_tensor_validated_products<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor products validated MP128", [](Testing::Context& ctx) {
        test_tensor_products<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_products<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_product_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor basis conversion approximate DP", [](Testing::Context& ctx) {
        test_tensor_basis_conversion<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor basis conversion approximate MP128", [](Testing::Context& ctx) {
        test_tensor_basis_conversion<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor basis conversion validated DP", [](Testing::Context& ctx) {
        test_tensor_basis_conversion<FloatDPBounds>(ctx, dp);
        test_tensor_validated_basis_conversion<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor basis conversion validated MP128", [](Testing::Context& ctx) {
        test_tensor_basis_conversion<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_basis_conversion<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor calculus approximate DP", [](Testing::Context& ctx) {
        test_tensor_calculus<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor calculus approximate MP128", [](Testing::Context& ctx) {
        test_tensor_calculus<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor calculus validated DP", [](Testing::Context& ctx) {
        test_tensor_calculus<FloatDPBounds>(ctx, dp);
        test_tensor_validated_calculus<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor calculus validated MP128", [](Testing::Context& ctx) {
        test_tensor_calculus<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_calculus<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor composition approximate DP", [](Testing::Context& ctx) {
        test_tensor_composition<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor composition approximate MP128", [](Testing::Context& ctx) {
        test_tensor_composition<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_tensor_composition_precision<FloatMPApproximation>(ctx);
    });
    suite.add("tensor composition validated DP", [](Testing::Context& ctx) {
        test_tensor_composition<FloatDPBounds>(ctx, dp);
        test_tensor_validated_composition<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor composition validated MP128", [](Testing::Context& ctx) {
        test_tensor_composition<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_composition<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_composition_precision<FloatMPBounds>(ctx);
    });
    suite.add("tensor degree reduction approximate DP", [](Testing::Context& ctx) {
        test_tensor_degree_reduction<FloatDPApproximation>(ctx, dp);
        test_reduction_arity_parity<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor degree reduction approximate MP128", [](Testing::Context& ctx) {
        test_tensor_degree_reduction<FloatMPApproximation>(ctx, MultiplePrecision(128u));
        test_reduction_arity_parity<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor degree reduction validated DP", [](Testing::Context& ctx) {
        test_tensor_degree_reduction<FloatDPBounds>(ctx, dp);
        test_reduction_arity_parity<FloatDPBounds>(ctx, dp);
        test_validated_reduction_arity_parity<FloatDPBounds>(ctx, dp);
        test_tensor_validated_degree_reduction<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor degree reduction validated MP128", [](Testing::Context& ctx) {
        test_tensor_degree_reduction<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_reduction_arity_parity<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_validated_reduction_arity_parity<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_degree_reduction<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor sweeping approximate DP", [](Testing::Context& ctx) {
        test_tensor_sweeping<FloatDPApproximation>(ctx, dp);
    });
    suite.add("tensor sweeping approximate MP128", [](Testing::Context& ctx) {
        test_tensor_sweeping<FloatMPApproximation>(ctx, MultiplePrecision(128u));
    });
    suite.add("tensor sweeping validated DP", [](Testing::Context& ctx) {
        test_tensor_sweeping<FloatDPBounds>(ctx, dp);
        test_tensor_validated_sweeping<FloatDPBounds>(ctx, dp);
    });
    suite.add("tensor sweeping validated MP128", [](Testing::Context& ctx) {
        test_tensor_sweeping<FloatMPBounds>(ctx, MultiplePrecision(128u));
        test_tensor_validated_sweeping<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    suite.add("native Bernstein Interval DP", [](Testing::Context& ctx) {
        const auto precision = dp;
        test_validated<FloatDPUpperInterval>(ctx, precision);
        test_validated_elevation_subdivision<FloatDPUpperInterval>(ctx, precision);
        test_validated_arithmetic<FloatDPUpperInterval>(ctx, precision);
        test_validated_products<FloatDPUpperInterval>(ctx, precision);
        test_validated_basis_conversion<FloatDPUpperInterval>(ctx, precision);
        test_validated_composition_restriction<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_products<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_basis_conversion<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_calculus<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_composition<FloatDPUpperInterval>(ctx, precision);
        test_degree_reduction<FloatDPUpperInterval>(ctx, precision);
        test_validated_degree_reduction<FloatDPUpperInterval>(ctx, precision);
        test_tensor_degree_reduction<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_degree_reduction<FloatDPUpperInterval>(ctx, precision);
        test_reduction_arity_parity<FloatDPUpperInterval>(ctx, precision);
        test_validated_reduction_arity_parity<FloatDPUpperInterval>(ctx, precision);
        test_validated_sweeping<FloatDPUpperInterval>(ctx, precision);
        test_tensor_validated_sweeping<FloatDPUpperInterval>(ctx, precision);
    });
    suite.add("native Bernstein Interval MP128", [](Testing::Context& ctx) {
        const auto precision = MultiplePrecision(128u);
        test_validated<FloatMPUpperInterval>(ctx, precision);
        test_validated_elevation_subdivision<FloatMPUpperInterval>(ctx, precision);
        test_validated_arithmetic<FloatMPUpperInterval>(ctx, precision);
        test_validated_products<FloatMPUpperInterval>(ctx, precision);
        test_validated_basis_conversion<FloatMPUpperInterval>(ctx, precision);
        test_validated_composition_restriction<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_products<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_basis_conversion<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_calculus<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_composition<FloatMPUpperInterval>(ctx, precision);
        test_degree_reduction<FloatMPUpperInterval>(ctx, precision);
        test_validated_degree_reduction<FloatMPUpperInterval>(ctx, precision);
        test_tensor_degree_reduction<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_degree_reduction<FloatMPUpperInterval>(ctx, precision);
        test_reduction_arity_parity<FloatMPUpperInterval>(ctx, precision);
        test_validated_reduction_arity_parity<FloatMPUpperInterval>(ctx, precision);
        test_validated_sweeping<FloatMPUpperInterval>(ctx, precision);
        test_tensor_validated_sweeping<FloatMPUpperInterval>(ctx, precision);
        test_mixed_precision_arithmetic<FloatMPUpperInterval>(ctx);
        test_mixed_precision_products<FloatMPUpperInterval>(ctx);
        test_mixed_evaluation_precision<FloatMPUpperInterval>(ctx);
        test_tensor_precision<FloatMPUpperInterval>(ctx);
        test_tensor_subdivision_precision<FloatMPUpperInterval>(ctx);
        test_tensor_mixed_precision<FloatMPUpperInterval>(ctx);
        test_tensor_composition_precision<FloatMPUpperInterval>(ctx);
    });
    return Testing::run_suite(suite, argc, argv);
}
