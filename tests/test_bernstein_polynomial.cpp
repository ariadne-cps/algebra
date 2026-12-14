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
    return Testing::run_suite(suite, argc, argv);
}
