/***************************************************************************
 *            test_chebyshev_polynomial_linkage.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_chebyshev_polynomial_linkage.cpp
 *  @brief Exercise validated Chebyshev storage from a public-header consumer.
 */

#include <utility>

// Deliberately do not include implementation (.tpl.hpp) headers.
#include "algebra/chebyshev_polynomial.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

namespace {

/** @brief Check copy and move construction and assignment across the library boundary. */
template<class X>
void test_linkage(Testing::Context& ctx, PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using E = Expansion<UniIndex, X>;
    const X one(1u, precision);
    const X coefficient(-0.25_x, 0.5_x, precision);
    U original = U::constant(one);
    original.set_coefficient(2u, coefficient);

    E copied_expansion(original.expansion());
    E moved_expansion(std::move(copied_expansion));
    E assigned_expansion(SizeOne(), precision);
    assigned_expansion = moved_expansion;
    E result_expansion(SizeOne(), precision);
    result_expansion = std::move(assigned_expansion);
    const U reconstructed(result_expansion);
    ctx.check([&] { return same(reconstructed[2u], coefficient); }, "native expansion coefficient");
    ctx.check([&] { return same(reconstructed[0u], one); }, "native expansion constant");

    U copied(original);
    U moved(std::move(copied));
    U assigned(precision);
    assigned = moved;
    U result(precision);
    result = std::move(assigned);
    ctx.check([&] { return result.number_of_terms() == 2u; }, "retained term count");
    ctx.check([&] { return same(result[2u], coefficient); }, "polynomial move preserves uncertain coefficient");
    result.set_coefficient(2u, one);
    ctx.check([&] { return same(original[2u], coefficient); }, "copy is independent");
    ctx.check([&] { return same(result[2u], one); }, "mutated copy");
    ctx.check([&] { return same(result(X(0u, precision)), X(0u, precision)); }, "evaluation of 1+T2 at zero");
}

} // namespace

int main(int argc, char** argv) {
    Testing::Suite suite("chebyshev_polynomial_linkage");
    suite.add("public-header validated DP", [](Testing::Context& ctx) {
        test_linkage<FloatDPBounds>(ctx, dp);
    });
    suite.add("public-header validated MP128", [](Testing::Context& ctx) {
        test_linkage<FloatMPBounds>(ctx, MultiplePrecision(128u));
    });
    return Testing::run_suite(suite, argc, argv);
}
