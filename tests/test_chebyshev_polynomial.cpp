/***************************************************************************
 *            test_chebyshev_polynomial.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/*
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Library General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/chebyshev_polynomial.tpl.hpp"
#include "algebra/differential.hpp"
#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"
#include "utility/metaprogramming.hpp"
#include "utility/typedefs.hpp"

using std::cerr;
using std::cout;
using std::endl;
using namespace Ariadne;

extern template Ariadne::Nat Ariadne::Error<Ariadne::FloatMP>::output_places;
extern template Ariadne::Nat Ariadne::Approximation<Ariadne::FloatDP>::output_places;
extern template Ariadne::Nat Ariadne::Approximation<Ariadne::FloatMP>::output_places;

template<class I, class X>
decltype(auto) sup_norm(const Polynomial<I, X>& p) {
    auto r = mag(p.expansion().zero_coefficient());
    for (auto term: p) {
        r += mag(term.coefficient());
    }
    return r;
}

template<class X>
class TestChebyshevPolynomial {
    typedef PrecisionType<X> PR;
    PR pr;

  public:
    TestChebyshevPolynomial(PrecisionType<X> prec);
    Void test();

  private:
    Void test_univariate();
    Void test_multivariate();
};

template<class X>
TestChebyshevPolynomial<X>::TestChebyshevPolynomial(PrecisionType<X> prec)
    : pr(prec) {
}

template<class X>
Void TestChebyshevPolynomial<X>::test() {
    Float<PR>::set_output_places(18);
    FloatBounds<PR>::set_output_places(18);
    FloatApproximation<PR>::set_output_places(8);

    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), pow2(0u), 1);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), pow2(3u), 8);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), powm1(0u), 1);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), powm1(1u), -1);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_univariate());
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_multivariate());
}

namespace {

template<class X>
constexpr bool check_concept() {
    return requires(X c, UnivariateChebyshevPolynomial<X> x) {
        x = +x;
        x = -x;
        x = x + x;
        x = x - x;
        x = x * x;
        x = x + c;
        x = c + x;
        x = x - c;
        x = c - x;
        x = x * c;
        x = c * x;
        x = x / c;
        x = pow(x, 2u);
    };
}

static_assert(check_concept<FloatDPApproximation>());
static_assert(check_concept<FloatMPApproximation>());

} // namespace

template<class X>
Void TestChebyshevPolynomial<X>::test_univariate() {
    UnivariateChebyshevPolynomial<X> one = UnivariateChebyshevPolynomial<X>::constant(1, pr);
    UnivariateChebyshevPolynomial<X> x = UnivariateChebyshevPolynomial<X>::coordinate(pr);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x.degree(), 1u);

    std::function<X(DegreeType)> coefficients = [this](DegreeType i) {
        return X(static_cast<Nat>(i) + 1u, pr);
    };
    UnivariateChebyshevPolynomial<X> generated(2u, coefficients);
    const UnivariateChebyshevPolynomial<X>& cgenerated = generated;
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cgenerated[0u], X(1u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cgenerated[2u], X(3u, pr));

    UnivariateChebyshevPolynomial<X> empty(pr);
    auto x_constant = UnivariateChebyshevPolynomial<X>::constant(X(2u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x_constant[0u], X(2u, pr));
    auto empty_plus_constant = UnivariateChebyshevPolynomial<X>::apply(Add(), empty, X(2u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty_plus_constant[0u], X(2u, pr));
    auto one_plus_constant = UnivariateChebyshevPolynomial<X>::apply(Add(), one, X(2u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), one_plus_constant[0u], X(3u, pr));
    auto x_plus_constant = UnivariateChebyshevPolynomial<X>::apply(Add(), x, X(2u, pr));
    auto left_tail = UnivariateChebyshevPolynomial<X>::apply(Add(), UnivariateChebyshevPolynomial<X>::basis(2u, pr), one);
    auto right_tail = UnivariateChebyshevPolynomial<X>::apply(Add(), one, UnivariateChebyshevPolynomial<X>::basis(2u, pr));
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "left_tail", left_tail);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "right_tail", right_tail);

    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x", x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "-x", -x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x*x", x * x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x*x*x", x * x * x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x*x*x*x", x * x * x * x);

    X y(-0.75_dy, pr);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(empty, y), X(0u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x_plus_constant(y), y + X(2u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (+x)(y), x(y));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x(y), (y));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x)(y), (y * y));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * x)(y), (y * y * y));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * x * x)(y), (y * y * y * y));

    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), UnivariateChebyshevPolynomial<X>::basis(0u, pr), one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), UnivariateChebyshevPolynomial<X>::basis(1u, pr), x);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), UnivariateChebyshevPolynomial<X>::basis(2u, pr), x * x * 2 - 1);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), UnivariateChebyshevPolynomial<X>::basis(3u, pr), x * x * x * 4 - x * 3);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), UnivariateChebyshevPolynomial<X>::basis(4u, pr), x * x * x * x * 8 - x * x * 8 + 1);

    UnivariatePolynomial<X> p = UnivariatePolynomial<X>::coordinate(pr);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "p", p);

    ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), "pnorm(x^4-x^2)=" << sup_norm(p * p * p * p - p * p) << "\n");
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sup_norm(x * x), 1.0_dy);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sup_norm(pow(x, 4u)), 1.0_dy);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sup_norm(pow(x, 4) - pow(x, 2)), 0.25_dy);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sup_norm(x * x * x * x - x * x), 0.25_dy);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sup_norm(3 * x * x * x * x - 2 * x * x - 1), 1.75_dy);
    ARIADNE_ALGEBRA_DECIDED_REL_CTX(AlgebraTesting::context(), sup_norm(3 * x * x * x * x - 2 * x * x - 1), <=, sup_norm(3 * p * p * p * p - 2 * p * p - 1));
    //    std::cout << "pnorm(3x^4-2x^2-1)=sup_norm("<<(X(3,pr)*p*p*p*p-X(2,pr)*p*p-X(1,pr)) << ")=" << sup_norm(X(3,pr)*p*p*p*p-X(2,pr)*p*p-X(1,pr)) << "\n";
    // Blank diagnostic omitted.
}

template<class X>
Void TestChebyshevPolynomial<X>::test_multivariate() {
    MultivariateChebyshevPolynomial<X> one = MultivariateChebyshevPolynomial<X>::constant(2u, 1, pr);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), one.zero_coefficient(), X(0u, pr));
    MultivariateChebyshevPolynomial<X> x = MultivariateChebyshevPolynomial<X>::coordinate(2u, 0u, pr);
    MultivariateChebyshevPolynomial<X> y = MultivariateChebyshevPolynomial<X>::coordinate(2u, 1u, pr);
    auto multivariate_constant = MultivariateChebyshevPolynomial<X>::constant(2u, X(2u, pr));
    auto multivariate_basis = MultivariateChebyshevPolynomial<X>::basis(2u, 0u, 2u, pr);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_constant", multivariate_constant);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_basis", multivariate_basis);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "-x", -x);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), multivariate_constant.sup_norm());

    MultivariateChebyshevPolynomial<X> multivariate_empty(2u, pr);
    auto multivariate_empty_plus = MultivariateChebyshevPolynomial<X>::apply(Add(), multivariate_empty, X(2u, pr));
    auto multivariate_one_plus = MultivariateChebyshevPolynomial<X>::apply(Add(), one, X(2u, pr));
    auto multivariate_x_plus = MultivariateChebyshevPolynomial<X>::apply(Add(), x, X(2u, pr));
    auto multivariate_scaled = MultivariateChebyshevPolynomial<X>::apply(Mul(), x, X(2u, pr));
    auto multivariate_empty_scaled = MultivariateChebyshevPolynomial<X>::apply(Mul(), multivariate_empty, X(2u, pr));
    auto multivariate_empty_product = MultivariateChebyshevPolynomial<X>::apply(Mul(), multivariate_empty, x);
    auto multivariate_zero = MultivariateChebyshevPolynomial<X>::constant(2u, X(0u, pr));
    auto multivariate_zero_product = MultivariateChebyshevPolynomial<X>::apply(Mul(), multivariate_zero, x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_empty_plus", multivariate_empty_plus);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_one_plus", multivariate_one_plus);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_empty_scaled", multivariate_empty_scaled);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "multivariate_zero_product", multivariate_zero_product);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_empty_product.sup_norm(), mag(X(0u, pr)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_zero_product.sup_norm(), mag(X(0u, pr)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), MultivariateChebyshevPolynomial<X>::apply(Add(), x, MultivariateChebyshevPolynomial<X>::coordinate(3u, 0u, pr)));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), MultivariateChebyshevPolynomial<X>::apply(Mul(), x, MultivariateChebyshevPolynomial<X>::coordinate(3u, 0u, pr)));
    auto xy = MultivariateChebyshevPolynomial<X>::apply(Add(), x, y);
    auto yx = MultivariateChebyshevPolynomial<X>::apply(Add(), y, x);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "xy", xy);
    ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "yx", yx);

    Vector<X> v({0.5, -0.75}, pr);
    Vector<X> wrong_dimension(1u, X(0u, pr));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), x(wrong_dimension));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_empty(v), X(0u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_empty_product(v), X(0u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x(v), v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_x_plus(v), v[0] + X(2u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate_scaled(v), X(2u, pr) * v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (+x)(v), x(v));
    auto xx = MultivariateChebyshevPolynomial<X>::apply(Mul(), x, x);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), xx.sup_norm(), mag(X(1u, pr)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), xx(v), v[0] * v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * x)(v), v[0] * v[0] * v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * x * x)(v), v[0] * v[0] * v[0] * v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), pow(x, 3)(v), pow(v[0], 3));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), pow(x, 4)(v), pow(v[0], 4));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * x * x - x * x)(v), v[0] * v[0] * v[0] * v[0] - v[0] * v[0]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (pow(x, 4) - pow(x, 2))(v), pow(v[0], 4) - pow(v[0], 2));

    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), y(v), v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (y * y)(v), v[1] * v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (y * y * y)(v), v[1] * v[1] * v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (y * y * y * y)(v), v[1] * v[1] * v[1] * v[1]);

    assert(v.size() == 2);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), ((x + y) * (x - y))(v), v[0] * v[0] - v[1] * v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * y)(v), v[0] * v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * x * y)(v), v[0] * v[0] * v[1]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x * y * y)(v), v[0] * v[1] * v[1]);
}

namespace {

//! \brief Check zero arithmetic and structural degree without a common basis representation.
template<class X>
void test_zero_and_degree(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const U empty(precision);
    const U constant = U::constant(X(3u, precision));
    const U basis = U::basis(3u, precision);
    const X point(-0.5_dy, precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty.degree(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), constant.degree(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), basis.degree(), 3u);
    for (const auto& zero: {empty * basis, basis * empty, empty * empty,
                            empty * constant, constant * empty, sqr(empty)}) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.degree(), 0u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.precision(), precision);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(zero, point), X(0u, precision));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.sup_norm(), mag(X(0u, precision)));
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (empty + basis)(point), basis(point));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (basis - empty)(point), basis(point));

    const V vector_empty(2u, precision);
    const V vector_constant = V::constant(2u, X(3u, precision));
    const V first = V::basis(2u, 0u, 3u, precision);
    const V second = V::basis(2u, 1u, 2u, precision);
    const Vector<X> argument{X(-0.5_dy, precision), X(0.25_dy, precision)};
    const V mixed = first * second;
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), vector_empty.degree(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), vector_constant.degree(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (first + second).degree(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed.degree(), 5u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed(argument), first(argument) * second(argument));
    for (const auto& zero: {vector_empty * mixed, mixed * vector_empty, vector_empty * vector_empty, sqr(vector_empty)}) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.degree(), 0u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.argument_size(), 2u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.precision(), precision);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero(argument), X(0u, precision));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), zero.sup_norm(), mag(X(0u, precision)));
    }
}

//! \brief Construct and edit native coefficients without violating merge order.
template<class X>
void test_native_coefficients(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X one(1u, precision);
    const X zero(0u, precision);
    const X two_value(2u, precision);
    const X point(0.5_dy, precision);
    Expansion<UniIndex, X> univariate_terms(SizeOne(), precision);
    univariate_terms.append(UniIndex(3u), two_value);
    univariate_terms.append(UniIndex(0u), one);
    U univariate(univariate_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate[1u], zero);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate(point), X(-1, precision));
    univariate.set_coefficient(2u, one);
    univariate.set_coefficient(0u, two_value);
    univariate.set_coefficient(1u, univariate[3u]);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate[3u], two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), univariate(point), X(0.5_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (univariate + U::coordinate(precision))(point), one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U(univariate.expansion())(point), X(0.5_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U(univariate_terms)(point), X(-1, precision));
    univariate_terms.append(UniIndex(3u), one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), U{univariate_terms});

    const MultiIndex constant_index = MultiIndex::zero(2u);
    const MultiIndex x_index = MultiIndex::unit(2u, 0u);
    const MultiIndex y_index = MultiIndex::unit(2u, 1u);
    const MultiIndex mixed_index{2u, 1u};
    const Vector<X> argument{point, X(-0.25_dy, precision)};
    Expansion<MultiIndex, X> multivariate_terms(2u, precision);
    multivariate_terms.append(mixed_index, two_value);
    multivariate_terms.append(constant_index, one);
    V multivariate(multivariate_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate[y_index], zero);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V::basis(mixed_index, precision)(argument), X(0.125_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate(argument), X(1.25_dy, precision));
    multivariate.set_coefficient(x_index, one);
    multivariate.set_coefficient(y_index, multivariate[mixed_index]);
    multivariate.set_coefficient(constant_index, two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate[mixed_index], two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), multivariate(argument), X(2.25_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (multivariate + V::coordinate(2u, 0u, precision))(argument), X(2.75_dy, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), multivariate + V::coordinate(1u, 0u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V(multivariate.expansion())(argument), X(2.25_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V(multivariate_terms)(argument), X(1.25_dy, precision));
    const MultiIndex invalid_index = MultiIndex::zero(3u);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), multivariate[invalid_index]);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), multivariate.set_coefficient(invalid_index, one));
    multivariate_terms.append(mixed_index, one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V{multivariate_terms});
}

//! \brief Verify scalar dispatch, zero and halving for either Chebyshev representation.
template<class P, class X, class A>
void check_scalar_dispatch(const P& polynomial, const X& scalar, const A& point, const X& expected) {
    const auto precision = scalar.precision();
    const X zero_value(0u, precision);
    const auto ctx_value = [&](const P& result, const X& value) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(result, point), value);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result.precision(), precision);
    };
    ctx_value(+polynomial, expected);
    ctx_value(-polynomial, -expected);
    ctx_value(polynomial + scalar, expected + scalar);
    ctx_value(scalar + polynomial, scalar + expected);
    ctx_value(polynomial - scalar, expected - scalar);
    ctx_value(scalar - polynomial, scalar - expected);
    ctx_value(polynomial * scalar, expected * scalar);
    ctx_value(scalar * polynomial, scalar * expected);
    ctx_value(polynomial / scalar, expected / scalar);
    ctx_value(hlf(polynomial), hlf(expected));
    const P empty = nul(polynomial);
    ctx_value(empty, zero_value);
    ctx_value(hlf(empty), zero_value);
    ctx_value(empty + scalar, scalar);
    ctx_value(empty - scalar, -scalar);
    ctx_value(scalar - empty, scalar);
    ctx_value(empty * scalar, zero_value);
    ctx_value(empty / scalar, zero_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty.number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty.degree(), 0u);
    P edited = polynomial;
    edited += scalar;
    ctx_value(edited, expected + scalar);
    edited -= scalar;
    ctx_value(edited, expected);
    edited *= scalar;
    ctx_value(edited, expected * scalar);
    edited /= scalar;
    ctx_value(edited, expected);
    ctx_value(polynomial, expected);
}

//! \brief Exercise the native scalar algebra and invalid basis indices at both precisions.
template<class X>
void test_scalar_dispatch_and_basis(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X scalar(2u, precision);
    const X point(0.5_dy, precision);
    const U univariate = U::basis(2u, precision) + U::coordinate(precision) + scalar;
    check_scalar_dispatch(univariate, scalar, point, X(2u, precision));
    const Vector<X> argument{point, X(-0.25_dy, precision)};
    const V multivariate = V::basis(MultiIndex{2u, 1u}, precision) + V::coordinate(2u, 0u, precision) + scalar;
    check_scalar_dispatch(multivariate, scalar, argument, X(2.625_dy, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), nul(multivariate).argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), hlf(multivariate).argument_size(), 2u);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V::basis(2u, 2u, 1u, precision));
    if constexpr (std::numeric_limits<SizeType>::max() > std::numeric_limits<DegreeType>::max()) {
        const SizeType invalid_degree = static_cast<SizeType>(std::numeric_limits<DegreeType>::max()) + 1u;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), U::basis(invalid_degree, precision));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V::basis(2u, 0u, invalid_degree, precision));
    }
}

//! \brief Check degree limits without evaluating high-degree basis polynomials.
template<class X>
void test_degree_limits(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    const X one(1u, precision);
    const X zero_value(0u, precision);
    const U top = U::basis(limit, precision);
    const U coordinate = U::coordinate(precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), top * coordinate);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), coordinate * top);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (nul(top) * top).degree(), 0u);
    const U unchanged = top * U::constant(one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), unchanged.degree(), limit);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), unchanged[limit], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), unchanged[0u], zero_value);
    constexpr SizeType outside = static_cast<SizeType>(limit) + 1u;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), static_cast<void>(top[outside]));
    U edited_top = top;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), edited_top.set_coefficient(outside, zero_value));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), edited_top.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), edited_top[limit], one);

    const MultiIndex top_index{limit, 0u};
    const MultiIndex overflow_index{limit, 1u};
    const V first = V::basis(top_index, precision);
    const V x = V::coordinate(2u, 0u, precision);
    const V y = V::coordinate(2u, 1u, precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), first.degree(), limit);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), first * x);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), first * y);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), y * first);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V::basis(overflow_index, precision));
    V edited = first;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), edited.set_coefficient(overflow_index, one));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), edited.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), edited[top_index], one);
    Expansion<MultiIndex, X> invalid(2u, precision);
    invalid.append(overflow_index, one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V{invalid});
    const V retained = first * V::constant(2u, one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), retained.degree(), limit);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), retained[top_index], one);
    const V boundary = V::basis(MultiIndex{static_cast<DegreeType>(limit - 1u), 0u}, precision) * y;
    const MultiIndex boundary_index{static_cast<DegreeType>(limit - 1u), 1u};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), boundary.degree(), limit);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), boundary[boundary_index], one);
}

//! \brief The generator must visit the maximum degree exactly once and terminate.
void test_maximum_degree_generator() {
    using X = FloatDPApproximation;
    using U = UnivariateChebyshevPolynomial<X>;
    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    SizeType last_visits = 0u;
    std::function<X(DegreeType)> generator = [&](DegreeType index) {
        if (index == limit) {
            ++last_visits;
        }
        // Fail promptly rather than looping forever if a narrow counter wraps.
        ARIADNE_PRECONDITION(last_visits == 0u || index == limit);
        return X(index == limit ? 1u : 0u, dp);
    };
    const U generated(limit, generator);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), last_visits, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), generated.number_of_terms(), static_cast<SizeType>(limit) + 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), generated.degree(), limit);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), generated[limit], X(1u, dp));
}

//! \brief Check enclosure inclusion and tightness for independent interval coefficients.
template<class X>
void test_validated_coefficients(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X one(1u, precision);
    const X zero_value(0u, precision);
    const X uncertain(2.0_x, 3.0_x, precision);
    const X crosses_zero(-1.0_x, 1.0_x, precision);
    const X point(0.5_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };

    // p(t) = 1 + b T_1(t) + a T_2(t), a in [2,3], b in [-1,1].
    Expansion<UniIndex, X> univariate_terms(SizeOne(), precision);
    univariate_terms.append(UniIndex(2u), uncertain);
    univariate_terms.append(UniIndex(0u), one);
    U univariate(univariate_terms);
    univariate.set_coefficient(1u, crosses_zero);
    check_bounds(univariate[1u], crosses_zero);
    check_bounds(univariate[2u], uncertain);
    check_bounds(univariate[3u], zero_value);
    check_bounds(evaluate(univariate, point), X(-1.0_x, 0.5_x, precision));
    check_bounds(evaluate(univariate, X(-1, precision)), X(2.0_x, 5.0_x, precision));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), univariate.sup_norm(), mag(X(5u, precision)));
    check_bounds(evaluate(nul(univariate), point), zero_value);
    check_bounds(evaluate(hlf(univariate), point), X(-0.5_x, 0.25_x, precision));
    check_bounds(evaluate(univariate + one, point), X(0.0_x, 1.5_x, precision));
    check_bounds(evaluate(-univariate, point), X(-0.5_x, 1.0_x, precision));
    check_bounds(evaluate(univariate * X(2u, precision), point), X(-2.0_x, 1.0_x, precision));

    // T_1 T_2 = (T_3+T_1)/2; T_1 T_1 = (T_2+T_0)/2.
    const U product = univariate * U::coordinate(precision);
    check_bounds(product[0u], X(-0.5_x, 0.5_x, precision));
    check_bounds(product[1u], X(2.0_x, 2.5_x, precision));
    check_bounds(product[2u], X(-0.5_x, 0.5_x, precision));
    check_bounds(product[3u], X(1.0_x, 1.5_x, precision));
    const X product_value = evaluate(product, point);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(-0.5_x, 0.25_x, precision), product_value);
    check_bounds(product_value, X(-1.25_x, 1.0_x, precision));
    const X three(3u, precision);
    const U divided = univariate / three;
    const X reconstructed = evaluate(divided * three, point);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(-1.0_x, 0.5_x, precision), reconstructed);

    // q(s,t) = 1 + a T_2(s)T_1(t) + b T_1(s).
    const MultiIndex mixed_index{2u, 1u};
    const MultiIndex x_index{1u, 0u};
    const Vector<X> argument{point, X(-0.25_x, precision)};
    Expansion<MultiIndex, X> multivariate_terms(2u, precision);
    multivariate_terms.append(mixed_index, uncertain);
    multivariate_terms.append(MultiIndex::zero(2u), one);
    V multivariate(multivariate_terms);
    multivariate.set_coefficient(x_index, crosses_zero);
    check_bounds(multivariate[mixed_index], uncertain);
    check_bounds(multivariate[x_index], crosses_zero);
    check_bounds(evaluate(multivariate, argument), X(0.75_x, 1.875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), multivariate.sup_norm(), mag(X(5u, precision)));
    check_bounds(evaluate(hlf(multivariate), argument), X(0.375_x, 0.9375_x, precision));
    check_bounds(evaluate(nul(multivariate), argument), zero_value);
    check_bounds(evaluate(multivariate + one, argument), X(1.75_x, 2.875_x, precision));

    const V tensor_product = multivariate * V::coordinate(2u, 1u, precision);
    const MultiIndex sum_index{2u, 2u};
    const MultiIndex difference_index{2u, 0u};
    const MultiIndex cross_index{1u, 1u};
    const MultiIndex y_index{0u, 1u};
    check_bounds(tensor_product[sum_index], X(1.0_x, 1.5_x, precision));
    check_bounds(tensor_product[difference_index], X(1.0_x, 1.5_x, precision));
    check_bounds(tensor_product[cross_index], crosses_zero);
    check_bounds(tensor_product[y_index], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor_product.number_of_terms(), 4u);
    const X tensor_value = evaluate(tensor_product, argument);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(-0.46875_x, -0.1875_x, precision), tensor_value);
    check_bounds(tensor_value, X(-0.6875_x, 0.03125_x, precision));
    const X tensor_reconstructed = evaluate((multivariate / three) * three, argument);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(0.75_x, 1.875_x, precision), tensor_reconstructed);
    const V copied(multivariate.expansion());
    check_bounds(evaluate(copied, argument), X(0.75_x, 1.875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), copied.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), copied.argument_size(), 2u);
}

//! \brief Mixed raw arguments must retain validated coefficient enclosures.
template<class X>
void test_mixed_evaluation(PrecisionType<X> precision) {
    using F = Float<PrecisionType<X>>;
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X one(1u, precision);
    const X uncertain(2.0_x, 3.0_x, precision);
    const X crosses_zero(-1.0_x, 1.0_x, precision);
    const F raw_point(0.5_x, precision);
    const X box(0.25_x, 0.5_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };

    U p(precision);
    p.set_coefficient(0u, one);
    p.set_coefficient(1u, crosses_zero);
    p.set_coefficient(2u, uncertain);
    static_assert(Same<decltype(evaluate(p, raw_point)), X>);
    check_bounds(evaluate(p, raw_point), X(-1.0_x, 0.5_x, precision));
    check_bounds(evaluate(p, X(raw_point)), evaluate(p, raw_point));
    check_bounds(evaluate(p, box), X(-2.125_x, 0.5_x, precision));
    check_bounds(evaluate(U::basis(3u, precision), raw_point), X(-1, precision));
    check_bounds(evaluate(U(precision), raw_point), X(0u, precision));
    check_bounds(evaluate(U::constant(uncertain), raw_point), uncertain);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p, raw_point).precision(), precision);

    V q(2u, precision);
    q.set_coefficient(MultiIndex{0u, 0u}, one);
    q.set_coefficient(MultiIndex{1u, 0u}, crosses_zero);
    q.set_coefficient(MultiIndex{2u, 1u}, uncertain);
    const Vector<F> argument{raw_point, F(-0.25_x, precision)};
    const Vector<X> native_argument{X(raw_point), X(-0.25_x, precision)};
    const Vector<X> box_argument{box, X(-0.25_x, precision)};
    static_assert(Same<decltype(evaluate(q, argument)), X>);
    check_bounds(evaluate(q, argument), X(0.75_x, 1.875_x, precision));
    check_bounds(evaluate(q, native_argument), evaluate(q, argument));
    check_bounds(evaluate(q, box_argument), X(0.75_x, 2.15625_x, precision));
    check_bounds(evaluate(V(2u, precision), argument), X(0u, precision));
    check_bounds(evaluate(V::constant(2u, uncertain), argument), uncertain);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(q, argument).precision(), precision);
    const Vector<F> wrong_argument(1u, raw_point);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), evaluate(q, wrong_argument));
    const Vector<F> empty_argument(0u, F(0u, precision));
    check_bounds(evaluate(V(0u, precision), empty_argument), X(0u, precision));
    check_bounds(evaluate(V::constant(0u, uncertain), empty_argument), uncertain);
}

//! \brief Verify certified unit-domain ranges independently of interval recurrence evaluation.
template<class X>
void test_validated_range(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X constant(10.0_x, 11.0_x, precision);
    const X uncertain(-2.0_x, 3.0_x, precision);
    const X crosses_zero(-1.0_x, 1.0_x, precision);
    const X expected(6.0_x, 15.0_x, precision);
    const auto check_bounds = [&](const X& actual, const X& enclosure) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, enclosure, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, enclosure);
    };

    U p(precision);
    p.set_coefficient(2u, uncertain);
    p.set_coefficient(0u, constant);
    p.set_coefficient(1u, crosses_zero);
    p.set_coefficient(5u, zero_value);
    static_assert(Same<decltype(range(p)), X>);
    check_bounds(p.range(), expected);
    check_bounds(range(p), expected);
    check_bounds(range(U(precision)), zero_value);
    check_bounds(range(U::constant(constant)), constant);
    check_bounds(range(U::basis(4u, precision)), X(-1.0_x, 1.0_x, precision));
    check_bounds(range(-p), X(-15.0_x, -6.0_x, precision));
    check_bounds(range(hlf(p)), X(3.0_x, 7.5_x, precision));
    for (const X& point: {X(-1, precision), X(-0.5_x, precision), zero_value, X(0.5_x, precision), one}) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, point), range(p));
    }
    // Natural interval recurrence on a whole box may overestimate even T_4.
    const U t4 = U::basis(4u, precision);
    const X unit(-1.0_x, 1.0_x, precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, range(t4), evaluate(t4, unit));
    ARIADNE_ALGEBRA_DECIDED_NOT_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(t4, unit), range(t4));

    V q(2u, precision);
    q.set_coefficient(MultiIndex{2u, 1u}, uncertain);
    q.set_coefficient(MultiIndex{0u, 0u}, constant);
    q.set_coefficient(MultiIndex{1u, 0u}, crosses_zero);
    q.set_coefficient(MultiIndex{0u, 5u}, zero_value);
    static_assert(Same<decltype(range(q)), X>);
    check_bounds(q.range(), expected);
    check_bounds(range(q), expected);
    check_bounds(range(V(2u, precision)), zero_value);
    check_bounds(range(V::constant(2u, constant)), constant);
    check_bounds(range(V::basis(MultiIndex{2u, 4u}, precision)), unit);
    check_bounds(range(-q), X(-15.0_x, -6.0_x, precision));
    check_bounds(range(hlf(q)), X(3.0_x, 7.5_x, precision));
    check_bounds(range(V(0u, precision)), zero_value);
    check_bounds(range(V::constant(0u, constant)), constant);
    for (const X& s: {X(-1, precision), zero_value, X(0.5_x, precision), one}) {
        for (const X& t: {X(-1, precision), X(-0.25_x, precision), one}) {
            const Vector<X> point{s, t};
            ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(q, point), range(q));
        }
    }
    // Non-dyadic coefficients require outward rounding in the radius and endpoints.
    const X third = one / X(3u, precision);
    const X exact_enclosure = X(2u, precision) / X(3u, precision);
    const X exact_upper = X(4u, precision) / X(3u, precision);
    const X rational_range = [&]() {
        if constexpr (Same<X, FloatUpperInterval<PrecisionType<X>>>) {
            return X(exact_enclosure.lower_bound(), exact_upper.upper_bound());
        } else {
            return X(exact_enclosure.lower_raw(), exact_upper.upper_raw());
        }
    }();
    const U non_dyadic = U::constant(one) + third * U::coordinate(precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, rational_range, range(non_dyadic));
    const V non_dyadic_tensor = V::constant(2u, one) + third * V::basis(MultiIndex{1u, 1u}, precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, rational_range, range(non_dyadic_tensor));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), range(p).precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), range(q).precision(), precision);
}

//! \brief Check both univariate basis conversions with exact dyadic coefficients.
template<class X>
void test_univariate_basis_conversion(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using M = UnivariatePolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X point(0.5_x, precision);
    const M empty_monomial(SizeOne(), zero_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U::from_monomial(empty_monomial).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U(precision).to_monomial().number_of_terms(), 0u);
    const U constant = U::constant(X(-3, precision));
    const M monomial_constant = constant.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial_constant[UniIndex(0u)], X(-3, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U::from_monomial(monomial_constant)[0u], X(-3, precision));

    // T_4(x) = 8*x^4 - 8*x^2 + 1 even when a higher zero mode is stored.
    Expansion<UniIndex, X> scalar_terms(SizeOne(), precision);
    scalar_terms.append(UniIndex(4u), one);
    scalar_terms.append(UniIndex(5u), zero_value);
    const U scalar(scalar_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.degree(), 5u);
    const M t4 = scalar.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4[UniIndex(4u)], X(8u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4[UniIndex(2u)], X(-8, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4[UniIndex(0u)], one);
    const U t4_roundtrip = U::from_monomial(t4);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4_roundtrip.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), t4_roundtrip[4u], one);

    // x^4 = (T_4 + 4*T_2 + 3*T_0)/8.
    M power(SizeOne(), zero_value);
    power.expansion().append(UniIndex(4u), one);
    const U converted_power = U::from_monomial(power);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[0u], X(0.375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[2u], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[4u], X(0.125_x, precision));
    const M power_roundtrip = converted_power.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), power_roundtrip.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), power_roundtrip[UniIndex(4u)], one);

    // Unsorted source with a repeated degree: 8*x^3 - 3*x - 1.
    M sparse(SizeOne(), zero_value);
    sparse.expansion().append(UniIndex(1u), X(-3, precision));
    sparse.expansion().append(UniIndex(3u), X(5u, precision));
    sparse.expansion().append(UniIndex(0u), X(-1, precision));
    sparse.expansion().append(UniIndex(3u), X(3u, precision));
    const U converted = U::from_monomial(sparse);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted[0u], X(-1, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted[1u], X(3u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted[3u], X(2u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted[2u], zero_value);
    const M roundtrip = converted.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), horner_evaluate(roundtrip.expansion(), point), X(-1.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(converted, point), X(-1.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), roundtrip.expansion().zero_coefficient().precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sparse.number_of_terms(), 4u);
}

//! \brief Validated conversion encloses the same family, possibly losing dependencies.
template<class X>
void test_validated_univariate_basis_conversion(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using M = UnivariatePolynomial<X>;
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    U p(precision);
    p.set_coefficient(2u, a);
    p.set_coefficient(0u, b);
    const M monomial = p.to_monomial();
    check_bounds(monomial[UniIndex(2u)], X(4.0_x, 6.0_x, precision));
    check_bounds(monomial[UniIndex(0u)], X(-4.0_x, -1.0_x, precision));
    const U recovered = U::from_monomial(monomial);
    check_bounds(recovered[2u], a);
    check_bounds(recovered[0u], X(-2.0_x, 2.0_x, precision));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, b, recovered[0u]);
    for (const X& point: {X(-1, precision), X(-0.5_x, precision), X(0u, precision), X(0.5_x, precision), X(1u, precision)}) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, point), horner_evaluate(monomial.expansion(), point));
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, point), evaluate(recovered, point));
    }
    const X third = X(1u, precision) / X(3u, precision);
    M non_dyadic(SizeOne(), X(0u, precision));
    non_dyadic.expansion().append(UniIndex(2u), third);
    const U converted = U::from_monomial(non_dyadic);
    const X sixth = X(1u, precision) / X(6u, precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, sixth, converted[0u]);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, sixth, converted[2u]);
    const M restored = converted.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, third, restored[UniIndex(2u)]);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(0u, precision), restored[UniIndex(0u)]);
}

//! \brief Check tensor basis coefficients, round trips, dimensions and evaluation.
template<class X>
void test_tensor_basis_conversion(PrecisionType<X> precision) {
    using V = MultivariateChebyshevPolynomial<X>;
    using M = MultivariatePolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const MultiIndex i23{2u, 3u};
    const MultiIndex i21{2u, 1u};
    const MultiIndex i03{0u, 3u};
    const MultiIndex i01{0u, 1u};
    const MultiIndex i00{0u, 0u};
    const V empty(3u, precision);
    const M empty_monomial = empty.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty_monomial.argument_size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V::from_monomial(empty_monomial).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V::from_monomial(empty_monomial).argument_size(), 3u);
    const M scalar = V::constant(0u, X(-3, precision)).to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.argument_size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V::from_monomial(scalar)[MultiIndex::zero(0u)], X(-3, precision));

    // T_2(x) T_3(y) = 8*x^2*y^3 - 6*x^2*y - 4*y^3 + 3*y.
    const MultiIndex zero_mode{1u, 4u};
    Expansion<MultiIndex, X> tensor_terms(2u, precision);
    tensor_terms.append(i23, one);
    tensor_terms.append(zero_mode, zero_value);
    const V tensor(tensor_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor.number_of_terms(), 2u);
    const M monomial = tensor.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial[i23], X(8u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial[i21], X(-6, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial[i03], X(-4, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), monomial[i01], X(3u, precision));
    const V recovered = V::from_monomial(monomial);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), recovered.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), recovered[i23], one);

    // x^2*y^3 = (T_2(x)+1)*(T_3(y)+3*T_1(y))/8.
    M power(2u, zero_value);
    power.expansion().append(i23, one);
    const V converted_power = V::from_monomial(power);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[i23], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[i21], X(0.375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[i03], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted_power[i01], X(0.375_x, precision));
    const M restored = converted_power.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restored.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restored[i23], one);

    // Unsorted terms, duplicate source indices, and a shared basis degree.
    M sparse(2u, zero_value);
    sparse.expansion().append(i00, X(3u, precision));
    sparse.expansion().append(i23, one);
    sparse.expansion().append(i21, X(2u, precision));
    sparse.expansion().append(i23, one);
    sparse.expansion().append(zero_mode, zero_value);
    const V converted = V::from_monomial(sparse);
    const Vector<X> point{X(0.5_x, precision), X(-0.5_x, precision)};
    const X expected(2.6875_x, precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(converted, point), expected);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), power_evaluate(converted.to_monomial().expansion(), point), expected);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted.degree(), 5u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), converted.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sparse.number_of_terms(), 5u);
    // Exercise ordering of the converted terms in existing merge arithmetic.
    const V shifted = converted + V::constant(2u, one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(shifted, point), expected + one);

    const MultiIndex high{std::numeric_limits<DegreeType>::max(), 1u};
    M invalid(2u, zero_value);
    invalid.expansion().append(high, one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), V::from_monomial(invalid));
}

//! \brief Non-singleton tensor coefficients retain their enclosure after conversion.
template<class X>
void test_validated_tensor_basis_conversion(PrecisionType<X> precision) {
    using V = MultivariateChebyshevPolynomial<X>;
    using M = MultivariatePolynomial<X>;
    const MultiIndex mixed{2u, 1u};
    const MultiIndex y_index{0u, 1u};
    const MultiIndex origin{0u, 0u};
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    V p(2u, precision);
    p.set_coefficient(mixed, a);
    p.set_coefficient(origin, b);
    const M monomial = p.to_monomial();
    check_bounds(monomial[mixed], X(4.0_x, 6.0_x, precision));
    check_bounds(monomial[y_index], X(-3.0_x, -2.0_x, precision));
    check_bounds(monomial[origin], b);
    const V recovered = V::from_monomial(monomial);
    check_bounds(recovered[mixed], a);
    check_bounds(recovered[y_index], X(-1.0_x, 1.0_x, precision));
    check_bounds(recovered[origin], b);
    for (const X& x: {X(-1, precision), X(0u, precision), X(0.5_x, precision), X(1u, precision)}) {
        for (const X& y: {X(-1, precision), X(0.25_x, precision), X(1u, precision)}) {
            const Vector<X> point{x, y};
            ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, point), power_evaluate(monomial.expansion(), point));
            ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, point), evaluate(recovered, point));
        }
    }
    const X third = X(1u, precision) / X(3u, precision);
    M non_dyadic(2u, X(0u, precision));
    non_dyadic.expansion().append(MultiIndex{2u, 2u}, third);
    const V converted = V::from_monomial(non_dyadic);
    const X twelfth = X(1u, precision) / X(12u, precision);
    const MultiIndex i22{2u, 2u};
    const MultiIndex i20{2u, 0u};
    const MultiIndex i02{0u, 2u};
    for (const auto& index: {i22, i20, i02, origin}) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, twelfth, converted[index]);
    }
    const M restored = converted.to_monomial();
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, third, restored[i22]);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(0u, precision), restored[origin]);
}

//! \brief Native derivatives and zero-anchored primitives in both representations.
template<class X>
void test_native_calculus(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);
    const U t4 = U::basis(4u, precision);
    const U d4 = derivative(t4);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), d4.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), d4[3u], X(8u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), d4[1u], X(8u, precision));
    const U p = U::basis(3u, precision) + two_value * U::coordinate(precision) + three;
    const U dp_value = derivative(p, 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dp_value[2u], X(6u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dp_value[0u], X(5u, precision));
    const U integral = antiderivative(p);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), integral[4u], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), integral[2u], X(0.25_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), integral[1u], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), integral[0u], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(integral, zero_value), zero_value);
    const U restored = derivative(integral);
    for (SizeType k = 0u; k <= p.degree(); ++k) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restored[k], p[k]);
    }
    U edited = p;
    edited.antidifferentiate().differentiate();
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(edited, X(0.5_x, precision)), evaluate(p, X(0.5_x, precision)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(U::constant(three)).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), antiderivative(U(precision)).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), integral.precision(), precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), derivative(p, 1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), antiderivative(p, 1u));

    V q(2u, precision);
    q.set_coefficient(MultiIndex{3u, 2u}, one);
    q.set_coefficient(MultiIndex{1u, 2u}, two_value);
    q.set_coefficient(MultiIndex{0u, 1u}, three);
    const MultiIndex i22{2u, 2u};
    const MultiIndex i02{0u, 2u};
    const MultiIndex i42{4u, 2u};
    const MultiIndex i11{1u, 1u};
    const MultiIndex i31{3u, 1u};
    const MultiIndex i00{0u, 0u};
    const V dx = derivative(q, 0u);
    const V dy = derivative(q, 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dx[i22], X(6u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dx[i02], X(5u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dy[i31], X(4u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dy[i11], X(8u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), dy[i00], three);
    const V primitive = antiderivative(q, 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), primitive[i42], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), primitive[i22], X(0.25_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), primitive[i02], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), primitive[i11], three);
    const Vector<X> anchor{zero_value, X(0.5_x, precision)};
    const Vector<X> point{X(0.5_x, precision), X(-0.25_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(primitive, anchor), zero_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(derivative(primitive, 0u), point), evaluate(q, point));
    V edited_tensor = q;
    edited_tensor.antidifferentiate(0u).differentiate(0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(edited_tensor, point), evaluate(q, point));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(V::constant(2u, three), 1u).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), antiderivative(V(2u, precision), 1u).argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), primitive.precision(), precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), derivative(q, 2u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), antiderivative(V(0u, precision), 0u));

    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    U high = U::basis(limit, precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), high.antidifferentiate());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), high[limit], one);
    const MultiIndex high_index{static_cast<DegreeType>(limit - 1u), 1u};
    V high_tensor = V::basis(high_index, precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), high_tensor.antidifferentiate(1u));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), high_tensor[high_index], one);
}

//! \brief Calculus discards exact zeros and anchors both signs of odd modes.
template<class X>
void test_sparse_calculus(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    auto& ctx = AlgebraTesting::context();
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);

    // d(T_3 - 3 T_1)/dx = 6 T_2. The explicitly stored T_4 is zero.
    Expansion<UniIndex, X> scalar_terms(SizeOne(), precision);
    scalar_terms.append(UniIndex(1u), -three);
    scalar_terms.append(UniIndex(3u), one);
    scalar_terms.append(UniIndex(4u), zero);
    const U scalar(scalar_terms);
    const U scalar_derivative = derivative(scalar);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar_derivative.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar_derivative[2u], X(6u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, antiderivative(scalar).degree(), 4u);

    const MultiIndex i11{1u, 1u};
    const MultiIndex i21{2u, 1u};
    const MultiIndex i31{3u, 1u};
    const MultiIndex i41{4u, 1u};
    Expansion<MultiIndex, X> tensor_terms(2u, precision);
    tensor_terms.append(i11, -three);
    tensor_terms.append(i31, one);
    tensor_terms.append(i41, zero);
    const V tensor(tensor_terms);
    const V tensor_derivative = derivative(tensor, 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_derivative.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_derivative[i21], X(6u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, antiderivative(tensor, 0u).degree(), 5u);

    // Integral of 2 T_3 + 3 T_1 is (T_4 + T_2)/4 with no constant mode.
    const X quarter(0.25_x, precision);
    const U primitive = antiderivative(two_value * U::basis(3u, precision) + three * U::basis(1u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, primitive.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, primitive[2u], quarter);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, primitive[4u], quarter);
    const V tensor_primitive = antiderivative(two_value * V::basis(i31, precision) + three * V::basis(i11, precision), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_primitive.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_primitive[i21], quarter);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_primitive[i41], quarter);

    // Integral of 24 T_5 is 2 T_6 - 3 T_4 + 5. The weights include a rounding step.
    const U fifth = antiderivative(X(24u, precision) * U::basis(5u, precision));
    const X tolerance(0x1p-45_x, precision);
    ARIADNE_ALGEBRA_DECIDED_REL_CTX(ctx, abs(fifth[0u] - X(5u, precision)), <, tolerance);
    ARIADNE_ALGEBRA_DECIDED_REL_CTX(ctx, abs(fifth[4u] + three), <, tolerance);
    ARIADNE_ALGEBRA_DECIDED_REL_CTX(ctx, abs(fifth[6u] - two_value), <, tolerance);
    ARIADNE_ALGEBRA_DECIDED_REL_CTX(ctx, abs(evaluate(fifth, zero)), <, tolerance);
}

//! \brief Coefficient uncertainty survives native differentiation and integration.
template<class X>
void test_validated_native_calculus(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const X zero_value(0u, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    U p(precision);
    p.set_coefficient(3u, a);
    p.set_coefficient(1u, b);
    const U dp_value = derivative(p);
    check_bounds(dp_value[2u], X(12.0_x, 18.0_x, precision));
    check_bounds(dp_value[0u], X(5.0_x, 10.0_x, precision));
    const U integral = antiderivative(p);
    check_bounds(integral[4u], X(0.25_x, 0.375_x, precision));
    check_bounds(integral[2u], X(-1.0_x, -0.25_x, precision));
    check_bounds(integral[0u], X(-1.375_x, -0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, zero_value, evaluate(integral, zero_value));
    const U restored = derivative(integral);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, a, restored[3u]);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, b, restored[1u]);
    // Non-dyadic weights in the primitive of T_2: T_3/6 - T_1/2.
    const U primitive2 = antiderivative(U::basis(2u, precision));
    const X sixth = X(1u, precision) / X(6u, precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, sixth, primitive2[3u]);
    check_bounds(primitive2[1u], X(-0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(1u, precision), derivative(primitive2)[2u]);

    V q(2u, precision);
    q.set_coefficient(MultiIndex{3u, 1u}, a);
    q.set_coefficient(MultiIndex{1u, 1u}, b);
    const V dx = derivative(q, 0u);
    const MultiIndex i21{2u, 1u};
    const MultiIndex i01{0u, 1u};
    const MultiIndex i41{4u, 1u};
    const MultiIndex i31{3u, 1u};
    const MultiIndex i11{1u, 1u};
    check_bounds(dx[i21], X(12.0_x, 18.0_x, precision));
    check_bounds(dx[i01], X(5.0_x, 10.0_x, precision));
    const V primitive = antiderivative(q, 0u);
    check_bounds(primitive[i41], X(0.25_x, 0.375_x, precision));
    check_bounds(primitive[i21], X(-1.0_x, -0.25_x, precision));
    check_bounds(primitive[i01], X(-1.375_x, -0.5_x, precision));
    const Vector<X> anchor{zero_value, X(0.5_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, zero_value, evaluate(primitive, anchor));
    const V recovered = derivative(primitive, 0u);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, a, recovered[i31]);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, b, recovered[i11]);
}

//! \brief Check native univariate-outer composition into both polynomial algebras.
template<class X>
void test_univariate_composition(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);
    const X point(0.5_x, precision);
    const U p = U::basis(2u, precision) + U::coordinate(precision) * two_value + three;
    const U q = U::coordinate(precision) * X(0.5_x, precision) + X(0.25_x, precision);
    const U result = compose(p, q);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[2u], X(0.25_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[1u], X(1.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[0u], X(2.875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(result, point), X(3.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(result, point), evaluate(p, evaluate(q, point)));
    const U nested = compose(U::basis(3u, precision), U::basis(2u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), nested.degree(), 6u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), nested[6u], one);
    for (SizeType i = 0u; i != 6u; ++i) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), nested[i], zero_value);
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(U(precision), q).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(compose(p, U(precision)), point), two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(U::constant(three), q)[0u], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result.precision(), precision);

    const V tensor = V::basis(MultiIndex{1u, 1u}, precision);
    const V mixed = compose(p, tensor);
    const MultiIndex i22{2u, 2u};
    const MultiIndex i20{2u, 0u};
    const MultiIndex i02{0u, 2u};
    const MultiIndex i11{1u, 1u};
    const MultiIndex i00{0u, 0u};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed[i22], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed[i20], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed[i02], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed[i11], two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed[i00], X(2.5_x, precision));
    const Vector<X> argument{point, X(-0.25_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(mixed, argument), X(1.78125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(mixed, argument), evaluate(p, evaluate(tensor, argument)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed.argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), mixed.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(U(precision), tensor).argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(p, V(2u, precision))[i00], two_value);
    const V scalar = compose(p, V::constant(0u, point));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.argument_size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar[MultiIndex::zero(0u)], X(3.5_x, precision));

    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    const U high = U::basis(limit, precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(U::basis(2u, precision), high));
    const V high_tensor = V::basis(MultiIndex{limit, 0u}, precision);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(U::basis(2u, precision), high_tensor));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(U::constant(one), high)[0u], one);
}

//! \brief Preserve coefficient uncertainty during native composition.
template<class X>
void test_validated_univariate_composition(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    U p(precision);
    p.set_coefficient(2u, a);
    p.set_coefficient(1u, b);
    const U q = U::coordinate(precision) * X(0.5_x, precision) + X(0.25_x, precision);
    const U result = compose(p, q);
    check_bounds(result[2u], X(0.5_x, 0.75_x, precision));
    check_bounds(result[1u], X(0.5_x, 2.0_x, precision));
    check_bounds(result[0u], X(-2.125_x, -1.0_x, precision));
    const X point(0.5_x, precision);
    check_bounds(evaluate(result, point), X(-2.25_x, -0.25_x, precision));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, evaluate(q, point)), evaluate(result, point));
    const V tensor = V::basis(MultiIndex{1u, 1u}, precision);
    const V composed_tensor = compose(p, tensor);
    const MultiIndex i22{2u, 2u};
    const MultiIndex i11{1u, 1u};
    const MultiIndex i00{0u, 0u};
    check_bounds(composed_tensor[i22], X(1.0_x, 1.5_x, precision));
    check_bounds(composed_tensor[i11], b);
    check_bounds(composed_tensor[i00], X(-1.5_x, -1.0_x, precision));
    const Vector<X> argument{point, X(-0.25_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, evaluate(tensor, argument)), evaluate(composed_tensor, argument));

    // The inner uncertainty also participates in the polynomial algebra.
    const U uncertain_inner = U::coordinate(precision) * b;
    const U square_inner = compose(U::basis(2u, precision), uncertain_inner);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(-1.0_x, -0.5_x, precision), evaluate(square_inner, point));
}

//! \brief Compose tensor-product outer polynomials into both native argument spaces.
template<class X>
void test_tensor_composition(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);
    const X point(0.5_x, precision);
    const MultiIndex mixed{2u, 1u};
    const MultiIndex first{1u, 0u};
    const MultiIndex origin{0u, 0u};
    V p(2u, precision);
    p.set_coefficient(mixed, one);
    p.set_coefficient(first, two_value);
    p.set_coefficient(origin, three);
    const U x = U::coordinate(precision);
    const U t2 = U::basis(2u, precision);
    const Vector<U> inner{x, t2};
    const U composed = compose(p, inner);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), composed[4u], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), composed[1u], two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), composed[0u], X(3.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(composed, point), X(4.25_x, precision));
    const Vector<X> substituted{evaluate(x, point), evaluate(t2, point)};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(composed, point), evaluate(p, substituted));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), composed.precision(), precision);

    const V s = V::coordinate(3u, 0u, precision);
    const V t = V::coordinate(3u, 2u, precision) * X(0.5_x, precision) + X(0.25_x, precision);
    const Vector<V> tensor_inner{s, t};
    const V tensor = compose(p, tensor_inner);
    const MultiIndex i201{2u, 0u, 1u};
    const MultiIndex i200{2u, 0u, 0u};
    const MultiIndex i100{1u, 0u, 0u};
    const MultiIndex i000{0u, 0u, 0u};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor[i201], X(0.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor[i200], X(0.25_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor[i100], two_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor[i000], three);
    const Vector<X> argument{point, one, X(-0.25_x, precision)};
    const Vector<X> tensor_substituted{evaluate(s, argument), evaluate(t, argument)};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(tensor, argument), X(3.9375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(tensor, argument), evaluate(p, tensor_substituted));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor.argument_size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), tensor.precision(), precision);

    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(V(2u, precision), inner).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(V(2u, precision), tensor_inner).argument_size(), 3u);
    const Vector<U> empty_inner(0u, U(precision));
    const Vector<V> empty_tensor(0u, V(3u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(V::constant(0u, three), empty_inner)[0u], three);
    const V constant = compose(V::constant(0u, three), empty_tensor);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), constant.argument_size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), constant[i000], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(V(0u, precision), empty_inner).number_of_terms(), 0u);
    const Vector<V> scalar_inner{V::constant(0u, point), V::constant(0u, X(-0.5_x, precision))};
    const V scalar = compose(p, scalar_inner);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.argument_size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar[MultiIndex::zero(0u)], X(4.25_x, precision));
    const Vector<U> wrong{x};
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(p, wrong));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(p, empty_tensor));
    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    const Vector<U> high{U::basis(limit, precision), x};
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(p, high));
    const Vector<V> high_tensor{V::basis(MultiIndex{limit, 0u, 0u}, precision), t};
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), compose(p, high_tensor));
    // A coordinate absent from the outer support must not trigger its recurrence.
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(V::constant(2u, one), high)[0u], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p[origin], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p[mixed], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), inner[0u][1u], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), inner.zero_element().number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), empty_tensor.zero_element().argument_size(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(compose(p, Vector<U>{U(precision), U(precision)}), zero_value), three);
}

//! \brief Stored zero modes do not require evaluating an overflowing substitution.
template<class X>
void test_sparse_composition(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    auto& ctx = AlgebraTesting::context();
    constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const MultiIndex high_mode{limit, 0u};
    const U scalar_inner = U::basis(limit, precision);
    const V tensor_inner = V::basis(high_mode, precision);

    // The omitted quadratic mode would require squaring the maximum-degree inner polynomial.
    Expansion<UniIndex, X> scalar_terms(SizeOne(), precision);
    scalar_terms.append(UniIndex(1u), one);
    scalar_terms.append(UniIndex(2u), zero);
    const U scalar(scalar_terms);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar.degree(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, compose(scalar, scalar_inner)[limit], one);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, compose(scalar, tensor_inner)[high_mode], one);

    // In s + st + 0 T_2(w), the linear factor is reused and w may have maximum degree.
    Expansion<MultiIndex, X> tensor_terms(3u, precision);
    tensor_terms.append(MultiIndex{1u, 0u, 0u}, one);
    tensor_terms.append(MultiIndex{1u, 1u, 0u}, one);
    tensor_terms.append(MultiIndex{0u, 0u, 2u}, zero);
    const V tensor(tensor_terms);
    const MultiIndex linear_mode{1u, 0u};
    const U scalar_result = compose(tensor, Vector<U>{U::coordinate(precision), U::constant(two_value), scalar_inner});
    const V tensor_result = compose(tensor, Vector<V>{V::coordinate(2u, 0u, precision), V::constant(2u, two_value), tensor_inner});
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar_result.degree(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar_result[0u], zero);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, scalar_result[1u], X(3u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_result.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, tensor_result[linear_mode], X(3u, precision));
}

//! \brief Check inclusion under tensor composition with uncertain coefficients.
template<class X>
void test_validated_tensor_composition(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const X one(1u, precision);
    const X point(0.5_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    V p(2u, precision);
    p.set_coefficient(MultiIndex{2u, 1u}, a);
    p.set_coefficient(MultiIndex{1u, 0u}, b);
    p.set_coefficient(MultiIndex{0u, 0u}, one);
    const Vector<U> inner{U::coordinate(precision), U::basis(2u, precision)};
    const U composed = compose(p, inner);
    check_bounds(composed[4u], X(1.0_x, 1.5_x, precision));
    check_bounds(composed[1u], b);
    check_bounds(composed[0u], X(2.0_x, 2.5_x, precision));
    check_bounds(evaluate(composed, point), X(0.75_x, 2.5_x, precision));
    const Vector<X> substituted{point, X(-0.5_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, substituted), evaluate(composed, point));
    const V s = V::coordinate(2u, 0u, precision);
    const V t = V::coordinate(2u, 1u, precision) * X(0.5_x, precision) + X(0.25_x, precision);
    const Vector<V> tensor_inner{s, t};
    const V tensor = compose(p, tensor_inner);
    const MultiIndex i21{2u, 1u};
    const MultiIndex i20{2u, 0u};
    const MultiIndex i10{1u, 0u};
    const MultiIndex i00{0u, 0u};
    check_bounds(tensor[i21], X(1.0_x, 1.5_x, precision));
    check_bounds(tensor[i20], X(0.5_x, 0.75_x, precision));
    check_bounds(tensor[i10], b);
    check_bounds(tensor[i00], one);
    const Vector<X> argument{point, X(-0.25_x, precision)};
    const Vector<X> substituted_tensor{point, X(0.125_x, precision)};
    check_bounds(evaluate(tensor, argument), X(0.25_x, 1.4375_x, precision));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, substituted_tensor), evaluate(tensor, argument));
    const Vector<U> uncertain_inner{U::coordinate(precision) * b, U::constant(one)};
    const V outer = V::basis(MultiIndex{2u, 1u}, precision);
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, X(-1.0_x, -0.5_x, precision), evaluate(compose(outer, uncertain_inner), point));
}

//! \brief Affine pullbacks preserve the selected coordinate map and sparse order.
template<class X>
void test_affine_restriction(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const U p = U::basis(2u, precision) + two_value * U::coordinate(precision) + three;
    const U restricted = affine_restrict(p, quarter, half);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restricted[0u], X(2.875_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restricted[1u], X(1.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restricted[2u], quarter);
    for (const X& point: {X(-1, precision), zero_value, half, one}) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(restricted, point), evaluate(p, quarter + half * point));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(zero_value, -one), point), evaluate(p, -point));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(quarter, zero_value), point), evaluate(p, quarter));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(zero_value, one), point), evaluate(p, point));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(-half, half), point), evaluate(p, -half + half * point));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(half, half), point), evaluate(p, half + half * point));
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), restricted.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U(precision).affine_restrict(quarter, half).number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), U::constant(three).affine_restrict(quarter, half)[0u], three);
    // The operation is also a polynomial pullback outside the normalized domain.
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(p.affine_restrict(two_value, one), half), evaluate(p, X(2.5_x, precision)));

    const MultiIndex i21{2u, 1u};
    const MultiIndex i20{2u, 0u};
    const MultiIndex i11{1u, 1u};
    const MultiIndex i10{1u, 0u};
    const MultiIndex i01{0u, 1u};
    const MultiIndex i00{0u, 0u};
    V q(2u, precision);
    q.set_coefficient(i21, one);
    q.set_coefficient(i10, two_value);
    q.set_coefficient(i00, three);
    const Vector<X> offset{quarter, -half};
    const Vector<X> scale{half, quarter};
    const V result = affine_restrict(q, offset, scale);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i21], X(0.0625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i20], X(-0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i11], X(0.125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i10], X(0.75_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i01], X(-0.15625_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result[i00], X(3.8125_x, precision));
    const Vector<X> point{half, -half};
    const Vector<X> mapped{half, X(-0.625_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(result, point), X(4.3125_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(result, point), evaluate(q, mapped));
    const Vector<X> zero_scale{zero_value, zero_value};
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(q.affine_restrict(offset, zero_scale), point), evaluate(q, offset));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result.argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), result.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), V(2u, precision).affine_restrict(offset, scale).number_of_terms(), 0u);
    const Vector<X> empty(0u, zero_value);
    const V scalar = V::constant(0u, three).affine_restrict(empty, empty);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.argument_size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar[MultiIndex::zero(0u)], three);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), q.affine_restrict(empty, scale));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), q.affine_restrict(offset, empty));

    // A scalar shift must maintain the reverse-lexicographic unique-term invariant.
    const V x = V::coordinate(2u, 0u, precision);
    const V shifted = x + one;
    const V merged = shifted + V::constant(2u, two_value);
    const V shifted_again = merged + one;
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), shifted_again.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), shifted_again[i00], X(4u, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), shifted_again[i10], one);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), shifted_again.expansion().front().index() == i10);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), shifted_again.expansion().back().index() == i00);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), evaluate(shifted_again, point), X(4.5_x, precision));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q[i00], three);
}

//! \brief Validated affine restriction encloses uncertain polynomial families.
template<class X>
void test_validated_affine_restriction(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X zero_value(0u, precision);
    const X a(2.0_x, 3.0_x, precision);
    const X b(-1.0_x, 1.0_x, precision);
    const X half(0.5_x, precision);
    const X quarter(0.25_x, precision);
    const auto check_bounds = [&](const X& actual, const X& expected) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, expected, actual);
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, actual, expected);
    };
    U p(precision);
    p.set_coefficient(2u, a);
    p.set_coefficient(1u, b);
    const U restricted = p.affine_restrict(quarter, half);
    check_bounds(restricted[0u], X(-2.125_x, -1.0_x, precision));
    check_bounds(restricted[1u], X(0.5_x, 2.0_x, precision));
    check_bounds(restricted[2u], X(0.5_x, 0.75_x, precision));
    for (const X& point: {X(-1, precision), zero_value, half, X(1u, precision)}) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(p, quarter + half * point), evaluate(restricted, point));
    }
    const X uncertain_shift(-0.25_x, 0.25_x, precision);
    const U uncertain_map = U::coordinate(precision).affine_restrict(uncertain_shift, half);
    check_bounds(uncertain_map[0u], uncertain_shift);
    check_bounds(uncertain_map[1u], half);
    check_bounds(evaluate(uncertain_map, half), X(0.0_x, 0.5_x, precision));

    V q(2u, precision);
    q.set_coefficient(MultiIndex{2u, 1u}, a);
    q.set_coefficient(MultiIndex{1u, 0u}, b);
    const Vector<X> offset{zero_value, -half};
    const Vector<X> scale{half, quarter};
    const V result = q.affine_restrict(offset, scale);
    check_bounds(result[MultiIndex{2u, 1u}], X(0.125_x, 0.1875_x, precision));
    check_bounds(result[MultiIndex{2u, 0u}], X(-0.375_x, -0.25_x, precision));
    check_bounds(result[MultiIndex{0u, 1u}], X(-0.5625_x, -0.375_x, precision));
    check_bounds(result[MultiIndex{0u, 0u}], X(0.75_x, 1.125_x, precision));
    check_bounds(result[MultiIndex{1u, 0u}], X(-0.5_x, 0.5_x, precision));
    const Vector<X> point{half, -half};
    const Vector<X> mapped{quarter, X(-0.625_x, precision)};
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(q, mapped), evaluate(result, point));
    ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(result, point), range(result));
}

//! \brief Native degree truncation and coefficient sweeping preserve retained terms.
template<class X>
void test_chebyshev_simplification(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    using Raw = typename X::RawType;
    const X zero_value(0u, precision);
    const X one(1u, precision);
    const X quarter(0.25_x, precision);
    const X eighth(0.125_x, precision);
    const X three(3u, precision);
    U p(precision);
    p.set_coefficient(0u, eighth);
    p.set_coefficient(1u, three);
    p.set_coefficient(2u, -quarter);
    p.set_coefficient(5u, one);
    const U original = p;
    const MagType<X> indeterminate_cutoff(Raw::nan(precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), p.sweep(indeterminate_cutoff));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p, original);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.truncate(2u), mag(one));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.degree(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.sweep(mag(quarter)), mag(X(0.375_x, precision)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p[1u], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p[0u], zero_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), original.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.sweep(mag(quarter)), mag(zero_value));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.truncate(0u), mag(three));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.number_of_terms(), 0u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.truncate(0u), mag(zero_value));
    p.set_coefficient(4u, zero_value);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p.sweep(mag(zero_value)), mag(zero_value));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.number_of_terms(), 0u);

    V q(2u, precision);
    const MultiIndex mixed{2u, 2u};
    const MultiIndex linear{1u, 0u};
    const MultiIndex quadratic{0u, 2u};
    const MultiIndex constant = MultiIndex::zero(2u);
    q.set_coefficient(mixed, one);
    q.set_coefficient(linear, three);
    q.set_coefficient(quadratic, -quarter);
    q.set_coefficient(constant, eighth);
    const V original_tensor = q;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), q.sweep(indeterminate_cutoff));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.number_of_terms(), original_tensor.number_of_terms());
    for (auto term: original_tensor.expansion()) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q[term.index()], term.coefficient());
    }
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), q.truncate(2u), mag(one));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.degree(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.number_of_terms(), 3u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), q.sweep(mag(quarter)), mag(X(0.375_x, precision)));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.number_of_terms(), 1u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q[linear], three);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q[mixed], zero_value);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.precision(), precision);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), original_tensor.number_of_terms(), 4u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), q.truncate(0u), mag(three));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.argument_size(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.number_of_terms(), 0u);
    V scalar = V::constant(0u, eighth);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), scalar.truncate(0u), mag(zero_value));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), scalar.sweep(mag(quarter)), mag(eighth));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.argument_size(), 0u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), scalar.number_of_terms(), 0u);
}

//! \brief Bounds sweeping accounts for whole uncertain coefficients, not their midpoints.
template<class X>
void test_validated_chebyshev_simplification(PrecisionType<X> precision) {
    using U = UnivariateChebyshevPolynomial<X>;
    using V = MultivariateChebyshevPolynomial<X>;
    const X one(1u, precision);
    const X zero_value(0u, precision);
    const X small(-0.25_x, 0.125_x, precision);
    const X wide(-2.0_x, 2.0_x, precision);
    const X tail(0.5_x, 0.75_x, precision);
    const X cutoff(0.25_x, precision);
    U p = U::constant(one);
    p.set_coefficient(1u, wide);
    p.set_coefficient(2u, small);
    p.set_coefficient(4u, tail);
    const U original = p;
    const auto high_error = p.truncate(2u);
    const auto small_error = p.sweep(mag(cutoff));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), high_error, mag(X(0.75_x, precision)));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), small_error, mag(cutoff));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), p.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), p[1u], wide);
    const auto total_error = high_error + small_error;
    const X remainder(-total_error.raw(), total_error.raw());
    for (const X& point: {X(-1, precision), zero_value, X(0.5_x, precision), one}) {
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(original, point), evaluate(p, point) + remainder);
    }
    const MultiIndex linear_index{1u, 0u};
    V q = V::constant(2u, one);
    q.set_coefficient(linear_index, wide);
    q.set_coefficient(MultiIndex{1u, 1u}, small);
    q.set_coefficient(MultiIndex{2u, 2u}, tail);
    const V original_tensor = q;
    const auto tensor_high_error = q.truncate(2u);
    const auto tensor_small_error = q.sweep(mag(cutoff));
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), tensor_high_error, high_error);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), tensor_small_error, small_error);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), q.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_SAME_CTX(AlgebraTesting::context(), q[linear_index], wide);
    for (const X& point: {X(-1, precision), zero_value, X(0.5_x, precision), one}) {
        const Vector<X> argument{point, -point};
        ARIADNE_ALGEBRA_DECIDED_BINARY_CTX(AlgebraTesting::context(), refines, evaluate(original_tensor, argument), evaluate(q, argument) + remainder);
    }
    // A non-dyadic coefficient and a unit coefficient require an outward sum.
    const X third(Rational(1, 3), precision);
    U roundoff_polynomial(precision);
    roundoff_polynomial.set_coefficient(1u, one);
    roundoff_polynomial.set_coefficient(2u, third);
    const auto error = roundoff_polynomial.truncate(0u);
    const X exact_sum(Rational(4, 3), precision);
    const auto exact_upper = [&]() {
        if constexpr (Same<X, FloatUpperInterval<PrecisionType<X>>>) {
            return exact_sum.upper_bound().raw();
        } else {
            return exact_sum.upper_raw();
        }
    }();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), error.raw() >= exact_upper);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), roundoff_polynomial.number_of_terms(), 0u);
}

//! \brief Compare indexed and sparse addressing on identical arithmetic sequences.
template<class X>
void test_tensor_workspace(PrecisionType<X> pr) {
    using P = MultivariateChebyshevPolynomial<X>;
    using namespace ChebyshevPolynomialDetail;
    const X zero_value(0u, pr);
    const X third = X(1u, pr) / X(3u, pr);
    P left(2u, pr), right(2u, pr);
    left.set_coefficient(MultiIndex{0u, 0u}, third);
    left.set_coefficient(MultiIndex{2u, 1u}, -third);
    left.set_coefficient(MultiIndex{1u, 2u}, X(2u, pr));
    right.set_coefficient(MultiIndex{0u, 0u}, third);
    right.set_coefficient(MultiIndex{2u, 1u}, third);
    right.set_coefficient(MultiIndex{1u, 2u}, X(-2, pr));
    if constexpr (Same<X, FloatBounds<PrecisionType<X>>> || Same<X, FloatUpperInterval<PrecisionType<X>>>) {
        // A zero midpoint with nonzero uncertainty is not an exact zero.
        right.set_coefficient(MultiIndex{1u, 1u}, X(-0.25_x, 0.25_x, pr));
    }
    const auto multiply = [](const X& a, const X& b) { return X(a * b); };
    const auto halve = [](const X& a) { return X(a / 2); };
    const auto add_to = [](X& a, const X& b) { a += b; };
    const auto is_zero = [&](const X& a) { return same(a, zero_value); };
    const auto compare = [&](const P& a, const P& b, bool expect_indexed) {
        const auto layout = tensor_product_layout(a.expansion(), b.expansion(), 131072u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), (layout.slots != 0u) == expect_indexed);
        const auto automatic = tensor_product_coefficients<X>(a.expansion(), b.expansion(), multiply, halve, add_to, is_zero);
        const auto sparse = tensor_product_coefficients<X>(a.expansion(), b.expansion(), multiply, halve, add_to, is_zero, false);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), automatic.size() == sparse.size());
        for (const auto& [index, coefficient]: automatic) {
            const auto iter = sparse.find(index);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), iter != sparse.end());
            if (iter != sparse.end()) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(coefficient, iter->second));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), coefficient.precision() == pr);
            }
        }
    };
    compare(left, right, true);
    compare(right, left, true);
    // A very sparse support must not allocate the enclosing rectangle.
    P high(2u, pr);
    high.set_coefficient(MultiIndex{32u, 0u}, third);
    compare(high, high, false);
    const P empty(2u, pr);
    compare(empty, right, false);
    // Independently exercise the hard workspace cap, even on a dense input.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      tensor_product_layout(left.expansion(), right.expansion(), 4u).slots == 0u);

    // Explicit stored zeros must advance the cached term ordinal, but must
    // not cause a degree-overflow rejection. Exercise repeated left rows
    // with an interposed zero right term and the maximum legal degree.
    using E = Expansion<MultiIndex, X>;
    constexpr DegreeType degree_limit = std::numeric_limits<DegreeType>::max();
    const MultiIndex origin{0u, 0u};
    const MultiIndex top{degree_limit, 0u};
    const MultiIndex unit{1u, 0u};
    const X one(1u, pr);
    E high_left(2u, pr), zero_right(2u, pr);
    high_left.append(top, one);
    high_left.append(origin, one);
    zero_right.append(unit, zero_value);
    zero_right.append(origin, one);
    const auto run = [&](const E& a, const E& b, bool indexed) {
        return tensor_product_coefficients<X>(a, b, multiply, halve, add_to, is_zero, indexed);
    };
    for (bool indexed: {false, true}) {
        for (const auto& result: {run(high_left, zero_right, indexed),
                                  run(zero_right, high_left, indexed)}) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), result.size() == 2u);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(result.at(top), one));
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(result.at(origin), one));
        }
        E nonzero_right(2u, pr);
        nonzero_right.append(unit, one);
        nonzero_right.append(origin, one);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), run(high_left, nonzero_right, indexed));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), run(nonzero_right, high_left, indexed));
    }

    // Exercise a degree-zero cached entry and a skipped nonzero-degree
    // entry in the indexed path with a small independently known result.
    E small_left(2u, pr), small_right(2u, pr);
    small_left.append(unit, one);
    small_left.append(origin, one);
    small_right.append(MultiIndex{2u, 0u}, zero_value);
    small_right.append(origin, one);
    small_right.append(unit, one);
    for (bool indexed: {false, true}) {
        const auto result = run(small_left, small_right, indexed);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), result.size() == 3u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(result.at(origin), X(1.5_x, pr)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(result.at(unit), X(2u, pr)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(result.at(MultiIndex{2u, 0u}), X(0.5_x, pr)));
    }
}

//! \brief Check the shared raw product, including branch collisions and rounding.
template<class F>
void test_certified_raw_tensor_product(typename F::PrecisionType pr) {
    using E = Expansion<MultiIndex, F>;
    const F one(1u, pr);
    const F zero_value(0u, pr);
    const MultiIndex i11{1u, 1u};
    const MultiIndex i22{2u, 2u};
    const MultiIndex i20{2u, 0u};
    const MultiIndex i02{0u, 2u};
    const MultiIndex i00{0u, 0u};
    E x(2u, pr);
    x.append(i11, one);
    const auto rounding_before = F::get_rounding_mode();
    const auto squared = ChebyshevPolynomialDetail::certified_raw_tensor_product(x, x);
    const auto sparse_squared = ChebyshevPolynomialDetail::certified_raw_tensor_product(x, x, false);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(squared.expansion, sparse_squared.expansion));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), squared.roundoff.raw(), sparse_squared.roundoff.raw());
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), squared.expansion.number_of_terms(), 4u);
    for (const auto& index: {i22, i20, i02, i00}) {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), squared.expansion[index], F(0.25_x, pr));
    }
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), squared.roundoff.raw(), zero_value);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), F::get_rounding_mode() == rounding_before);

    // T1*T2 cancels between the two cross products; so do the constant modes.
    E left(1u, pr);
    E right(1u, pr);
    left.append(MultiIndex{2u}, one);
    left.append(MultiIndex{1u}, one);
    right.append(MultiIndex{2u}, -one);
    right.append(MultiIndex{1u}, one);
    const auto cancellation = ChebyshevPolynomialDetail::certified_raw_tensor_product(left, right);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cancellation.expansion.number_of_terms(), 2u);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cancellation.expansion[MultiIndex{4u}], F(-0.5_x, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cancellation.expansion[MultiIndex{2u}], F(0.5_x, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cancellation.roundoff.raw(), zero_value);

    // Exact dyadic input, nonrepresentable product: compare against an
    // independent exact dyadic oracle at the unit-box endpoint.
    const F third = div(near, one, F(3u, pr));
    E non_dyadic(1u, pr);
    non_dyadic.append(MultiIndex{1u}, third);
    const auto rounded_product = ChebyshevPolynomialDetail::certified_raw_tensor_product(non_dyadic, non_dyadic);
    const auto sparse_rounded = ChebyshevPolynomialDetail::certified_raw_tensor_product(non_dyadic, non_dyadic, false);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(rounded_product.expansion, sparse_rounded.expansion));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), rounded_product.roundoff.raw(), sparse_rounded.roundoff.raw());
    const Dyadic exact = Dyadic(third) * Dyadic(third);
    Dyadic computed(0);
    for (auto term: rounded_product.expansion) {
        computed += Dyadic(F(term.coefficient()));
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      abs(exact - computed) <= Dyadic(rounded_product.roundoff.raw()));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), rounded_product.roundoff.raw() > 0);
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), rounded_product.roundoff.precision(), pr);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(),
                                         ChebyshevPolynomialDetail::certified_raw_tensor_product(left, x));
    if constexpr (Same<F, FloatMP>) {
        const E other(1u, MultiplePrecision(256u));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(),
                                             ChebyshevPolynomialDetail::certified_raw_tensor_product(left, other));
    }
    if constexpr (Same<F, FloatDP>) {
        // Splitting the smallest subnormal in two must charge the error even
        // if both nearest-rounded branch centres are zero.
        const F tiny(ExactDouble(std::numeric_limits<double>::denorm_min()), pr);
        E small(1u, pr);
        small.append(MultiIndex{1u}, tiny);
        E unit(1u, pr);
        unit.append(MultiIndex{1u}, one);
        const auto underflow = ChebyshevPolynomialDetail::certified_raw_tensor_product(small, unit);
        const auto sparse_underflow = ChebyshevPolynomialDetail::certified_raw_tensor_product(small, unit, false);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), same(underflow.expansion, sparse_underflow.expansion));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), underflow.roundoff.raw(), sparse_underflow.roundoff.raw());
        Dyadic endpoint(0);
        for (auto term: underflow.expansion) {
            endpoint += Dyadic(F(term.coefficient()));
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          abs(Dyadic(tiny) - endpoint) <= Dyadic(underflow.roundoff.raw()));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), underflow.roundoff.raw() > 0);
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), F::get_rounding_mode() == rounding_before);
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("chebyshev_polynomial");
    suite.add("tensor workspace Approximation DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatDPApproximation>(dp);
    });
    suite.add("tensor workspace Approximation MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("tensor workspace Bounds DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatDPBounds>(dp);
    });
    suite.add("tensor workspace Bounds MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("tensor workspace Interval DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatDPUpperInterval>(dp);
    });
    suite.add("tensor workspace Interval MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_workspace<FloatMPUpperInterval>(MultiplePrecision(128u));
    });
    suite.add("certified raw tensor multiplication DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_certified_raw_tensor_product<FloatDP>(dp);
    });
    suite.add("certified raw tensor multiplication MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_certified_raw_tensor_product<FloatMP>(MultiplePrecision(128u));
    });
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        MultiplePrecision mp(128);
        TestChebyshevPolynomial<FloatDPApproximation>(dp).test();
        TestChebyshevPolynomial<FloatMPApproximation>(mp).test();
    });
    suite.add("zero and structural degree DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_zero_and_degree<FloatDPApproximation>(dp);
    });
    suite.add("zero and structural degree MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_zero_and_degree<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("native coefficients DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_coefficients<FloatDPApproximation>(dp);
    });
    suite.add("native coefficients MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_coefficients<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("scalar dispatch and basis DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_scalar_dispatch_and_basis<FloatDPApproximation>(dp);
    });
    suite.add("scalar dispatch and basis MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_scalar_dispatch_and_basis<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("degree limits DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_degree_limits<FloatDPApproximation>(dp);
    });
    suite.add("degree limits MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_degree_limits<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("maximum degree generator DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_maximum_degree_generator();
    });
    suite.add("validated coefficient arithmetic DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_validated_coefficients<FloatDPBounds>(dp);
    });
    suite.add("validated coefficient arithmetic MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_validated_coefficients<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("mixed validated evaluation DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_mixed_evaluation<FloatDPBounds>(dp);
    });
    suite.add("mixed validated evaluation MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_mixed_evaluation<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("certified normalized range DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_validated_range<FloatDPBounds>(dp);
    });
    suite.add("certified normalized range MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_validated_range<FloatMPBounds>(MultiplePrecision(128u));
    });
    // Exercise the same native kernels and independent expected enclosures for
    // directed intervals, with no conversion of the stored polynomial to Bounds.
    suite.add("native directed-interval coefficients DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_validated_coefficients<FloatDPUpperInterval>(dp);
        test_validated_range<FloatDPUpperInterval>(dp);
        test_native_calculus<FloatDPUpperInterval>(dp);
        test_validated_univariate_composition<FloatDPUpperInterval>(dp);
        test_validated_tensor_composition<FloatDPUpperInterval>(dp);
        test_validated_chebyshev_simplification<FloatDPUpperInterval>(dp);
    });
    suite.add("native directed-interval coefficients MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const MultiplePrecision precision(128u);
        test_validated_coefficients<FloatMPUpperInterval>(precision);
        test_validated_range<FloatMPUpperInterval>(precision);
        test_native_calculus<FloatMPUpperInterval>(precision);
        test_validated_univariate_composition<FloatMPUpperInterval>(precision);
        test_validated_tensor_composition<FloatMPUpperInterval>(precision);
        test_validated_chebyshev_simplification<FloatMPUpperInterval>(precision);
    });
    suite.add("univariate basis conversion approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_basis_conversion<FloatDPApproximation>(dp);
    });
    suite.add("univariate basis conversion approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_basis_conversion<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("univariate basis conversion validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_basis_conversion<FloatDPBounds>(dp);
        test_validated_univariate_basis_conversion<FloatDPBounds>(dp);
    });
    suite.add("univariate basis conversion validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_basis_conversion<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_univariate_basis_conversion<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("tensor basis conversion approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_basis_conversion<FloatDPApproximation>(dp);
    });
    suite.add("tensor basis conversion approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_basis_conversion<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("tensor basis conversion validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_basis_conversion<FloatDPBounds>(dp);
        test_validated_tensor_basis_conversion<FloatDPBounds>(dp);
    });
    suite.add("tensor basis conversion validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_basis_conversion<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_tensor_basis_conversion<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("native calculus approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_calculus<FloatDPApproximation>(dp);
        test_sparse_calculus<FloatDPApproximation>(dp);
    });
    suite.add("native calculus approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_calculus<FloatMPApproximation>(MultiplePrecision(128u));
        test_sparse_calculus<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("native calculus validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_calculus<FloatDPBounds>(dp);
        test_sparse_calculus<FloatDPBounds>(dp);
        test_validated_native_calculus<FloatDPBounds>(dp);
    });
    suite.add("native calculus validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_native_calculus<FloatMPBounds>(MultiplePrecision(128u));
        test_sparse_calculus<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_native_calculus<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("univariate outer composition approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_composition<FloatDPApproximation>(dp);
    });
    suite.add("univariate outer composition approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_composition<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("univariate outer composition validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_composition<FloatDPBounds>(dp);
        test_validated_univariate_composition<FloatDPBounds>(dp);
    });
    suite.add("univariate outer composition validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_univariate_composition<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_univariate_composition<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("tensor outer composition approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_composition<FloatDPApproximation>(dp);
        test_sparse_composition<FloatDPApproximation>(dp);
    });
    suite.add("tensor outer composition approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_composition<FloatMPApproximation>(MultiplePrecision(128u));
        test_sparse_composition<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("tensor outer composition validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_composition<FloatDPBounds>(dp);
        test_sparse_composition<FloatDPBounds>(dp);
        test_validated_tensor_composition<FloatDPBounds>(dp);
    });
    suite.add("tensor outer composition validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_tensor_composition<FloatMPBounds>(MultiplePrecision(128u));
        test_sparse_composition<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_tensor_composition<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("affine restriction approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_affine_restriction<FloatDPApproximation>(dp);
    });
    suite.add("affine restriction approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_affine_restriction<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("affine restriction validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_affine_restriction<FloatDPBounds>(dp);
        test_validated_affine_restriction<FloatDPBounds>(dp);
    });
    suite.add("affine restriction validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_affine_restriction<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_affine_restriction<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("Chebyshev simplification approximate DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_chebyshev_simplification<FloatDPApproximation>(dp);
    });
    suite.add("Chebyshev simplification approximate MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_chebyshev_simplification<FloatMPApproximation>(MultiplePrecision(128u));
    });
    suite.add("Chebyshev simplification validated DP", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_chebyshev_simplification<FloatDPBounds>(dp);
        test_validated_chebyshev_simplification<FloatDPBounds>(dp);
    });
    suite.add("Chebyshev simplification validated MP128", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_chebyshev_simplification<FloatMPBounds>(MultiplePrecision(128u));
        test_validated_chebyshev_simplification<FloatMPBounds>(MultiplePrecision(128u));
    });
    suite.add("multivariate merge and output branches", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using X = FloatDPApproximation;
        using P = MultivariateChebyshevPolynomial<X>;
        // Disjoint supports exercise the Add merge branches.
        P a = P::coordinate(2u, 0u, dp);
        P b = P::coordinate(2u, 1u, dp);
        const P sum = a + b;
        const Vector<X> point({X(3u, dp), X(5u, dp)});
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), evaluate(sum, point) == X(8u, dp));
        // Streaming a non-first negative coefficient prints a '+' separator.
        P mixed = P::constant(2u, X(2u, dp)) - P::coordinate(2u, 1u, dp);
        std::ostringstream os;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), os << mixed);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), os.str().find('+') != String::npos);
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}

