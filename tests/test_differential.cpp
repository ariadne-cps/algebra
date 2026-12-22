/***************************************************************************
 *            test_differential.cpp
 *
 *  Copyright  2007-20  Pieter Collins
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
 *  along with Ariadne Algebra.  If not, see <https://www.gnu.org/licenses/>.
 */

#include <cassert>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "algebra/covector.hpp"
#include "algebra/dense_differential.hpp"
#include "algebra/differential.hpp"
#include "algebra/expansion.tpl.hpp"
#include "algebra/fixed_differential.hpp"
#include "algebra/vector.hpp"
#include "algebra_testing_context.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

using namespace std;

template<class R, class A, class P>
Void henon(R& r, const A& x, const P& p) {
    r[0] = p[0] - x[0] * x[0] - p[1] * x[1];
    r[1] = x[0];
}

template<class DF>
Vector<DF>
    henon(const Vector<DF>& x, const Vector<typename DF::NumericType>& p) {
    Vector<DF> r(2, 2, x.degree(), p.zero_element());
    henon(r, x, p);
    return r;
}

template<class DF>
class TestDifferential {
    typedef typename DF::ValueType X;
    typedef typename X::PrecisionType PR;
    typedef X ScalarType;
    typedef typename DF::SeriesType SeriesType;
    typedef DF DifferentialType;
    typedef Vector<DF> DifferentialVectorType;

  private:
    PR pr;
    X c1;
    DifferentialType x1, x2, x3;

  public:
    TestDifferential()
        : c1(pr), x1(2, 4, pr), x2(2, 4, pr), x3(1, 4, pr) {
        c1 = ScalarType(3.0_x, pr);
        x1 = DifferentialType(2, 4, {
                                        {{0, 0}, 2.0_x},
                                        {{1, 0}, 1.0_x},
                                        {{2, 0}, 0.5_x}
        },
                              pr);
        x2 = DifferentialType(2, 4, {
                                        {{0, 0},  3.0_x},
                                        {{1, 0},  1.0_x},
                                        {{2, 0}, 0.25_x}
        },
                              pr);
        x3 = DifferentialType(1, 4, {
                                        {{0},   2.0_x},
                                        {{1},   1.0_x},
                                        {{2}, 0.125_x}
        },
                              pr);

        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x1", x1);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x2", x2);

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_construct());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_degree());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_neg());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_add());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sub());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_mul());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_div());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rec());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_pow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_compose());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_gradient());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_hessian());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_tpl_helpers());
    }

    Void test_degree() {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), x1.degree() == 4);
    }

    Void test_construct() {
        DifferentialType x(2, 4, {
                                     {{0, 0}, 2.0_x},
                                     {{1, 0}, 1.0_x},
                                     {{2, 0}, 0.5_x}
        },
                           pr);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x", x);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), x.expansion().is_sorted(GradedIndexLess()));

        // Constructor taking coefficients of the numeric type directly.
        DifferentialType xi(2, 4, {
                                      {{0, 0}, X(2.0_x, pr)},
                                      {{1, 0}, X(1.0_x, pr)},
                                      {{2, 0}, X(0.5_x, pr)}
        });
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), xi, x);
        // An argument size inconsistent with the index size is rejected.
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType(3, 4, {
                                                                                                   {{0, 0}, X(1.0_x, pr)}
        }));
    }

    Void test_neg() {
        DifferentialType nx1(2, 4, {
                                       {{0, 0}, -2.0_x},
                                       {{1, 0}, -1.0_x},
                                       {{2, 0}, -0.5_x}
        },
                             pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), -x1, nx1);
    }

    Void test_add() {
        DifferentialType x1px2(2, 4, {
                                         {{0, 0},  5.0_x},
                                         {{1, 0},  2.0_x},
                                         {{2, 0}, 0.75_x}
        },
                               pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x1 + x2, x1px2);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), x1 + c1);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), c1 + x1);
        // assert((x1+x2)==DifferentialType("[3,2,0,0]"));
    }

    Void test_sub() {
        DifferentialType x1mx2(2, 4, {
                                         {{0, 0}, -1.0_x},
                                         {{1, 0},  0.0_x},
                                         {{2, 0}, 0.25_x}
        },
                               pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x1 - x2, x1mx2);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), x1 - c1);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), c1 - x1);
        // assert((x1-x2)==DifferentialType("[-1,0,0,0]"));
    }

    Void test_mul() {
        DifferentialType y1(2, 2, {
                                      {{0, 0}, 1.0_x},
                                      {{1, 0}, 2.0_x},
                                      {{0, 1}, 3.0_x},
                                      {{2, 0}, 4.0_x},
                                      {{1, 1}, 5.0_x},
                                      {{0, 2}, 6.0_x}
        },
                            pr);
        DifferentialType y2(2, 2, {
                                      {{0, 0},  2.0_x},
                                      {{1, 0},  3.0_x},
                                      {{0, 1},  5.0_x},
                                      {{2, 0},  7.0_x},
                                      {{1, 1}, 11.0_x},
                                      {{0, 2}, 13.0_x}
        },
                            pr);
        DifferentialType y1my2(2, 2, {
                                         {{0, 0},  2.0_x},
                                         {{1, 0},  7.0_x},
                                         {{0, 1}, 11.0_x},
                                         {{2, 0}, 21.0_x},
                                         {{1, 1}, 40.0_x},
                                         {{0, 2}, 40.0_x}
        },
                               pr);
        DifferentialType cmy2(2, 2, {
                                        {{0, 0}, 10.0_x},
                                        {{1, 0}, 15.0_x},
                                        {{0, 1}, 25.0_x},
                                        {{2, 0}, 35.0_x},
                                        {{1, 1}, 55.0_x},
                                        {{0, 2}, 65.0_x}
        },
                              pr);
        X c = {5, pr};
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), y1 * y2, y1my2);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), c * y2, cmy2);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), y2 * c, cmy2);
    }

    Void test_div() {
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rec());

        DifferentialType y2(2, 2, {
                                      {{0, 0},  4.0_x},
                                      {{1, 0},  3.0_x},
                                      {{0, 1},  5.0_x},
                                      {{2, 0},  7.0_x},
                                      {{1, 1}, 11.0_x},
                                      {{0, 2}, 13.0_x}
        },
                            pr);

        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x1", x1);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "y2", y2);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "c1", c1);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), x1 / c1);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), c1 / x1);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), ((x1 / c1) * c1), x1);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (c1 / x1) * x1, DifferentialType::constant(2, 4, c1));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), x1 / y2);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), (x1 / y2) * y2, x1);
        /*
          DifferentialType x3("[2,3,4]");
          DifferentialType x4("[1,0,0]");
          cout << x3 << "/" << x4 << " = " << x3/x4 << std::endl;
          assert((x3/x4)==x3);
          cout << x4 << "/" << x3 << " = " << x4/x3 << std::endl;
          assert((x4/x3)==DifferentialType("[0.5_x,-0.75_x,1.25_x]"));
          cout << 1 << "/" << x2 << " = " << 1/x2 << std::endl;
          assert((1/x2)==DifferentialType("[0.5_x,-0.25_x,0.25_x,-0.375_x]"));
          cout << x1 << "/" << x2 << " = " << x1/x2 << std::endl;
          assert((x1/x2)==DifferentialType("[0.5_x,0.25_x,-0.25_x,0.375_x]"));
        */
    }

    Void test_rec() {
        DifferentialType y1(2, 2, {
                                      {{0, 0}, 1.0_x},
                                      {{1, 0}, 2.0_x},
                                      {{0, 1}, 3.0_x},
                                      {{2, 0}, 4.0_x},
                                      {{1, 1}, 5.0_x},
                                      {{0, 2}, 6.0_x}
        },
                            pr);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "Series<X>(Rec(),2*y1.value())", Series<X>(Rec(), 2 * y1.value()));
        auto drec = UnivariateDifferential<X>(Rec(), y1.degree(), y1.value());
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "drec", drec);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "compose(drec,y1)", compose(drec, y1));

        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "DifferentialType::_compose(Series<X>(Rec(),y1.value()),y1)", DifferentialType::_compose(Series<X>(Rec(), y1.value()), y1));
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "rec(y1)", rec(y1));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), rec(rec(y1)), y1);
    }

    Void test_pow() {
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), x2 << "^5 = " << pow(x2, 5));
        //    assert(pow(x2,5)==DifferentialType("[32,80,160,240]"));
    }

    Void test_compose() {
        // double ax[10] = { 3.0_x, 1.0_x, 0.0_x, 0.5_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x };
        DifferentialType x(2, 3, {
                                     {{0, 0}, 3.0_x},
                                     {{1, 0}, 1.0_x},
                                     {{0, 1}, 2.0_x},
                                     {{2, 0}, 1.0_x},
                                     {{1, 1}, 0.5_x},
                                     {{0, 2}, 2.0_x}
        },
                           pr);
        SeriesType y(3, {1.0_x, 2.0_x, -3.0_x, 5.0_x}, pr);
        SeriesType id(3, {3.0_x, 1.0_x, 0.0_x}, pr);
        DifferentialType r(2, 3, {
                                     {{0, 0},   1.0_x},
                                     {{1, 0},   2.0_x},
                                     {{0, 1},   4.0_x},
                                     {{2, 0},  -1.0_x},
                                     {{1, 1}, -11.0_x},
                                     {{0, 2},  -8.0_x},
                                     {{3, 0},  -1.0_x},
                                     {{2, 1},  15.0_x},
                                     {{1, 2},  42.0_x},
                                     {{0, 3},  16.0_x}
        },
                           pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(y, x), r);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(id, x), x);
    }

    Void test_gradient() {
        // Regression test based on errors in Henon evaluation.
        Vector<FloatDPApproximation> x({0.875_x, -0.125_x}, pr);
        Vector<Differential<FloatDPApproximation>> dx = Differential<FloatDPApproximation>::variables(1u, x);
        Differential<FloatDPApproximation> dfx = 1.5_x - dx[0] * dx[0] - 0.25_x * dx[1];
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "dfx", dfx);
        Covector<FloatDPApproximation> g = dfx.gradient();
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "g", g);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), g[0], -1.75_x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), g[1], -0.25_x);
    }

    Void test_hessian() {
        // Test Hessian matrix of
        FloatDPApproximation a00 = {1.5_x, pr};
        FloatDPApproximation a01 = {2.5_x, pr};
        FloatDPApproximation a11 = {3.5_x, pr};
        ExactDouble y0 = 0.875_x;
        ExactDouble y1 = -1.25_x;
        Vector<FloatDPApproximation> x({y0, y1}, pr);
        Vector<Differential<FloatDPApproximation>> dx = Differential<FloatDPApproximation>::variables(2u, x);
        Differential<FloatDPApproximation> dfx = a00 * dx[0] * dx[0] + a01 * dx[0] * dx[1] + a11 * dx[1] * dx[1];
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "dfx", dfx);
        Matrix<FloatDPApproximation> H = dfx.hessian();
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "H", H);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), H[0][1], H[1][0]);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), H[0][0], a00 * 2);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), H[0][1], a01);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), H[1][1], a11 * 2);
    }

    Void test_tpl_helpers() {
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), +x1);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), x1 != x3);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), x1.coefficient_characteristics());
        auto created = x1.create();
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), created.argument_size(), x1.argument_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), created.degree(), x1.degree());

        DifferentialType indexed = x1;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), indexed[0u] = X(7u, pr));
        const DifferentialType& cindexed = indexed;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), cindexed[0u]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), indexed.set_gradient(1u, X(8u, pr)));

        Covector<X> g(2u, pr);
        g[0u] = X(2u, pr);
        g[1u] = X(-3, pr);
        auto affine1 = DifferentialType::affine(2u, 2u, X(4u, pr), g);
        auto affine2 = DifferentialType::affine(2u, X(4u, pr), g);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "affine1", affine1);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "affine2", affine2);
        Covector<X> short_g(1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::affine(2u, 2u, X(4u, pr), short_g));

        Vector<X> values({1.0_x, 2.0_x}, pr);
        Matrix<X> G({
                        {1.0_x, 0.0_x},
                        {0.0_x, 2.0_x}
        },
                    pr);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), DifferentialType::affine(2u, values, G));
        // Degree zero skips the gradient assignment.
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), DifferentialType::affine(0u, values, G));
        // Inconsistent value, gradient and argument counts are rejected.
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::affine(3u, 2u, 1u, values, G));
        Matrix<X> tall_G({
                             {1.0_x, 0.0_x},
                             {0.0_x, 2.0_x},
                             {1.0_x, 1.0_x}
        },
                         pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::affine(2u, 2u, 1u, values, tall_G));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::affine(2u, 3u, 1u, values, G));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), DifferentialType::identity(2u, X(1u, pr)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), DifferentialType::identity(2u, values));

        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::constants(1u, 2u, 2u, values));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::variables(1u, 2u, 2u, values));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialType::variables(2u, 3u, 2u, values));

        DifferentialType low = DifferentialType::constant(1u, 1u, X(-2, pr));
        DifferentialType high = DifferentialType::constant(1u, 1u, X(3u, pr));
        DifferentialType zero = DifferentialType::constant(1u, 1u, X(0u, pr));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Min(), low, high));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Min(), high, low));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Max(), low, high));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Max(), high, low));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Min(), low, low));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Max(), high, high));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Abs(), low));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Abs(), high));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Abs(), zero));
        DifferentialType wrong_as = DifferentialType::constant(2u, 1u, X(1u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Min(), low, wrong_as));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(Max(), high, wrong_as));

        DifferentialType explicit_values(2u, 2u, {
                                                     {{0u, 0u}, 1.0_x},
                                                     {{1u, 0u}, 2.0_x}
        },
                                         pr);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "explicit_values", explicit_values);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialType(2u, 1u, {
                                                                                                           {{0u}, 1.0_x}
        },
                                                                                               pr));

        DifferentialType degree_one = DifferentialType::constant(1u, 1u, X(1u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)degree_one.half_hessian());

        DifferentialVectorType compose_one(1u, 1u, 1u, pr);
        DifferentialType compose_wrong_size = DifferentialType::constant(2u, 1u, X(1u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)compose(compose_wrong_size, compose_one));
        DifferentialType compose_degree_zero = DifferentialType::constant(1u, 0u, X(1u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)compose(compose_degree_zero, compose_one));

        Vector<X> one_value(1u, pr);
        Vector<X> two_values(2u, pr);
        Vector<X> one_parameter(1u, pr);

        DifferentialVectorType solve_bad_dimension(2u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)solve(solve_bad_dimension, two_values));
        DifferentialVectorType solve_bad_value_size(1u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)solve(solve_bad_value_size, two_values));

        DifferentialVectorType autonomous_bad_result(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(autonomous_bad_result, two_values));
        DifferentialVectorType autonomous_bad_initial(1u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(autonomous_bad_initial, two_values));

        DifferentialVectorType timed_bad_result(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(timed_bad_result, two_values, X(0u, pr)));
        DifferentialVectorType timed_bad_arguments(1u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(timed_bad_arguments, one_value, X(0u, pr)));

        DifferentialVectorType parameter_bad_result(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(parameter_bad_result, two_values, one_parameter));
        DifferentialVectorType parameter_bad_arguments(1u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(parameter_bad_arguments, one_value, one_parameter));

        DifferentialVectorType timed_parameter_bad_result(1u, 3u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(timed_parameter_bad_result, two_values, X(0u, pr), one_parameter));
        DifferentialVectorType timed_parameter_bad_arguments(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)flow(timed_parameter_bad_arguments, one_value, X(0u, pr), one_parameter));

        DifferentialVectorType internal_df_first(1u, 2u, 1u, pr);
        DifferentialVectorType internal_dx_first(2u, 2u, 1u, pr);
        DifferentialVectorType internal_dt_first(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialVectorType::_flow(internal_df_first, internal_dx_first, internal_dt_first));

        DifferentialVectorType internal_df_second(1u, 1u, 1u, pr);
        DifferentialVectorType internal_dx_second(1u, 2u, 1u, pr);
        DifferentialVectorType internal_dt_second(1u, 2u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialVectorType::_flow(internal_df_second, internal_dx_second, internal_dt_second));

        DifferentialVectorType internal_df_third(1u, 2u, 1u, pr);
        DifferentialVectorType internal_dx_third(1u, 2u, 1u, pr);
        DifferentialVectorType internal_dt_third(1u, 3u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialVectorType::_flow(internal_df_third, internal_dx_third, internal_dt_third));

        DifferentialVectorType internal_df_fourth(1u, 2u, 1u, pr);
        DifferentialVectorType internal_dx_fourth(1u, 1u, 1u, pr);
        DifferentialVectorType internal_dt_fourth(1u, 1u, 1u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialVectorType::_flow(internal_df_fourth, internal_dx_fourth, internal_dt_fourth));
    }
};

template<class DF>
class TestDifferentialVector {
    typedef typename DF::ValueType X;
    typedef typename X::PrecisionType PrecisionType;
    typedef X ScalarType;
    typedef Vector<X> VectorType;
    typedef Series<X> SeriesType;
    typedef DF DifferentialType;
    typedef Vector<DF> DifferentialVectorType;

  private:
    PrecisionType pr;
    DifferentialVectorType x1, x2, x3;

  public:
    TestDifferentialVector()
        : x1(1, 2, 4, pr), x2(1, 2, 4, pr), x3(1, 1, 4, pr) {
        x1 = DifferentialVectorType(1, 2, 4, {
                                                 {{{0, 0}, 2.0_x}, {{1, 0}, 1.0_x}, {{2, 0}, 0.5_x}}
        },
                                    pr);
        x2 = DifferentialVectorType(1, 2, 4, {
                                                 {{{0, 0}, 3.0_x}, {{1, 0}, 1.0_x}, {{2, 0}, 0.25_x}}
        },
                                    pr);
        x3 = DifferentialVectorType(1, 2, 4, {
                                                 {{{0, 0}, 2.0_x}, {{1, 0}, 1.0_x}, {{2, 0}, 0.125_x}}
        },
                                    pr);

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_degree());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_add());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sub());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_mul());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_div());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_jacobian());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_differentiate());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_compose());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_autonomous_flow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_time_dependent_flow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_linear_flow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_solve());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_mapping());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_header_helpers());
    }

    Void test_degree() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), x1.degree(), 4);

        // Regression test to check setting of degree for null vector
        DifferentialVectorType dx(0u, 2u, 3u, pr);

        if (dx.argument_size() != 2u) {
            ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), "Vector<Differential<X>>::argument_size() returns 0 if the vector of differentials has no elements.");
        }
        if (dx.degree() != 3u) {
            ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), "Vector<Differential<X>>::degree() returns 0 if the vector of differentials has no elements.");
        }
    }

    Void test_add() {
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), x1 << "+" << x2 << " = " << x1 + x2);
        // assert((x1+x2)==DifferentialVectorType("[3,2,0,0]"));
    }

    Void test_sub() {
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), x1 << "-" << x2 << " = " << x1 - x2);
        // assert((x1-x2)==DifferentialVectorType("[-1,0,0,0]"));
    }

    Void test_mul() {
        X c = {2, pr};
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), x1 << "*" << c << " = " << x1 * c);
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), c << "*" << x1 << " = " << c * x1);
        // assert((x1*x2)==DifferentialVectorType("[2,3,2,0]"));
    }

    Void test_div() {
        X c = {2, pr};
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), x1 << "/" << c << " = " << x1 / c);
    }

    Void test_jacobian() {
        DifferentialVectorType dv(0u, 2u, 3u, pr);
        Matrix<FloatDPApproximation> J = dv.jacobian();
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), J.row_size(), dv.result_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), J.column_size(), dv.argument_size());
    }

    Void test_differentiate() {
        DifferentialType x(2, 2, {
                                     {{0, 0},  2.0_x},
                                     {{1, 0}, 12.0_x},
                                     {{0, 1},  7.0_x},
                                     {{2, 0}, 33.0_x},
                                     {{1, 1}, 24.0_x},
                                     {{0, 2}, 13.0_x}
        },
                           pr);
        DifferentialType y(2, 3, {
                                     {{0, 0}, 1.0_x},
                                     {{1, 0},     2},
                                     {{0, 1},     3},
                                     {{2, 0},     6},
                                     {{1, 1},     7},
                                     {{0, 2},     9},
                                     {{3, 0},    11},
                                     {{2, 1},    12},
                                     {{1, 2},    13},
                                     {{0, 3},    14}
        },
                           pr);
        DifferentialType z(2, 4, {
                                     {{1, 0},  1.0_x},
                                     {{2, 0},      1},
                                     {{1, 1},      3},
                                     {{3, 0},  2.0_x},
                                     {{2, 1},  3.5_x},
                                     {{1, 2},  9.0_x},
                                     {{4, 0}, 2.75_x},
                                     {{3, 1},  4.0_x},
                                     {{2, 2},  6.5_x},
                                     {{1, 3}, 14.0_x}
        },
                           pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(y, 0), x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), antiderivative(y, 0), z);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "y", y);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "antiderivative(y,0)", antiderivative(y, 0));
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "derivative(antiderivative(y,0),0)", derivative(antiderivative(y, 0), 0));
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "derivative(antiderivative(y,0),0)-y", derivative(antiderivative(y, 0), 0) - y);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(antiderivative(y, 0), 0), y);
    }

    Void test_compose() {
        DifferentialVectorType x(1, 2, 3, {
                                              {{{0, 0}, 3.0_x}, {{1, 0}, 1.0_x}, {{1, 1}, 0.125_x}, {{0, 2}, 0.25_x}}
        },
                                 pr);
        DifferentialType y(1, 3, {
                                     {{0},   1.0_x},
                                     {{1},  -1.0_x},
                                     {{2},   0.5_x},
                                     {{3}, -0.25_x}
        },
                           pr);
        DifferentialType z(2, 3, {
                                     {{0, 0},    1.0_x},
                                     {{1, 0},   -1.0_x},
                                     {{2, 0},    0.5_x},
                                     {{1, 1}, -0.125_x},
                                     {{0, 2},  -0.25_x},
                                     {{3, 0},  -0.25_x},
                                     {{2, 1},  0.125_x},
                                     {{1, 2},   0.25_x}
        },
                           pr);
        DifferentialVectorType id(1, 1, 3, {
                                               {{{0}, 3.0_x}, {{1}, 1.0_x}}
        },
                                  pr);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "x", x);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "y", y);
        ARIADNE_TESTING_INSPECT_CTX(AlgebraTesting::context(), "z", z);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(y, x), z);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(id, x), x);
    }

    Void test_solve() {
        SizeType m = 2;
        SizeType n = 4;
        DegreeType deg = 3;
        X z(pr);
        Vector<X> x0({0, 0}, pr);
        Vector<X> y0({0, 0}, pr);
        Vector<X> xy0 = join(x0, y0);
        DifferentialVectorType xy = DifferentialType::variables(n, n, deg, xy0);
        DifferentialVectorType x = {xy[0], xy[1]};
        DifferentialVectorType y = {xy[2], xy[3]};
        DifferentialVectorType f = {x[0] + 3 * y[0] - 2 * y[1] + x[1] * y[0] * y[1], x[0] - x[1] * x[1] + y[0] + 2 * y[1] - x[0] * x[1] + x[0] * y[0] * y[0] / 2};
        DifferentialVectorType h = solve(f, y0);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), h.result_size(), f.result_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), h.argument_size(), f.argument_size() - h.result_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), h.degree(), f.degree());

        x = DifferentialType::variables(n - m, n - m, deg, x0);
        DifferentialVectorType zero(m, n - m, deg, z);

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), compose(f, join(x, h)), zero);
    }

    Void test_autonomous_flow() {
        SizeType n = 2;
        DegreeType deg = 4;
        X z(pr);
        Vector<X> x0 = {z, z};
        DifferentialVectorType x = DifferentialType::variables(n, n, deg, x0);
        DifferentialVectorType f = {5 + 2 * x[0] - 3 * x[1] + x[0] * x[1], 2 + x[1] - x[0] * x[1] + x[0] * x[0] * x[0] / 2};
        DifferentialVectorType phi = flow(f, x0);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.result_size(), f.result_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.argument_size(), f.argument_size() + 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.degree(), f.degree() + 1u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(phi, n), compose(f, phi));

        n = 1;
        x0 = {z + 1};
        auto t0 = z;
        x = DifferentialType::variables(n, n, deg, x0);
        f = {x[0]};
        phi = flow(f, x0);
        x = {DifferentialType::variable(n + 1, deg + 1, x0[0], 0)};
        DifferentialType t = DifferentialType::variable(n + 1, deg + 1, t0, 1);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi[0], x[0] * exp(t));
    }

    Void test_time_dependent_flow() {
        SizeType n = 2;
        DegreeType deg = 4;
        X z(pr);
        Vector<X> x0 = {z, z};
        X t0 = z;
        DifferentialVectorType xt = DifferentialType::variables(n + 1, n + 1, deg, join(x0, t0));
        DifferentialVectorType x = project(xt, Range(0, n));
        DifferentialType t = xt[n];

        DifferentialVectorType f = {5 + 2 * x[0] - 3 * x[1] + x[0] * x[1] + t, 2 + x[1] - x[0] * x[1] * t + x[0] * x[0] * x[0] / 2};
        DifferentialVectorType phi = flow(f, x0, t0);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.result_size(), f.result_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.argument_size(), f.argument_size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi.degree(), f.degree() + 1u);
        t = DifferentialType::variable(n + 1, deg + 1, t0, n);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), derivative(phi, n), compose(f, join(phi, t)));
    }

    Void test_linear_flow() {
        SizeType n = 1;
        DegreeType deg = 4;
        X z(pr);
        Vector<X> x0 = {z + 1};
        X t0 = z;
        DifferentialVectorType xt = DifferentialType::variables(n + 1, n + 1, deg, join(x0, t0));
        DifferentialVectorType x = project(xt, Range(0, n));
        DifferentialType t = xt[n];
        DifferentialVectorType f = {2 * x[0] + 12 * t};
        DifferentialVectorType phi = flow(f, x0, t0);
        xt = DifferentialType::variables(n + 1, n + 1, deg + 1, join(x0, t0));
        x = static_cast<DifferentialVectorType>(project(xt, Range(0, n)));
        t = xt[n];
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), phi[0], (x[0] + 3) * exp(2 * t) - 6 * t - 3);
    }

    Void test_header_helpers() {
        DifferentialType delegated(2u, 2u, pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), delegated.argument_size(), 2u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), delegated.degree(), 2u);

        DifferentialType positive = DifferentialType::constant(1u, 2u, X(4u, pr));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<DifferentialType>::apply(UnaryElementaryOperator(Sqrt()), positive));

        DifferentialVectorType v(2u, 2u, 2u, pr);
        v[0] = DifferentialType::variable(2u, 2u, X(1u, pr), 0u);
        v[1] = DifferentialType::variable(2u, 2u, X(2u, pr), 1u);
        const DifferentialVectorType& cv = v;
        auto vr = cv[Range(0u, 1u)];
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), vr.size(), 1u);
        auto chrs = cv.element_characteristics();
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), chrs.argument_size(), 2u);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), cv.get(0u), cv[0u]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), v.set(0u, cv[1u]));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v.set(v.size(), cv[0u]));
        DifferentialType wrong = DifferentialType::constant(1u, 2u, X(0u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v.set(0u, wrong));

        DifferentialType wrong_argument_size = DifferentialType::constant(1u, 2u, X(0u, pr));
        DifferentialType wrong_degree = DifferentialType::constant(2u, 1u, X(0u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v[0u] = wrong_argument_size);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v[0u] = wrong_degree);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (DifferentialType(2u, 1u, {
                                                                                                      {{0u}, 1.0_x}
        },
                                                                                          pr)));

        auto generator = [this](SizeType i) {
            return DifferentialType::constant(1u, 1u, X(static_cast<Nat>(i), pr));
        };
        DifferentialVectorType generated(1u, generator);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), generated.size(), 1u);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), DifferentialVectorType(0u, generator));

        auto empty_range = cv[Range(0u, 0u)];
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)DifferentialVectorType(empty_range));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v = empty_range);

        DifferentialVectorType source = v;
        const DifferentialVectorType& csource = source;
        auto source_range = csource[Range(0u, 1u)];
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), v = source_range);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), v.size(), 1u);

        X z(pr);
        DifferentialVectorType df = {DifferentialType::constant(2u, 1u, z)};
        DifferentialVectorType dx0 = {DifferentialType::variable(2u, 1u, z, 0u)};
        DifferentialVectorType da = {DifferentialType::variable(2u, 1u, z, 1u)};
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), v.flow(df, dx0, da));

        auto vv = v.value();
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), v.set_value(vv));
        Vector<X> wrong_values(2u, pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), v.set_value(wrong_values));

        DifferentialVectorType compose_source(1u, 1u, 2u, pr);
        compose_source[0u] = DifferentialType::variable(1u, 2u, X(1u, pr), 0u);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), DifferentialType::_compose(compose_source, compose_source));

        DifferentialVectorType lie_source(1u, 1u, 2u, pr);
        lie_source[0u] = DifferentialType::variable(1u, 2u, X(1u, pr), 0u);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), lie_derivative(lie_source, lie_source));

        Vector<X> x0({0.0_x}, pr);
        Vector<X> a({0.0_x}, pr);
        DifferentialVectorType autonomous_param_df = {DifferentialType::constant(2u, 1u, X(0u, pr))};
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), flow(autonomous_param_df, x0, a));

        X t0(0u, pr);
        DifferentialVectorType timed_param_df = {DifferentialType::constant(3u, 1u, X(0u, pr))};
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), flow(timed_param_df, x0, t0, a));
    }

    Void test_mapping() {
        DifferentialVectorType x(2, 2, 2, pr);
        x[0][MultiIndex::unit(2, 0)] = 1;
        x[1][MultiIndex::unit(2, 1)] = 1;
        ARIADNE_TESTING_NOTE_CTX(AlgebraTesting::context(), "x=" << x);
        Vector<FloatDPApproximation> p(2, dp);
        p[0] = 1.5_x;
        p[1] = 0.375_x;
        DifferentialVectorType hxp(2, 2, 2, {
                                                {{{0, 0}, 1.5_x}, {{0, 1}, -0.375_x}, {{2, 0}, -1.0_x}},
                                                {{{1, 0}, 1.0_x}}
        },
                                   pr);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), henon(x, p), hxp);
    }
};

template<class X, class PR>
Void test_differential_tpl_instantiation_branches(PR const& pr) {
    using D = Differential<X>;
    X coefficient_zero(0u, pr);
    X coefficient_one(1u, pr);
    X coefficient_two(2u, pr);

    Expansion<MultiIndex, X> expansion(1u, pr);
    expansion.append(MultiIndex({0u}), coefficient_one);
    expansion.append(MultiIndex({2u}), coefficient_two);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)D(expansion, 1u));

    D empty(1u, 2u, coefficient_zero);
    D constant = D::constant(1u, 2u, coefficient_one);
    D high(1u, 2u, coefficient_zero);
    high[MultiIndex({2u})] = coefficient_one;
    D low(1u, 1u, coefficient_zero);
    low[MultiIndex({0u})] = coefficient_one;

    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)(empty == constant));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)(constant == high));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)(high == constant));

    D const_missing(1u, 2u, coefficient_zero);
    const D& const_ref = const_missing;
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)const_ref[MultiIndex({1u})]);

    D linear_only(1u, 2u, coefficient_zero);
    linear_only.set_gradient(0u, coefficient_one);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), linear_only.half_hessian());

    D cubic_only(1u, 3u, coefficient_zero);
    cubic_only[MultiIndex({3u})] = coefficient_one;
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), cubic_only.half_hessian());

    D mixed_gap(3u, 2u, coefficient_zero);
    mixed_gap[MultiIndex({1u, 0u, 1u})] = coefficient_one;
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), mixed_gap.half_hessian());

    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Add(), high, low));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Add(), low, high));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Sub(), high, low));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Sub(), low, high));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Mul(), high, low));
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Mul(), low, high));

    D degree_zero = D::constant(1u, 0u, coefficient_one);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), derivative(degree_zero, 0u));

    D valid_check = D::constant(1u, 1u, coefficient_one);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), valid_check.check());
    D empty_check(1u, 1u, coefficient_zero);
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), empty_check.check());
    D invalid_check(1u, 1u, coefficient_zero);
    invalid_check.expansion().append(MultiIndex({2u}), coefficient_one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), invalid_check.check());

    MultiIndex wrong_index({0u, 0u});
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)constant[wrong_index]);
    const D& constant_ref = constant;
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)constant_ref[wrong_index]);

    D wrong_as = D::constant(2u, 1u, coefficient_one);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Add(), low, wrong_as));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Sub(), low, wrong_as));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), AlgebraOperations<D>::apply(Mul(), low, wrong_as));
}

template<class X, class PR>
Void test_differential_tpl_compose_branch(PR const& pr) {
    X coefficient_one(1u, pr);
    Differential<X> linear_only(1u, 2u, X(0u, pr));
    linear_only.set_gradient(0u, coefficient_one);
    UnivariateDifferential<X> series(2u, pr);
    series[0u] = coefficient_one;
    series[1u] = coefficient_one;
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), compose(series, linear_only));
    // Regression: nul() composes through an empty expansion, so exercise
    // it only for the numerical types with a supported univariate differential.
    Differential<X> empty(1u, 2u, X(0u, pr));
    ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), nul(empty).value(), X(0u, pr));
    // Nonzero outer constant composed with an empty inner polynomial.
    ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), compose(series, empty));
}

namespace {

template<class F>
void test_activation_jets(Ariadne::Testing::Context& ctx, typename F::PrecisionType pr) {
    using X = Bounds<F>;
    const X zero(0, pr), one(1, pr), coefficient_two(2, pr);
    const auto exact_coefficient = [&](const X& actual, ExactDouble expected) {
        const F point(expected, pr);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.lower_raw(), point);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.upper_raw(), point);
    };

    // g(u,v)=u+2v+u^2 at the origin. Both terms in the second-order
    // chain rule are needed; the mixed derivative is nonzero for softplus.
    const auto u = Differential<X>::variable(2u, 3u, zero, 0u);
    const auto v = Differential<X>::variable(2u, 3u, zero, 1u);
    const auto g = u + coefficient_two * v + sqr(u);

    const auto logistic = sigmoid(g);
    const auto smooth_relu = softplus(g);
    exact_coefficient(logistic.value(), 0.5_x);
    exact_coefficient(logistic.gradient()[0u], 0.25_x);
    exact_coefficient(logistic.gradient()[1u], 0.5_x);
    exact_coefficient(logistic.hessian()[0u][0u], 0.5_x);
    exact_coefficient(logistic.hessian()[0u][1u], 0.0_x);
    exact_coefficient(logistic.hessian()[1u][1u], 0.0_x);
    exact_coefficient(smooth_relu.gradient()[0u], 0.5_x);
    exact_coefficient(smooth_relu.gradient()[1u], 1.0_x);
    exact_coefficient(smooth_relu.hessian()[0u][0u], 1.25_x);
    exact_coefficient(smooth_relu.hessian()[0u][1u], 0.5_x);
    exact_coefficient(smooth_relu.hessian()[1u][0u], 0.5_x);
    exact_coefficient(smooth_relu.hessian()[1u][1u], 1.0_x);

    const Covector<X> input_gradient({one, coefficient_two});
    const FirstDifferential<X> first(zero, input_gradient);
    const auto first_logistic = sigmoid(first);
    const auto first_softplus = softplus(first);
    exact_coefficient(first_logistic.gradient(0u), 0.25_x);
    exact_coefficient(first_logistic.gradient(1u), 0.5_x);
    exact_coefficient(first_softplus.gradient(0u), 0.5_x);
    exact_coefficient(first_softplus.gradient(1u), 1.0_x);

    Matrix<X> input_half_hessian(2u, 2u, zero);
    input_half_hessian[0u][0u] = one;
    const SecondDifferential<X> second(zero, input_gradient, input_half_hessian);
    const auto second_logistic = sigmoid(second);
    const auto second_softplus = softplus(second);
    exact_coefficient(second_logistic.gradient(0u), 0.25_x);
    exact_coefficient(second_logistic.gradient(1u), 0.5_x);
    exact_coefficient(second_logistic.hessian()[0u][0u], 0.5_x);
    exact_coefficient(second_logistic.hessian()[0u][1u], 0.0_x);
    exact_coefficient(second_logistic.hessian()[1u][1u], 0.0_x);
    exact_coefficient(second_softplus.gradient(0u), 0.5_x);
    exact_coefficient(second_softplus.gradient(1u), 1.0_x);
    exact_coefficient(second_softplus.hessian()[0u][0u], 1.25_x);
    exact_coefficient(second_softplus.hessian()[0u][1u], 0.5_x);
    exact_coefficient(second_softplus.hessian()[1u][0u], 0.5_x);
    exact_coefficient(second_softplus.hessian()[1u][1u], 1.0_x);

    // Nonzero gradient and inner second derivative in the fixed
    // univariate form: g(t)=2t+t^2.
    const UnivariateFirstDifferential<X> univariate_first(zero, coefficient_two);
    const UnivariateFirstDifferential<X> outer_jet(one, coefficient_two);
    const auto composed_first = compose(outer_jet, univariate_first);
    exact_coefficient(composed_first.value(), 1.0_x);
    exact_coefficient(composed_first.gradient(), 4.0_x);
    exact_coefficient(tanh(univariate_first).value(), 0.0_x);
    exact_coefficient(tanh(univariate_first).gradient(), 2.0_x);
    exact_coefficient(sigmoid(univariate_first).gradient(), 0.5_x);
    exact_coefficient(softplus(univariate_first).gradient(), 1.0_x);
    const UnivariateSecondDifferential<X> univariate_second(zero, coefficient_two, one);
    const auto uni_logistic = sigmoid(univariate_second);
    const auto uni_softplus = softplus(univariate_second);
    exact_coefficient(uni_logistic.gradient(), 0.5_x);
    exact_coefficient(uni_logistic.hessian(), 0.5_x);
    exact_coefficient(uni_softplus.gradient(), 1.0_x);
    exact_coefficient(uni_softplus.hessian(), 2.0_x);
}

template<class F>
void test_fixed_differential_chain_rules(Ariadne::Testing::Context& ctx, typename F::PrecisionType pr) {
    using X = Bounds<F>;
    const X zero(0, pr), one(1, pr), coefficient_two(2, pr);
    const X tolerance(-0x1p-40_x, 0x1p-40_x, pr);
    const auto coefficient = [&](const X& actual, const X& expected) {
        const X difference = actual - expected;
        ARIADNE_TESTING_PROVE_CTX(ctx, difference.lower_raw() <= 0);
        ARIADNE_TESTING_PROVE_CTX(ctx, difference.upper_raw() >= 0);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(difference, tolerance));
    };

    // g(u,v)=c+u+2v+u^2, h(t)=c+2t+t^2. The expected Hessian
    // uses the full mathematical second derivative, not half-Hessian.
    const Covector<X> gradient({one, coefficient_two});
    Matrix<X> half_hessian(2u, 2u, zero);
    half_hessian[0u][0u] = one;
    const auto check = [&](auto operation, const X& centre, const X& expected_value,
                           const X& slope, const X& curvature) {
        const FirstDifferential<X> first(centre, gradient);
        const SecondDifferential<X> second(centre, gradient, half_hessian);
        const UnivariateFirstDifferential<X> uni_first(centre, coefficient_two);
        const UnivariateSecondDifferential<X> uni_second(centre, coefficient_two, one);
        const auto f = operation(first);
        const auto g = operation(second);
        const auto u = operation(uni_first);
        const auto v = operation(uni_second);
        coefficient(f.value(), expected_value);
        coefficient(g.value(), expected_value);
        coefficient(u.value(), expected_value);
        coefficient(v.value(), expected_value);
        coefficient(f.gradient(0u), slope);
        coefficient(f.gradient(1u), 2 * slope);
        coefficient(g.gradient(0u), slope);
        coefficient(g.gradient(1u), 2 * slope);
        coefficient(g.hessian()[0u][0u], 2 * slope + curvature);
        coefficient(g.hessian()[0u][1u], 2 * curvature);
        coefficient(g.hessian()[1u][0u], 2 * curvature);
        coefficient(g.hessian()[1u][1u], 4 * curvature);
        coefficient(u.gradient(), 2 * slope);
        coefficient(v.gradient(), 2 * slope);
        coefficient(v.hessian(), 2 * slope + 4 * curvature);
    };

    check(Rec{}, coefficient_two, X(0.5_x, pr), X(-0.25_x, pr), X(0.25_x, pr));
    check(Sqr{}, coefficient_two, X(4, pr), X(4, pr), coefficient_two);
    check(Sqrt{}, X(4, pr), coefficient_two, X(0.25_x, pr), X(-0.03125_x, pr));
    check(Exp{}, zero, one, one, one);
    check(Log{}, coefficient_two, log(coefficient_two), X(0.5_x, pr), X(-0.25_x, pr));
    check(Sin{}, zero, zero, one, zero);
    check(Cos{}, zero, one, zero, -one);
    const X centre(0.5_x, pr);
    check(Sin{}, centre, sin(centre), cos(centre), -sin(centre));
    check(Cos{}, centre, cos(centre), -sin(centre), -cos(centre));
    const X tangent = tan(centre);
    const X secant_squared = 1 + sqr(tangent);
    check(Tan{}, centre, tangent, secant_squared, 2 * tangent * secant_squared);
    const X arcsine_slope = coefficient_two / sqrt(X(3, pr));
    const X arcsine_curvature = (2 * arcsine_slope) / 3;
    check(Asin{}, centre, asin(centre), arcsine_slope, arcsine_curvature);
    check(Acos{}, centre, acos(centre), -arcsine_slope, -arcsine_curvature);
    check(Atan{}, centre, atan(centre), X(4, pr) / 5, X(-16, pr) / 25);

    // Explicit signed integer dispatch, including powers that must not
    // evaluate negative powers of zero when the derivative vanishes.
    const auto check_power = [&](Int n, const X& c, const X& value, const X& slope, const X& curvature) {
        check([n](const auto& jet) { return pow(jet, n); }, c, value, slope, curvature);
    };
    check_power(0, zero, one, zero, zero);
    check_power(1, zero, zero, one, zero);
    check_power(2, zero, zero, zero, coefficient_two);
    check_power(3, coefficient_two, X(8, pr), X(12, pr), X(12, pr));
    check_power(-2, coefficient_two, X(0.25_x, pr), X(-0.25_x, pr), X(0.375_x, pr));

    // The quotient rule must subtract the denominator derivative.
    const FirstDifferential<X> numerator(coefficient_two, gradient);
    const FirstDifferential<X> denominator(X(4, pr), Covector<X>({coefficient_two, -one}));
    const auto quotient = numerator / denominator;
    coefficient(quotient.value(), X(0.5_x, pr));
    coefficient(quotient.gradient(0u), zero);
    coefficient(quotient.gradient(1u), X(0.625_x, pr));

    // (3+u+2v+u²)² = 9+6u+12v+7u²+4uv+4v² through degree two.
    const X three(3, pr), six(6, pr), nine(9, pr);
    auto composed_first = compose(UnivariateFirstDifferential<X>(nine, six), FirstDifferential<X>(three, gradient));
    auto composed_second = compose(UnivariateSecondDifferential<X>(nine, six, one), SecondDifferential<X>(three, gradient, half_hessian));
    const auto composed_uni_first = compose(UnivariateFirstDifferential<X>(nine, six), UnivariateFirstDifferential<X>(three, coefficient_two));
    const auto composed_uni_second = compose(UnivariateSecondDifferential<X>(nine, six, one), UnivariateSecondDifferential<X>(three, coefficient_two, one));
    coefficient(composed_first.value(), nine);
    coefficient(composed_first.gradient(0u), six);
    coefficient(composed_first.gradient(1u), X(12, pr));
    coefficient(composed_second.value(), nine);
    const auto& second_result = as_const(composed_second);
    coefficient(second_result[0u], six);
    coefficient(second_result[1u], X(12, pr));
    const auto hessian = second_result.hessian();
    coefficient(hessian[0u][0u], X(14, pr));
    coefficient(hessian[0u][1u], X(4, pr));
    coefficient(hessian[1u][0u], X(4, pr));
    coefficient(hessian[1u][1u], X(8, pr));
    coefficient(composed_uni_first.value(), nine);
    coefficient(composed_uni_first.gradient(), X(12, pr));
    coefficient(composed_uni_second.value(), nine);
    coefficient(composed_uni_second.gradient(), X(12, pr));
    coefficient(composed_uni_second.hessian(), X(20, pr));

    const auto label = [&](const auto& jet, const char* prefix) {
        std::ostringstream stream;
        stream << jet;
        ARIADNE_TESTING_PROVE_CTX(ctx, stream.str().starts_with(prefix));
        return stream.str();
    };
    const auto first_description = label(composed_first, "D<R2,1>");
    ARIADNE_TESTING_PROVE_CTX(ctx, first_description.find(",1:") != std::string::npos);
    const auto second_description = label(composed_second, "D<R2,2>");
    ARIADNE_TESTING_PROVE_CTX(ctx, second_description.find(",1,1:") != std::string::npos);
    label(composed_uni_first, "D<R1,1>");
    label(composed_uni_second, "D<R1,2>");

    // A branch choice may not silently change the number of variables.
    const auto other_first_shape = FirstDifferential<X>::constant(1u, three);
    const auto other_shape = SecondDifferential<X>::constant(1u, three);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(composed_first, other_first_shape));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(composed_first, other_first_shape));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(composed_second, other_shape));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(composed_second, other_shape));

    // Both constructors require an entire square half-Hessian of the
    // same dimension as the gradient.
    for (const auto& malformed: {Matrix<X>(1u, 2u, zero), Matrix<X>(2u, 1u, zero)}) {
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)SecondDifferential<X>(three, gradient, malformed));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)SecondDifferential<X>(three, gradient, malformed, SeriesTag()));
    }

    composed_first.clear();
    composed_second.clear();
    coefficient(composed_first.value(), zero);
    coefficient(composed_first.gradient(1u), zero);
    coefficient(composed_second.value(), zero);
    coefficient(composed_second.gradient(1u), zero);
    coefficient(composed_second.hessian()[0u][1u], zero);
}

template<class F>
void test_differential_smooth_branches(Ariadne::Testing::Context& ctx, typename F::PrecisionType pr) {
    using X = Bounds<F>;
    const X zero(0, pr), one(1, pr), coefficient_two(2, pr);
    const X low_value(-2, pr), high_value(3, pr);
    const X uncertain(F(-1, pr), F(1, pr));
    const X overlapping(F(0, pr), F(2, pr));
    const X touching(F(-1, pr), F(0, pr));
    const auto exact = [&](const X& actual, Int expected) {
        const F point(expected, pr);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.lower_raw(), point);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.upper_raw(), point);
    };
    const auto check_result = [&](const auto& result, Int value, Int slope, Int curvature) {
        exact(result.value(), value);
        if constexpr (requires { result.gradient(0u); }) {
            exact(result.gradient(0u), slope);
            if constexpr (requires { result.hessian(); }) {
                exact(result.hessian()[0u][0u], curvature);
            }
        } else {
            exact(result.gradient(), slope);
            if constexpr (requires { result.hessian(); }) {
                exact(result.hessian(), curvature);
            }
        }
    };
    const auto check = [&](auto make) {
        const auto low = make(low_value, coefficient_two, one);
        const auto high = make(high_value, X(-3, pr), low_value);
        const auto crossing = make(uncertain, one, coefficient_two);
        const auto overlap = make(overlapping, coefficient_two, one);
        const auto endpoint = make(touching, one, one);
        const auto cusp = make(zero, one, one);

        check_result(min(low, high), -2, 2, 2);
        check_result(min(high, low), -2, 2, 2);
        check_result(max(low, high), 3, -3, -4);
        check_result(max(high, low), 3, -3, -4);
        check_result(abs(low), 2, -2, -2);
        check_result(abs(high), 3, -3, -4);

        check_result(min(low, zero), -2, 2, 2);
        check_result(min(zero, high), 0, 0, 0);
        check_result(max(low, zero), 0, 0, 0);
        check_result(max(zero, high), 3, -3, -4);
        check_result(min(high, zero), 0, 0, 0);
        check_result(max(zero, low), 0, 0, 0);

        // Generic Number operands must be converted at the jet precision.
        // Test both orders with both possible active branches.
        const ValidatedNumber generic_zero(0);
        const ValidatedNumber generic_uncertain = uncertain;
        check_result(min(low, generic_zero), -2, 2, 2);
        check_result(min(generic_zero, low), -2, 2, 2);
        check_result(min(high, generic_zero), 0, 0, 0);
        check_result(min(generic_zero, high), 0, 0, 0);
        check_result(max(low, generic_zero), 0, 0, 0);
        check_result(max(generic_zero, low), 0, 0, 0);
        check_result(max(high, generic_zero), 3, -3, -4);
        check_result(max(generic_zero, high), 3, -3, -4);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, min(generic_zero, high).value().precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(low, generic_zero).value().precision(), pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(cusp, generic_zero));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(generic_zero, cusp));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(crossing, generic_uncertain));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(generic_uncertain, crossing));

        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(low, low));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(high, high));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(crossing, overlap));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(overlap, crossing));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(crossing));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(endpoint));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(cusp));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(crossing, zero));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(zero, crossing));
    };
    check([&](const X& value, const X& slope, const X&) {
        return FirstDifferential<X>(value, Covector<X>({slope}));
    });
    check([&](const X& value, const X& slope, const X& half_curvature) {
        return SecondDifferential<X>(value, Covector<X>({slope}), Matrix<X>(1u, 1u, half_curvature));
    });
    check([&](const X& value, const X& slope, const X&) {
        return UnivariateFirstDifferential<X>(value, slope);
    });
    check([&](const X& value, const X& slope, const X& half_curvature) {
        return UnivariateSecondDifferential<X>(value, slope, half_curvature);
    });
    check([&](const X& value, const X& slope, const X& half_curvature) {
        return UnivariateDifferential<X>(3u, InitializerList<X>{value, slope, half_curvature, zero});
    });
    check([&](const X& value, const X& slope, const X& half_curvature) {
        auto result = Differential<X>::variable(1u, 3u, value, 0u);
        result[MultiIndex({1u})] = slope;
        result[MultiIndex({2u})] = half_curvature;
        return result;
    });

    using D = Differential<X>;
    const auto negative = D::variable(1u, 3u, low_value, 0u);
    const auto ambiguous = D::variable(1u, 3u, uncertain, 0u);
    const UnaryElementaryOperator absolute(Abs{});
    const auto selected = AlgebraOperations<D>::apply(absolute, negative);
    check_result(selected, 2, -1, 0);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)AlgebraOperations<D>::apply(absolute, ambiguous));

    // Approximate predicates may choose a strict approximate branch; they
    // must not be subjected to the validated-only definitely() rule.
    using A = Approximation<F>;
    const UnivariateSecondDifferential<A> a(A(-2, pr), A(2, pr), A(1, pr));
    const UnivariateSecondDifferential<A> b(A(3, pr), A(-3, pr), A(-2, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, abs(a).gradient().raw(), F(-2, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, min(a, b).hessian().raw(), F(2, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(a, b).hessian().raw(), F(-4, pr));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(a, a));
    const ApproximateNumber generic_zero(0);
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, min(a, generic_zero).gradient().raw(), F(2, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, min(generic_zero, b).gradient().raw(), F(0, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(a, generic_zero).hessian().raw(), F(0, pr));
    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(generic_zero, b).hessian().raw(), F(-4, pr));
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("differential");
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        MultiplePrecision mp(128);
        test_differential_tpl_instantiation_branches<RoundedFloatDP>(dp);
        {
            const Differential<RoundedFloatDP> x(1u, 1u, dp);
            const auto z = create_zero(x);
            ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), z.degree(), x.degree());
        }
        test_differential_tpl_instantiation_branches<FloatDPApproximation>(dp);
        test_differential_tpl_instantiation_branches<FloatDPBounds>(dp);
        test_differential_tpl_instantiation_branches<FloatDPUpperInterval>(dp);
        test_differential_tpl_instantiation_branches<FloatMPApproximation>(mp);
        test_differential_tpl_instantiation_branches<FloatMPBounds>(mp);
        test_differential_tpl_instantiation_branches<FloatMPUpperInterval>(mp);

        test_differential_tpl_compose_branch<RoundedFloatDP>(dp);
        test_differential_tpl_compose_branch<FloatDPApproximation>(dp);
        test_differential_tpl_compose_branch<FloatDPBounds>(dp);
        test_differential_tpl_compose_branch<FloatDPUpperInterval>(dp);
        test_differential_tpl_compose_branch<FloatMPApproximation>(mp);
        test_differential_tpl_compose_branch<FloatMPBounds>(mp);

        TestDifferential<Differential<FloatDPApproximation>> tf;
        TestDifferentialVector<Differential<FloatDPApproximation>> tfv;
    });
    suite.add("disjoint support arithmetic", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using X = RoundedFloatDP;
        using DF = Differential<X>;
        const X zero(0u, dp), one(1u, dp), two_value(2u, dp);
        // Disjoint supports exercise the merge branches of Add and Sub.
        DF x(2u, 2u, zero);
        x[MultiIndex({2u, 0u})] = one;
        DF y(2u, 2u, zero);
        y[MultiIndex({0u, 1u})] = two_value;
        const DF sum = x + y;
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), sum.expansion().size(), 2u);
        const DF diff = x - y;
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), diff.expansion().size(), 2u);
        // abs of a differential with zero value throws.
        DF z(2u, 1u, zero);
        z[MultiIndex({0u, 0u})] = zero;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)abs(z));
    });
    suite.add("validated activation jets", [](Ariadne::Testing::Context& ctx) {
        test_activation_jets<FloatDP>(ctx, dp);
        test_activation_jets<FloatMP>(ctx, MultiplePrecision(128u));
    });
    suite.add("fixed differential chain rules", [](Ariadne::Testing::Context& ctx) {
        test_fixed_differential_chain_rules<FloatDP>(ctx, dp);
        test_fixed_differential_chain_rules<FloatMP>(ctx, MultiplePrecision(128u));
    });
    suite.add("fixed first differential factory characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class X>(const X& value) {
            const auto c = FirstDifferential<X>::constant(2u, value);
            const auto v = FirstDifferential<X>::variable(2u, value, 1u);
            const auto pr = value.precision();
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.value().precision(), pr);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.value().precision(), pr);
            for (SizeType i = 0u; i < 2u; ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.gradient(i).precision(), pr);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.gradient(i).precision(), pr);
            }
            if constexpr (Same<X, FloatDPBounds> || Same<X, FloatMPBounds>) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(c.value(), value));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(value, c.value()));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(v.value(), value));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(value, v.value()));
                ARIADNE_TESTING_PROVE_CTX(ctx, c.gradient(0u) == 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, c.gradient(1u) == 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, v.gradient(0u) == 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, v.gradient(1u) == 1);
            } else {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.value().raw(), value.raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.value().raw(), value.raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.gradient(0u).raw(), 0);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.gradient(1u).raw(), 0);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.gradient(0u).raw(), 0);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.gradient(1u).raw(), 1);
            }
        };
        check(FloatDPBounds(2, dp));
        check(FloatMPBounds(2, MultiplePrecision(128u)));
        check(FloatDPApproximation(2, dp));
        check(FloatMPApproximation(2, MultiplePrecision(128u)));
    });
    suite.add("fixed differential multi-index access", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            const auto pr = zero_value.precision();
            const X value(7, pr);
            const Covector<X> gradient({X(2, pr), X(3, pr), X(4, pr)});
            Matrix<X> half_hessian(3u, 3u, X(zero_value));
            half_hessian[0u][0u] = 5;
            half_hessian[2u][2u] = 6;
            half_hessian[0u][2u] = 8;
            half_hessian[2u][0u] = 8;
            const FirstDifferential<X> first(value, gradient);
            const SecondDifferential<X> second(value, gradient, half_hessian);
            const auto equal = [&](const X& actual, Int expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, actual == X(expected, pr));
            };
            equal(first[MultiIndex({0u, 0u, 0u})], 7);
            equal(first[MultiIndex({1u, 0u, 0u})], 2);
            equal(first[MultiIndex({0u, 1u, 0u})], 3);
            equal(first[MultiIndex({0u, 0u, 1u})], 4);
            equal(second[MultiIndex({0u, 0u, 0u})], 7);
            equal(second[MultiIndex({0u, 0u, 1u})], 4);
            equal(second[MultiIndex({2u, 0u, 0u})], 5);
            equal(second[MultiIndex({0u, 0u, 2u})], 6);
            // Preserve the established stored half-Hessian entry convention.
            equal(second[MultiIndex({1u, 0u, 1u})], 8);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)first[MultiIndex({0u, 0u})]);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)first[MultiIndex({2u, 0u, 0u})]);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)second[MultiIndex({0u, 0u})]);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)second[MultiIndex({0u, 0u, 3u})]);
            // Each exponent is representable, but their total exceeds
            // the range of DegreeType and must not alias a stored term.
            constexpr DegreeType largest = std::numeric_limits<DegreeType>::max();
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::out_of_range, (void)first[MultiIndex({largest, 1u, 0u})]);
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::out_of_range, (void)second[MultiIndex({largest, 1u, 0u})]);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("fixed differential vector characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            const auto pr = zero_value.precision();
            const Vector<X> point({X(2, pr), X(3, pr)});
            const auto exercise = [&]<class D>(const D& sample) {
                using DV = Vector<D>;
                const auto variables = D::variables(point);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, variables.degree(), sample.degree());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, variables.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, variables.result_size(), 2u);
                const auto values = variables.value();
                const auto jac = variables.jacobian();
                for (SizeType i = 0u; i < 2u; ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, values[i].precision(), pr);
                    ARIADNE_TESTING_PROVE_CTX(ctx, values[i] == point[i]);
                    for (SizeType k = 0u; k < 2u; ++k) {
                        ARIADNE_TESTING_PROVE_CTX(ctx, jac[i][k] == X(i == k ? 1 : 0, pr));
                    }
                }
                DV v(2u, 2u, pr);
                v.set(0u, variables[1u]);
                ARIADNE_TESTING_PROVE_CTX(ctx, v.value()[0u] == point[1u]);
                ARIADNE_TESTING_PROVE_CTX(ctx, v.value()[1u] == X(0, pr));
                DV empty(0u, 2u, pr);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty.value().size(), 0u);
            };
            exercise(FirstDifferential<X>::constant(2u, point[0u]));
            exercise(SecondDifferential<X>::constant(2u, point[0u]));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("differential smooth branches", [](Ariadne::Testing::Context& ctx) {
        test_differential_smooth_branches<FloatDP>(ctx, dp);
        test_differential_smooth_branches<FloatMP>(ctx, MultiplePrecision(128u));
    });
    suite.add("multivariate composition preserves const operands and vector shape", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const X c(2, 3, pr), d(-2, -1, pr);
            // g0 = c + 2*u + v; g1 = d + u - v + u*v.
            D g0(2u, 2u, zero), g1(2u, 2u, zero);
            g0[i00] = c;
            g0[i10] = X(2, pr);
            g0[i01] = X(1, pr);
            g1[i00] = d;
            g1[i10] = X(1, pr);
            g1[i01] = X(-1, pr);
            g1[i11] = X(1, pr);
            const V inner({g0, g1});
            const auto unchanged = [&] {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, inner.degree(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, inner.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, inner.result_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, inner[0u].expansion().size(), g0.expansion().size());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, inner[1u].expansion().size(), g1.expansion().size());
                const D& first = g0;
                const D& second = g1;
                for (const MultiIndex& index: {i00, i10, i01, i20, i11, i02}) {
                    equal(inner[0u][index], first[index]);
                    equal(inner[1u][index], second[index]);
                }
            };
            // Outer and inner deliberately alias. Composition uses
            // g0(z0,z1), g1(z0,z1) with z = g - g(0) structurally.
            // Independent expansion to degree two:
            // r0 = c + 5*u + v + u*v,
            // r1 = d + u + 2*v + 2*u^2 - 2*u*v - v^2.
            const auto first_coefficients = [&](const D& r, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.argument_size(), 2u);
                equal(r[i00], c);
                equal(r[i10], X(5, pr));
                equal(r[i01], X(1, pr));
                if (degree >= 2u) {
                    equal(r[i20], zero);
                    equal(r[i11], X(1, pr));
                    equal(r[i02], zero);
                }
            };
            const auto vector_coefficients = [&](const V& r, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.element_characteristics().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.result_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.argument_size(), 2u);
                first_coefficients(r[0u], degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r[1u].degree(), degree);
                equal(r[1u][i00], d);
                equal(r[1u][i10], X(1, pr));
                equal(r[1u][i01], X(2, pr));
                if (degree >= 2u) {
                    equal(r[1u][i20], X(2, pr));
                    equal(r[1u][i11], X(-2, pr));
                    equal(r[1u][i02], X(-1, pr));
                }
            };
            first_coefficients(compose(inner[0u], inner), DegreeType{2u});
            unchanged();
            vector_coefficients(compose(inner, inner), DegreeType{2u});
            unchanged();
            vector_coefficients(D::_compose(inner, inner), DegreeType{2u});
            unchanged();

            // Both mixed-degree directions must agree with the
            // first-order truncation, including the vector metadata.
            D low0(g0), low1(g1);
            low0.set_degree(1u);
            low1.set_degree(1u);
            const V low({low0, low1});
            vector_coefficients(compose(low, inner), DegreeType{1u});
            vector_coefficients(compose(inner, low), DegreeType{1u});
            vector_coefficients(D::_compose(low, inner), DegreeType{1u});
            vector_coefficients(D::_compose(inner, low), DegreeType{1u});
            unchanged();
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, low.degree(), 1u);
            equal(low[0u][i00], c);
            equal(low[1u][i00], d);

            // The input can contain structurally absent constants.
            const D sparse(2u, 2u, zero);
            const V sparse_inner({g0, sparse});
            const D sparse_result = compose(g0, sparse_inner);
            equal(sparse_result[i00], c);
            equal(sparse_result[i10], X(4, pr));
            equal(sparse_result[i01], X(2, pr));
            equal(sparse_result[i20], zero);
            equal(sparse_result[i11], zero);
            equal(sparse_result[i02], zero);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, sparse_inner[1u].expansion().size(), 0u);

            // Preserve the established dimension and degree-zero
            // rejection contracts without mutating operands on failure.
            const D wrong(1u, 2u, zero);
            const D constant(2u, 0u, zero);
            const V wrong_vector({wrong}), constant_vector({constant});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compose(wrong, inner));
            unchanged();
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compose(constant, inner));
            unchanged();
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compose(wrong_vector, inner));
            unchanged();
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compose(constant_vector, inner));
            unchanged();
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compose(wrong, sparse_inner));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, sparse_inner[1u].expansion().size(), 0u);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("dynamic differential vector degree changes preserve characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            const MultiIndex i30({3u, 0u});
            D polynomial(2u, 3u, zero), sparse(2u, 3u, zero);
            polynomial[i00] = X(2, 3, pr);
            polynomial[i10] = X(-2, pr);
            polynomial[i01] = X(5, pr);
            polynomial[i20] = X(7, pr);
            polynomial[i11] = X(-3, pr);
            polynomial[i30] = X(11, pr);
            V vector({polynomial, sparse});
            const auto check_metadata = [&](const V& v, DegreeType degree, SizeType size) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_element().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.result_size(), size);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_coefficient().precision(), pr);
                for (SizeType i = 0u; i < size; ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].argument_size(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].zero_coefficient().precision(), pr);
                }
            };
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const auto coefficients = [&](const V& v, bool linear, bool quadratic, bool cubic) {
                equal(v[0u][i00], X(2, 3, pr));
                equal(v[0u][i10], linear ? X(-2, pr) : zero);
                equal(v[0u][i01], linear ? X(5, pr) : zero);
                equal(v[0u][i20], quadratic ? X(7, pr) : zero);
                equal(v[0u][i11], quadratic ? X(-3, pr) : zero);
                equal(v[0u][i02], zero);
                equal(v[0u][i30], cubic ? X(11, pr) : zero);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[1u].expansion().size(), 0u);
            };
            check_metadata(vector, DegreeType{3u}, 2u);
            coefficients(vector, true, true, true);
            vector.set_degree(DegreeType{2u});
            check_metadata(vector, DegreeType{2u}, 2u);
            coefficients(vector, true, true, false);
            vector.set_degree(DegreeType{2u});
            check_metadata(vector, DegreeType{2u}, 2u);
            coefficients(vector, true, true, false);
            vector.set_degree(DegreeType{1u});
            check_metadata(vector, DegreeType{1u}, 2u);
            coefficients(vector, true, false, false);
            vector.set_degree(DegreeType{4u});
            check_metadata(vector, DegreeType{4u}, 2u);
            coefficients(vector, true, false, false);
            // Assignment of a compatible element must use the new degree.
            const D replacement(2u, 4u, zero);
            vector.set(1u, replacement);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, vector[1u].expansion().size(), 0u);
            vector.set_degree(DegreeType{0u});
            check_metadata(vector, DegreeType{0u}, 2u);
            coefficients(vector, false, false, false);
            vector.set_degree(DegreeType{3u});
            check_metadata(vector, DegreeType{3u}, 2u);
            coefficients(vector, false, false, false);
            // Degree changes on an empty vector still change its metadata.
            V empty(0u, 2u, DegreeType{3u}, zero);
            for (const DegreeType degree: {DegreeType{1u}, DegreeType{0u}, DegreeType{4u}, DegreeType{4u}}) {
                empty.set_degree(degree);
                check_metadata(empty, degree, 0u);
            }
            // The input scalar objects were copied, not modified.
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, polynomial.degree(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, sparse.degree(), 3u);
            equal(static_cast<const D&>(polynomial)[i30], X(11, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, sparse.expansion().size(), 0u);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("Lie derivative preserves truncated vector characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            // f = c + 2*u + 3*v + 5*u^2 + 7*u*v + 11*v^2.
            // g = (1+u, 2-v). The exact Lie derivative is
            // 8 + 26*u + 48*v + 10*u^2 - 22*v^2.
            D f(2u, 3u, zero), sparse(2u, 3u, zero);
            f[i00] = X(2, 3, pr);
            f[i10] = X(2, pr);
            f[i01] = X(3, pr);
            f[i20] = X(5, pr);
            f[i11] = X(7, pr);
            f[i02] = X(11, pr);
            D g0(2u, 3u, zero), g1(2u, 3u, zero);
            g0[i00] = X(1, pr);
            g0[i10] = X(1, pr);
            g1[i00] = X(2, pr);
            g1[i01] = X(-1, pr);
            const V outer({f, sparse}), field({g0, g1});
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const auto verify = [&](const V& r, DegreeType degree, bool constant_outer) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.element_characteristics().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.zero_element().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r.result_size(), 2u);
                for (SizeType i = 0u; i != r.size(); ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r[i].degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, r[i].zero_coefficient().precision(), pr);
                }
                equal(r[0u][i00], constant_outer ? zero : X(8, pr));
                equal(r[0u][i10], degree >= 1u ? X(26, pr) : zero);
                equal(r[0u][i01], degree >= 1u ? X(48, pr) : zero);
                equal(r[0u][i20], degree >= 2u ? X(10, pr) : zero);
                equal(r[0u][i11], zero);
                equal(r[0u][i02], degree >= 2u ? X(-22, pr) : zero);
                for (const MultiIndex& index: {i00, i10, i01, i20, i11, i02}) {
                    equal(r[1u][index], zero);
                }
            };
            verify(lie_derivative(outer, field), DegreeType{2u}, false);
            V low_field(field), low_outer(outer);
            low_field.set_degree(DegreeType{1u});
            verify(lie_derivative(outer, low_field), DegreeType{1u}, false);
            low_outer.set_degree(DegreeType{2u});
            verify(lie_derivative(low_outer, field), DegreeType{1u}, false);
            low_field.set_degree(DegreeType{0u});
            verify(lie_derivative(outer, low_field), DegreeType{0u}, false);
            low_outer.set_degree(DegreeType{0u});
            verify(lie_derivative(low_outer, field), DegreeType{0u}, true);
            const V wrong_size(1u, 2u, DegreeType{3u}, zero);
            const V wrong_arguments(2u, 1u, DegreeType{3u}, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)lie_derivative(outer, wrong_size));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)lie_derivative(outer, wrong_arguments));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, outer.degree(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, field.degree(), 3u);
            equal(outer[0u][i00], X(2, 3, pr));
            equal(field[0u][i10], X(1, pr));
            equal(field[1u][i01], X(-1, pr));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("differential vector expression assignment preserves source characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i02({0u, 2u});
            D first(2u, 2u, zero), second(2u, 2u, zero), sparse(2u, 2u, zero);
            first[i00] = X(2, 3, pr);
            first[i10] = X(4, pr);
            first[i02] = X(5, pr);
            second[i00] = X(-7, pr);
            second[i02] = X(9, pr);
            const V source({first, second, sparse});
            V target(1u, 1u, DegreeType{1u}, zero);
            target = source[Range(0u, 3u)];
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const auto metadata = [&](const V& v, SizeType size) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.size(), size);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.degree(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().degree(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_element().argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_element().degree(), 2u);
                for (SizeType i = 0; i != size; ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].argument_size(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].degree(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].zero_coefficient().precision(), pr);
                }
            };
            metadata(target, 3u);
            const V& view = target;
            equal(view[0u][i00], X(2, 3, pr));
            equal(view[0u][i10], X(4, pr));
            equal(view[0u][i02], X(5, pr));
            equal(view[1u][i00], X(-7, pr));
            equal(view[1u][i02], X(9, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, view[2u].expansion().size(), 0u);

            // The source range aliases the destination and includes an
            // element which a premature resize would destroy.
            target = view[Range(1u, 3u)];
            metadata(target, 2u);
            equal(view[0u][i00], X(-7, pr));
            equal(view[0u][i02], X(9, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, view[1u].expansion().size(), 0u);
            const D wrong_degree(2u, 1u, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, target.set(0u, wrong_degree));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, target = view[Range(0u, 0u)]);
            metadata(target, 2u);
            equal(view[0u][i00], X(-7, pr));
            equal(view[0u][i02], X(9, pr));
            target.set(1u, first);
            equal(view[1u][i00], X(2, 3, pr));
            equal(view[1u][i02], X(5, pr));
            metadata(source, 3u);
            equal(source[0u][i00], X(2, 3, pr));
            equal(source[1u][i02], X(9, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, source[2u].expansion().size(), 0u);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("jet-valued in-place vector arithmetic preserves uniform characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i0({0u}), i1({1u}), i2({2u});
            // p = 2+3*u+5*u^2, s = 6+2*u, q = 4-u, r = 2.
            D p(1u, 2u, zero), s(1u, 2u, zero);
            D q(1u, 1u, zero), r(1u, 1u, zero);
            p[i0] = X(2, pr);
            p[i1] = X(3, pr);
            p[i2] = X(5, pr);
            s[i0] = X(6, pr);
            s[i1] = X(2, pr);
            q[i0] = X(4, pr);
            q[i1] = X(-1, pr);
            r[i0] = X(2, pr);
            const V high({p, s}), low({q, r});
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const auto metadata = [&](const V& v, SizeType size, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.size(), size);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.argument_size(), 1u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_element().degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.zero_coefficient().precision(), pr);
                for (SizeType i = 0u; i != size; ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].degree(), degree);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].argument_size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v[i].zero_coefficient().precision(), pr);
                }
            };
            const auto coefficients = [&](const V& v, const X& a0, const X& a1, const X& b0, const X& b1) {
                metadata(v, 2u, DegreeType{1u});
                equal(v[0u][i0], a0);
                equal(v[0u][i1], a1);
                equal(v[1u][i0], b0);
                equal(v[1u][i1], b1);
                equal(v[0u][i2], zero);
                equal(v[1u][i2], zero);
            };

            V result(high), low_copy(low);
            // A restricted component cannot independently lower its degree.
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result[0u] += q);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result[0u] -= q);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result[0u] *= q);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result[0u] /= q);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result[0u] = low_copy[0u]);
            metadata(result, 2u, DegreeType{2u});
            const V& unchanged = result;
            equal(unchanged[0u][i0], X(2, pr));
            equal(unchanged[0u][i1], X(3, pr));
            equal(unchanged[0u][i2], X(5, pr));

            // The higher-degree right operand may be truncated to the
            // existing component degree, without changing its metadata.
            low_copy[0u] += p;
            coefficients(low_copy, X(6, pr), X(2, pr), X(2, pr), zero);
            low_copy = low;
            low_copy[0u] -= p;
            coefficients(low_copy, X(2, pr), X(-4, pr), X(2, pr), zero);
            low_copy = low;
            low_copy[0u] *= p;
            coefficients(low_copy, X(8, pr), X(10, pr), X(2, pr), zero);
            low_copy = low;
            low_copy[0u] /= p;
            coefficients(low_copy, X(2, pr), X(-7, pr) / X(2, pr), X(2, pr), zero);

            // Whole-vector operations must adopt the common result degree.
            result += low;
            coefficients(result, X(6, pr), X(2, pr), X(8, pr), X(2, pr));
            result = high;
            result -= low;
            coefficients(result, X(-2, pr), X(4, pr), X(4, pr), X(2, pr));
            result = high;
            result *= q;
            coefficients(result, X(8, pr), X(10, pr), X(24, pr), X(2, pr));
            result = high;
            result /= q;
            coefficients(result, X(1, pr) / X(2, pr), X(7, pr) / X(8, pr),
                         X(3, pr) / X(2, pr), X(7, pr) / X(8, pr));

            result = low;
            result *= result[0u];
            coefficients(result, X(16, pr), X(-8, pr), X(8, pr), X(-2, pr));
            result = low;
            result /= result[0u];
            coefficients(result, X(1, pr), zero, X(1, pr) / X(2, pr), X(1, pr) / X(8, pr));

            V empty_high(0u, 1u, DegreeType{2u}, zero);
            const V empty_low(0u, 1u, DegreeType{1u}, zero);
            empty_high += empty_low;
            metadata(empty_high, 0u, DegreeType{1u});
            empty_high.set_degree(DegreeType{2u});
            empty_high -= empty_low;
            metadata(empty_high, 0u, DegreeType{1u});
            empty_high.set_degree(DegreeType{2u});
            empty_high *= q;
            metadata(empty_high, 0u, DegreeType{1u});
            empty_high.set_degree(DegreeType{2u});
            empty_high /= q;
            metadata(empty_high, 0u, DegreeType{1u});

            const V wrong_size(1u, 1u, DegreeType{1u}, zero);
            const V wrong_arguments(2u, 2u, DegreeType{1u}, zero);
            result = high;
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result += wrong_size);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, result -= wrong_arguments);
            metadata(result, 2u, DegreeType{2u});
            equal(unchanged[0u][i2], X(5, pr));
            metadata(high, 2u, DegreeType{2u});
            equal(high[0u][i2], X(5, pr));
            coefficients(low, X(4, pr), X(-1, pr), X(2, pr), zero);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("dense differential graded storage and series composition", [](Ariadne::Testing::Context& ctx) {
        using X = Rational;
        using D = DenseDifferential<X>;
        const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
        const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
        const auto equal = [&](const X& actual, const X& expected) {
            ARIADNE_TESTING_PROVE_CTX(ctx, actual == expected);
        };
        // Distinct coefficients detect a permutation of the dense indices.
        D p(2u, 2u);
        p.set_coefficient(i00, X(2));
        p.set_coefficient(i10, X(3));
        p.set_coefficient(i01, X(1));
        p.set_coefficient(i20, X(5));
        p.set_coefficient(i11, X(7));
        p.set_coefficient(i02, X(11));
        const D& source = p;
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, source.data().size(), 6u);
        equal(source.data()[0u], X(2));
        equal(source.data()[1u], X(3));
        equal(source.data()[2u], X(1));
        equal(source.data()[3u], X(5));
        equal(source.data()[4u], X(7));
        equal(source.data()[5u], X(11));
        const D linear = reduce(source, DegreeType{1u});
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, linear.degree(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, linear.data().size(), 3u);
        equal(linear[i00], X(2));
        equal(linear[i10], X(3));
        equal(linear[i01], X(1));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)linear[i20]);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)p[MultiIndex({1u})]);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)reduce(source, DegreeType{3u}));

        D short_accumulator(2u, 1u);
        acc(short_accumulator, X(2), source);
        equal(short_accumulator[i00], X(4));
        equal(short_accumulator[i10], X(6));
        equal(short_accumulator[i01], X(2));
        D long_accumulator(source);
        acc(long_accumulator, X(2), linear);
        equal(long_accumulator[i00], X(6));
        equal(long_accumulator[i10], X(9));
        equal(long_accumulator[i01], X(3));
        equal(long_accumulator[i20], X(5));
        equal(long_accumulator[i11], X(7));
        equal(long_accumulator[i02], X(11));

        // p=2+3*u+v+5*u^2+7*u*v+11*v^2.
        // p^2=4+12*u+4*v+29*u^2+34*u*v+45*v^2+O(3).
        const Series<X> square(Sqr{}, X(2));
        const D composed = compose(square, source);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, composed.degree(), 2u);
        equal(composed[i00], X(4));
        equal(composed[i10], X(12));
        equal(composed[i01], X(4));
        equal(composed[i20], X(29));
        equal(composed[i11], X(34));
        equal(composed[i02], X(45));
        D truncated(2u, 1u);
        compute_composition(truncated, square, source);
        const D& ct = truncated;
        equal(ct[i00], X(4));
        equal(ct[i10], X(12));
        equal(ct[i01], X(4));
        D aliased(source);
        compute_composition(aliased, square, aliased);
        const D& ca = aliased;
        equal(ca[i20], X(29));
        equal(ca[i11], X(34));
        equal(ca[i02], X(45));
        D invalid(2u, 3u);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute_composition(invalid, square, source));
        const D constant = D::variable(2u, DegreeType{0u}, X(2), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, constant.data().size(), 1u);
        equal(compose(square, constant).value(), X(4));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D::variable(2u, DegreeType{0u}, X(2), 2u));

        const D reciprocal = rec(linear);
        equal(reciprocal[i00], X(1) / X(2));
        equal(reciprocal[i10], -X(3) / X(4));
        equal(reciprocal[i01], -X(1) / X(4));
        equal(source[i00], X(2));
        equal(source[i20], X(5));
        equal(source[i11], X(7));
        equal(source[i02], X(11));
    });
    suite.add("dense differential checked combinatorial storage and index bounds", [](Ariadne::Testing::Context& ctx) {
        using D = DenseDifferential<Rational>;
        const SizeType limit = std::numeric_limits<SizeType>::max();
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(1u, 2u, DegreeType{2u}), 6u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(3u, 2u, DegreeType{2u}), 18u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(1u, 0u, DegreeType{100u}), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(1u, 1u, DegreeType{100u}), 101u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(1u, 2u, DegreeType{100u}), 5151u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compute_polynomial_data_size(0u, limit, DegreeType{1u}), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compute_polynomial_data_size(1u, limit, DegreeType{1u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compute_polynomial_data_size(limit, 1u, DegreeType{1u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)compute_polynomial_data_size(1u, 100u, DegreeType{100u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D(limit - 1u, DegreeType{1u}));

        // The narrow total degree of this index wraps to zero.
        const MultiIndex wrapped({std::numeric_limits<DegreeType>::max(), DegreeType{1u}});
        D p(2u, DegreeType{2u});
        const D& cp = p;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, p.set_coefficient(wrapped, Rational(0)));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)cp[wrapped]);

        // Verify ranks against independently enumerated graded order
        // for three variables, not just the two-variable quadratic.
        D q(3u, DegreeType{5u});
        for (SizeType i = 0u; i != q.data().size(); ++i) {
            q.set_coefficient_at(i, Rational(i));
        }
        const D& cq = q;
        MultiIndex a(3u);
        for (SizeType i = 0u; i != q.data().size(); ++i, ++a) {
            ARIADNE_TESTING_PROVE_CTX(ctx, cq[a] == Rational(i));
        }
        D high(1u, DegreeType{100u});
        high.set_coefficient(MultiIndex({DegreeType{100u}}), Rational(7));
        const D& ch = high;
        ARIADNE_TESTING_PROVE_CTX(ctx, ch.data()[100u] == Rational(7));
        ARIADNE_TESTING_PROVE_CTX(ctx, ch[MultiIndex({DegreeType{100u}})] == Rational(7));
    });
    suite.add("dense differential coefficient precision and series temporaries", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = DenseDifferential<X>;
            const auto pr = zero_value.precision();
            const X zero(0, pr);
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const auto metadata = [&](const D& d, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), degree);
                equal(d.zero_coefficient(), zero);
                for (SizeType i = 0u; i != d.data().size(); ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data()[i].precision(), pr);
                }
            };
            // A nonzero interval prototype supplies characteristics, not values.
            D p(2u, DegreeType{2u}, X(2, 3, pr));
            metadata(p, DegreeType{2u});
            for (SizeType i = 0u; i != p.data().size(); ++i) {
                equal(p.data()[i], zero);
            }
            p.set_coefficient(i00, X(2, pr));
            p.set_coefficient(i10, X(3, pr));
            p.set_coefficient(i01, X(1, pr));
            p.set_coefficient(i20, X(5, pr));
            p.set_coefficient(i11, X(7, pr));
            p.set_coefficient(i02, X(11, pr));
            const D& source = p;
            const D low = reduce(source, DegreeType{1u});
            metadata(low, DegreeType{1u});
            equal(low[i00], X(2, pr));
            equal(low[i10], X(3, pr));
            equal(low[i01], X(1, pr));
            const D negative = -source;
            metadata(negative, DegreeType{2u});
            equal(negative[i20], X(-5, pr));
            equal(negative[i11], X(-7, pr));
            const D sum = source + low;
            const D difference = source - low;
            const D product = source * low;
            for (const D& d: {sum, difference, product}) {
                metadata(d, DegreeType{1u});
            }
            equal(sum[i00], X(4, pr));
            equal(sum[i10], X(6, pr));
            equal(sum[i01], X(2, pr));
            equal(difference[i00], zero);
            equal(difference[i10], zero);
            equal(difference[i01], zero);
            equal(product[i00], X(4, pr));
            equal(product[i10], X(12, pr));
            equal(product[i01], X(4, pr));

            // Independent quadratic oracle, including all Horner coefficients.
            const Series<X> square(Sqr{}, X(2, pr));
            const D composed = compose(square, source);
            metadata(composed, DegreeType{2u});
            equal(composed[i00], X(4, pr));
            equal(composed[i10], X(12, pr));
            equal(composed[i01], X(4, pr));
            equal(composed[i20], X(29, pr));
            equal(composed[i11], X(34, pr));
            equal(composed[i02], X(45, pr));
            const D reciprocal = rec(low);
            metadata(reciprocal, DegreeType{1u});
            equal(reciprocal[i00], X(0.5_x, pr));
            equal(reciprocal[i10], X(-0.75_x, pr));
            equal(reciprocal[i01], X(-0.25_x, pr));

            const D variable = D::variable(2u, DegreeType{2u}, X(2, 3, pr), 1u);
            const D constant = D::constant(2u, DegreeType{2u}, X(2, 3, pr));
            metadata(variable, DegreeType{2u});
            metadata(constant, DegreeType{2u});
            equal(variable[i00], X(2, 3, pr));
            equal(variable[i01], X(1, pr));
            equal(variable[i10], zero);
            equal(variable[i02], zero);
            equal(constant[i00], X(2, 3, pr));
            equal(constant[i01], zero);
            D assigned(source);
            assigned = X(2, 3, pr);
            const D& ca = assigned;
            metadata(ca, DegreeType{2u});
            equal(ca[i00], X(2, 3, pr));
            for (SizeType i = 1u; i != ca.data().size(); ++i) {
                equal(ca.data()[i], zero);
            }
            metadata(source, DegreeType{2u});
            equal(source[i00], X(2, pr));
            equal(source[i20], X(5, pr));
            equal(source[i11], X(7, pr));
            equal(source[i02], X(11, pr));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("dense differential checked gradients and calculus", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class X>(const X& zero) {
            using D = DenseDifferential<X>;
            const auto number = [&](Int n) {
                X result = zero;
                result = n;
                return result;
            };
            const auto equal = [&](const X& actual, const X& expected) {
                if constexpr (Same<X, Rational>) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, actual == expected);
                } else {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), zero.precision());
                }
            };
            const auto metadata = [&](const D& d, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), degree);
                equal(d.zero_coefficient(), zero);
                if constexpr (not Same<X, Rational>) {
                    for (SizeType k = 0u; k != d.data().size(); ++k) {
                        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data()[k].precision(), zero.precision());
                    }
                }
            };
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            const MultiIndex i30({3u, 0u}), i21({2u, 1u}), i12({1u, 2u}), i03({0u, 3u});
            // f = 6+8*u+10*v+12*u^2+14*u*v+18*v^2.
            D f(2u, DegreeType{2u}, zero);
            f.set_coefficient(i00, number(6));
            f.set_gradient(0u, number(8));
            f.set_gradient(SizeType{1u}, number(10));
            f.set_coefficient(i20, number(12));
            f.set_coefficient(i11, number(14));
            f.set_coefficient(i02, number(18));
            const D& cf = f;
            equal(cf.gradient(0u), number(8));
            equal(cf[SizeType{1u}], number(10));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)cf.gradient(2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, f.set_gradient(2u, number(1)));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)f[SizeType{2u}]);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)cf[SizeType{2u}]);

            const D du = derivative(cf, 0u);
            const D dv = derivative(cf, 1u);
            metadata(du, DegreeType{1u});
            metadata(dv, DegreeType{1u});
            equal(du[i00], number(8));
            equal(du[i10], number(24));
            equal(du[i01], number(14));
            equal(dv[i00], number(10));
            equal(dv[i10], number(14));
            equal(dv[i01], number(36));

            const D integral = antiderivative(cf, 0u);
            metadata(integral, DegreeType{3u});
            equal(integral[i00], zero);
            equal(integral[i10], number(6));
            equal(integral[i01], zero);
            equal(integral[i20], number(4));
            equal(integral[i11], number(10));
            equal(integral[i02], zero);
            equal(integral[i30], number(4));
            equal(integral[i21], number(7));
            equal(integral[i12], number(18));
            equal(integral[i03], zero);
            const D recovered = derivative(integral, 0u);
            metadata(recovered, DegreeType{2u});
            for (SizeType k = 0u; k != cf.data().size(); ++k) {
                equal(recovered.data()[k], cf.data()[k]);
            }

            D constant = D::constant(2u, DegreeType{0u}, number(6));
            const D& cc = constant;
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)cc.gradient(0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, constant.set_gradient(0u, number(1)));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)constant[SizeType{0u}]);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)cc[SizeType{0u}]);
            const D dc = derivative(cc, 1u);
            metadata(dc, DegreeType{0u});
            equal(dc.value(), zero);
            const D ic = antiderivative(cc, 1u);
            metadata(ic, DegreeType{1u});
            equal(ic[i00], zero);
            equal(ic[i10], zero);
            equal(ic[i01], number(6));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(cc, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(cf, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(cf, 2u));
            const D no_arguments(0u, DegreeType{0u}, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(no_arguments, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(no_arguments, 0u));
            equal(cc.value(), number(6));
            equal(cf[i00], number(6));
            equal(cf[i10], number(8));
            equal(cf[i01], number(10));
            equal(cf[i20], number(12));
            equal(cf[i11], number(14));
            equal(cf[i02], number(18));
        };
        check(Rational(0));
        check(FloatDPBounds(0, dp));
        check(FloatMPBounds(0, MultiplePrecision(128u)));

        const DenseDifferential<Rational> maximal(1u, std::numeric_limits<DegreeType>::max());
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(maximal, 0u));
    });
    suite.add("dense evaluation and zero-argument arithmetic", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class X>(const X& zero) {
            using D = DenseDifferential<X>;
            const auto number = [&](Int n) {
                X result = zero;
                result = n;
                return result;
            };
            const auto equal = [&](const X& actual, const X& expected) {
                if constexpr (Same<X, Rational>) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, actual == expected);
                } else {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), zero.precision());
                }
            };
            const MultiIndex i00({0u, 0u}), i10({1u, 0u}), i01({0u, 1u});
            const MultiIndex i20({2u, 0u}), i11({1u, 1u}), i02({0u, 2u});
            D f(2u, DegreeType{2u}, zero);
            f.set_coefficient(i00, number(2));
            f.set_coefficient(i10, number(3));
            f.set_coefficient(i01, number(1));
            f.set_coefficient(i20, number(5));
            f.set_coefficient(i11, number(7));
            f.set_coefficient(i02, number(11));
            const Vector<X> point({number(2), number(-1)});
            // 2+6-1+20-14+11 = 24.
            equal(evaluate(f, point), number(24));
            equal(evaluate<X, X>(f, point), number(24));
            const Vector<X> origin(2u, zero);
            equal(evaluate(f, origin), number(2));
            const D constant = D::constant(2u, DegreeType{0u}, number(7));
            equal(evaluate(constant, point), number(7));
            const Vector<X> empty(0u, zero);
            const Vector<X> wrong(1u, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)evaluate(f, wrong));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)evaluate(constant, empty));

            const D a = D::constant(0u, DegreeType{4u}, number(2));
            const D b = D::constant(0u, DegreeType{2u}, number(3));
            const MultiIndex scalar(0u);
            equal(evaluate(a, empty), number(2));
            equal(a[scalar], number(2));
            const D sum = a + b;
            const D difference = a - b;
            const D product = a * b;
            const D quotient = a / a;
            for (const D& d: {sum, difference, product}) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data().size(), 1u);
                equal(d.zero_coefficient(), zero);
            }
            equal(sum.value(), number(5));
            equal(difference.value(), number(-1));
            equal(product.value(), number(6));
            equal(quotient.value(), number(1));
            D accumulated = D::constant(0u, DegreeType{3u}, number(5));
            acc(accumulated, a, b);
            equal(accumulated.value(), number(11));
            const Series<X> square(Sqr{}, number(2));
            const D composed = compose(square, a);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, composed.degree(), 4u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, composed.data().size(), 1u);
            equal(composed.value(), number(4));
            const D zero_degree = D::constant(2u, DegreeType{0u}, number(2));
            equal(compose(square, zero_degree).value(), number(4));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(f + a));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(f - a));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(f * a));
            std::ostringstream stream;
            stream << a;
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, stream.str().substr(0u, 7u), std::string("D(0,4)["));
            equal(a.value(), number(2));
            equal(b.value(), number(3));
            equal(evaluate(f, point), number(24));
        };
        check(Rational(0));
        check(FloatDPBounds(0, dp));
        check(FloatMPBounds(0, MultiplePrecision(128u)));

        // Distinct coefficient and argument types, with exact rational oracle.
        DenseDifferential<Integer> p(1u, DegreeType{2u});
        p.set_coefficient(MultiIndex({0u}), Integer(1));
        p.set_coefficient(MultiIndex({1u}), Integer(2));
        p.set_coefficient(MultiIndex({2u}), Integer(3));
        const Vector<Rational> point(1u, Rational(1) / Rational(2));
        ARIADNE_TESTING_PROVE_CTX(ctx, evaluate(p, point) == Rational(11) / Rational(4));
    });
    suite.add("dense differential aliased accumulation and compound assignment", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class X>(const X& zero) {
            using D = DenseDifferential<X>;
            const auto number = [&](Int n) {
                X result = zero;
                result = n;
                return result;
            };
            const auto equal = [&](const X& actual, const X& expected) {
                if constexpr (Same<X, Rational>) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, actual == expected);
                } else {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), zero.precision());
                }
            };
            const auto coefficients = [&](const D& d, DegreeType degree, Int c0, Int c1, Int c2) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 1u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data().size(), static_cast<SizeType>(degree) + 1u);
                equal(d.zero_coefficient(), zero);
                equal(d.data()[0u], number(c0));
                equal(d.data()[1u], number(c1));
                if (degree >= 2u) {
                    equal(d.data()[2u], number(c2));
                }
            };
            // p=2+3*u+5*u^2, q=4-u (known through degree two).
            D p(1u, DegreeType{2u}, zero), q(1u, DegreeType{2u}, zero);
            p.set_coefficient_at(0u, number(2));
            p.set_coefficient_at(1u, number(3));
            p.set_coefficient_at(2u, number(5));
            q.set_coefficient_at(0u, number(4));
            q.set_coefficient_at(1u, number(-1));
            const D& cp = p;
            const D& cq = q;
            const D low = reduce(cq, DegreeType{1u});

            // p*q=8+10*u+17*u^2, p^2=4+12*u+29*u^2.
            D r(cp);
            acc(r, r, cq);
            coefficients(r, DegreeType{2u}, 10, 13, 22);
            r = cq;
            acc(r, cp, r);
            coefficients(r, DegreeType{2u}, 12, 9, 17);
            r = cp;
            acc(r, r, r);
            coefficients(r, DegreeType{2u}, 6, 15, 34);
            r = low;
            acc(r, cp, r);
            coefficients(r, DegreeType{1u}, 12, 9, 0);

            r = cp;
            acc(r, r.value(), r);
            coefficients(r, DegreeType{2u}, 6, 9, 15);
            r = cp;
            acc(r, r.value(), cq);
            coefficients(r, DegreeType{2u}, 10, 1, 5);
            r = cp;
            r *= r.value();
            coefficients(r, DegreeType{2u}, 4, 6, 10);
            r /= r.value();
            const D& scaled = r;
            equal(scaled.data()[0u], number(1));
            equal(scaled.data()[1u], number(3) / number(2));
            equal(scaled.data()[2u], number(5) / number(2));

            r = cp;
            r += low;
            coefficients(r, DegreeType{1u}, 6, 2, 0);
            r = cp;
            r -= low;
            coefficients(r, DegreeType{1u}, -2, 4, 0);
            r = cp;
            Ariadne::operator+=(r, low);
            coefficients(r, DegreeType{1u}, 6, 2, 0);
            r = cp;
            const D& self = r;
            r += self;
            coefficients(r, DegreeType{2u}, 4, 6, 10);
            r -= self;
            coefficients(r, DegreeType{2u}, 0, 0, 0);
            r = cp;
            r.assign(low);
            coefficients(r, DegreeType{2u}, 4, -1, 5);

            // Equal storage size is not sufficient for equal argument size.
            const D wrong(2u, DegreeType{1u}, zero);
            r = cp;
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r += wrong);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r -= wrong);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r.assign(wrong));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, acc(r, r, wrong));
            coefficients(r, DegreeType{2u}, 2, 3, 5);
            r = low;
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r.assign(cp));
            coefficients(r, DegreeType{1u}, 4, -1, 0);

            D scalar = D::constant(0u, DegreeType{3u}, number(2));
            acc(scalar, scalar, scalar);
            equal(scalar.value(), number(6));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, scalar.degree(), 3u);
            coefficients(cp, DegreeType{2u}, 2, 3, 5);
            coefficients(cq, DegreeType{2u}, 4, -1, 0);
            coefficients(low, DegreeType{1u}, 4, -1, 0);
        };
        check(Rational(0));
        check(FloatDPBounds(0, dp));
        check(FloatMPBounds(0, MultiplePrecision(128u)));
    });
    suite.add("dense differential vector factories and characteristics", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class X>(const X& zero) {
            using D = DenseDifferential<X>;
            const auto number = [&](Int n) {
                X result = zero;
                result = n;
                return result;
            };
            const auto equal = [&](const X& actual, const X& expected) {
                if constexpr (Same<X, Rational>) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, actual == expected);
                } else {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), zero.precision());
                }
            };
            const auto metadata = [&](const D& d, SizeType as, DegreeType degree) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), as);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), degree);
                equal(d.zero_coefficient(), zero);
                if constexpr (not Same<X, Rational>) {
                    for (SizeType k = 0u; k != d.data().size(); ++k) {
                        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data()[k].precision(), zero.precision());
                    }
                }
            };
            const Vector<X> point({number(2), number(-3)});
            const auto constants = D::constants(2u, 3u, DegreeType{2u}, point);
            const auto variables = D::variables(2u, 2u, DegreeType{2u}, point);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, constants.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, variables.size(), 2u);
            for (SizeType i = 0u; i != 2u; ++i) {
                metadata(constants[i], 3u, DegreeType{2u});
                metadata(variables[i], 2u, DegreeType{2u});
                equal(constants[i].value(), point[i]);
                equal(variables[i].value(), point[i]);
                for (SizeType k = 1u; k != constants[i].data().size(); ++k) {
                    equal(constants[i].data()[k], zero);
                }
                for (SizeType k = 1u; k != variables[i].data().size(); ++k) {
                    equal(variables[i].data()[k], number(k == i + 1u ? 1 : 0));
                }
            }
            const auto check_zero = [&](const Vector<D>& v, SizeType as, DegreeType degree) {
                const D z = v.zero_element();
                metadata(z, as, degree);
                for (SizeType k = 0u; k != z.data().size(); ++k) {
                    equal(z.data()[k], zero);
                }
            };
            check_zero(constants, 3u, DegreeType{2u});
            check_zero(variables, 2u, DegreeType{2u});
            const auto degree_zero = D::variables(2u, 2u, DegreeType{0u}, point);
            check_zero(degree_zero, 2u, DegreeType{0u});
            for (SizeType i = 0u; i != 2u; ++i) {
                metadata(degree_zero[i], 2u, DegreeType{0u});
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, degree_zero[i].data().size(), 1u);
                equal(degree_zero[i].value(), point[i]);
            }
            const Vector<X> empty(0u, zero);
            const auto empty_constants = D::constants(0u, 3u, DegreeType{2u}, empty);
            const auto empty_variables = D::variables(0u, 0u, DegreeType{3u}, empty);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_constants.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_variables.size(), 0u);
            check_zero(empty_constants, 3u, DegreeType{2u});
            check_zero(empty_variables, 0u, DegreeType{3u});
            const auto scalar_constants = D::constants(2u, 0u, DegreeType{2u}, point);
            check_zero(scalar_constants, 0u, DegreeType{2u});
            equal(scalar_constants[0u].value(), number(2));
            equal(scalar_constants[1u].value(), number(-3));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D::constants(1u, 3u, DegreeType{2u}, point));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D::variables(1u, 2u, DegreeType{2u}, point));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D::variables(2u, 3u, DegreeType{2u}, point));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D::variables(0u, 1u, DegreeType{0u}, empty));
            equal(point[0u], number(2));
            equal(point[1u], number(-3));
        };
        check(Rational(0));
        check(FloatDPBounds(0, dp));
        check(FloatMPBounds(0, MultiplePrecision(128u)));
    });
    suite.add("dense mixed precision storage and arithmetic", [](Ariadne::Testing::Context& ctx) {
        using X = FloatMPBounds;
        using D = DenseDifferential<X>;
        const MultiplePrecision hi(128u), lo(64u);
        const X hz(0, hi), lz(0, lo);
        const auto metadata = [&](const D& d, MultiplePrecision pr) {
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.zero_coefficient().precision(), pr);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.coefficient_characteristics(), pr);
            for (SizeType i = 0u; i != d.data().size(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data()[i].precision(), pr);
            }
        };
        const auto coefficients = [&](const D& d, MultiplePrecision pr, Int a, Int b, Int c) {
            metadata(d, pr);
            const Int expected[] = {a, b, c};
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data().size(), 3u);
            for (SizeType i = 0u; i != 3u; ++i) {
                const X exact(expected[i], pr);
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(d.data()[i], exact));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(exact, d.data()[i]));
            }
        };
        D p(1u, DegreeType{2u}, hz), q(1u, DegreeType{2u}, lz);
        p.set_coefficient_at(0u, X(2, hi));
        p.set_coefficient_at(1u, X(3, hi));
        p.set_coefficient_at(2u, X(5, hi));
        q.set_coefficient_at(0u, X(4, lo));
        q.set_coefficient_at(1u, X(-1, lo));
        const D& cp = p;
        const D& cq = q;
        coefficients(cp + cq, lo, 6, 2, 5);
        coefficients(cp - cq, lo, -2, 4, 5);
        coefficients(cp * cq, lo, 8, 10, 17);
        D r(cp);
        r += cq;
        coefficients(r, lo, 6, 2, 5);
        r = cp;
        r *= X(2, lo);
        coefficients(r, lo, 4, 6, 10);
        r = cp;
        r /= X(1, lo);
        coefficients(r, lo, 2, 3, 5);
        coefficients(cp / X(1, lo), lo, 2, 3, 5);

        r = cp;
        r.set_value(X(7, lo));
        r.set_gradient(0u, X(8, lo));
        coefficients(r, hi, 7, 8, 5);
        r += X(2, lo);
        r -= X(1, lo);
        coefficients(r, hi, 8, 8, 5);
        r = X(4, lo);
        coefficients(r, hi, 4, 0, 0);
        r.assign(cq);
        coefficients(r, hi, 4, -1, 0);

        r = cp;
        acc(r, cp, cq);
        coefficients(r, hi, 10, 13, 22);
        r = cp;
        acc(r, X(2, lo), cq);
        coefficients(r, hi, 10, 1, 5);
        const Series<X> square(Sqr{}, X(2, lo));
        coefficients(compose(square, cp), hi, 4, 12, 29);

        // A non-dyadic exact rational is enclosed at both precisions.
        // Narrowing the stored precision must not discard the high-precision enclosure.
        const Rational third = Rational(1) / Rational(3);
        const X high_third(third, hi);
        D low_target(1u, DegreeType{2u}, lz);
        low_target.set_value(high_third);
        low_target.set_gradient(0u, high_third);
        const D& cl = low_target;
        metadata(cl, lo);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, cl.value()));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, cl.gradient(0u)));
        coefficients(cp, hi, 2, 3, 5);
        coefficients(cq, lo, 4, -1, 0);
    });
    suite.add("dense pointer construction preserves storage characteristics", [](Ariadne::Testing::Context& ctx) {
        using X = FloatMPBounds;
        using D = DenseDifferential<X>;
        const MultiplePrecision hi(128u), lo(64u);
        const X hz(0, hi), lz(0, lo);
        const Rational third = Rational(1) / Rational(3);
        const X high_third(third, hi), low_third(third, lo);
        const X mixed[] = {X(2, lo), high_third, X(-5, hi)};
        const auto metadata = [&](const D& d, MultiplePrecision pr) {
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data().size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.coefficient_characteristics(), pr);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.zero_coefficient().precision(), pr);
            for (SizeType i = 0u; i != d.data().size(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.data()[i].precision(), pr);
            }
        };
        const D inferred(1u, DegreeType{2u}, mixed);
        metadata(inferred, lo);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(X(2, lo), inferred.data()[0u]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, inferred.data()[1u]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(inferred.data()[1u], low_third));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(X(-5, lo), inferred.data()[2u]));
        const D explicit_hi(1u, DegreeType{2u}, mixed, hz);
        metadata(explicit_hi, hi);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, explicit_hi.data()[1u]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(explicit_hi.data()[1u], high_third));
        const int integers[] = {2, 3, -5};
        const D explicit_lo(1u, DegreeType{2u}, integers, lz);
        metadata(explicit_lo, lo);
        for (SizeType i = 0u; i != 3u; ++i) {
            const X expected(integers[i], lo);
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, explicit_lo.data()[i]));
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(explicit_lo.data()[i], expected));
        }
        const DenseDifferential<Rational> exact(1u, DegreeType{2u}, integers);
        for (SizeType i = 0u; i != 3u; ++i) {
            ARIADNE_TESTING_PROVE_CTX(ctx, exact.data()[i] == Rational(integers[i]));
        }
        const D constant(0u, DegreeType{4u}, mixed, hz);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, constant.data().size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, constant.value().precision(), hi);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(constant.value(), X(2, hi)));
        const X* missing = nullptr;
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D(1u, DegreeType{2u}, missing));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D(1u, DegreeType{2u}, missing, hz));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)D(std::numeric_limits<SizeType>::max(), DegreeType{1u}, mixed));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, mixed[0u].precision(), lo);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, mixed[1u].precision(), hi);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(mixed[1u], high_third));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, mixed[1u]));
    });
    suite.add("dense coefficient encapsulation and checked mutation", [](Ariadne::Testing::Context& ctx) {
        using X = FloatMPBounds;
        using D = DenseDifferential<X>;
        static_assert(std::is_same_v<decltype(std::declval<D&>().data()), std::span<const X>>);
        static_assert(std::is_same_v<decltype(std::declval<D&>().value()), const X&>);
        static_assert(std::is_same_v<decltype(std::declval<D&>()[std::declval<const MultiIndex&>()]), const X&>);
        static_assert(std::is_same_v<decltype(std::declval<D&>()[SizeType{0u}]), const X&>);
        const auto exposes_storage = []<class T>() {
            return requires(T& t) { t._data; } || requires(T& t) { t._degree; } ||
                   requires(T& t) { t._argument_size; };
        };
        static_assert(!exposes_storage.template operator()<D>());
        const MultiplePrecision hi(128u), lo(64u);
        const X zero(0, lo);
        const Rational third = Rational(1) / Rational(3);
        const X high_third(third, hi);
        const MultiIndex i0({0u}), i1({1u}), i2({2u});
        D jet(1u, DegreeType{2u}, zero);
        jet.set_value(high_third);
        jet.set_gradient(0u, X(2, hi));
        jet.set_coefficient(i2, high_third);
        const auto coefficients = jet.data();
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, coefficients.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, jet.coefficient_characteristics(), lo);
        for (const X& coefficient: coefficients) {
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, coefficient.precision(), lo);
        }
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, jet[i0]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, jet[i2]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(X(2, lo), jet[i1]));
        jet.set_coefficient_at(1u, high_third);
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, jet[i1]));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, jet.set_coefficient_at(3u, X(7, hi)));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, jet.set_coefficient(MultiIndex({3u}), X(7, hi)));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, jet.set_coefficient(MultiIndex({0u, 0u}), X(7, hi)));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, jet.set_gradient(1u, X(7, hi)));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, jet.argument_size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, jet.degree(), DegreeType{2u});
        for (const X& coefficient: jet.data()) {
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, coefficient.precision(), lo);
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(high_third, coefficient));
        }
    });
    suite.add("dense vector controlled component access and construction", [](Ariadne::Testing::Context& ctx) {
        using X = FloatMPBounds;
        using D = DenseDifferential<X>;
        using V = Vector<D>;
        static_assert(std::is_same_v<decltype(std::declval<V&>()[SizeType{0u}]), const D&>);
        static_assert(std::is_same_v<decltype(std::declval<V&>().at(0u)), const D&>);
        static_assert(std::is_same_v<decltype(std::declval<V&>().get(0u)), const D&>);
        static_assert(std::is_same_v<decltype(std::declval<const V&>().array()), std::span<const D>>);
        // Range reads are values, not writable aliases. In particular
        // there must be no set operation or lvalue component reference.
        using R = decltype(std::declval<V&>()[Range(0u, 1u)]);
        const auto has_range_set = []<class T>() {
            return requires(T& r, const D& d) { r.set(0u, d); };
        };
        static_assert(!has_range_set.template operator()<R>());
        static_assert(!std::is_lvalue_reference_v<decltype(std::declval<R&>()[0u])>);
        using P = decltype(project(std::declval<V&>(), Range(0u, 1u)));
        static_assert(!has_range_set.template operator()<P>());
        static_assert(!std::is_lvalue_reference_v<decltype(std::declval<P&>()[0u])>);

        const MultiplePrecision hi(128u), lo(64u);
        const X hz(0, hi), lz(0, lo);
        D p(1u, DegreeType{2u}, hz), s(1u, DegreeType{2u}, hz);
        p.set_value(X(2, hi));
        p.set_gradient(0u, X(3, hi));
        p.set_coefficient_at(2u, X(5, hi));
        s.set_value(X(6, hi));
        s.set_gradient(0u, X(2, hi));
        D q(1u, DegreeType{1u}, lz), t(1u, DegreeType{1u}, lz);
        q.set_value(X(4, lo));
        q.set_gradient(0u, X(-1, lo));
        t.set_value(X(2, lo));
        const D wrong_arguments(2u, DegreeType{1u}, hz);
        const D wrong_degree(1u, DegreeType{1u}, hz);
        const D wrong_precision(1u, DegreeType{2u}, lz);
        const V high({p, s}), low({q, t});
        V r(high);
        struct InconsistentExpression : VectorExpression<InconsistentExpression> {
            using ScalarType = D;
            const D& first;
            const D& second;
            InconsistentExpression(const D& a, const D& b) : first(a), second(b) {}
            SizeType size() const { return 2u; }
            D zero_element() const { return D(first.characteristics()); }
            const D& operator[](SizeType i) const { return i == 0u ? first : second; }
        };
        const auto metadata = [&](const V& v, SizeType n, DegreeType degree, MultiplePrecision pr) {
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.size(), n);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().argument_size, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().degree, degree);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, v.element_characteristics().coefficient_characteristics, pr);
            const D zero = v.zero_element();
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, zero.degree(), degree);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, zero.coefficient_characteristics(), pr);
            for (const D& d: v.array()) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 1u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), degree);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.coefficient_characteristics(), pr);
                for (const X& c: d.data()) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, c.precision(), pr);
                }
            }
        };
        const auto equal = [&](const X& actual, const X& expected) {
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
        };
        const auto coefficients = [&](const V& v, const X& a0, const X& a1, const X& b0, const X& b1) {
            metadata(v, 2u, DegreeType{1u}, lo);
            equal(v[0u].data()[0u], a0);
            equal(v[0u].data()[1u], a1);
            equal(v[1u].data()[0u], b0);
            equal(v[1u].data()[1u], b1);
        };

        // Release-active checks, even for equal storage sizes but
        // incompatible degree, dimension or coefficient precision.
        for (const D& bad: {wrong_arguments, wrong_degree, wrong_precision}) {
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r.set(0u, bad));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V({p, bad}));
            const Array<D> imported(InitializerList<D>{p, bad});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(imported));
            const UniformArray<D> raw(InitializerList<D>{p, bad});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(raw));
            const List<D> list({p, bad});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(list));
            const auto g = [&](SizeType i) { return i == 0u ? p : bad; };
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(2u, g));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(2u, g, p));
            const InconsistentExpression expression(p, bad);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)V(expression));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r = expression);
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, r.set(2u, p));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)r[2u]);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)r[Range(1u, 3u)]);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)r[Range(2u, 1u)]);
        metadata(r, 2u, DegreeType{2u}, hi);
        equal(r[0u].data()[2u], X(5, hi));
        r.set(0u, s);
        equal(r[0u].value(), X(6, hi));

        SizeType calls = 0u;
        const auto generator = [&](SizeType i) { ++calls; return i == 0u ? p : s; };
        const V inferred(2u, generator);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, calls, 2u);
        metadata(inferred, 2u, DegreeType{2u}, hi);
        const V explicit_prototype(2u, generator, p);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, calls, 4u);
        metadata(explicit_prototype, 2u, DegreeType{2u}, hi);
        const V tuple_prototype(2u, generator, Tuple<D>(p));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, calls, 6u);
        metadata(tuple_prototype, 2u, DegreeType{2u}, hi);
        V empty(0u, generator, p);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, calls, 6u);
        metadata(empty, 0u, DegreeType{2u}, hi);

        // Whole-vector operations reuse scalar arithmetic and adopt the
        // common result degree and precision, including aliased factors.
        r = high;
        r += low;
        coefficients(r, X(6, lo), X(2, lo), X(8, lo), X(2, lo));
        r = high;
        r -= low;
        coefficients(r, X(-2, lo), X(4, lo), X(4, lo), X(2, lo));
        r = high;
        r *= q;
        coefficients(r, X(8, lo), X(10, lo), X(24, lo), X(2, lo));
        r = high;
        r /= q;
        coefficients(r, X(1, lo) / X(2, lo), X(7, lo) / X(8, lo),
                     X(3, lo) / X(2, lo), X(7, lo) / X(8, lo));
        r = low;
        r *= r[0u];
        coefficients(r, X(16, lo), X(-8, lo), X(8, lo), X(-2, lo));
        r = low;
        r /= r[0u];
        coefficients(r, X(1, lo), lz, X(1, lo) / X(2, lo), X(1, lo) / X(8, lo));
        r = low;
        r *= X(2, hi);
        coefficients(r, X(8, lo), X(-2, lo), X(4, lo), lz);
        r /= X(2, hi);
        coefficients(r, X(4, lo), X(-1, lo), X(2, lo), lz);

        // Materialize an aliased range before replacing the container.
        r = high;
        const V& view = r;
        r = view[Range(1u, 2u)];
        metadata(r, 1u, DegreeType{2u}, hi);
        equal(r[0u].value(), X(6, hi));
        r.resize(2u);
        metadata(r, 2u, DegreeType{2u}, hi);
        equal(r[1u].value(), hz);
        UniformArray<D> imported(InitializerList<D>{p, s});
        const V copied(imported);
        imported.set(0u, s);
        equal(copied[0u].value(), X(2, hi));
        const V joined = join(high, high);
        metadata(joined, 4u, DegreeType{2u}, hi);
        equal(joined[2u].data()[2u], X(5, hi));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)join(high, low));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)join(high, wrong_precision, high));
        const V empty_low(0u, q);
        empty += empty_low;
        metadata(empty, 0u, DegreeType{1u}, lo);
        const V empty_joined = join(empty, empty_low);
        metadata(empty_joined, 0u, DegreeType{1u}, lo);
        metadata(high, 2u, DegreeType{2u}, hi);
        equal(high[0u].data()[2u], X(5, hi));
        coefficients(low, X(4, lo), X(-1, lo), X(2, lo), lz);
    });
    suite.add("sparse differential calculus index and degree boundaries", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F prototype) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = prototype.precision();
            const X zero(0, pr);
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };
            const MultiIndex i0({0u}), i1({1u}), i2({2u}), i3({3u});
            D p(1u, 2u, zero);
            p[i0] = X(2, pr);
            p[i1] = X(4, pr);
            p[i2] = X(6, pr);
            const D primitive = antiderivative(p, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, primitive.degree(), DegreeType{3u});
            equal(primitive[i0], zero);
            equal(primitive[i1], X(2, pr));
            equal(primitive[i2], X(2, pr));
            equal(primitive[i3], X(2, pr));
            const D recovered = derivative(primitive, 0u);
            equal(recovered[i0], X(2, pr));
            equal(recovered[i1], X(4, pr));
            equal(recovered[i2], X(6, pr));
            const V vector({p, p});
            const V integrated = antiderivative(vector, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, integrated.degree(), DegreeType{3u});
            equal(integrated[1u][i3], X(2, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(p, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(p, 1u));
            const D constant(1u, 0u, zero), no_arguments(0u, 0u, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(constant, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(no_arguments, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(no_arguments, 0u));
            const V empty(0u, 1u, DegreeType{2u}, zero);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)derivative(empty, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)antiderivative(empty, 1u));
            const V empty_derivative = derivative(empty, 0u);
            const V empty_primitive = antiderivative(empty, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_derivative.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_derivative.degree(), DegreeType{1u});
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_primitive.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty_primitive.degree(), DegreeType{3u});
            constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
            const D high(1u, limit, zero);
            const V high_vector(1u, high), high_empty(0u, high);
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)antiderivative(high, 0u));
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)antiderivative(high_vector, 0u));
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)antiderivative(high_empty, 0u));
            D below(1u, static_cast<DegreeType>(limit - 1u), zero);
            below[i0] = X(2, pr);
            const D maximal = antiderivative(below, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, maximal.degree(), limit);
            // The input remains sparse: no maximum-degree dense allocation.
            equal(maximal[i1], X(2, pr));
            equal(p[i2], X(6, pr));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("sparse differential flow coordinates and degree bounds", [](Ariadne::Testing::Context& ctx) {
        auto check = [&]<class F>(const F& prototype) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using V = Vector<D>;
            const auto pr = prototype.precision();
            const X zero(0u, pr), one(1u, pr), two(2u, pr), three(3u, pr), five(5u, pr);
            const Vector<X> x0(1u, five), parameters(1u, three), empty(0u, zero);
            const auto equal = [&](const X& actual, const X& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.precision(), pr);
            };

            // For x' = a, the solution is x0 + (3 + da) * dt.
            const V autonomous = {D::variable(2u, 1u, three, 1u)};
            const V autonomous_flow = flow(autonomous, x0, parameters);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, autonomous_flow.argument_size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, autonomous_flow.degree(), DegreeType{2u});
            equal(autonomous_flow[0u][MultiIndex({0u, 0u, 0u})], five);
            equal(autonomous_flow[0u][MultiIndex({1u, 0u, 0u})], one);
            equal(autonomous_flow[0u][MultiIndex({0u, 1u, 0u})], three);
            equal(autonomous_flow[0u][MultiIndex({0u, 0u, 1u})], zero);
            equal(autonomous_flow[0u][MultiIndex({0u, 1u, 1u})], one);
            equal(autonomous_flow[0u][MultiIndex({0u, 2u, 0u})], zero);

            // For x' = t + a at t0 = 2, the solution adds dt^2 / 2.
            const V timed = {D::variable(3u, 1u, two, 1u) + D::variable(3u, 1u, three, 2u)};
            const V timed_flow = flow(timed, x0, two, parameters);
            equal(timed_flow[0u][MultiIndex({0u, 1u, 0u})], five);
            equal(timed_flow[0u][MultiIndex({0u, 1u, 1u})], one);
            equal(timed_flow[0u][MultiIndex({0u, 2u, 0u})], one / two);

            constexpr DegreeType limit = std::numeric_limits<DegreeType>::max();
            const V high(1u, 1u, limit, one), high_extra(1u, 2u, limit, one), high_both(1u, 3u, limit, one);
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)flow(high, x0));
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)flow(high_extra, x0, two));
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)flow(high_extra, x0, parameters));
            ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::overflow_error, (void)flow(high_both, x0, two, parameters));

            const V high_field = {D::constant(2u, limit, two)};
            const V initial_jet = {D::variable(2u, 2u, five, 0u)};
            const V time_jet = {D::variable(2u, limit, two, 1u)};
            const V bounded_flow = V::_flow(high_field, initial_jet, time_jet);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, bounded_flow.degree(), DegreeType{2u});
            equal(bounded_flow[0u][MultiIndex({1u, 0u})], one);
            equal(bounded_flow[0u][MultiIndex({0u, 1u})], two);

            const V empty_autonomous(0u, 0u, 1u, zero), empty_extra(0u, 1u, 1u, zero), empty_both(0u, 2u, 1u, zero);
            const auto check_empty = [&](const V& result, SizeType argument_size) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.size(), 0u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.argument_size(), argument_size);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.degree(), DegreeType{2u});
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.zero_coefficient().precision(), pr);
            };
            check_empty(flow(empty_autonomous, empty), 1u);
            check_empty(flow(empty_extra, empty, two), 1u);
            check_empty(flow(empty_extra, empty, parameters), 2u);
            check_empty(flow(empty_both, empty, two, parameters), 2u);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
