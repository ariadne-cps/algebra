/***************************************************************************
 *            test_series.cpp
 *
 *  Copyright  2015-20  Pieter Collins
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

#include <sstream>

#include "algebra/series.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

template<class F>
decltype(auto) operator==(const Rounded<F>& x, const Rational& q) { return x.raw() == q; }

// template<class Iter> container(Iter b, Iter e) -> container<typename std::iterator_traits<Iter>::value_type>;
template<class X>
List(InitializerList<X>) -> List<X>;

template<class T1, class T2>
EqualsType<T1, T2> operator==(const List<T1>& lst1, const List<T2>& lst2) {
    if (lst1.size() != lst2.size()) {
        return false;
    }
    EqualsType<T1, T2> r = true;
    for (SizeType i = 0; i != lst1.size(); ++i) {
        r = r && (lst1[i] == lst2[i]);
    }
    return r;
}

template<class T>
Bool same(const List<T>& lst1, const List<T>& lst2) {
    if (lst1.size() != lst2.size()) {
        return false;
    }
    for (SizeType i = 0; i != lst1.size(); ++i) {
        if (!same(lst1[i], lst2[i])) {
            return false;
        }
    }
    return true;
    auto iter1 = lst1.begin();
    auto iter2 = lst2.begin();
    for (; iter1 != lst1.end(); ++iter1, ++iter2) {
        if (not same(*iter1, *iter2)) {
            return false;
        }
    }
    return true;
}
} // namespace Ariadne

using namespace Ariadne;

template<class X>
class TestSeries {
    typedef Rational Q;
    typedef typename X::PrecisionType PR;
    PR pr;

  public:
    TestSeries(PR prec) : pr(prec) {}

    void test() {
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_class());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_basic_operators());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rec());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sqrt());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exp());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_log());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sin());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_cos());
    }

  private:
    void test_class() {
        Series<X> series(Rec(), X(1.0_x, pr));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), series[0], 1.0_x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), series[10], 1.0_x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), series[1], -1.0_x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), series[127], -1.0_x);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), series[255], -1.0_x);
        //        ARIADNE_TEST_EQUALS(series[32767],1.0);
        std::cerr << std::setprecision(18);
    }
    void test_basic_operators() {
        const X zero(0, pr), one(1, pr), two_value(2, pr);

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Pos(), two_value).coefficients(2), (List<X>{two_value, one, zero}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Neg(), two_value).coefficients(2), (List<X>{-two_value, -one, zero}));

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Asin(), zero)[0], zero);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Acos(), zero)[0], acos(zero));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Asin(), zero)[1], one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Acos(), zero)[1], -one);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)Series<X>(Abs(), zero)[0]);
    }

    void test_rec() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Rec(), X(2.0_x, pr)).coefficients(5), (List<Q>{0.5_q, -0.25_q, 0.125_q, -0.0625_q, 0.03125_q, -0.015625_q}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Rec(), X(1.0_x, pr)).coefficients(5), (List<Q>{1.0_q, -1.0_q, 1.0_q, -1.0_q, 1.0_q, -1.0_q}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Rec(), X(0.5_x, pr)).coefficients(5), (List<Q>{2.0_q, -4.0_q, 8.0_q, -16.0_q, 32.0_q, -64.0_q}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Rec(), X(-1.0_x, pr)).coefficients(5), (List<Q>{-1.0_q, -1.0_q, -1.0_q, -1.0_q, -1.0_q, -1.0_q}));
    }

    void test_sqrt() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Sqrt(), X(4.0_x, pr)).coefficients(5), (List<Q>{2.0_q, 0.25_q, -0.015625_q, 0.001953125_q, -0.00030517578125_q, 0.00005340576171875_q}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Sqrt(), X(1.0_x, pr)).coefficients(5), (List<Q>{1.0_q, 0.5_q, -0.125_q, 0.0625_q, -0.0390625_q, 0.02734375_q}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Sqrt(), X(0.25_x, pr)).coefficients(5), (List<Q>{0.5_q, 1.0_q, -1.0_q, 2.0_q, -5.0_q, 14.0_q}));
    }

    void test_exp() {
        const X zero(0, pr), one(1, pr);
        const X exp1 = exp(one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Exp(), zero).coefficients(5), (List<X>{one, one / 1, one / 2, one / 6, one / 24, one / 120}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Exp(), one).coefficients(5), (List<X>{exp1, exp1 / 1, exp1 / 2, exp1 / 6, exp1 / 24, exp1 / 120}));
    }

    void test_log() {
        const X zero(0, pr), one(1, pr), two_value(2, pr);
        const X log2 = log(two_value);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Log(), one).coefficients(5), (List<X>{zero, one, -one / 2, one / 3, -one / 4, one / 5}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Log(), two_value).coefficients(5), (List<X>{log2, one / 2, -one / 8, one / 24, -one / 64, one / 160}));
    }

    void test_sin() {
        const X zero(0, pr), one(1, pr);
        const X sin1 = sin(one);
        const X cos1 = cos(one);

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Sin(), zero).coefficients(5), (List<X>{zero, one, zero, -one / 6, zero, one / 120}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Sin(), one).coefficients(5), (List<X>{sin1, cos1, -sin1 / 2, -cos1 / 6, sin1 / 24, cos1 / 120}));
    }

    void test_cos() {
        const X zero(0, pr), one(1, pr);
        const X sin1 = sin(one);
        const X cos1 = cos(one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Cos(), zero).coefficients(5), (List<X>{one, zero, -one / 2, zero, one / 24, zero}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), Series<X>(Cos(), one).coefficients(4), (List<X>{cos1, -sin1, -cos1 / 2, sin1 / 6, cos1 / 24}));
    }
};

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("series");
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        TestSeries<RoundedFloatDP>(dp).test();

        AnalyticFunction analytic_exp{Exp()};
        FloatDPApproximation approximate_c = {1.0_x, dp};
        FloatDPBounds validated_c(1.0_x, dp);
        FloatDP exact_c(1.0_x, dp);

        auto approximate_series = analytic_exp.series(approximate_c);
        auto validated_series = analytic_exp.series(validated_c);
        auto exact_series = analytic_exp.series(exact_c);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)approximate_series[0]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)validated_series[0]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)exact_series[0]);

        AnalyticFunction analytic_log{Log()};
        AnalyticFunction analytic_sin{Sin()};
        AnalyticFunction analytic_cos{Cos()};
        const auto log_series = analytic_log.series(FloatDPBounds(2.0_x, dp));
        const auto sin_series = analytic_sin.series(FloatDPBounds(0.5_x, dp));
        const auto cos_series = analytic_cos.series(FloatDPBounds(0.5_x, dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)log_series[2]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)sin_series[2]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)cos_series[2]);

        std::ostringstream analytic_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), analytic_stream << analytic_exp);
    });
    suite.add("activation series", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value);
            const Series<B> logistic(Sigmoid(), zero);
            const Series<B> smooth_relu(Softplus(), zero);
            const auto exact_coefficient = [&](const B& actual, ExactDouble expected) {
                const F point(expected, pr);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.lower_raw(), point);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.upper_raw(), point);
            };
            exact_coefficient(logistic[0u], 0.5_x);
            exact_coefficient(logistic[1u], 0.25_x);
            exact_coefficient(logistic[2u], 0.0_x);
            exact_coefficient(smooth_relu[1u], 0.5_x);
            exact_coefficient(smooth_relu[2u], 0.125_x);
            exact_coefficient(smooth_relu[3u], 0.0_x);
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(B(-1, pr) / 48, logistic[3u]));
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(B(1, pr) / 480, logistic[5u]));
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(B(-1, pr) / 192, smooth_relu[4u]));
            const B uncertain(F(0.125_x, pr), F(0.375_x, pr));
            const Series<B> range_logistic(Sigmoid(), uncertain);
            const Series<B> range_softplus(Softplus(), uncertain);
            const B midpoint(0.25_x, pr);
            const Series<B> point_logistic(Sigmoid(), midpoint);
            const Series<B> point_softplus(Softplus(), midpoint);
            for (DegreeType k = 0u; k <= 12u; ++k) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(point_logistic[k], range_logistic[k]));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(point_softplus[k], range_softplus[k]));
            }
            const B exact_value = sigmoid(midpoint);
            ARIADNE_TESTING_PROVE_CTX(ctx, refines(exact_value, point_softplus[1u]));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
        const AnalyticFunction logistic{Sigmoid()};
        const AnalyticFunction smooth_relu{Softplus()};
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(ctx, (void)logistic.series(FloatDPBounds(0, dp))[12u]);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(ctx, (void)smooth_relu.series(FloatDPBounds(0, dp))[12u]);
    });
    suite.add("inverse circular series and finite coefficients", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr);
            const B tolerance(-0x1p-40_x, 0x1p-40_x, pr);
            const auto coefficient = [&](const B& actual, const B& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected + tolerance));
            };
            const Series<B> arcsine(Asin{}, zero), arccosine(Acos{}, zero);
            coefficient(arcsine[0u], zero);
            coefficient(arccosine[0u], acos(zero));
            coefficient(arcsine[1u], one);
            coefficient(arcsine[2u], zero);
            coefficient(arcsine[3u], one / 6);
            coefficient(arcsine[4u], zero);
            coefficient(arcsine[5u], B(3, pr) / 40);
            coefficient(arcsine[6u], zero);
            coefficient(arcsine[7u], B(5, pr) / 112);
            coefficient(arccosine[1u], -one);
            coefficient(arccosine[2u], zero);
            coefficient(arccosine[3u], -one / 6);
            coefficient(arccosine[5u], B(-3, pr) / 40);
            coefficient(arccosine[7u], B(-5, pr) / 112);

            // Nonzero centres exercise both recurrence terms and both signs.
            // At c=+/-1/2, y'[c]^2=4/3 and y''[c]/2=(2c/3)y'[c].
            for (const B& centre: {B(-0.5_x, pr), B(0.5_x, pr)}) {
                const Series<B> a(Asin{}, centre), b(Acos{}, centre);
                coefficient(B(0.75_x, pr) * sqr(a[1u]), one);
                ARIADNE_TESTING_PROVE_CTX(ctx, a[1u].lower_raw() > 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, b[1u].upper_raw() < 0);
                const B second_identity = 3 * a[2u] - 2 * centre * a[1u];
                coefficient(second_identity, zero);
                for (DegreeType k = 1u; k <= 12u; ++k) {
                    const B sum = a[k] + b[k];
                    ARIADNE_TESTING_PROVE_CTX(ctx, sum.lower_raw() <= 0);
                    ARIADNE_TESTING_PROVE_CTX(ctx, sum.upper_raw() >= 0);
                }
            }

            // Enclose the derivatives over a range of possible centres.
            const B uncertain(F(-0.25_x, pr), F(0.5_x, pr));
            const Series<B> range_asin(Asin{}, uncertain), range_acos(Acos{}, uncertain);
            for (const B& centre: {B(-0.25_x, pr), zero, B(0.5_x, pr)}) {
                const Series<B> a(Asin{}, centre), b(Acos{}, centre);
                for (DegreeType k = 0u; k <= 12u; ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(a[k], range_asin[k]));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(b[k], range_acos[k]));
                }
            }

            const FiniteSeries<B, 7u> finite_asin(Asin{}, zero);
            const FiniteSeries<B, 7u> finite_acos(Acos{}, zero);
            const FiniteSeries<B, 0u> finite_constant(Exp{}, zero);
            for (DegreeType k = 0u; k <= 7u; ++k) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, finite_asin[k].lower_raw(), arcsine[k].lower_raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, finite_asin[k].upper_raw(), arcsine[k].upper_raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, finite_acos[k].lower_raw(), arccosine[k].lower_raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, finite_acos[k].upper_raw(), arccosine[k].upper_raw());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, finite_asin[k].precision(), pr);
            }
            coefficient(finite_constant[0u], one);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
        const AnalyticFunction arcsine{Asin{}}, arccosine{Acos{}};
        const auto a = arcsine.series(FloatDPBounds(0, dp));
        const auto b = arccosine.series(FloatDPBounds(0, dp));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(FloatDPBounds(1, dp) / 6, a[3u]));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(FloatDPBounds(-1, dp) / 6, b[3u]));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, arcsine.series(FloatDPApproximation(0, dp))[1u].raw(), FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, arccosine.series(FloatDPApproximation(0, dp))[1u].raw(), FloatDP(-1, dp));
    });
    suite.add("integer power series", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using A = Approximation<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr);
            const auto coefficient = [&](const B& actual, const B& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
            };
            for (Int n: {0, 1, 2, 5}) {
                const Series<B> lazy(Pow{}, zero, n);
                const FiniteSeries<B, 7u> finite(Pow{}, zero, n);
                const Series<A> approximate(Pow{}, A(0, pr), n);
                for (DegreeType k = 0u; k <= 7u; ++k) {
                    const B expected = std::cmp_equal(k, n) ? one : zero;
                    coefficient(lazy[k], expected);
                    coefficient(finite[k], expected);
                    coefficient(next_series_coefficient(Pow{}, k, zero, static_cast<DegreeType>(n),
                                                        static_cast<const B*>(nullptr)),
                                expected);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, approximate[k].raw(), expected.lower_raw());
                }
            }
            const Series<B> cube(Pow{}, B(-2, pr), 3);
            const List<B> cube_expected{B(-8, pr), B(12, pr), B(-6, pr), one, zero};
            for (DegreeType k = 0u; k <= 4u; ++k) {
                coefficient(cube[k], cube_expected[k]);
            }
            const Series<B> inverse_square(Pow{}, B(2, pr), -2);
            const FiniteSeries<B, 4u> finite_inverse(Pow{}, B(2, pr), -2);
            const List<B> inverse_expected{B(0.25_x, pr), B(-0.25_x, pr), B(0.1875_x, pr),
                                           B(-0.125_x, pr), B(0.078125_x, pr)};
            for (DegreeType k = 0u; k <= 4u; ++k) {
                coefficient(inverse_square[k], inverse_expected[k]);
                coefficient(finite_inverse[k], inverse_expected[k]);
            }
            const B uncertain(F(-0.5_x, pr), F(0.25_x, pr));
            const Series<B> enclosure(Pow{}, uncertain, 3);
            const FiniteSeries<B, 5u> finite_enclosure(Pow{}, uncertain, 3);
            for (const B& centre: {B(-0.5_x, pr), zero, B(0.25_x, pr)}) {
                const List<B> expected{pow(centre, 3), 3 * sqr(centre), 3 * centre, one, zero, zero};
                for (DegreeType k = 0u; k <= 5u; ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected[k], enclosure[k]));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected[k], finite_enclosure[k]));
                }
            }
            coefficient(enclosure[3u], one);
            coefficient(enclosure[4u], zero);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("absolute value on strict series branches", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using A = Approximation<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr);
            const auto equal = [&](const B& actual, const B& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
            };
            for (const B& centre: {B(-2, pr), B(2, pr),
                                   B(F(-2, pr), F(-1, pr)), B(F(1, pr), F(2, pr))}) {
                const Series<B> lazy(Abs{}, centre);
                const FiniteSeries<B, 5u> finite(Abs{}, centre);
                const B sign = centre.upper_raw() < 0 ? -one : one;
                for (DegreeType k = 0u; k <= 5u; ++k) {
                    const B expected = k == 0u ? abs(centre) : k == 1u ? sign
                                                                       : zero;
                    equal(lazy[k], expected);
                    equal(finite[k], expected);
                }
            }
            for (const B& centre: {zero, B(F(-1, pr), F(1, pr)),
                                   B(F(-1, pr), zero_value), B(zero_value, F(1, pr))}) {
                const Series<B> lazy(Abs{}, centre);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)lazy[0u]);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)lazy[3u]);
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(FiniteSeries<B, 5u>(Abs{}, centre)));
            }
            const Series<A> approximate(Abs{}, A(-2, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, approximate[0u].raw(), F(2, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, approximate[1u].raw(), F(-1, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, approximate[5u].raw(), zero_value);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
