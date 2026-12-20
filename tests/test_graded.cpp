/***************************************************************************
 *            test_graded.cpp
 *
 *  Copyright  2018-20  Pieter Collins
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

#include <array>
#include <limits>
#include <sstream>
#include <string>

#include "algebra/differential.hpp"
#include "algebra/graded.hpp"
#include "algebra/series.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

template<class T1, class T2>
decltype(declval<T1>() == declval<T2>()) operator==(const List<T1>& lst1, const List<T2>& lst2) {
    if (lst1.size() != lst2.size()) {
        return false;
    }
    if (lst1.size() == 0) {
        return true;
    }
    auto r = lst1[0] == lst2[0];
    for (SizeType i = 1; i != lst1.size(); ++i) {
        r = r && (lst1[i] == lst2[i]);
    }
    return r;
}
template<class T1, class T2>
decltype(declval<T1>() == declval<T2>()) same(const List<T1>& lst1, const List<T2>& lst2) {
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
class TestGraded {
    typedef typename X::PrecisionType PR;

    static Graded<X> variable(Dbl v0, DegreeType deg) {
        assert(deg >= 1);
        X z(0.0);
        X x0(v0);
        Graded<X> r(x0);
        r.append(z + 1);
        for (DegreeType d = 2; d <= deg; ++d) {
            r.append(z);
        }
        return r;
    }

    static Graded<X> graded(InitializerList<Dbl> lst) {
        assert(lst.size() >= 2);
        Graded<X> r;
        for (Double x: lst) {
            r.append(X(x));
        }
        return r;
    }

    static Graded<X> graded(InitializerList<X> lst) {
        assert(lst.size() >= 2);
        Graded<X> r;
        for (X x: lst) {
            r.append(x);
        }
        return r;
    }

    template<class OP>
    Graded<X> apply(OP op, const Graded<X>& a) {
        Graded<X> r(a.element_characteristics());
        while (r.size() != a.size()) {
            compute(r, op, a);
        }
        return r;
    }

    template<class OP>
    Graded<X> apply(OP op, const Graded<X>& a, Int n) {
        Graded<X> r(a.element_characteristics());
        while (r.size() != a.size()) {
            compute(r, op, a, n);
        }
        return r;
    }

    PR pr;

  public:
    TestGraded(PR prec) : pr(prec) {}

    void test() {
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_class());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sqr());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rec());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_pow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sqrt());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exp());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_log());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sin());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_cos());
    }

  private:
    void test_class() {
        X coefficient_one(1, pr);
        X coefficient_two(2, pr);
        X coefficient_minus_one(-1, pr);
        X coefficient_minus_two(-2, pr);

        Graded<X> direct({coefficient_one, coefficient_two});
        Graded<X> copied(direct);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), copied.size(), 2u);

        std::ostringstream generic_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), generic_stream << copied);

        Graded<X> generic_high_degree({coefficient_one, coefficient_two, coefficient_one});
        std::ostringstream generic_high_degree_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), generic_high_degree._write(generic_high_degree_stream));

        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), Graded<X>::variable(coefficient_one, 0u));

        Graded<X> generic_empty(pr);
        std::ostringstream generic_empty_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), generic_empty._write(generic_empty_stream));

        FloatDP raw_zero(0, dp);
        FloatDP raw_one(1, dp);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), compatible(raw_zero, raw_one));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), create(raw_one), raw_zero);

        Graded<FloatDP> raw_empty(dp);
        std::ostringstream raw_empty_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), raw_empty._write(raw_empty_stream));

        Graded<FloatDP> raw_values(FloatDP(0, dp));
        raw_values.extend(FloatDP(1, dp));
        raw_values.extend(FloatDP(-1, dp));
        raw_values.extend(FloatDP(2, dp));
        raw_values.extend(FloatDP(-2, dp));
        raw_values.extend(FloatDP(0, dp));
        std::ostringstream raw_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), raw_values._write(raw_stream));

        Graded<FloatDP> raw_nonzero(FloatDP(3, dp));
        raw_nonzero.extend(FloatDP(1, dp));
        std::ostringstream raw_nonzero_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), raw_nonzero._write(raw_nonzero_stream));

        Graded<FloatDP> raw_negative_linear(FloatDP(0, dp));
        raw_negative_linear.extend(FloatDP(-1, dp));
        std::ostringstream raw_negative_linear_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), raw_negative_linear._write(raw_negative_linear_stream));

        Graded<FloatDP> raw_all_zero(FloatDP(0, dp));
        raw_all_zero.extend(FloatDP(0, dp));
        std::ostringstream raw_all_zero_stream;
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), raw_all_zero._write(raw_all_zero_stream));

        Graded<X> invalid_argument({coefficient_one, coefficient_two});
        Graded<X> invalid_result({coefficient_one, coefficient_two});

        Graded<X> sincos_empty_s(pr);
        Graded<X> sincos_empty_c(pr);
        Graded<X> sincos_nonempty_s(coefficient_one);
        Graded<X> sincos_nonempty_c(coefficient_one);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), sincos(sincos_nonempty_s, sincos_empty_c, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), sincos(sincos_empty_s, sincos_nonempty_c, invalid_argument));

        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), sqr(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), rec(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), pow(invalid_result, invalid_argument, 2));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), sqrt(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), exp(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), log(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), sin(invalid_result, invalid_argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), cos(invalid_result, invalid_argument));

        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)coefficient_minus_one);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), (void)coefficient_minus_two);
    }

    void test_sqr() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sqr(), Graded<X>::variable(X(2.0_x, pr), 5u)), (Graded<X>({4.0_x, 4.0_x, 1.0_x, 0.0_x, 0.0_x, 0.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sqr(), Graded<X>({3.0_x, 2.0_x, 1.0_x, 0.0_x, 0.0_x, 0.0_x}, pr)), (Graded<X>({9.0_x, 12.0_x, 10.0_x, 4.0_x, 1.0_x, 0.0_x}, pr)));
    }

    void test_rec() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Rec(), Graded<X>::variable(X(2.0_x, pr), 5u)), (Graded<X>({0.5_x, -0.25_x, 0.125_x, -0.0625_x, 0.03125_x, -0.015625_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Rec(), Graded<X>::variable(X(1.0_x, pr), 5u)), (Graded<X>({1.0_x, -1.0_x, 1.0_x, -1.0_x, 1.0_x, -1.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Rec(), Graded<X>::variable(X(0.5_x, pr), 5u)), (Graded<X>({2.0_x, -4.0_x, 8.0_x, -16.0_x, 32.0_x, -64.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Rec(), Graded<X>::variable(X(-1.0_x, pr), 5u)), (Graded<X>({-1.0_x, -1.0_x, -1.0_x, -1.0_x, -1.0_x, -1.0_x}, pr)));
    }

    void test_pow() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 2), apply(Sqr(), Graded<X>::variable(X(3.0_x, pr), 5u)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 4), apply(Sqr(), apply(Sqr(), Graded<X>::variable(X(3.0_x, pr), 5u))));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 4), apply(Sqr(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 2)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 4), apply(Pow(), apply(Sqr(), Graded<X>::variable(X(3.0_x, pr), 5u)), 2));

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 7u), 6), (apply(Pow(), apply(Sqr(), Graded<X>::variable(X(2, pr), 7u)), 3)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 7u), 6), (apply(Sqr(), apply(Pow(), Graded<X>::variable(X(2, pr), 7u), 3))));

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 0), (Graded<X>({1, 0, 0, 0, 0, 0}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 1), (Graded<X>({3.0_x, 1.0_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 2), (Graded<X>({9.0_x, 6.0_x, 1.0_x, 0.0_x, 0.0_x, 0.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(1.0_x, pr), 5u), 5), (Graded<X>({1.0_x, 5.0_x, 10.0_x, 10.0_x, 5.0_x, 1.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(3.0_x, pr), 5u), 5), (Graded<X>({243.0_x, 405.0_x, 270.0_x, 90.0_x, 15.0_x, 1.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(-3.0_x, pr), 5u), 5), (Graded<X>({-243.0_x, 405.0_x, -270.0_x, 90.0_x, -15.0_x, 1.0_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(-3.0_x, pr), 7u), 2), (apply(Sqr(), Graded<X>::variable(X(-3, pr), 7u))));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 7u), 6), (apply(Sqr(), apply(Pow(), Graded<X>::variable(X(2, pr), 7u), 3))));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>({2.0_x, 0.0_x, 1.0_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x, 0.0_x}, pr), 3), (Graded<X>({8.0_x, 0.0_x, 12.0_x, 0.0_x, 6.0_x, 0.0_x, 1.0_x, 0.0_x}, pr)));

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>({4.0_x, 4.0_x, 1.0_x, 0, 0, 0, 0, 0}, pr), 3), (Graded<X>({64.0_x, 192.0_x, 240.0_x, 160.0_x, 60.0_x, 12.0_x, 1.0_x, 0.0_x}, pr)));

        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(0.0_x, pr), 7u), 6), (Graded<X>({0, 0, 0, 0, 0, 0, 1, 0}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 5u), -1), apply(Rec(), Graded<X>::variable(X(2.0_x, pr), 5u)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 5u), -6), apply(Rec(), apply(Pow(), Graded<X>::variable(X(2.0_x, pr), 5u), 6)));
    }

    void test_sqrt() {
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sqrt(), Graded<X>::variable(X(4.0_x, pr), 5u)), (Graded<X>({2.0_x, 0.25_x, -0.015625_x, 0.001953125_x, -0.00030517578125_x, 0.00005340576171875_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sqrt(), Graded<X>::variable(X(1.0_x, pr), 5u)), (Graded<X>({1.0_x, 0.5_x, -0.125_x, 0.0625_x, -0.0390625_x, 0.02734375_x}, pr)));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sqrt(), Graded<X>::variable(X(0.25_x, pr), 5u)), (Graded<X>({0.5_x, 1.0_x, -1.0_x, 2.0_x, -5.0_x, 14.0_x}, pr)));
    }

    void test_exp() {
        const X zero(0, pr), one(1, pr);
        const X exp1 = exp(one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Exp(), Graded<X>::variable(zero, 5u)), (Graded<X>{one, one, one / 2, one / 6, one / 24, one / 120}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Exp(), Graded<X>::variable(one, 5u)), (Graded<X>{exp1, exp1 / 1, exp1 / 2, exp1 / 6, exp1 / 24, exp1 / 120}));
    }

    void test_log() {
        const X zero(0, pr), one(1, pr), two_value(2, pr);
        const X log2 = log(two_value);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Log(), Graded<X>::variable(one, 5u)), (Graded<X>{zero, one, -one / 2, one / 3, -one / 4, one / 5}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Log(), Graded<X>::variable(two_value, 5u)), (Graded<X>{log2, one / 2, -one / 8, one / 24, -one / 64, one / 160}));
    }

    void test_sin() {
        const X zero(0, pr), one(1, pr);
        const X sin1 = sin(one), cos1 = cos(one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sin(), Graded<X>::variable(zero, 5u)), (Graded<X>{zero, one, zero, -one / 6, zero, one / 120}));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Sin(), Graded<X>::variable(one, 5u)), (Graded<X>{sin1, cos1, -sin1 / 2, -cos1 / 6, sin1 / 24, cos1 / 120}));
    }

    void test_cos() {
        const X zero(0, pr), one(1, pr);
        const X sin1 = sin(one), cos1 = cos(one);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Cos(), Graded<X>::variable(zero, 5u)), (Graded<X>{one, zero, -one / 2, zero, one / 24, zero}));
        // Only go to degree 4 here due to roundoff error
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(AlgebraTesting::context(), apply(Cos(), Graded<X>::variable(one, 4u)), (Graded<X>{cos1, -sin1, -cos1 / 2, sin1 / 6, cos1 / 24}));
    }
};

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("graded");
    suite.add("legacy tests", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);

        TestGraded<RoundedFloatDP>(dp).test();
    });
    suite.add("create_zero", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        Graded<FloatDP> g(FloatDP(1u, dp));
        g.append(FloatDP(2u, dp));
        const auto z = g.create_zero();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), z.degree() == g.degree());
    });
    suite.add("activation chain rule", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        // a(t)=2t+t^2 exercises composition with a nonlinear argument.
        using X = RoundedFloatDP;
        const Graded<X> a({0.0_x, 2.0_x, 1.0_x, 0.0_x}, dp);
        Graded<X> logistic(a.characteristics());
        Graded<X> smooth_relu(a.characteristics());
        while (logistic.size() < a.size()) {
            logistic = sigmoid(a);
            smooth_relu = softplus(a);
        }
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, logistic[0u], X(0.5_x, dp));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, logistic[1u], X(0.5_x, dp));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, logistic[2u], X(0.25_x, dp));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, smooth_relu[1u], X(1.0_x, dp));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, smooth_relu[2u], X(1.0_x, dp));
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, smooth_relu[3u], X(0.5_x, dp));
    });
    suite.add("circular chain rules", [](Ariadne::Testing::Context& ctx) {
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr), coefficient_two(2, pr);
            const B tolerance(-0x1p-40_x, 0x1p-40_x, pr);
            const auto coefficient = [&](const B& actual, const B& expected) {
                const B difference = actual - expected;
                ARIADNE_TESTING_PROVE_CTX(ctx, difference.lower_raw() <= 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, difference.upper_raw() >= 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(difference, tolerance));
            };
            const auto evaluate = [&]<class OP>(OP op, const Graded<B>& argument) {
                Graded<B> result(argument.characteristics());
                while (result.size() < argument.size()) {
                    const SizeType old_size = result.size();
                    compute(result, op, argument);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.size(), old_size + 1u);
                }
                return result;
            };

            // Nonlinear input 2t+t^2. The fourth coefficient tests the
            // convolution, not just the scalar derivative or linear case.
            const Graded<B> a({zero, coefficient_two, one, zero, zero});
            const auto check_nonlinear = [&]<class OP>(OP op, const B& constant, const B& sign,
                                                       const B& cubic, const B& quartic) {
                const auto result = evaluate(op, a);
                coefficient(result[0u], constant);
                coefficient(result[1u], sign * coefficient_two);
                coefficient(result[2u], sign);
                coefficient(result[3u], cubic);
                coefficient(result[4u], quartic);
            };
            check_nonlinear(Tan{}, zero, one, B(8, pr) / 3, B(4, pr));
            check_nonlinear(Asin{}, zero, one, B(4, pr) / 3, coefficient_two);
            check_nonlinear(Acos{}, acos(zero), -one, B(-4, pr) / 3, -coefficient_two);
            check_nonlinear(Atan{}, zero, one, B(-8, pr) / 3, B(-4, pr));

            // Independently computed Series coefficients at nonzero centres.
            const auto check_series = [&]<class OP>(OP op, const B& centre) {
                const Series<B> series(op, centre);
                const auto result = evaluate(op, Graded<B>::variable(centre, 8u));
                for (DegreeType k = 0u; k <= 8u; ++k) {
                    coefficient(result[k], series[k]);
                }
            };
            for (const B& centre: {B(-0.25_x, pr), B(0.5_x, pr)}) {
                check_series(Tan{}, centre);
                check_series(Asin{}, centre);
                check_series(Acos{}, centre);
                check_series(Atan{}, centre);
            }

            // Validated uncertain centres must enclose each point jet.
            const B uncertain(F(-0.25_x, pr), F(0.25_x, pr));
            const auto check_range = [&]<class OP>(OP op) {
                const auto range = evaluate(op, Graded<B>::variable(uncertain, 5u));
                for (const B& centre: {B(-0.25_x, pr), zero, B(0.25_x, pr)}) {
                    const auto point = evaluate(op, Graded<B>::variable(centre, 5u));
                    for (DegreeType k = 0u; k <= 5u; ++k) {
                        ARIADNE_TESTING_PROVE_CTX(ctx, refines(point[k], range[k]));
                    }
                }
            };
            check_range(Tan{});
            check_range(Asin{});
            check_range(Acos{});
            check_range(Atan{});
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("integer powers at zero and uncertain centres", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr);
            const auto evaluate = [&](const Graded<B>& argument, Int n) {
                Graded<B> result(argument.characteristics());
                while (result.size() < argument.size()) {
                    const SizeType old_size = result.size();
                    compute(result, Pow{}, argument, n);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, result.size(), old_size + 1u);
                }
                return result;
            };
            const auto coefficient = [&](const B& actual, const B& expected) {
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, actual));
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual, expected));
            };
            for (Int n: {0, 1, 2, 3, 5, 9}) {
                const auto result = evaluate(Graded<B>::variable(zero, 7u), n);
                for (DegreeType k = 0u; k <= 7u; ++k) {
                    coefficient(result[k], std::cmp_equal(k, n) ? one : zero);
                }
            }
            // (2t+t^2)^3 = 8t^3+12t^4+6t^5+t^6.
            const Graded<B> nonlinear({zero, B(2, pr), one, zero, zero, zero, zero, zero});
            const auto cube = evaluate(nonlinear, 3);
            const List<B> expected{zero, zero, zero, B(8, pr), B(12, pr), B(6, pr), one, zero};
            for (DegreeType k = 0u; k <= 7u; ++k) {
                coefficient(cube[k], expected[k]);
            }
            const B uncertain(F(-0.5_x, pr), F(0.25_x, pr));
            const auto enclosure = evaluate(Graded<B>::variable(uncertain, 5u), 3);
            for (const B& centre: {B(-0.5_x, pr), zero, B(0.25_x, pr)}) {
                const List<B> point{pow(centre, 3), 3 * sqr(centre), 3 * centre, one, zero, zero};
                for (DegreeType k = 0u; k <= 5u; ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(point[k], enclosure[k]));
                }
            }
            coefficient(enclosure[3u], one);
            coefficient(enclosure[4u], zero);
            // Definite positive and negative centres use the recurrence.
            for (const B& centre: {one, -one}) {
                const auto definite_cube = evaluate(Graded<B>::variable(centre, 5u), 3);
                const List<B> point{centre, B(3, pr), 3 * centre, one, zero, zero};
                for (DegreeType k = 0u; k <= 5u; ++k) {
                    coefficient(definite_cube[k], point[k]);
                }
            }
            // The highest representable degree still fits in the coefficient container.
            constexpr DegreeType degree_limit = std::numeric_limits<DegreeType>::max();
            constexpr SizeType coefficient_count = SizeType(degree_limit) + 1u;
            const auto constant = Graded<B>::constant(one, degree_limit);
            const auto variable = Graded<B>::variable(one, degree_limit);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, constant.size(), coefficient_count);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, variable.size(), coefficient_count);
            coefficient(constant[0u], one);
            coefficient(constant[1u], zero);
            coefficient(constant[degree_limit], zero);
            coefficient(variable[0u], one);
            coefficient(variable[1u], one);
            coefficient(variable[degree_limit], zero);

            const auto inverse = evaluate(Graded<B>::variable(B(2, pr), 4u), -2);
            const List<B> inverse_expected{B(0.25_x, pr), B(-0.25_x, pr), B(0.1875_x, pr),
                                           B(-0.125_x, pr), B(0.078125_x, pr)};
            for (DegreeType k = 0u; k <= 4u; ++k) {
                coefficient(inverse[k], inverse_expected[k]);
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("maximum-degree graded output and convolution", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        constexpr DegreeType degree_limit = std::numeric_limits<DegreeType>::max();
        const FloatDP raw_one(1, dp);
        Graded<FloatDP> compact(degree_limit, dp);
        compact[degree_limit] = raw_one;
        std::ostringstream compact_stream;
        compact_stream << compact;
        const std::string degree_text = std::to_string(static_cast<unsigned>(degree_limit));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, compact_stream.str(), "G[" + degree_text + "]{t^" + degree_text + "}");

        using X = RoundedFloatDP;
        using G = Graded<X>;
        const X one(1, dp), two(2, dp), four(4, dp);
        auto sparse = G::constant(one, degree_limit);
        sparse[degree_limit] = two;
        const G prefix = G::constant(one, static_cast<DegreeType>(degree_limit - 1u));
        G product(prefix), square(prefix), quotient(prefix);
        // (1+2t^d)^2 has constant coefficient 1 and coefficient 4 at degree d.
        compute(product, Mul{}, sparse, sparse);
        compute(square, Sqr{}, sparse);
        compute(quotient, Div{}, product, sparse);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, product.size(), sparse.size());
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, square.size(), sparse.size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, product[degree_limit], four);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, square[degree_limit], four);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, quotient.size(), sparse.size());
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, quotient[degree_limit], two);

        // The last representable antiderivative coefficient is valid.
        // Appending one more would wrap the public degree to zero.
        G derivative(sparse), integral(prefix);
        derivative[degree_limit - 1u] = X(degree_limit, dp);
        integral[1u] = one;
        antidifferentiate(integral, derivative);
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, integral.degree(), degree_limit);
        ARIADNE_ALGEBRA_DECIDED_EQUAL_CTX(ctx, integral[degree_limit], one);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, antidifferentiate(integral, derivative));
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, integral.size(), derivative.size());

        std::ostringstream generic_stream;
        generic_stream << sparse;
        ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, generic_stream.str().ends_with("*t^" + degree_text + "}"), true);
    });
    suite.add("strict local graded branches", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using G = Graded<B>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr);
            const G low({B(-2, pr), B(3, pr), -one});
            const G high({B(2, pr), -one, B(4, pr)});
            const G zero_jet({zero, zero, zero});
            const G negative_expected({B(2, pr), B(-3, pr), one});
            const auto equal = [&](const G& actual, const G& expected) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.size(), expected.size());
                for (SizeType k = 0u; k < expected.size(); ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected[k], actual[k]));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual[k], expected[k]));
                }
            };
            equal(min(low, high), low);
            equal(min(high, low), low);
            equal(max(low, high), high);
            equal(max(high, low), high);
            equal(abs(low), negative_expected);
            equal(abs(high), high);

            // Native and generic constants, both argument orders and branches.
            const ValidatedNumber generic_zero(0);
            const auto check_scalar = [&](const auto& scalar) {
                equal(min(low, scalar), low);
                equal(min(scalar, low), low);
                equal(min(high, scalar), zero_jet);
                equal(min(scalar, high), zero_jet);
                equal(max(low, scalar), zero_jet);
                equal(max(scalar, low), zero_jet);
                equal(max(high, scalar), high);
                equal(max(scalar, high), high);
            };
            check_scalar(zero);
            check_scalar(generic_zero);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, min(high, generic_zero)[0u].precision(), pr);

            // Incremental dispatch appends exactly one coefficient per call.
            G minimum(pr), maximum(pr), absolute(pr), positive_absolute(pr);
            for (SizeType k = 0u; k < low.size(); ++k) {
                compute(minimum, Min{}, high, low);
                compute(maximum, Max{}, low, high);
                compute(absolute, Abs{}, low);
                compute(positive_absolute, Abs{}, high);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, minimum.size(), k + 1u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, maximum.size(), k + 1u);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, absolute.size(), k + 1u);
            }
            equal(minimum, low);
            equal(maximum, high);
            equal(absolute, negative_expected);
            equal(positive_absolute, high);

            const G crossing({B(F(-1, pr), F(1, pr)), one, one});
            const G touching({B(F(-1, pr), zero_value), one, one});
            const G overlap({B(zero_value, F(2, pr)), -one, one});
            const G cusp({zero, one, one});
            const G singleton(zero);
            const G empty(pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(crossing));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(touching));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(cusp));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(low, low));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(crossing, overlap));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(crossing, generic_zero));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(generic_zero, cusp));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(singleton, low));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(empty));
            G failed(pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(failed, Abs{}, crossing));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(failed, Min{}, crossing, overlap));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, failed.size(), SizeType(0u));
            // A degree-zero jet is a valid local constant.
            equal(max(singleton, B(1, pr)), G(one));

            using A = Approximation<F>;
            const Graded<A> approximate_low({A(-2, pr), A(3, pr)});
            const Graded<A> approximate_high({A(2, pr), A(-5, pr)});
            const Graded<A> approximate_cusp({A(zero_value), A(1, pr)});
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, abs(approximate_low)[1u].raw(), F(-3, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, abs(approximate_high)[1u].raw(), F(-5, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(approximate_low, ApproximateNumber(0))[1u].raw(), zero_value);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, max(approximate_high, approximate_low)[1u].raw(), F(-5, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(approximate_cusp));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(approximate_high, approximate_high));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("graded incremental prefix recurrences", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using G = Graded<B>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr), scalar(2, pr);
            const B tolerance(-0x1p-40_x, 0x1p-40_x, pr);
            const G a({one, scalar, B(4, pr), B(8, pr)});
            const G b({scalar, -one, one, zero});
            const auto equal = [&](const G& actual, const G& expected) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.size(), expected.size());
                for (SizeType k = 0u; k < expected.size(); ++k) {
                    const B difference = actual[k] - expected[k];
                    ARIADNE_TESTING_PROVE_CTX(ctx, difference.lower_raw() <= 0);
                    ARIADNE_TESTING_PROVE_CTX(ctx, difference.upper_raw() >= 0);
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(difference, tolerance));
                }
            };
            // Both full-input and streaming schedules append exactly one coefficient.
            const auto unary = [&]<class OP>(OP op, const G& input, const G& expected) {
                G full(pr), streamed(pr), partial(pr);
                for (SizeType k = 0u; k < input.size(); ++k) {
                    partial.append(input[k]);
                    compute(full, op, input);
                    compute(streamed, op, partial);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, full.size(), k + 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, streamed.size(), k + 1u);
                }
                equal(full, expected);
                equal(streamed, expected);
            };
            unary(Nul{}, a, G({zero, zero, zero, zero}));
            unary(Pos{}, a, a);
            unary(Neg{}, a, G({-one, -scalar, B(-4, pr), B(-8, pr)}));
            unary(Hlf{}, a, G({B(0.5_x, pr), one, scalar, B(4, pr)}));
            const G at_zero({zero, one, zero, zero});
            const G at_one({one, one, zero, zero});
            unary(Exp{}, at_zero, G({one, one, one / 2, one / 6}));
            unary(Log{}, at_one, G({zero, one, -one / 2, one / 3}));
            unary(Tanh{}, at_zero, G({zero, one, zero, -one / 3}));
            unary(Sigmoid{}, at_zero, G({one / 2, one / 4, zero, -one / 48}));
            unary(Softplus{}, at_zero, G({log(scalar), one / 2, one / 8, zero}));
            const G nonlinear({zero, scalar, one, zero});
            const G sine_expected({zero, scalar, one, B(-4, pr) / 3});
            const G cosine_expected({one, zero, -scalar, -scalar});
            // sin(2t+t^2)=2t+t^2-4t^3/3+..., cos=1-2t^2-2t^3+...
            unary(Sin{}, nonlinear, sine_expected);
            unary(Cos{}, nonlinear, cosine_expected);
            G sine(pr), cosine(pr);
            sincos(sine, cosine, nonlinear);
            equal(sine, sine_expected);
            equal(cosine, cosine_expected);

            const auto binary = [&]<class OP>(OP op, const G& expected) {
                G full(pr), streamed(pr), pa(pr), pb(pr);
                for (SizeType k = 0u; k < a.size(); ++k) {
                    pa.append(a[k]);
                    pb.append(b[k]);
                    compute(full, op, a, b);
                    compute(streamed, op, pa, pb);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, full.size(), k + 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, streamed.size(), k + 1u);
                }
                equal(full, expected);
                equal(streamed, expected);
            };
            binary(Add{}, G({B(3, pr), one, B(5, pr), B(8, pr)}));
            binary(Sub{}, G({-one, B(3, pr), B(3, pr), B(8, pr)}));
            binary(Mul{}, G({scalar, B(3, pr), B(7, pr), B(14, pr)}));
            // (1+2t+4t^2+8t^3)/(2-t+t^2).
            binary(Div{}, G({B(0.5_x, pr), B(1.25_x, pr), B(2.375_x, pr), B(4.5625_x, pr)}));

            G integrated(zero), streamed_integral(zero), partial(pr);
            for (SizeType k = 0u; k < a.size(); ++k) {
                partial.append(a[k]);
                antidifferentiate(integrated, a);
                antidifferentiate(streamed_integral, partial);
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, integrated.size(), k + 2u);
            }
            const G integral({zero, one, one, B(4, pr) / 3, scalar});
            equal(integrated, integral);
            equal(streamed_integral, integral);
            equal(G::constant(scalar, 0u), G(scalar));
            equal(make_graded_variable(one, 3u), G({one, one, zero, zero}));
            const G empty = create_graded(one);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty.size(), SizeType(0u));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, empty.characteristics(), pr);
            G complete(a), no_output(pr);
            const auto reject_unary = [&](auto op) {
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(complete, op, a));
            };
            const auto reject_unary_prefixes = [&](auto... ops) {
                (reject_unary(ops), ...);
            };
            reject_unary_prefixes(Nul{}, Pos{}, Neg{}, Hlf{}, Rec{}, Sqr{}, Sqrt{}, Exp{}, Log{},
                                  Sin{}, Cos{}, Tan{}, Tanh{}, Sigmoid{}, Softplus{},
                                  Asin{}, Acos{}, Atan{}, Abs{});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(complete, Pow{}, a, 3));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(complete, Min{}, a, b));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(complete, Max{}, a, b));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, antidifferentiate(no_output, a));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)G::variable(one, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(empty, scalar));

            const auto reject_binary = [&](auto op) {
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(complete, op, a, b));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(no_output, op, a, empty));
            };
            reject_binary(Add{});
            reject_binary(Sub{});
            reject_binary(Mul{});
            reject_binary(Div{});

            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, sincos(sine, no_output, nonlinear));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, sincos(no_output, cosine, nonlinear));
            G second_output(pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, sincos(no_output, second_output, empty));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, sincos(no_output, no_output, nonlinear));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)make_graded_variable(one, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(no_output += scalar));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(no_output *= scalar));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)sub(no_output, scalar));
            if constexpr (std::is_same_v<F, FloatMP>) {
                const G incompatible(B(1, MultiplePrecision(80u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(no_output, Mul{}, a, incompatible));
                ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(no_output, Div{}, a, incompatible));
            }
            equal(complete, a);
            equal(sine, sine_expected);
            equal(cosine, cosine_expected);
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, no_output.size(), SizeType(0u));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, second_output.size(), SizeType(0u));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("eager graded scalar arithmetic", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using B = Bounds<F>;
            using G = Graded<B>;
            const auto pr = zero_value.precision();
            const B zero(zero_value), one(1, pr), scalar(2, pr);
            const G a({one, scalar, B(4, pr), B(8, pr)});
            const auto equal = [&](const G& actual, const G& expected) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.size(), expected.size());
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.characteristics(), pr);
                for (SizeType k = 0u; k < expected.size(); ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected[k], actual[k]));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(actual[k], expected[k]));
                }
            };
            const auto scalar_arithmetic = [&](const auto& c) {
                const G sum({B(3, pr), scalar, B(4, pr), B(8, pr)});
                const G right_difference({-one, scalar, B(4, pr), B(8, pr)});
                const G left_difference({one, -scalar, B(-4, pr), B(-8, pr)});
                const G product({scalar, B(4, pr), B(8, pr), B(16, pr)});
                const G right_quotient({B(0.5_x, pr), one, scalar, B(4, pr)});
                // 2/(1+2t+4t^2+8t^3) = 2-4t+O(t^4).
                const G left_quotient({scalar, B(-4, pr), zero, zero});
                equal(a + c, sum);
                equal(c + a, sum);
                equal(a - c, right_difference);
                equal(c - a, left_difference);
                equal(a * c, product);
                equal(c * a, product);
                equal(a / c, right_quotient);
                equal(c / a, left_quotient);
                equal(add(a, c), sum);
                equal(add(c, a), sum);
                equal(sub(a, c), right_difference);
                equal(sub(c, a), left_difference);
                equal(mul(a, c), product);
                equal(mul(c, a), product);
                equal(div(a, c), right_quotient);
                equal(div(c, a), left_quotient);
            };
            scalar_arithmetic(scalar);
            scalar_arithmetic(ValidatedNumber(2));
            equal(a * zero, G({zero, zero, zero, zero}));
            equal(zero / a, G({zero, zero, zero, zero}));
            equal(scalar / G(one), G(scalar));
            equal(G(one) - scalar, G(-one));
            equal(a, G({one, scalar, B(4, pr), B(8, pr)}));

            // The established compound operations update the current
            // coefficient only, and must not be changed into eager scaling.
            G prefix(pr);
            for (SizeType k = 0u; k < a.size(); ++k) {
                prefix.append(a[k]);
                prefix += scalar;
                prefix *= scalar;
            }
            equal(prefix, G({B(6, pr), B(4, pr), B(8, pr), B(16, pr)}));

            // Uncertain scalar multiplication must retain all endpoint values.
            const B uncertain(F(1, pr), F(2, pr));
            const G enclosure = uncertain * a;
            for (const B& endpoint: {one, scalar}) {
                const G expected = a * endpoint;
                for (SizeType k = 0u; k < a.size(); ++k) {
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected[k], enclosure[k]));
                }
            }

            using A = Approximation<F>;
            const Graded<A> approximate({A(1, pr), A(2, pr), A(4, pr), A(8, pr)});
            const ApproximateNumber generic(2);
            const auto scaled = generic * approximate;
            const auto divided = generic / approximate;
            const auto shifted = generic - approximate;
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, scaled[3u].raw(), F(16, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, divided[1u].raw(), F(-4, pr));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, shifted[2u].raw(), F(-4, pr));
            const G empty(pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(empty + scalar));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(scalar - empty));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)(scalar / empty));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("nested differential graded branches", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using G = Graded<D>;
            const auto pr = zero_value.precision();
            const auto make = [&](Int centre, Int slope) {
                D d = D::constant(1u, 2u, X(centre, pr));
                d[MultiIndex({1u})] = X(slope, pr);
                return d;
            };
            const G low({make(-2, 1), make(3, -4), make(5, 6)});
            const G high({make(2, -3), make(-5, 7), make(-8, -9)});
            const auto equal = [&](const G& actual, const G& expected) {
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.size(), expected.size());
                for (SizeType i = 0u; i < expected.size(); ++i) {
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual[i].argument_size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual[i].degree(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual[i].value().precision(), pr);
                    for (DegreeType k = 0u; k <= 2u; ++k) {
                        const MultiIndex index({k});
                        ARIADNE_TESTING_PROVE_CTX(ctx, actual[i][index] == expected[i][index]);
                    }
                }
            };
            const G positive({make(2, -1), make(-3, 4), make(-5, -6)});
            equal(min(low, high), low);
            equal(max(low, high), high);
            equal(max(high, low), high);
            equal(abs(low), positive);
            equal(abs(high), high);
            const ValidatedNumber generic_zero(0);
            equal(min(generic_zero, low), low);
            equal(max(low, generic_zero), G({make(0, 0), make(0, 0), make(0, 0)}));
            G minimum(low.characteristics()), absolute(low.characteristics());
            G positive_absolute(high.characteristics());
            for (SizeType i = 0u; i < low.size(); ++i) {
                compute(minimum, Min{}, low, high);
                compute(absolute, Abs{}, low);
                compute(positive_absolute, Abs{}, high);
            }
            equal(minimum, low);
            equal(absolute, positive);
            equal(positive_absolute, high);
            const G cusp({make(0, 1), make(2, 3), make(4, 5)});
            D uncertain = make(0, 1);
            uncertain[MultiIndex({0u})] = X(F(-1, pr), F(1, pr));
            const G ambiguous({uncertain, make(2, 3), make(4, 5)});
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(cusp));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)abs(ambiguous));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)min(low, low));
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)max(cusp, ambiguous));
            G failed(low.characteristics());
            ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, compute(failed, Abs{}, ambiguous));
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, failed.size(), SizeType(0u));
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    suite.add("nested differential graded elementary recurrences", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        const auto check = [&]<class F>(F zero_value) {
            using X = Bounds<F>;
            using D = Differential<X>;
            using G = Graded<D>;
            using Coefficients = std::array<X, 5u>;
            const auto pr = zero_value.precision();
            const X zero(zero_value), one(1, pr), unit_two(2, pr);
            const X tolerance(-0x1p-40_x, 0x1p-40_x, pr);

            // The input is c+s+t, truncated to degree two independently
            // in the inner variable s and the outer time variable t.
            const G a = G::variable(D::variable(1u, 2u, zero, 0u), 2u);
            const G b = G::variable(D::variable(1u, 2u, one, 0u), 2u);
            const auto coefficient = [&](const X& actual, const X& expected) {
                const X difference = actual - expected;
                ARIADNE_TESTING_PROVE_CTX(ctx, difference.lower_raw() <= 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, difference.upper_raw() >= 0);
                ARIADNE_TESTING_PROVE_CTX(ctx, refines(difference, tolerance));
            };
            const auto compare = [&](const G& actual, const Coefficients& expected) {
                constexpr Int binomial[3][3] = {
                    {1, 1, 1},
                    {1, 2, 3},
                    {1, 3, 6}
                };
                ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, actual.size(), SizeType(3u));
                for (SizeType i = 0u; i < 3u; ++i) {
                    const D& d = actual[i];
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.argument_size(), 1u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.degree(), 2u);
                    ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, d.value().precision(), pr);
                    for (DegreeType k = 0u; k <= 2u; ++k) {
                        // [t^i s^k] f(c+s+t) = binomial(i+k,k) [z^(i+k)] f(c+z).
                        coefficient(d[MultiIndex({k})], binomial[i][k] * expected[i + k]);
                    }
                }
            };
            const auto unary = [&]<class OP>(OP op, const G& input, const Coefficients& expected) {
                G result(input.characteristics());
                while (result.size() < input.size()) {
                    compute(result, op, input);
                }
                compare(result, expected);
            };
            const auto binary = [&]<class OP>(OP op, const G& left, const G& right,
                                              const Coefficients& expected) {
                G result(left.characteristics());
                while (result.size() < left.size()) {
                    compute(result, op, left, right);
                }
                compare(result, expected);
            };
            const auto power = [&](const G& input, Int n, const Coefficients& expected) {
                G result(input.characteristics());
                while (result.size() < input.size()) {
                    compute(result, Pow{}, input, n);
                }
                compare(result, expected);
            };

            // Independent analytic Taylor coefficients through total order four.
            compare(a, {zero, one, zero, zero, zero});
            compare(b, {one, one, zero, zero, zero});
            unary(Nul{}, a, {zero, zero, zero, zero, zero});
            unary(Pos{}, a, {zero, one, zero, zero, zero});
            unary(Neg{}, a, {zero, -one, zero, zero, zero});
            unary(Hlf{}, a, {zero, one / 2, zero, zero, zero});
            unary(Sqr{}, a, {zero, zero, one, zero, zero});
            unary(Rec{}, b, {one, -one, one, -one, one});
            unary(Sqrt{}, b, {one, one / 2, -one / 8, one / 16, -X(5, pr) / 128});
            unary(Exp{}, a, {one, one, one / 2, one / 6, one / 24});
            unary(Log{}, b, {zero, one, -one / 2, one / 3, -one / 4});
            unary(Sin{}, a, {zero, one, zero, -one / 6, zero});
            unary(Cos{}, a, {one, zero, -one / 2, zero, one / 24});
            unary(Tan{}, a, {zero, one, zero, one / 3, zero});
            unary(Tanh{}, a, {zero, one, zero, -one / 3, zero});
            unary(Asin{}, a, {zero, one, zero, one / 6, zero});
            unary(Acos{}, a, {acos(zero), -one, zero, -one / 6, zero});
            unary(Atan{}, a, {zero, one, zero, -one / 3, zero});
            unary(Sigmoid{}, a, {one / 2, one / 4, zero, -one / 48, zero});
            unary(Softplus{}, a, {log(unit_two), one / 2, one / 8, zero, -one / 192});
            power(a, 0, {one, zero, zero, zero, zero});
            power(a, 1, {zero, one, zero, zero, zero});
            power(a, 2, {zero, zero, one, zero, zero});
            power(a, 3, {zero, zero, zero, one, zero});
            power(b, 6, {one, X(6, pr), X(15, pr), X(20, pr), X(15, pr)});
            power(b, -2, {one, -unit_two, X(3, pr), X(-4, pr), X(5, pr)});

            binary(Add{}, a, b, {one, unit_two, zero, zero, zero});
            binary(Sub{}, b, a, {one, zero, zero, zero, zero});
            binary(Mul{}, a, b, {zero, one, one, zero, zero});
            binary(Div{}, a, b, {zero, one, -one, one, -one});

            const ValidatedNumber scalar(2);
            compare(add(a, scalar), {unit_two, one, zero, zero, zero});
            compare(sub(scalar, a), {unit_two, -one, zero, zero, zero});
            compare(mul(scalar, a), {zero, unit_two, zero, zero, zero});
            compare(div(a, scalar), {zero, one / 2, zero, zero, zero});
            compare(div(scalar, b), {unit_two, -unit_two, unit_two, -unit_two, unit_two});

            G s(a.characteristics()), c(a.characteristics());
            sincos(s, c, a);
            compare(s, {zero, one, zero, -one / 6, zero});
            compare(c, {one, zero, -one / 2, zero, one / 24});
            // Integrate s+t in t while retaining the inner s coefficient.
            G integral(D::constant(1u, 2u, zero));
            while (integral.size() <= a.size()) {
                antidifferentiate(integral, a);
            }
            ARIADNE_TESTING_EXPECT_EQUAL_CTX(ctx, integral.size(), SizeType(4u));
            coefficient(integral[1u].value(), zero);
            coefficient(integral[1u][MultiIndex({1u})], one);
            coefficient(integral[2u].value(), one / 2);
            coefficient(integral[2u][MultiIndex({1u})], zero);
            coefficient(integral[3u].value(), zero);
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
