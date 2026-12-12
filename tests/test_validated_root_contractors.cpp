/***************************************************************************
 *            tests/test_validated_root_contractors.cpp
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

/** @file tests/test_validated_root_contractors.cpp
 *  @brief Test interval Newton and Krawczyk image semantics without equation-solving.
 */

#include "algebra/validated_root_contractors.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

namespace {

//! \brief Require interval inclusion of a known real integer.
template<class PR>
bool encloses_integer(const FloatBounds<PR>& value, Int integer, PR precision) {
    const FloatBounds<PR> exact(integer, precision);
    return value.lower_raw() <= exact.lower_raw() &&
           value.upper_raw() >= exact.upper_raw();
}

//! \brief Check both image maps on a coupled two-variable linear problem.
template<class PR>
Void test_linear_problem(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three(3u, precision);

    // f(x) = [2*x0+x1-4, x0+2*x1-5]; exact root (1,2).
    Matrix<X> jacobian(2u, 2u, zero);
    jacobian[0u][0u] = two_value;
    jacobian[0u][1u] = one;
    jacobian[1u][0u] = one;
    jacobian[1u][1u] = two_value;

    Vector<X> center(2u, zero);
    Vector<X> residual(2u, zero);
    residual[0u] = X(-4, precision);
    residual[1u] = X(-5, precision);

    Vector<X> domain(2u, X(-1, 4, precision));
    Matrix<X> preconditioner(2u, 2u, zero);
    preconditioner[0u][0u] = two_value / three;
    preconditioner[0u][1u] = -one / three;
    preconditioner[1u][0u] = -one / three;
    preconditioner[1u][1u] = two_value / three;

    const Vector<X> newton = interval_newton_image(center, residual, jacobian);
    const Vector<X> krawczyk = krawczyk_image(center, residual, jacobian,
                                              domain, preconditioner);
    const bool uniquely_solved = krawczyk_certifies_unique_root(
        center, residual, jacobian, domain, preconditioner);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      uniquely_solved);

    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      encloses_integer(newton[0u], 1, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      encloses_integer(newton[1u], 2, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      encloses_integer(krawczyk[0u], 1, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      encloses_integer(krawczyk[1u], 2, precision));

    // The Krawczyk map, unlike interval Newton, accepts an arbitrary
    // preconditioner. C=0 cannot prove a root: its image is the input box.
    Matrix<X> ineffective(2u, 2u, zero);
    const Vector<X> trivial_image = krawczyk_image(center, residual, jacobian,
                                                   domain, ineffective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(
                                          center, residual, jacobian, domain, ineffective));
    for (SizeType i = 0u; i != 2u; ++i) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          trivial_image[i].lower_raw() <= domain[i].lower_raw() &&
                                              trivial_image[i].upper_raw() >= domain[i].upper_raw());
    }
}

//! \brief An interval-Jacobian example with independently known irrational root.
template<class PR>
Void test_nonlinear_problem(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X four(4u, precision);

    // f(x)=x^2-2 with X=[1,2], x0=3/2, f(x0)=1/4 and J(X)=[2,4].
    // Every output must contain sqrt(2), but the image by itself does not
    // assert existence or uniqueness.
    Vector<X> center(1u, X(3u, precision) / two_value);
    Vector<X> residual(1u, one / four);
    Vector<X> box(1u, X(1, 2, precision));
    Matrix<X> jacobian(1u, 1u, zero);
    jacobian[0u][0u] = X(2, 4, precision);
    Matrix<X> preconditioner(1u, 1u, zero);
    preconditioner[0u][0u] = one / X(3u, precision);

    const auto newton = interval_newton_image(center, residual, jacobian);
    const auto krawczyk = krawczyk_image(center, residual, jacobian,
                                         box, preconditioner);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      krawczyk_certifies_unique_root(
                                          center, residual, jacobian, box, preconditioner));

    // A box including a critical point of f'(x)=2*x cannot establish a
    // contraction using the same coarse preconditioner.
    Vector<X> wide(1u, X(0, 3, precision));
    Matrix<X> wide_jacobian(1u, 1u, zero);
    wide_jacobian[0u][0u] = X(0, 6, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(
                                          center, residual, wide_jacobian, wide, preconditioner));

    // The center argument must be a singleton point in the interior.
    Vector<X> nonpoint_center(1u, X(1, 2, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(
                                          nonpoint_center, residual, jacobian, box, preconditioner));

    const X radical = sqrt(two_value);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      newton[0u].lower_raw() <= radical.lower_raw() &&
                                          newton[0u].upper_raw() >= radical.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      krawczyk[0u].lower_raw() <= radical.lower_raw() &&
                                          krawczyk[0u].upper_raw() >= radical.upper_raw());
}

//! \brief Rejections: dimension preconditions, empty problem, non-finite or
//! non-containing inputs, and non-contractive defect or image.
template<class PR>
Void test_rejections(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);

    Vector<X> center(1u, one);
    Vector<X> residual(1u, one / two_value);
    Vector<X> box(1u, X(0, 2, precision));
    Matrix<X> jacobian(1u, 1u, X(2, 4, precision));
    Matrix<X> preconditioner(1u, 1u, one / X(3u, precision));

    // Every dimension precondition of the three entry points rejects mismatched sizes.
    Vector<X> wrong_vector(2u, zero);
    Matrix<X> wrong_matrix(2u, 2u, zero);
    Matrix<X> wide_matrix(1u, 2u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)interval_newton_image(center, wrong_vector, jacobian));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)interval_newton_image(center, residual, wrong_matrix));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)interval_newton_image(center, residual, wide_matrix));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, wrong_vector, jacobian, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, residual, jacobian, wrong_vector, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, residual, wrong_matrix, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, residual, wide_matrix, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, residual, jacobian, box, wrong_matrix));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_image(center, residual, jacobian, box, wide_matrix));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, wrong_vector, jacobian, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, residual, jacobian, wrong_vector, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, residual, wrong_matrix, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, residual, wide_matrix, box, preconditioner));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, residual, jacobian, box, wrong_matrix));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(), (void)krawczyk_certifies_unique_root(center, residual, jacobian, box, wide_matrix));

    // The empty problem is inconclusive rather than an error.
    Vector<X> empty_vector(0u, zero);
    Matrix<X> empty_matrix(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(empty_vector, empty_vector, empty_matrix, empty_vector, empty_matrix));

    // Non-finite center, box or residual entries are rejected.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(Vector<X>(1u, X(inf, inf, precision)), residual, jacobian, box, preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, jacobian, Vector<X>(1u, X(-inf, 2.0_x, precision)), preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, jacobian, Vector<X>(1u, X(0.0_x, inf, precision)), preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, X(-inf, 0.0_x, precision)), jacobian, box, preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, X(0.0_x, inf, precision)), jacobian, box, preconditioner));

    // The box must strictly contain the singleton center.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, jacobian, Vector<X>(1u, X(1, 2, precision)), preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, jacobian, Vector<X>(1u, X(0, 1, precision)), preconditioner));

    // A non-finite defect matrix (I - C*J) is rejected.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, Matrix<X>(1u, 1u, X(inf, inf, precision)), box, preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, residual, Matrix<X>(1u, 1u, X(-inf, 0.0_x, precision)), box, preconditioner));

    // A finite defect with row sum below one can still have an image outside the box.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, X(10u, precision)), jacobian, box, preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, X(-10, precision)), jacobian, box, preconditioner));

    // Overflow in the correction makes the image non-finite.
    const X huge = pow(two_value, 1000);
    Matrix<X> huge_preconditioner(1u, 1u, huge);
    Matrix<X> tiny_jacobian(1u, 1u, rec(huge));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, huge), tiny_jacobian, box, huge_preconditioner));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !krawczyk_certifies_unique_root(center, Vector<X>(1u, X(-huge, huge, precision)), tiny_jacobian, box, huge_preconditioner));

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // In binary64 a finite residual times a finite preconditioner can
        // still overflow the image to infinity while the defect I-C*J
        // remains an exact contraction (here zero).
        Vector<X> finite_center(1u, zero);
        Vector<X> finite_residual(1u, X(ExactDouble(-1e308), ExactDouble(1e308), precision));
        Vector<X> finite_box(1u, X(ExactDouble(-1e308), ExactDouble(1e308), precision));
        Matrix<X> half_jacobian(1u, 1u, X(ExactDouble(0.5), precision));
        Matrix<X> two_preconditioner(1u, 1u, two_value);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !krawczyk_certifies_unique_root(
                                              finite_center, finite_residual, half_jacobian, finite_box, two_preconditioner));

        // A one-sided negative residual leaves the lower image endpoint
        // finite while overflowing the upper endpoint. Distinguish this
        // from the two-sided overflow covered above.
        Vector<X> negative_residual(1u, X(ExactDouble(-1e308), ExactDouble(0.0), precision));
        const Vector<X> upper_overflow_image = krawczyk_image(
            finite_center, negative_residual, half_jacobian, finite_box, two_preconditioner);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          is_finite(upper_overflow_image[0u].lower_raw()) &&
                                              !is_finite(upper_overflow_image[0u].upper_raw()));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !krawczyk_certifies_unique_root(
                                              finite_center, negative_residual, half_jacobian, finite_box, two_preconditioner));
    }
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("validated_root_contractors");
    suite.add("linear and nonlinear interval images", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_linear_problem(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_linear_problem(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonlinear_problem(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonlinear_problem(MultiplePrecision(80u)));
    });
    suite.add("rejections and edge cases", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rejections(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rejections(MultiplePrecision(80u)));
    });
    suite.add("dimension precondition failures", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        using X = FloatBounds<DoublePrecision>;
        const X zero(0u, dp), one(1u, dp);
        const Vector<X> center(1u, one);
        const Vector<X> box(1u, one);
        const Vector<X> wrong_size(2u, one);
        const Matrix<X> identity = Matrix<X>::identity(1u, zero);
        const Matrix<X> wrong_matrix(2u, 2u, zero);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_image(center, wrong_size, identity, box, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_image(center, center, wrong_matrix, box, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_image(center, center, identity, wrong_size, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_image(center, center, identity, box, wrong_matrix));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_certifies_unique_root(center, wrong_size, identity, box, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_certifies_unique_root(center, center, wrong_matrix, box, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_certifies_unique_root(center, center, identity, wrong_size, identity));
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)krawczyk_certifies_unique_root(center, center, identity, box, wrong_matrix));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
