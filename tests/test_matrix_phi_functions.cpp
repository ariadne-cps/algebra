/***************************************************************************
 *            tests/test_matrix_phi_functions.cpp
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

/** @file tests/test_matrix_phi_functions.cpp
 *  @brief Analytic tests of matrix phi functions in both arithmetic paradigms.
 */

#include <cmath>
#include <limits>
#include <stdexcept>

#include "algebra/matrix_phi_functions.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

//! \brief Check inclusion of an independently computed reference interval.
template<class PR>
bool encloses(const FloatBounds<PR>& outer, const FloatBounds<PR>& inner) {
    return outer.lower_raw() <= inner.lower_raw() &&
           outer.upper_raw() >= inner.upper_raw();
}

//! \brief Check exact zero, singular nilpotent, and interval matrix cases.
//! \details For N^3=0, phi_k(N)=I/k!+N/(k+1)!+N^2/(k+2)!.
template<class PR>
void test_nilpotent(PR precision, MatrixPhiFunctionsMethod method) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = MatrixExponentialStatus;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const MatrixPhiFunctions<ApproximateTag, PR> approximate(precision, method);
    const MatrixPhiFunctions<ValidatedTag, PR> validated(precision, method);

    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      (MatrixPhiFunctions<ValidatedTag, PR>(precision).method() == MatrixPhiFunctionsMethod::DIRECT));
    const auto empty = validated(Matrix<VX>(0u, 0u, zero), 2u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      empty.status == Status::UNSUPPORTED_DIMENSION && !empty.data);

    Matrix<VX> nv(3u, 3u, zero);
    Matrix<AX> na(3u, 3u, AX(0u, precision));
    nv[0u][1u] = nv[1u][2u] = VX(2u, precision);
    na[0u][1u] = na[1u][2u] = AX(2u, precision);
    const auto av = approximate(na, 4u);
    const auto vv = validated(nv, 4u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, av.status == Status::SUCCESS && av.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, vv.status == Status::SUCCESS && vv.data.has_value());
    if (av.data && vv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, av.data->size() == 5u && vv.data->size() == 5u);
        if (av.data->size() == 5u && vv.data->size() == 5u) {
            unsigned factorial = 1u;
            for (unsigned k = 0u; k != 5u; ++k) {
                if (k != 0u) {
                    factorial *= k;
                }
                for (SizeType i = 0u; i != 3u; ++i) {
                    for (SizeType j = 0u; j != 3u; ++j) {
                        VX reference(zero);
                        double expected = 0.0;
                        if (i == j) {
                            reference = one / VX(factorial, precision);
                            expected = 1.0 / static_cast<double>(factorial);
                        } else if (j == i + 1u) {
                            const unsigned denominator = factorial * (k + 1u);
                            reference = VX(2u, precision) / VX(denominator, precision);
                            expected = 2.0 / static_cast<double>(denominator);
                        } else if (j == i + 2u) {
                            const unsigned denominator = factorial * (k + 1u) * (k + 2u);
                            reference = VX(4u, precision) / VX(denominator, precision);
                            expected = 4.0 / static_cast<double>(denominator);
                        }
                        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                          encloses((*vv.data)[k][i][j], reference));
                        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                          std::abs((*av.data)[k][i][j].get_d() - expected) < 1e-10);
                    }
                }
            }
        }
    }

    // Order zero must reproduce the existing exponential interface.
    const auto only_exp = validated(nv, 0u);
    const auto direct_exp = MatrixExponential<ValidatedTag, PR>(precision)(nv);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, only_exp.data.has_value() && direct_exp.data.has_value());
    if (only_exp.data && direct_exp.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, only_exp.data->size() == 1u);
        if (only_exp.data->size() == 1u) {
            for (SizeType i = 0u; i != 3u; ++i) {
                for (SizeType j = 0u; j != 3u; ++j) {
                    const auto& entry = (*only_exp.data)[0u][i][j];
                    const auto& reference = (*direct_exp.data)[i][j];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      encloses(entry, reference) && encloses(reference, entry));
                }
            }
        }
    }

    // N^2=0 for every member; the uncertain upper-right entry
    // of phi_1 is exactly N_01/2 and that of phi_2 is N_01/6.
    Matrix<VX> family(2u, 2u, zero);
    family[0u][1u] = VX(-3, 6, precision);
    const auto fv = validated(family, 2u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, fv.status == Status::SUCCESS && fv.data.has_value());
    if (fv.data && fv.data->size() == 3u) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[1u][0u][1u], VX(-3, 6, precision) / VX(2u, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[2u][0u][1u], VX(-3, 6, precision) / VX(6u, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[2u][0u][0u], one / VX(2u, precision)));
    }

    // A lower triangular family with a nonnegative interval touching
    // zero still contributes to the first and second subdiagonals.
    Matrix<VX> lower(3u, 3u, zero);
    lower[1u][0u] = VX(0, 2, precision);
    lower[2u][1u] = VX(2u, precision);
    const auto lv = validated(lower, 2u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, lv.status == Status::SUCCESS && lv.data && lv.data->size() == 3u);
    if (lv.data && lv.data->size() == 3u) {
        const auto& phi = (*lv.data)[2u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(phi[1u][0u], VX(0, 2, precision) / VX(6u, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(phi[2u][0u], VX(0, 4, precision) / VX(24u, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(phi[0u][2u], zero));
        if (method == MatrixPhiFunctionsMethod::DIRECT) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(zero, phi[0u][2u]));
        }
    }
    const auto lower_exp = MatrixExponential<ValidatedTag, PR>(precision)(lower);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, lower_exp.status == Status::SUCCESS && lower_exp.data);
    if (lower_exp.data) {
        const auto& exp = *lower_exp.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(exp[2u][0u], VX(0, 2, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(exp[0u][2u], zero) && encloses(zero, exp[0u][2u]));
    }

    // Zero argument, including a non-dyadic factorial reference.
    const auto zv = validated(Matrix<VX>(2u, 2u, zero), 3u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, zv.status == Status::SUCCESS && zv.data.has_value());
    if (zv.data && zv.data->size() == 4u) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*zv.data)[3u][0u][0u], one / VX(6u, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*zv.data)[3u][0u][1u], zero));
    }
}

//! \brief Check stiff separated eigenvalues, a zero mode, and complex spectrum.
template<class PR>
void test_stiff_and_rotation(PR precision, MatrixPhiFunctionsMethod method) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = MatrixExponentialStatus;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const VX two_value(2u, precision);
    const MatrixPhiFunctions<ValidatedTag, PR> validated(precision, method);
    const MatrixPhiFunctions<ApproximateTag, PR> approximate(precision, method);

    // Dense symmetric matrix with eigenvalues 0 and -1000.
    // The zero mode is intentional: inversion-based formulas are invalid.
    Matrix<VX> A(2u, 2u, VX(500, precision));
    Matrix<AX> Aa(2u, 2u, AX(500, precision));
    A[0u][0u] = A[1u][1u] = VX(-500, precision);
    Aa[0u][0u] = Aa[1u][1u] = AX(-500, precision);
    const auto v = validated(A, 2u);
    const auto a = approximate(Aa, 2u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, v.status == Status::SUCCESS && v.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, a.status == Status::SUCCESS && a.data.has_value());
    if (v.data && a.data && v.data->size() == 3u && a.data->size() == 3u) {
        const VX fast = exp(VX(-1000, precision));
        const VX fast_phi1 = (one - fast) / VX(1000u, precision);
        const VX fast_phi2 = (one - fast_phi1) / VX(1000u, precision);
        const VX slow[3] = {one, one, one / two_value};
        const VX fast_values[3] = {fast, fast_phi1, fast_phi2};
        const double fast_expected[3] = {0.0, 0.001, 0.000999};
        const double slow_expected[3] = {1.0, 1.0, 0.5};
        for (unsigned k = 0u; k != 3u; ++k) {
            for (SizeType i = 0u; i != 2u; ++i) {
                for (SizeType j = 0u; j != 2u; ++j) {
                    const VX reference = (slow[k] + (i == j ? fast_values[k] : -fast_values[k])) / two_value;
                    const double expected = 0.5 * (slow_expected[k] + (i == j ? fast_expected[k] : -fast_expected[k]));
                    const auto& entry = (*v.data)[k][i][j];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(entry, reference));
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      sub(up, entry.upper_raw(), entry.lower_raw()) <
                                                          (VX(1u, precision) / VX(100000000u, precision)).lower_raw());
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      std::abs((*a.data)[k][i][j].get_d() - expected) < 1e-10);
                }
            }
        }
    }

    // For J^2=-I, phi_1(J)=sin(1)I+(1-cos(1))J.
    Matrix<VX> rotation(2u, 2u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;
    const auto rv = validated(rotation, 1u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rv.status == Status::SUCCESS && rv.data.has_value());
    if (rv.data && rv.data->size() == 2u) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][0u][0u], sin(one)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][1u][1u], sin(one)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][0u][1u], cos(one) - one));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][1u][0u], one - cos(one)));
    }
}

//! \brief Compare independent backends on a dense nonnormal matrix.
//! \details A=S diag(-1,-2,0) S^-1 with a nonorthogonal dyadic
//! change of basis. Both enclosures must overlap, not necessarily
//! contain each other. The approximate results must also agree.
template<class PR>
void test_backend_agreement(PR precision) {
    using VX = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    // A is a similarity transform of diag(-1,-2,0) by the matrix
    // with columns (1,1,0), (1,0,1), (0,1,1), whose inverse is dyadic.
    const int twice_A[3][3] = {
        {-3,  1, -1},
        {-1, -1,  1},
        {-2,  2, -2}
    };
    Matrix<VX> A(3u, 3u, zero);
    Matrix<AX> Aa(3u, 3u, AX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            A[i][j] = VX(twice_A[i][j], precision) / VX(2u, precision);
            Aa[i][j] = AX(twice_A[i][j], precision) / AX(2u, precision);
        }
    }
    const auto direct = MatrixPhiFunctions<ValidatedTag, PR>(precision, MatrixPhiFunctionsMethod::DIRECT)(A, 5u);
    const auto augmented = MatrixPhiFunctions<ValidatedTag, PR>(precision, MatrixPhiFunctionsMethod::AUGMENTED)(A, 5u);
    const auto approx_direct = MatrixPhiFunctions<ApproximateTag, PR>(precision, MatrixPhiFunctionsMethod::DIRECT)(Aa, 5u);
    const auto approx_augmented = MatrixPhiFunctions<ApproximateTag, PR>(precision, MatrixPhiFunctionsMethod::AUGMENTED)(Aa, 5u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, direct.data.has_value() && augmented.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approx_direct.data.has_value() && approx_augmented.data.has_value());
    if (!direct.data || !augmented.data || !approx_direct.data || !approx_augmented.data) {
        return;
    }
    const bool sizes_correct = direct.data->size() == 6u && augmented.data->size() == 6u &&
                               approx_direct.data->size() == 6u && approx_augmented.data->size() == 6u;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sizes_correct);
    if (!sizes_correct) {
        return;
    }
    for (SizeType k = 0u; k != 6u; ++k) {
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                const auto& lhs = (*direct.data)[k][i][j];
                const auto& rhs = (*augmented.data)[k][i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  lhs.lower_raw() <= rhs.upper_raw() && rhs.lower_raw() <= lhs.upper_raw());
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  std::abs((*approx_direct.data)[k][i][j].get_d() -
                                                           (*approx_augmented.data)[k][i][j].get_d()) < 1e-10);
            }
        }
    }
}

//! \brief Check rejection before allocating an unrepresentable augmentation.
template<class PR>
void test_phi_limits(PR precision) {
    using VX = FloatBounds<PR>;
    using Raw = typename VX::RawType;
    using Status = MatrixExponentialStatus;
    using Method = MatrixPhiFunctionsMethod;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    const MatrixPhiFunctions<ValidatedTag, PR> direct(precision, Method::DIRECT);
    const MatrixPhiFunctions<ValidatedTag, PR> augmented(precision, Method::AUGMENTED);
    const auto rejects = [](const auto& result) {
        return result.status == Status::INCONCLUSIVE && !result.data;
    };

    const Matrix<VX> rectangular(2u, 3u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)direct(rectangular, 1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)augmented(rectangular, 1u));

    const Matrix<VX> empty_dynamics(2u, 2u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      rejects(augmented(empty_dynamics, std::numeric_limits<unsigned>::max())));
    const MatrixPhiFunctions<ValidatedTag, PR> unknown(precision, static_cast<Method>(-1));
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, unknown(empty_dynamics, 1u));

    Matrix<VX> unbounded(empty_dynamics);
    unbounded[0u][1u] = VX(Raw(0u, precision), Raw::inf(precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(unbounded, 0u)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(unbounded, 1u)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(augmented(unbounded, 1u)));
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        Matrix<VX> nilpotent(empty_dynamics);
        nilpotent[0u][1u] = VX(shft(Raw(1u, precision), Int(2050)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(nilpotent, 1u)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(augmented(nilpotent, 1u)));
    } else {
        const Matrix<VX> rapid_growth(1u, 1u, VX(1024u, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(rapid_growth, 1u)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(augmented(rapid_growth, 1u)));

        // Row sums overflow: the augmented work matrix and the direct
        // scaling budget both reject the family.
        const Raw huge = shft(Raw(1u, precision), Int(1023));
        const Matrix<VX> huge_family(2u, 2u, VX(huge));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(huge_family, 1u)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(augmented(huge_family, 1u)));

        // exp(710) exceeds binary64 while phi_1(710) remains finite.
        // The entire result must fail even when the higher order fits.
        const Matrix<VX> first_block_overflow(1u, 1u, VX(710u, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(direct(first_block_overflow, 1u)));

        // The row sum of A overflows, yet A^2=0 and phi_1(A)=I+A/2
        // fits in binary64. The direct method must rescale before Taylor.
        using AX = FloatApproximation<PR>;
        const AX extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
        Matrix<AX> nilpotent(3u, 3u, AX(0u, precision));
        nilpotent[0u][1u] = nilpotent[0u][2u] = extent;
        const MatrixPhiFunctions<ApproximateTag, PR> approximate(precision, Method::DIRECT);
        const auto recovered = approximate(nilpotent, 1u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, recovered.status == Status::SUCCESS && recovered.data);
        if (recovered.data) {
            const auto& phi = (*recovered.data)[1u];
            const AX half_extent = extent / AX(2u, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, phi[0u][0u].get_d() == 1.0 &&
                                                       phi[0u][1u].raw() == half_extent.raw() &&
                                                       phi[0u][2u].raw() == half_extent.raw());
        }
    }
}

//! \brief Exercise the approximate entry points with independent matrix identities.
template<class PR>
void test_approximate_phi_contracts(PR precision) {
    using X = FloatApproximation<PR>;
    using Raw = typename X::RawType;
    using Status = MatrixExponentialStatus;
    using Method = MatrixPhiFunctionsMethod;
    auto& ctx = AlgebraTesting::context();
    const X zero(0u, precision), one(1u, precision);
    const Matrix<X> empty(0u, 0u, zero);
    const Matrix<X> rectangular(2u, 3u, zero);
    const Matrix<X> zeros(2u, 2u, zero);
    Matrix<X> nonfinite(zeros);
    nonfinite[0u][1u] = X(Raw::inf(precision));
    const auto rejects = [](const auto& result) {
        return result.status == Status::INCONCLUSIVE && !result.data;
    };

    Matrix<X> lower(2u, 2u, zero);
    lower[0u][0u] = lower[1u][1u] = lower[1u][0u] = one;
    Matrix<X> rotation(2u, 2u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;

    const auto close = [](const X& actual, double expected) {
        return std::abs(actual.get_d() - expected) < 1e-12;
    };
    for (const Method method: {Method::DIRECT, Method::AUGMENTED}) {
        const MatrixPhiFunctions<ApproximateTag, PR> phi(precision, method);
        const auto unsupported = phi(empty, 1u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, unsupported.status == Status::UNSUPPORTED_DIMENSION && !unsupported.data);
        ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)phi(rectangular, 1u));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(phi(nonfinite, 0u)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(phi(nonfinite, 1u)));
        if (method == Method::AUGMENTED) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(phi(zeros, std::numeric_limits<unsigned>::max())));
        }

        // For N^2=0, exp(I+N)=e(I+N) and phi_1(I+N)=(e-1)I+N.
        const auto only_exp = phi(lower, 0u);
        const auto lower_phi = phi(lower, 1u);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, only_exp.status == Status::SUCCESS && only_exp.data && only_exp.data->size() == 1u);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, lower_phi.status == Status::SUCCESS && lower_phi.data && lower_phi.data->size() == 2u);
        const auto& exponential = (*only_exp.data)[0u];
        const auto& first = (*lower_phi.data)[1u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, close(exponential[0u][0u], std::exp(1.0)) &&
                                                   close(exponential[1u][0u], std::exp(1.0)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, first[0u][1u].raw() == zero.raw() &&
                                                   close(first[0u][0u], std::expm1(1.0)) &&
                                                   close(first[1u][1u], std::expm1(1.0)) &&
                                                   close(first[1u][0u], 1.0));

        // For J^2=-I, phi_1(J)=sin(1)I+(1-cos(1))J.
        const auto rotation_phi = phi(rotation, 1u);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, rotation_phi.status == Status::SUCCESS && rotation_phi.data &&
                                             rotation_phi.data->size() == 2u);
        const auto& rotated = (*rotation_phi.data)[1u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, close(rotated[0u][0u], std::sin(1.0)) &&
                                                   close(rotated[1u][1u], std::sin(1.0)) &&
                                                   close(rotated[0u][1u], std::cos(1.0) - 1.0) &&
                                                   close(rotated[1u][0u], 1.0 - std::cos(1.0)));
    }

    const auto bad_method = static_cast<Method>(-1);
    const MatrixPhiFunctions<ApproximateTag, PR> unknown(precision, bad_method);
    ARIADNE_TESTING_EXPECT_THROWS_CTX(ctx, std::invalid_argument, unknown(zeros, 1u));
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("matrix phi functions");
    suite.add("zero, nilpotent, and interval matrices", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nilpotent(dp, MatrixPhiFunctionsMethod::AUGMENTED));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nilpotent(dp, MatrixPhiFunctionsMethod::DIRECT));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nilpotent(MultiplePrecision(80u), MatrixPhiFunctionsMethod::AUGMENTED));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nilpotent(MultiplePrecision(80u), MatrixPhiFunctionsMethod::DIRECT));
    });
    suite.add("stiff singular and rotation matrices", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_stiff_and_rotation(dp, MatrixPhiFunctionsMethod::AUGMENTED));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_stiff_and_rotation(dp, MatrixPhiFunctionsMethod::DIRECT));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_stiff_and_rotation(MultiplePrecision(80u), MatrixPhiFunctionsMethod::AUGMENTED));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_stiff_and_rotation(MultiplePrecision(80u), MatrixPhiFunctionsMethod::DIRECT));
    });
    suite.add("direct versus augmented on a dense nonnormal matrix", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_backend_agreement(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_backend_agreement(MultiplePrecision(80u)));
    });
    suite.add("invalid inputs and phi resource limits", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_phi_limits(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_phi_limits(MultiplePrecision(80u)));
    });
    suite.add("approximate phi contracts", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(ctx, test_approximate_phi_contracts(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(ctx, test_approximate_phi_contracts(MultiplePrecision(80u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
