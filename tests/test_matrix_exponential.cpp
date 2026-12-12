/***************************************************************************
 *            tests/test_matrix_exponential.cpp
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

/** @file tests/test_matrix_exponential.cpp
 *  @brief Analytic and interval-family tests of the real matrix exponential.
 */

#include <cmath>

#include "algebra/matrix_exponential.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

//! \brief Check inclusion of an independently constructed reference interval.
template<class PR>
bool encloses(const FloatBounds<PR>& outer, const FloatBounds<PR>& inner) {
    return outer.lower_raw() <= inner.lower_raw() &&
           outer.upper_raw() >= inner.upper_raw();
}

//! \brief Check diagonal, singular, and defective inputs at the chosen precision.
template<class PR>
void test_structural(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = MatrixExponentialStatus;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const MatrixExponential<ApproximateTag, PR> approximate(precision);
    const MatrixExponential<ValidatedTag, PR> validated(precision);

    const auto empty = validated(Matrix<VX>(0u, 0u, zero));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      empty.status == Status::UNSUPPORTED_DIMENSION && !empty.data);

    Matrix<VX> diagonal(3u, 3u, zero);
    diagonal[0u][0u] = VX(-100, precision);
    diagonal[1u][1u] = VX(-2, -1, precision);
    const auto result = validated(diagonal);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::SUCCESS && result.data.has_value());
    if (result.data) {
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                const VX reference = i == j ? exp(diagonal[i][i]) : zero;
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*result.data)[i][j], reference));
                if (i != j) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(zero, (*result.data)[i][j]));
                }
            }
        }
    }

    // Nilpotent N with N^3=0: exp(N)=I+N+N^2/2, exactly.
    Matrix<AX> na(3u, 3u, AX(0u, precision));
    Matrix<VX> nv(3u, 3u, zero);
    na[0u][1u] = AX(2u, precision);
    na[1u][2u] = AX(2u, precision);
    nv[0u][1u] = VX(2u, precision);
    nv[1u][2u] = VX(2u, precision);
    const auto av = approximate(na);
    const auto vv = validated(nv);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, av.status == Status::SUCCESS && av.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, vv.status == Status::SUCCESS && vv.data.has_value());
    if (av.data && vv.data) {
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                const int expected = i == j ? 1 : (i < j ? 2 : 0);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses((*vv.data)[i][j], VX(expected, precision)));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  std::abs((*av.data)[i][j].get_d() - expected) < 1e-10);
                if (i > j) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(zero, (*vv.data)[i][j]));
                }
            }
        }
    }

    // Defective stiff Jordan block: exp(A)=exp(-20)*(I+N).
    Matrix<VX> jordan(2u, 2u, zero);
    jordan[0u][0u] = VX(-20, precision);
    jordan[1u][1u] = jordan[0u][0u];
    jordan[0u][1u] = VX(100, precision);
    const auto jv = validated(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, jv.status == Status::SUCCESS && jv.data.has_value());
    if (jv.data) {
        const VX scalar = exp(jordan[0u][0u]);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*jv.data)[0u][0u], scalar));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*jv.data)[0u][1u], scalar * VX(100, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*jv.data)[1u][0u], zero));
    }

    const auto identity = validated(Matrix<VX>(2u, 2u, zero));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, identity.status == Status::SUCCESS && identity.data.has_value());
    if (identity.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(one, (*identity.data)[0u][0u]));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*identity.data)[0u][0u], one));
    }
}

//! \brief Check rotations, separated dissipative eigenvalues, and interval families.
template<class PR>
void test_dense(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = MatrixExponentialStatus;
    auto& ctx = AlgebraTesting::context();
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const VX two_value(2u, precision);
    const MatrixExponential<ApproximateTag, PR> approximate(precision);
    const MatrixExponential<ValidatedTag, PR> validated(precision);

    // Nonreal eigenvalues: exp of the real rotation generator.
    Matrix<VX> rotation(2u, 2u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;
    const auto rv = validated(rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rv.status == Status::SUCCESS && rv.data.has_value());
    if (rv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[0u][0u], cos(one)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[0u][1u], -sin(one)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][0u], sin(one)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*rv.data)[1u][1u], cos(one)));
    }

    // Orthogonal 45-degree rotation of diag(-1,-1000).
    // Independent analytic formula avoids using the method under test.
    Matrix<VX> stiff(2u, 2u, zero);
    Matrix<AX> stiff_a(2u, 2u, AX(0u, precision));
    const VX diagonal = VX(-1001, precision) / two_value;
    const VX coupling = VX(999, precision) / two_value;
    for (SizeType i = 0u; i != 2u; ++i) {
        for (SizeType j = 0u; j != 2u; ++j) {
            stiff[i][j] = i == j ? diagonal : coupling;
            stiff_a[i][j] = AX(i == j ? -1001 : 999, precision) / AX(2u, precision);
        }
    }
    const auto sv = validated(stiff);
    const auto sa = approximate(stiff_a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sv.status == Status::SUCCESS && sv.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sa.status == Status::SUCCESS && sa.data.has_value());
    if (sv.data && sa.data) {
        const VX slow = exp(VX(-1, precision));
        const VX fast = exp(VX(-1000, precision));
        const VX diagonal_ref = (slow + fast) / two_value;
        const VX offdiagonal_ref = (slow - fast) / two_value;
        for (SizeType i = 0u; i != 2u; ++i) {
            for (SizeType j = 0u; j != 2u; ++j) {
                const auto& entry = (*sv.data)[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses(entry, i == j ? diagonal_ref : offdiagonal_ref));
                // Excluding an enormous but mathematically valid interval
                // is a meaningful regression check for the stiff workload.
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  sub(up, entry.upper_raw(), entry.lower_raw()) <
                                                      (VX(1u, precision) / VX(100000000u, precision)).lower_raw());
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  std::abs((*sa.data)[i][j].get_d() - 0.5 * std::exp(-1.0)) < 1e-10);
            }
        }
    }

    // An interval family with both diagonal and off-diagonal uncertainty.
    // It contains I-scaled and nilpotent members with known exponentials.
    Matrix<VX> family(2u, 2u, VX(-1, 1, precision));
    const auto fv = validated(family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, fv.status == Status::SUCCESS && fv.data.has_value());
    if (fv.data) {
        const VX e = exp(one);
        const VX inv_e = exp(-one);
        const VX reference = exp(VX(-1, 1, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[0u][0u], reference));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[1u][1u], e));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[1u][1u], inv_e));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[0u][1u], VX(-1, 1, precision)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses((*fv.data)[1u][0u], VX(-1, 1, precision)));
    }
}

//! \brief Distinguish invalid inputs, exponential range, and scaling limits.
template<class PR>
void test_exponential_limits(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Raw = typename AX::RawType;
    using Status = MatrixExponentialStatus;
    auto& ctx = AlgebraTesting::context();
    const MatrixExponential<ApproximateTag, PR> approximate(precision);
    const MatrixExponential<ValidatedTag, PR> validated(precision);
    const Raw raw_zero(0u, precision);
    const auto rejects = [](const auto& result) {
        return result.status == Status::INCONCLUSIVE && !result.data;
    };

    const Matrix<AX> rectangular_point(2u, 3u, AX(raw_zero));
    const Matrix<VX> rectangular_bounds(2u, 3u, VX(raw_zero));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)approximate(rectangular_point));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)validated(rectangular_bounds));

    const Matrix<AX> invalid_point(1u, 1u, AX(Raw::nan(precision)));
    const Matrix<VX> unbounded(1u, 1u, VX(raw_zero, Raw::inf(precision)));
    const Matrix<VX> inverted(1u, 1u, VX(1, 0, precision));
    const Matrix<VX> unbounded_below(1u, 1u, VX(neg(Raw::inf(precision)), raw_zero));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(approximate(invalid_point)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(unbounded)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(inverted)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(unbounded_below)));

    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        // This finite scalar exceeds the scalar MP exponential's
        // argument-reduction budget. An equally large nilpotent has
        // a finite mathematical exponential but exceeds the matrix budget.
        const Raw extent = shft(Raw(1u, precision), Int(2050));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(approximate(Matrix<AX>(1u, 1u, AX(extent)))));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(Matrix<VX>(1u, 1u, VX(extent)))));
        Matrix<AX> nilpotent(2u, 2u, AX(raw_zero));
        nilpotent[0u][1u] = AX(extent);
        Matrix<VX> family(2u, 2u, VX(raw_zero));
        family[0u][1u] = VX(extent);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(approximate(nilpotent)));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(family)));
    } else {
        const Raw diagonal(1024u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(approximate(Matrix<AX>(1u, 1u, AX(diagonal)))));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(Matrix<VX>(1u, 1u, VX(diagonal)))));

        // The largest eigenvalue of [[1024,1],[1,1024]] is 1025.
        // Its dense exponential exceeds the output range only on squaring.
        Matrix<VX> dense(2u, 2u, VX(1u, precision));
        dense[0u][0u] = dense[1u][1u] = VX(diagonal);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(dense)));

        // Row sums overflow immediately; the radius must be recomputed
        // after scaling, and the final squaring overflows to INCONCLUSIVE.
        const Raw huge = shft(Raw(1u, precision), Int(1023));
        const Matrix<VX> huge_family(2u, 2u, VX(huge));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejects(validated(huge_family)));

        // The first row sum overflows, but A^2=0 and the entries of I+A
        // are representable. The row sum must be recomputed after scaling.
        const AX extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
        Matrix<AX> nilpotent(3u, 3u, AX(raw_zero));
        nilpotent[0u][1u] = nilpotent[0u][2u] = extent;
        const auto result = approximate(nilpotent);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::SUCCESS && result.data);
        if (result.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, (*result.data)[0u][0u].get_d() == 1.0);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, (*result.data)[0u][1u].raw() == extent.raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, (*result.data)[0u][2u].raw() == extent.raw());
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("matrix exponential");
    suite.add("diagonal and defective systems", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_structural(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_structural(MultiplePrecision(80u)));
    });
    suite.add("dense stiff, complex spectrum, and family systems", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_dense(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_dense(MultiplePrecision(80u)));
    });
    suite.add("finite exponential range and scaling budgets", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exponential_limits(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exponential_limits(MultiplePrecision(80u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
