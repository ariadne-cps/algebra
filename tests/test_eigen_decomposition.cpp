/***************************************************************************
 *            tests/test_eigen_decomposition.cpp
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

/** @file tests/test_eigen_decomposition.cpp
 *  @brief Test real approximate and validated eigendecomposition contracts.
 */

#include <algorithm>
#include <bit>
#include <cmath>
#include <vector>

#include "algebra/eigen_decomposition.hpp"
#include "algebra_testing_context.hpp"
#include "numeric/numeric.hpp"

using namespace Ariadne;

namespace {

// Check inclusion against exact integers using stored directed endpoints.
// A small floating point residual alone is not a validated certificate.
template<class PR>
bool encloses(const FloatBounds<PR>& interval, Int integer, PR pr) {
    const FloatBounds<PR> exact(integer, pr);
    return interval.lower_raw() <= exact.lower_raw() && interval.upper_raw() >= exact.upper_raw();
}

template<class PR>
Void test_real_examples(PR pr) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;

    Matrix<AX> a(2u, 2u, AX(0u, pr));
    a[0u][0u] = AX(2u, pr);
    a[0u][1u] = AX(1u, pr);
    a[1u][0u] = AX(1u, pr);
    a[1u][1u] = AX(2u, pr);

    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(pr);
    const auto approximation = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), approximation.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), approximation.data.has_value());
    if (approximation.data) {
        const auto& values = approximation.data->eigenvalues;
        const auto& vectors = approximation.data->eigenvectors;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), std::abs(values[0u].get_d() - 1.0) < 1e-12);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), std::abs(values[1u].get_d() - 3.0) < 1e-12);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), std::abs(vectors[1u][0u].get_d() + 1.0) < 1e-12);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), std::abs(vectors[1u][1u].get_d() - 1.0) < 1e-12);
        const auto D = approximation.data->diagonal_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), D.size() == 2u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          D.at(0u, 1u).raw() == AX(0u, pr).raw());
        const Matrix<AX> left = a * vectors;
        const Matrix<AX> right = vectors * D;
        for (SizeType row = 0u; row != 2u; ++row) {
            for (SizeType col = 0u; col != 2u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs((left[row][col] - right[row][col]).get_d()) < 1e-12);
            }
        }
        const auto inverse_basis = approximation.data->inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          inverse_basis.has_value());
        if (inverse_basis) {
            const Matrix<AX> reconstructed = (vectors * D) * *inverse_basis;
            for (SizeType row = 0u; row != 2u; ++row) {
                for (SizeType col = 0u; col != 2u; ++col) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      std::abs((reconstructed[row][col] - a[row][col]).get_d()) < 1e-12);
                }
            }
        }
    }

    Matrix<VX> v(2u, 2u, VX(0u, pr));
    v[0u][0u] = VX(2u, pr);
    v[0u][1u] = VX(1u, pr);
    v[1u][0u] = VX(1u, pr);
    v[1u][1u] = VX(2u, pr);

    detail::RealEigenDecomposition<ValidatedTag, PR> validated(pr);
    const auto certificate = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), certificate.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), certificate.data.has_value());
    if (certificate.data) {
        const auto& eigen = *certificate.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), encloses(eigen.eigenvalues[0u], 1, pr));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), encloses(eigen.eigenvalues[1u], 3, pr));
        const auto D = eigen.diagonal_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), D.size() == 2u);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          D.at(0u, 1u).lower_raw() == VX(0u, pr).lower_raw() &&
                                              D.at(0u, 1u).upper_raw() == VX(0u, pr).upper_raw());
        const Matrix<VX> product = v * eigen.eigenvectors;
        const Matrix<VX> expected = eigen.eigenvectors * D;
        for (SizeType row = 0u; row != 2u; ++row) {
            for (SizeType col = 0u; col != 2u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  product[row][col].lower_raw() <= expected[row][col].upper_raw() && product[row][col].upper_raw() >= expected[row][col].lower_raw());
            }
        }
        const auto inverse_basis = eigen.inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          inverse_basis.has_value());
        if (inverse_basis) {
            const Matrix<VX> reconstructed = (eigen.eigenvectors * D) * *inverse_basis;
            for (SizeType row = 0u; row != 2u; ++row) {
                for (SizeType col = 0u; col != 2u; ++col) {
                    // A coherent exact V and lambda exist for each input;
                    // interval reconstruction must enclose those matrices,
                    // not be literally equal to the original interval box.
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      reconstructed[row][col].lower_raw() <= v[row][col].lower_raw() && reconstructed[row][col].upper_raw() >= v[row][col].upper_raw());
                }
            }
        }
    }

    // Nonsymmetric, real distinct spectrum; b!=0 branch.
    v[0u][0u] = VX(2u, pr);
    v[0u][1u] = VX(1u, pr);
    v[1u][0u] = VX(0u, pr);
    v[1u][1u] = VX(3u, pr);
    const auto triangular = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), triangular.status == EigenDecompositionStatus::SUCCESS);
    if (triangular.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), encloses(triangular.data->eigenvalues[0u], 2, pr));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), encloses(triangular.data->eigenvalues[1u], 3, pr));
    }

    // b=0, c!=0 branch and diagonal branch (including a zero eigenvalue).
    v[0u][0u] = VX(1u, pr);
    v[0u][1u] = VX(0u, pr);
    v[1u][0u] = VX(1u, pr);
    v[1u][1u] = VX(2u, pr);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), validated(v).status == EigenDecompositionStatus::SUCCESS);
    v[1u][0u] = VX(0u, pr);
    v[0u][0u] = VX(0u, pr);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), validated(v).status == EigenDecompositionStatus::SUCCESS);

    // Avoid losing the small eigenvalue to subtraction cancellation.
    // Both examples have one eigenvalue very close to +1 or -1, while
    // the other has magnitude 1e16.
    Matrix<AX> ill_conditioned(2u, 2u, AX(0u, pr));
    ill_conditioned[0u][0u] = AX(1e16, pr);
    ill_conditioned[0u][1u] = AX(1u, pr);
    ill_conditioned[1u][0u] = AX(1u, pr);
    ill_conditioned[1u][1u] = AX(1u, pr);
    const auto stable_positive = approximate(ill_conditioned);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), stable_positive.status == EigenDecompositionStatus::SUCCESS);
    if (stable_positive.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          std::abs(stable_positive.data->eigenvalues[0u].get_d() - 1.0) < 1e-6);
    }

    ill_conditioned[0u][0u] = AX(-1e16, pr);
    ill_conditioned[1u][1u] = AX(-1, pr);
    const auto stable_negative = approximate(ill_conditioned);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), stable_negative.status == EigenDecompositionStatus::SUCCESS);
    if (stable_negative.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          std::abs(stable_negative.data->eigenvalues[1u].get_d() + 1.0) < 1e-6);
    }

    // Dense symmetric 3x3 Jacobi eigenpairs: exactly 2, 2 +/- sqrt(2).
    // Test the known spectrum independently and check M*V=V*D.
    Matrix<AX> symmetric(3u, 3u, AX(0u, pr));
    symmetric[0u][0u] = AX(2u, pr);
    symmetric[1u][1u] = AX(2u, pr);
    symmetric[2u][2u] = AX(2u, pr);
    symmetric[0u][1u] = AX(1u, pr);
    symmetric[1u][0u] = AX(1u, pr);
    symmetric[1u][2u] = AX(1u, pr);
    symmetric[2u][1u] = AX(1u, pr);
    const auto three = approximate(symmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), three.status == EigenDecompositionStatus::SUCCESS);
    if (three.data) {
        const double expected[3] = {2.0 - std::sqrt(2.0), 2.0, 2.0 + std::sqrt(2.0)};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(three.data->eigenvalues[col].get_d() - expected[col]) < 1e-10);
            for (SizeType row = 0u; row != 3u; ++row) {
                AX action(0u, pr);
                for (SizeType k = 0u; k != 3u; ++k) {
                    action += symmetric[row][k] * three.data->eigenvectors[k][col];
                }
                const AX residual = action - three.data->eigenvalues[col] * three.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-10);
            }
        }
    }

    // A dense symmetric 4x4 matrix with an independently constructed
    // orthogonal eigenbasis and known spectrum {1,2,3,4}.
    Matrix<AX> four_by_four(4u, 4u, AX(0u, pr));
    const double entries_4[4][4] = {
        { 2.5, -0.5, -1.0,  0.0},
        {-0.5,  2.5,  0.0, -1.0},
        {-1.0,  0.0,  2.5, -0.5},
        { 0.0, -1.0, -0.5,  2.5}
    };
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            four_by_four[row][col] = AX(entries_4[row][col], pr);
        }
    }
    const auto four = approximate(four_by_four);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), four.status == EigenDecompositionStatus::SUCCESS);
    if (four.data) {
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(four.data->eigenvalues[col].get_d() - static_cast<double>(col + 1u)) < 1e-10);
        }
    }

    // This now enters the general nonsymmetric QR path. Its independent
    // characteristic roots are {0,2,4}, not the former Jacobi spectrum.
    symmetric[0u][1u] = AX(3u, pr);
    const auto asymmetric = approximate(symmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      asymmetric.status == EigenDecompositionStatus::SUCCESS);
    if (asymmetric.data) {
        for (SizeType col = 0u; col != 3u; ++col) {
            const double exact = 2.0 * static_cast<double>(col);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(asymmetric.data->eigenvalues[col].get_d() - exact) < 1e-8);
        }
    }
    Matrix<VX> symmetric_bounds(3u, 3u, VX(0u, pr));
    symmetric_bounds[0u][0u] = VX(2u, pr);
    symmetric_bounds[1u][1u] = VX(2u, pr);
    symmetric_bounds[2u][2u] = VX(2u, pr);
    symmetric_bounds[0u][1u] = VX(1u, pr);
    symmetric_bounds[1u][0u] = VX(1u, pr);
    symmetric_bounds[1u][2u] = VX(1u, pr);
    symmetric_bounds[2u][1u] = VX(1u, pr);
    // Gershgorin disks of the original symmetric tridiagonal matrix
    // overlap, but the Jacobi candidate basis permits certification
    // after a verified change of coordinates.
    const auto preconditioned_symmetric = validated(symmetric_bounds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      preconditioned_symmetric.status == EigenDecompositionStatus::SUCCESS);
    if (preconditioned_symmetric.data) {
        const VX radical = sqrt(VX(2u, pr));
        const VX expected[3] = {VX(2u, pr) - radical,
                                VX(2u, pr),
                                VX(2u, pr) + radical};
        for (SizeType col = 0u; col != 3u; ++col) {
            const VX& enclosed = preconditioned_symmetric.data->eigenvalues[col];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              enclosed.lower_raw() <= expected[col].lower_raw() &&
                                                  enclosed.upper_raw() >= expected[col].upper_raw());
        }
    }

    // Small nonsymmetric perturbation: the same verification remains
    // rigorous for the actual matrix, not merely for the symmetric seed.
    symmetric_bounds[0u][1u] = VX(9u, pr) / VX(8u, pr);
    const auto preconditioned_nonsymmetric = validated(symmetric_bounds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      preconditioned_nonsymmetric.status == EigenDecompositionStatus::SUCCESS);

    // Wide uncertain entries are not certified by a narrow midpoint
    // approximation. The method must return INCONCLUSIVE.
    symmetric_bounds[0u][1u] = VX(-2, 2, pr);
    const auto unseparated = validated(symmetric_bounds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unseparated.status == EigenDecompositionStatus::INCONCLUSIVE);

    // A symmetric dense interval family with pairwise disjoint Gershgorin
    // disks. Certify real eigenvalue enclosures and normalized eigenvectors
    // of every member, not merely the midpoint matrix.
    Matrix<VX> dense(3u, 3u, VX(0u, pr));
    dense[0u][0u] = VX(1, 2, pr);
    dense[1u][1u] = VX(4u, pr);
    dense[2u][2u] = VX(7u, pr);
    const VX coupling = VX(1u, pr) / VX(16u, pr);
    dense[0u][1u] = coupling;
    dense[1u][0u] = coupling;
    dense[1u][2u] = coupling;
    dense[2u][1u] = coupling;
    const auto dense_certificate = validated(dense);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      dense_certificate.status == EigenDecompositionStatus::SUCCESS);
    if (dense_certificate.data) {
        const auto& eigen = *dense_certificate.data;
        for (SizeType col = 0u; col != 3u; ++col) {
            // Sorted eigenvalue intervals are strictly disjoint.
            if (col > 0u) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  eigen.eigenvalues[col - 1u].upper_raw() <
                                                      eigen.eigenvalues[col].lower_raw());
            }
        }
        const auto applied = dense * eigen.eigenvectors;
        for (SizeType row = 0u; row != 3u; ++row) {
            for (SizeType col = 0u; col != 3u; ++col) {
                const VX expected = eigen.eigenvalues[col] * eigen.eigenvectors[row][col];
                // The two independently evaluated expressions contain
                // the same exact residual even if their intervals differ.
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  applied[row][col].lower_raw() <= expected.upper_raw() &&
                                                      applied[row][col].upper_raw() >= expected.lower_raw());
            }
        }
    }

    // The same rigorous method also applies to a nonsymmetric dense
    // matrix with an isolated real spectrum.
    Matrix<VX> nonsymmetric(4u, 4u, VX(0u, pr));
    for (SizeType row = 0u; row != 4u; ++row) {
        nonsymmetric[row][row] = VX(static_cast<unsigned>(2u * row + 1u), pr);
    }
    nonsymmetric[0u][1u] = VX(1u, pr) / VX(8u, pr);
    nonsymmetric[1u][0u] = -coupling;
    nonsymmetric[1u][2u] = coupling;
    nonsymmetric[2u][1u] = coupling;
    nonsymmetric[2u][3u] = VX(1u, pr) / VX(8u, pr);
    nonsymmetric[3u][2u] = -coupling;
    const auto general = validated(nonsymmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      general.status == EigenDecompositionStatus::SUCCESS);
    if (general.data) {
        for (SizeType col = 0u; col != 4u; ++col) {
            const VX& value = general.data->eigenvalues[col];
            const VX integer(static_cast<unsigned>(2u * col + 1u), pr);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              value.lower_raw() < integer.lower_raw() &&
                                                  value.upper_raw() > integer.upper_raw());
        }
    }

    // Loss of Gershgorin separation is inconclusive rather than evidence
    // of complex eigenvalues or a defective matrix.
    nonsymmetric[0u][0u] = VX(1u, pr);
    nonsymmetric[1u][1u] = VX(1u, pr);
    const auto overlapping_disks = validated(nonsymmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      overlapping_disks.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !overlapping_disks.data.has_value());

    // A 1x1 matrix is decomposable even with an interval entry.
    Matrix<VX> scalar(1u, 1u, VX(0u, pr));
    scalar[0u][0u] = VX(1, 2, pr);
    const auto one_by_one = validated(scalar);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), one_by_one.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), one_by_one.data.has_value());
    if (one_by_one.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          one_by_one.data->eigenvalues[0u].lower_raw() <= VX(1u, pr).lower_raw());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          one_by_one.data->eigenvalues[0u].upper_raw() >= VX(2u, pr).upper_raw());
    }

    // Real upper triangular matrix of order four. Its eigenvalues are
    // the diagonal entries, independent of the off-diagonal coefficients.
    Matrix<VX> upper(4u, 4u, VX(0u, pr));
    upper[0u][0u] = VX(4u, pr);
    upper[1u][1u] = VX(1u, pr);
    upper[2u][2u] = VX(3u, pr);
    upper[3u][3u] = VX(2u, pr);
    upper[0u][1u] = VX(2u, pr);
    upper[0u][2u] = VX(1u, pr);
    upper[1u][2u] = VX(-1, pr);
    upper[2u][3u] = VX(1u, pr);
    const auto upper_result = validated(upper);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), upper_result.status == EigenDecompositionStatus::SUCCESS);
    if (upper_result.data) {
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(upper_result.data->eigenvalues[col], static_cast<Int>(col + 1u), pr));
        }
        const auto lhs = upper * upper_result.data->eigenvectors;
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                const VX rhs = upper_result.data->eigenvalues[col] * upper_result.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  lhs[row][col].lower_raw() <= rhs.upper_raw() &&
                                                      lhs[row][col].upper_raw() >= rhs.lower_raw());
            }
        }
    }

    // Lower triangular case with the same pairwise distinct spectrum.
    Matrix<VX> lower(4u, 4u, VX(0u, pr));
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            lower[row][col] = upper[col][row];
        }
    }
    const auto lower_result = validated(lower);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), lower_result.status == EigenDecompositionStatus::SUCCESS);
    if (lower_result.data) {
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(lower_result.data->eigenvalues[col], static_cast<Int>(col + 1u), pr));
        }
    }

    // Wide diagonal intervals prevent a consistent eigenvalue ordering.
    Matrix<VX> overlapping(3u, 3u, VX(0u, pr));
    overlapping[0u][0u] = VX(0, 2, pr);
    overlapping[1u][1u] = VX(1, 3, pr);
    overlapping[2u][2u] = VX(4, 5, pr);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(overlapping).status == EigenDecompositionStatus::INCONCLUSIVE);

    // An interval family with strictly separated diagonal values.
    overlapping[0u][0u] = VX(0, 1, pr);
    overlapping[1u][1u] = VX(2, 3, pr);
    const auto separated = validated(overlapping);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), separated.status == EigenDecompositionStatus::SUCCESS);

    // Dimension zero has no individual eigenpairs and is deliberately
    // excluded from this diagonalization API.
    Matrix<VX> empty(0u, 0u, VX(0u, pr));
    const auto empty_result = validated(empty);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), empty_result.status == EigenDecompositionStatus::UNSUPPORTED_DIMENSION);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !empty_result.data.has_value());

    // This reducible symmetric 3x3 matrix has simple real eigenvalues
    // {-1, 0, 1}. Its original Gershgorin disks overlap, but the verified
    // similarity path introduced later must certify the eigenbasis.
    Matrix<VX> decoupled(3u, 3u, VX(0u, pr));
    decoupled[0u][1u] = VX(1u, pr);
    decoupled[1u][0u] = VX(1u, pr);

    const auto decoupled_result = validated(decoupled);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      decoupled_result.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      decoupled_result.data.has_value());
    if (decoupled_result.data) {
        const auto& result = *decoupled_result.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(result.eigenvalues[0u], -1, pr));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(result.eigenvalues[1u], 0, pr));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(result.eigenvalues[2u], 1, pr));
        const auto lhs = decoupled * result.eigenvectors;
        for (SizeType row = 0u; row != 3u; ++row) {
            for (SizeType col = 0u; col != 3u; ++col) {
                const VX rhs = result.eigenvalues[col] * result.eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  lhs[row][col].lower_raw() <= rhs.upper_raw() &&
                                                      lhs[row][col].upper_raw() >= rhs.lower_raw());
            }
        }
    }

    // Changing only the isolated third diagonal entry to one gives
    // spectrum {-1, 1, 1}. Although the eigenvalue 1 is repeated,
    // the two invariant blocks contribute independent eigenvectors.
    // The block-decomposition algorithm must certify a full real basis.
    decoupled[2u][2u] = VX(1u, pr);
    const auto repeated_spectrum = validated(decoupled);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated_spectrum.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated_spectrum.data.has_value());
    if (repeated_spectrum.data) {
        const auto& result = *repeated_spectrum.data;
        const Int expected[3] = {-1, 1, 1};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(result.eigenvalues[col], expected[col], pr));
        }
        const auto lhs = decoupled * result.eigenvectors;
        for (SizeType row = 0u; row != 3u; ++row) {
            for (SizeType col = 0u; col != 3u; ++col) {
                const VX rhs = result.eigenvalues[col] * result.eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  lhs[row][col].lower_raw() <= rhs.upper_raw() &&
                                                      lhs[row][col].upper_raw() >= rhs.lower_raw());
            }
        }
    }

    // A truly defective repeated eigenvalue remains inconclusive even
    // when an independent one-dimensional block is also present.
    Matrix<VX> defective(3u, 3u, VX(0u, pr));
    defective[0u][1u] = VX(1u, pr);
    defective[2u][2u] = VX(1u, pr);
    const auto defective_spectrum = validated(defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective_spectrum.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !defective_spectrum.data.has_value());
}

Void test_validated_uncertainty() {
    using X = FloatDPBounds;
    detail::RealEigenDecomposition<ValidatedTag, DoublePrecision> solver(dp);
    Matrix<X> M(2u, 2u, X(0u, dp));

    // Irrational eigenvalues +/- sqrt(2), checked through exact squares.
    M[0u][1u] = X(1u, dp);
    M[1u][0u] = X(2u, dp);
    auto irrational = solver(M);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), irrational.status == EigenDecompositionStatus::SUCCESS);
    if (irrational.data) {
        for (SizeType j = 0u; j != 2u; ++j) {
            const X square = sqr(irrational.data->eigenvalues[j]);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), encloses(square, 2, dp));
        }
    }

    // A nontrivial interval matrix family: every member has two real
    // separated eigenvalues with a certified eigenvector basis.
    M[0u][0u] = X(2, 3, dp);
    M[0u][1u] = X(1u, dp);
    M[1u][0u] = X(1u, dp);
    M[1u][1u] = X(2u, dp);
    const auto family = solver(M);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), family.status == EigenDecompositionStatus::SUCCESS);

    // A rotation has nonreal eigenvalues; a Jordan block has a double
    // eigenvalue. Neither may claim a real simple eigendecomposition.
    M[0u][0u] = X(0u, dp);
    M[0u][1u] = X(-1, dp);
    M[1u][0u] = X(1u, dp);
    M[1u][1u] = X(0u, dp);
    const auto rotation = solver(M);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), rotation.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !rotation.data.has_value());

    M[0u][0u] = X(1u, dp);
    M[0u][1u] = X(1u, dp);
    M[1u][0u] = X(0u, dp);
    M[1u][1u] = X(1u, dp);
    const auto jordan = solver(M);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), jordan.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !jordan.data.has_value());
}

/** @brief Exercise repeated real eigenvalues without confusing degeneracy and defect. */
template<class PR>
Void test_repeated_real_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX approx_zero(0u, precision);
    const VX validated_zero(0u, precision);
    const VX validated_one(1u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // A repeated 2x2 diagonal eigenvalue is not a defective matrix.
    Matrix<AX> diagonal_approx(2u, 2u, approx_zero);
    diagonal_approx[0u][0u] = AX(4u, precision);
    diagonal_approx[1u][1u] = AX(4u, precision);
    const auto two_approx = approximate(diagonal_approx);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      two_approx.status == EigenDecompositionStatus::SUCCESS);
    if (two_approx.data) {
        for (SizeType col = 0u; col != 2u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              two_approx.data->eigenvalues[col].raw() == AX(4u, precision).raw());
        }
    }

    Matrix<VX> diagonal_two(2u, 2u, validated_zero);
    diagonal_two[0u][0u] = VX(4u, precision);
    diagonal_two[1u][1u] = VX(4u, precision);
    const auto two_validated = validated(diagonal_two);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      two_validated.status == EigenDecompositionStatus::SUCCESS);
    if (two_validated.data) {
        for (SizeType col = 0u; col != 2u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(two_validated.data->eigenvalues[col], 4, precision));
        }
    }

    // Pointwise-equal repeated entries are sortable even in ValidatedTag.
    // Another entry can remain a genuine interval if order is unambiguous.
    Matrix<VX> diagonal_four(4u, 4u, validated_zero);
    diagonal_four[0u][0u] = VX(2, 3, precision);
    diagonal_four[1u][1u] = VX(-1, precision);
    diagonal_four[2u][2u] = VX(5u, precision);
    diagonal_four[3u][3u] = VX(-1, precision);
    const auto four = validated(diagonal_four);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      four.status == EigenDecompositionStatus::SUCCESS);
    if (four.data) {
        const auto& data = *four.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(data.eigenvalues[0u], -1, precision) &&
                                              encloses(data.eigenvalues[1u], -1, precision) &&
                                              encloses(data.eigenvalues[2u], 2, precision) &&
                                              encloses(data.eigenvalues[2u], 3, precision) &&
                                              encloses(data.eigenvalues[3u], 5, precision));
        const Matrix<VX> product = diagonal_four * data.eigenvectors;
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                const VX rhs = data.eigenvalues[col] * data.eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  product[row][col].lower_raw() <= rhs.upper_raw() &&
                                                      product[row][col].upper_raw() >= rhs.lower_raw());
            }
        }
        // The column permutation gives an exact coordinate basis.
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.eigenvectors[1u][0u].lower_raw() == validated_one.lower_raw());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.eigenvectors[3u][1u].lower_raw() == validated_one.lower_raw());
    }

    // Identical interval descriptions are not the same real parameter:
    // independent entries may reverse eigenvalue order across the family.
    Matrix<VX> ambiguous(3u, 3u, validated_zero);
    ambiguous[0u][0u] = VX(2, 3, precision);
    ambiguous[1u][1u] = VX(2, 3, precision);
    ambiguous[2u][2u] = VX(5u, precision);
    const auto unorderable = validated(ambiguous);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unorderable.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !unorderable.data.has_value());

    // Jacobi's orthogonal eigenvectors remain independent even when
    // the fully connected symmetric matrix 4*I - ones(3,3) has repeated
    // eigenvalues {1,4,4}. This case must NOT be block-decomposable:
    // it preserves independent coverage of the Jacobi path.
    Matrix<AX> symmetric(3u, 3u, approx_zero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            symmetric[row][col] = row == col
                                    ? AX(3u, precision)
                                    : AX(-1, precision);
        }
    }
    const auto repeated = approximate(symmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated.status == EigenDecompositionStatus::SUCCESS);
    if (repeated.data) {
        const double expected[3] = {1.0, 4.0, 4.0};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(repeated.data->eigenvalues[col].get_d() - expected[col]) < 1e-10);
            for (SizeType row = 0u; row != 3u; ++row) {
                AX action(approx_zero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    action += symmetric[row][k] * repeated.data->eigenvectors[k][col];
                }
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs((action - repeated.data->eigenvalues[col] *
                                                                         repeated.data->eigenvectors[row][col])
                                                               .get_d()) < 1e-10);
            }
        }
    }
}

/** @brief Diagonalize connected directed-acyclic patterns after permutation. */
template<class PR>
Void test_permuted_triangular_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);

    // In coordinate order {2,0,3,1}, the 4x4 matrix is upper
    // triangular with eigenvalues {1,3,5,7}. In its stored order
    // it is neither upper nor lower triangular. The undirected graph
    // is connected: this must not be mistaken for block diagonal.
    const SizeType order[4] = {2u, 0u, 3u, 1u};
    Matrix<AX> a(4u, 4u, azero);
    Matrix<VX> v(4u, 4u, vzero);
    for (SizeType i = 0u; i != 4u; ++i) {
        const unsigned diagonal = 2u * static_cast<unsigned>(i) + 1u;
        a[order[i]][order[i]] = AX(diagonal, precision);
        v[order[i]][order[i]] = VX(diagonal, precision);
        if (i + 1u != 4u) {
            a[order[i]][order[i + 1u]] = AX(1u, precision);
            v[order[i]][order[i + 1u]] = VX(1u, precision);
        }
    }

    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);
    const auto point = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point.status == EigenDecompositionStatus::SUCCESS);
    const auto certified = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified.status == EigenDecompositionStatus::SUCCESS);
    if (point.data && certified.data) {
        const Int expected[4] = {1, 3, 5, 7};
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              point.data->eigenvalues[col].raw() ==
                                                  AX(expected[col], precision).raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(certified.data->eigenvalues[col], expected[col], precision));
        }
        const auto lhs = v * certified.data->eigenvectors;
        const auto rhs = certified.data->eigenvectors *
                         certified.data->diagonal_matrix();
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  lhs[row][col].lower_raw() <= rhs[row][col].upper_raw() &&
                                                      lhs[row][col].upper_raw() >= rhs[row][col].lower_raw());
            }
        }
    }

    // An off-diagonal interval containing zero does not constitute an
    // exact structural zero. Nevertheless the directed pattern remains
    // acyclic, and all real members have the same sorted eigenvalues.
    v[order[1u]][order[2u]] = VX(0, 1, precision);
    const auto uncertain = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      uncertain.status == EigenDecompositionStatus::SUCCESS);
    if (uncertain.data) {
        const auto lhs = v * uncertain.data->eigenvectors;
        const auto rhs = uncertain.data->eigenvectors *
                         uncertain.data->diagonal_matrix();
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  lhs[row][col].lower_raw() <= rhs[row][col].upper_raw() &&
                                                      lhs[row][col].upper_raw() >= rhs[row][col].lower_raw());
            }
        }
    }
}

/** @brief Blockwise diagonalization with noncontiguous invariant components. */
template<class PR>
Void test_block_diagonal_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // The two coupled 2x2 blocks occupy indices {0,2} and {1,3},
    // not contiguous intervals. Their spectra {2,4} and {4,6}
    // overlap at 4, but the block eigenvector bases are independent.
    Matrix<AX> a(4u, 4u, azero);
    Matrix<VX> v(4u, 4u, vzero);
    for (SizeType row = 0u; row != 4u; ++row) {
        const unsigned diagonal = (row % 2u == 0u) ? 3u : 5u;
        a[row][row] = AX(diagonal, precision);
        v[row][row] = VX(diagonal, precision);
    }
    a[0u][2u] = AX(1u, precision);
    a[2u][0u] = AX(1u, precision);
    a[1u][3u] = AX(1u, precision);
    a[3u][1u] = AX(1u, precision);
    v[0u][2u] = VX(1u, precision);
    v[2u][0u] = VX(1u, precision);
    v[1u][3u] = VX(1u, precision);
    v[3u][1u] = VX(1u, precision);

    const std::vector<std::vector<SizeType>> components{
        {0u, 2u},
        {1u, 3u}
    };
    detail::RealEigenSeedCache<PR> point_seeds;
    detail::RealEigenSeedCache<PR> interval_seeds;
    const auto point = approximate(a, nullptr, &point_seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point.status == EigenDecompositionStatus::SUCCESS);
    const auto certified = validated(v, nullptr, &interval_seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point_seeds.independent_components == components);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      interval_seeds.independent_components == components);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified.status == EigenDecompositionStatus::SUCCESS);
    if (point.data && certified.data) {
        // The same diagonal-matrix API must retain the blockwise
        // eigenpair ordering, including the repeated eigenvalue.
        const auto D = certified.data->diagonal_matrix();
        const Matrix<VX> left = v * certified.data->eigenvectors;
        const Matrix<VX> right = certified.data->eigenvectors * D;
        const auto inverse_basis = certified.data->inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          inverse_basis.has_value());
        if (inverse_basis) {
            const Matrix<VX> reconstructed = right * *inverse_basis;
            for (SizeType row = 0u; row != 4u; ++row) {
                for (SizeType col = 0u; col != 4u; ++col) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      reconstructed[row][col].lower_raw() <= v[row][col].lower_raw() && reconstructed[row][col].upper_raw() >= v[row][col].upper_raw());
                }
            }
        }
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  left[row][col].lower_raw() <= right[row][col].upper_raw() &&
                                                      left[row][col].upper_raw() >= right[row][col].lower_raw());
            }
        }
        const Int expected[4] = {2, 4, 4, 6};
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              point.data->eigenvalues[col].raw() ==
                                                  AX(expected[col], precision).raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(certified.data->eigenvalues[col], expected[col], precision));
            for (SizeType row = 0u; row != 4u; ++row) {
                AX action(azero);
                VX rigorous_action(vzero);
                for (SizeType k = 0u; k != 4u; ++k) {
                    action += a[row][k] * point.data->eigenvectors[k][col];
                    rigorous_action += v[row][k] *
                                       certified.data->eigenvectors[k][col];
                }
                const AX residual = action -
                                    point.data->eigenvalues[col] * point.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-11);
                const VX rigorous_rhs = certified.data->eigenvalues[col] *
                                        certified.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  rigorous_action.lower_raw() <= rigorous_rhs.upper_raw() &&
                                                      rigorous_action.upper_raw() >= rigorous_rhs.lower_raw());
            }
        }
    }

    // The second block has spectrum safely above the first, even if its
    // first diagonal coefficient varies independently in a small interval.
    v[1u][1u] = VX(6u, precision) +
                VX(0, 1, precision) / VX(64u, precision);
    v[3u][3u] = VX(6u, precision);
    const auto family = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      family.status == EigenDecompositionStatus::SUCCESS);
    if (family.data) {
        const Int expected[4] = {2, 4, 5, 7};
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(family.data->eigenvalues[col], expected[col], precision));
        }
    }

    // Repeated interval descriptions in distinct blocks do not imply
    // equal real eigenvalues for every possible input matrix.
    v[1u][1u] = VX(5u, precision) +
                VX(0, 1, precision) / VX(64u, precision);
    v[3u][3u] = VX(5u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(v).status == EigenDecompositionStatus::INCONCLUSIVE);

    // A defective Jordan block is not made diagonalizable by adding
    // another independent diagonalizable block.
    v[0u][0u] = VX(1u, precision);
    v[2u][2u] = VX(1u, precision);
    v[2u][0u] = vzero;
    a[0u][0u] = AX(1u, precision);
    a[2u][2u] = AX(1u, precision);
    a[2u][0u] = azero;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(a).status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(v).status == EigenDecompositionStatus::INCONCLUSIVE);
}

/** @brief Repeated triangular eigenvalues that still admit an invertible basis. */
template<class PR>
Void test_repeated_triangular_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // Non-diagonal upper triangular A, with eigenvalues {1,1,2}.
    // The repeated eigenvalue 1 has two independent eigenvectors:
    // e0 and (0,-1,1); the dependent row equation cancels exactly.
    const Int entries[3][3] = {
        {1, 1, 1},
        {0, 2, 1},
        {0, 0, 1}
    };
    Matrix<AX> upper_approx(3u, 3u, azero);
    Matrix<VX> upper_validated(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            upper_approx[row][col] = AX(entries[row][col], precision);
            upper_validated[row][col] = VX(entries[row][col], precision);
        }
    }
    const auto aresult = approximate(upper_approx);
    const auto vresult = validated(upper_validated);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      aresult.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      vresult.status == EigenDecompositionStatus::SUCCESS);
    if (aresult.data && vresult.data) {
        const Int expected[3] = {1, 1, 2};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              aresult.data->eigenvalues[col].raw() ==
                                                  AX(expected[col], precision).raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(vresult.data->eigenvalues[col], expected[col], precision));
            for (SizeType row = 0u; row != 3u; ++row) {
                AX lhs(azero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    lhs += upper_approx[row][k] * aresult.data->eigenvectors[k][col];
                }
                const AX residual = lhs -
                                    aresult.data->eigenvalues[col] * aresult.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  abs(residual).get_d() < 1e-12);
                VX rigorous_lhs(vzero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    rigorous_lhs += upper_validated[row][k] *
                                    vresult.data->eigenvectors[k][col];
                }
                const VX rigorous_rhs = vresult.data->eigenvalues[col] *
                                        vresult.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  rigorous_lhs.lower_raw() <= rigorous_rhs.upper_raw() &&
                                                      rigorous_lhs.upper_raw() >= rigorous_rhs.lower_raw());
            }
        }
        // The repeated eigenspace is two-dimensional. Both canonical
        // pivot entries are exact ones in the corresponding columns.
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          vresult.data->eigenvectors[0u][0u].lower_raw() ==
                                              VX(1u, precision).lower_raw());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          vresult.data->eigenvectors[2u][1u].lower_raw() ==
                                              VX(1u, precision).lower_raw());
    }

    // Transposition exercises the distinct lower-triangular recurrence.
    Matrix<AX> lower_approx(3u, 3u, azero);
    Matrix<VX> lower_validated(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            lower_approx[row][col] = upper_approx[col][row];
            lower_validated[row][col] = upper_validated[col][row];
        }
    }
    const auto lower_result = validated(lower_validated);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      lower_result.status == EigenDecompositionStatus::SUCCESS);

    const auto lower_point = approximate(lower_approx);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      lower_point.status == EigenDecompositionStatus::SUCCESS &&
                                          lower_point.data.has_value());
    if (lower_point.data) {
        const auto residual = lower_approx * lower_point.data->eigenvectors -
                              lower_point.data->eigenvectors * lower_point.data->diagonal_matrix();
        const Int expected[3] = {1, 1, 2};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              lower_point.data->eigenvalues[col].raw() ==
                                                  AX(expected[col], precision).raw());
            for (SizeType row = 0u; row != 3u; ++row) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  abs(residual[row][col]).get_d() < 1e-12);
            }
        }
    }
    // Changing the last coefficient prevents cancellation at the repeated eigenvalue.
    lower_approx[2u][0u] = AX(2u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(lower_approx).status == EigenDecompositionStatus::INCONCLUSIVE);

    // Different independent interval diagonal entries that happen to use
    // the same bounds do not represent a guaranteed repeated eigenvalue.
    upper_validated[0u][0u] = VX(1, 2, precision);
    upper_validated[2u][2u] = VX(1, 2, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(upper_validated).status == EigenDecompositionStatus::INCONCLUSIVE);

    // A Jordan block is still defective: the repeated-eigenvalue row has
    // a nonzero compatibility obstruction.
    Matrix<VX> jordan(3u, 3u, vzero);
    jordan[0u][0u] = VX(1u, precision);
    jordan[1u][1u] = VX(1u, precision);
    jordan[2u][2u] = VX(2u, precision);
    jordan[0u][1u] = VX(1u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(jordan).status == EigenDecompositionStatus::INCONCLUSIVE);
}

//! \brief Exercise ordering and failure contracts of structural solvers.
template<class PR>
Void test_structural_ordering_and_failures(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // Descending coordinate order exercises insertion before an existing
    // eigenvalue. A 3x3 diagonal result is classified as TRIANGULAR, while
    // the same n=2 branch is already covered as ANALYTIC elsewhere.
    Matrix<AX> diagonal_a(3u, 3u, azero);
    Matrix<VX> diagonal_v(3u, 3u, vzero);
    const Int descending[3] = {3, 1, 2};
    for (SizeType i = 0u; i != 3u; ++i) {
        diagonal_a[i][i] = AX(descending[i], precision);
        diagonal_v[i][i] = VX(descending[i], precision);
    }
    const auto diagonal_point = approximate(diagonal_a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      diagonal_point.status == EigenDecompositionStatus::SUCCESS);
    const auto diagonal_certified = validated(diagonal_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      diagonal_certified.status == EigenDecompositionStatus::SUCCESS);

    // Two independent 2x2 components are discovered in high-spectrum-first
    // order. Global insertion must move the later low-spectrum eigenpairs.
    Matrix<AX> blocks_a(4u, 4u, azero);
    Matrix<VX> blocks_v(4u, 4u, vzero);
    const Int blocks[4][4] = {
        {6, 1, 0, 0},
        {1, 6, 0, 0},
        {0, 0, 2, 1},
        {0, 0, 1, 2}
    };
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            blocks_a[row][col] = AX(blocks[row][col], precision);
            blocks_v[row][col] = VX(blocks[row][col], precision);
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(blocks_a).status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(blocks_v).status == EigenDecompositionStatus::SUCCESS);

    // A cyclic high-spectrum 2x2 block coupled to a lower scalar remains
    // diagonalizable. Its block-triangular eigenpair ordering must insert
    // the scalar before both already produced block roots.
    const Int ordered[3][3] = {
        {6, 1, 1},
        {1, 6, 0},
        {0, 0, 1}
    };
    Matrix<AX> ordered_a(3u, 3u, azero);
    Matrix<VX> ordered_v(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            ordered_a[row][col] = AX(ordered[row][col], precision);
            ordered_v[row][col] = VX(ordered[row][col], precision);
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(ordered_a).status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(ordered_v).status == EigenDecompositionStatus::SUCCESS);

    // An independently varying scalar that overlaps the first block's root
    // has no family-wide fixed ordering and must be rejected.
    ordered_v[2u][2u] = VX(4, 6, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(ordered_v).status == EigenDecompositionStatus::INCONCLUSIVE);

    // A strongly connected defective 2x2 diagonal block cannot be rescued
    // by coupling it one-way to an independent scalar block.
    const Int defective[3][3] = {
        { 1, 1, 1},
        {-1, 3, 0},
        { 0, 0, 5}
    };
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            ordered_a[row][col] = AX(defective[row][col], precision);
            ordered_v[row][col] = VX(defective[row][col], precision);
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(ordered_a).status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(ordered_v).status == EigenDecompositionStatus::INCONCLUSIVE);

    // Connected upper and lower Jordan chains reach the triangular
    // compatibility checks directly; the repeated row obstruction is real.
    const Int jordan[3][3] = {
        {1, 1, 0},
        {0, 1, 1},
        {0, 0, 2}
    };
    Matrix<AX> upper_a(3u, 3u, azero);
    Matrix<VX> upper_v(3u, 3u, vzero);
    Matrix<AX> lower_a(3u, 3u, azero);
    Matrix<VX> lower_v(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            upper_a[row][col] = AX(jordan[row][col], precision);
            upper_v[row][col] = VX(jordan[row][col], precision);
            lower_a[row][col] = AX(jordan[col][row], precision);
            lower_v[row][col] = VX(jordan[col][row], precision);
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(upper_a).status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          approximate(lower_a).status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(upper_v).status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          validated(lower_v).status == EigenDecompositionStatus::INCONCLUSIVE);
}

/** @brief Test dense nonsymmetric approximate simple real eigendecompositions. */
template<class PR>
Void test_nonsymmetric_approximate(PR precision) {
    using X = FloatApproximation<PR>;
    const X zero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> solver(precision);

    // Both QR matrices have directed off-diagonal cycles and known
    // simple integer spectra. The former acyclic 4x4 is tested separately.
    const Int three_coefficients[3][3] = {
        { 0,  1, 0},
        {-2,  3, 1},
        { 3, -3, 6}
    };
    Matrix<X> three(3u, 3u, zero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            three[row][col] = X(three_coefficients[row][col], precision);
        }
    }

    // A=S*(H*diag(1,3,5,7)*H^T/4)*S^{-1}, with H the integer
    // order-four Hadamard matrix and S=I+E_01 unimodular.
    // Its off-diagonal graph has cycles, forcing genuine nonsymmetric QR.
    const Int four_coefficients[4][4] = {
        { 3,  0, -2, -2},
        {-1,  5,  0, -2},
        {-2,  2,  4, -1},
        { 0, -2, -1,  4}
    };
    Matrix<X> four(4u, 4u, zero);
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            four[row][col] = X(four_coefficients[row][col], precision);
        }
    }

    // Preserve the original 4x4 fixture as a permutation-triangular test.
    const Int acyclic_coefficients[4][4] = {
        { 1,  2, 0, 0},
        { 0,  3, 0, 0},
        {-8, 10, 5, 0},
        {-6,  2, 0, 7}
    };
    Matrix<X> acyclic(4u, 4u, zero);
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            acyclic[row][col] = X(acyclic_coefficients[row][col], precision);
        }
    }

    const auto verify = [&](const Matrix<X>& A,
                            const std::vector<Int>& expected) {
        const auto answer = solver(A);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          answer.status == EigenDecompositionStatus::SUCCESS);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          answer.data.has_value());
        if (answer.data) {
            const auto& data = *answer.data;
            for (SizeType col = 0u; col != expected.size(); ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(data.eigenvalues[col].get_d() -
                                                           static_cast<double>(expected[col])) < 1e-8);
                for (SizeType row = 0u; row != A.row_size(); ++row) {
                    X action(zero);
                    for (SizeType k = 0u; k != A.row_size(); ++k) {
                        action += A[row][k] * data.eigenvectors[k][col];
                    }
                    const X residual = action -
                                       data.eigenvalues[col] * data.eigenvectors[row][col];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      std::abs(residual.get_d()) < 1e-8);
                }
            }
        }
    };
    verify(three, {1, 3, 5});
    verify(four, {1, 3, 5, 7});
    verify(acyclic, {1, 3, 5, 7});

    // The eigenvalues +-i and 2 are not a complete real spectrum.
    Matrix<X> complex(3u, 3u, zero);
    complex[0u][1u] = X(-1, precision);
    complex[1u][0u] = X(1u, precision);
    complex[2u][2u] = X(2u, precision);
    const auto complex_answer = solver(complex);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      complex_answer.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !complex_answer.data.has_value());

    // A repeated eigenvalue does not by itself make a symmetric matrix
    // defective. This matrix is orthogonally diagonalizable with 0,2,2.
    Matrix<X> repeated(3u, 3u, zero);
    repeated[0u][0u] = X(1u, precision);
    repeated[0u][1u] = X(1u, precision);
    repeated[1u][0u] = X(1u, precision);
    repeated[1u][1u] = X(1u, precision);
    repeated[2u][2u] = X(2u, precision);
    const auto repeated_answer = solver(repeated);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated_answer.status == EigenDecompositionStatus::SUCCESS);
    if (repeated_answer.data) {
        const double expected[3] = {0.0, 2.0, 2.0};
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(repeated_answer.data->eigenvalues[col].get_d() - expected[col]) < 1e-10);
        }
    }

    // A genuine Jordan block has insufficient eigenvectors despite real
    // eigenvalues. It must remain INCONCLUSIVE.
    Matrix<X> defective(3u, 3u, zero);
    defective[0u][0u] = X(2u, precision);
    defective[0u][1u] = X(1u, precision);
    defective[1u][1u] = X(2u, precision);
    defective[2u][2u] = X(3u, precision);
    const auto defective_answer = solver(defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective_answer.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !defective_answer.data.has_value());

    // A dense, cyclic but diagonalizable matrix with spectrum {1,1,2}
    // reaches the Schur path; the real API rejects the unresolved cluster.
    const Int repeated_dense_entries[3][3] = {
        {2, 1, -1},
        {1, 2, -1},
        {1, 1,  0}
    };
    Matrix<X> repeated_dense(3u, 3u, zero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            repeated_dense[row][col] = X(repeated_dense_entries[row][col], precision);
        }
    }
    const auto unresolved_cluster = solver(repeated_dense);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unresolved_cluster.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !unresolved_cluster.data.has_value());
}

//! \brief The public approximate facade recovers real semisimple repetitions.
//! \brief A defective Jordan block fails the numerical-nullity certificate.
template<class PR>
Void test_nearly_defective_inconclusive(PR precision) {
    using X = FloatApproximation<PR>;
    const X zero(0u, precision), one(1u, precision);
    auto& ctx = AlgebraTesting::context();
    // The Jordan block has a repeated eigenvalue but geometric multiplicity one.
    Matrix<X> jordan(2u, 2u, zero);
    jordan[0u][0u] = one;
    jordan[0u][1u] = one;
    jordan[1u][1u] = one;
    const auto result = detail::eigen_decomposition_impl<ApproximateTag, PR>(
        jordan, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      result.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !result.data);
}

//! \brief Hand-crafted Schur data violating a structural precondition is
//! rejected with INCONCLUSIVE by the approximate complex solver.
template<class PR>
Void test_malformed_schur_data_rejections(PR precision) {
    using X = FloatApproximation<PR>;
    using Status = detail::ComplexEigenDecompositionStatus;
    const X zero(0u, precision), one(1u, precision);
    auto& ctx = AlgebraTesting::context();
    const detail::ComplexEigenDecomposition<ApproximateTag, PR> solver(precision);

    Matrix<X> a(2u, 2u, zero);
    a[0u][0u] = one;
    a[1u][1u] = one;

    Matrix<X> identity(2u, 2u, zero);
    identity[0u][0u] = one;
    identity[1u][1u] = one;

    const auto expect_inconclusive = [&](const auto& result) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::INCONCLUSIVE && !result.data);
    };

    // Empty input is unsupported regardless of the supplied factors.
    {
        SchurDecompositionData<ApproximateTag, PR> empty{Matrix<X>(0u, 0u, zero), Matrix<X>(0u, 0u, zero), {}};
        const auto result = solver(Matrix<X>(0u, 0u, zero), empty);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::UNSUPPORTED_DIMENSION && !result.data);
    }
    // Orthogonal factor of the wrong size.
    expect_inconclusive(solver(a, SchurDecompositionData<ApproximateTag, PR>{
                                      Matrix<X>(3u, 3u, zero), identity, {1u, 1u}
    }));
    // A diagonal block wider than two.
    expect_inconclusive(solver(a, SchurDecompositionData<ApproximateTag, PR>{
                                      identity, identity, {3u}}));
    // Block sizes that do not sum to the matrix order.
    expect_inconclusive(solver(a, SchurDecompositionData<ApproximateTag, PR>{
                                      identity, identity, {1u}}));
    // A non-finite spectral root on a 1x1 block.
    {
        const X huge = X(1e308, precision) * X(1e308, precision);
        Matrix<X> tri(2u, 2u, zero);
        tri[0u][0u] = huge;
        expect_inconclusive(solver(a, SchurDecompositionData<ApproximateTag, PR>{
                                          identity, tri, {1u, 1u}
        }));
    }
    // Repeated huge roots trigger the fallback; the consistency residual
    // against the small input overflows and must be rejected.
    {
        const X huge(1e308, precision);
        Matrix<X> tri(2u, 2u, zero);
        tri[0u][0u] = huge;
        tri[1u][1u] = huge;
        expect_inconclusive(solver(a, SchurDecompositionData<ApproximateTag, PR>{
                                          identity, tri, {1u, 1u}
        }));
    }
    // The validated solver never accepts externally supplied Schur data.
    {
        using BX = FloatBounds<PR>;
        Matrix<BX> videntity(2u, 2u, BX(0u, precision));
        videntity[0u][0u] = BX(1u, precision);
        videntity[1u][1u] = BX(1u, precision);
        Matrix<BX> va(2u, 2u, BX(0u, precision));
        const detail::ComplexEigenDecomposition<ValidatedTag, PR> vsolver(precision);
        const auto result = vsolver(va, SchurDecompositionData<ValidatedTag, PR>{
                                            videntity, videntity, {1u, 1u}
        });
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::INCONCLUSIVE && !result.data);
    }
}

template<class PR>
Void test_approximate_squarefree_real_basis(PR precision) {
    using X = FloatApproximation<PR>;
    const X zero(0u, precision), one(1u, precision);
    const EigenDecomposition<ApproximateTag, PR> solver(precision);
    const auto check = [&](const Matrix<X>& input, const std::vector<double>& expected) {
        const auto result = solver(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS &&
                                              result.real_data() != nullptr && result.complex_data() == nullptr);
        if (!result.real_data()) {
            return;
        }
        const auto& data = *result.real_data();
        const SizeType n = input.row_size();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.eigenvalues.size() == n && data.eigenvectors.row_size() == n &&
                                              data.eigenvectors.column_size() == n);
        if (data.eigenvalues.size() != n || data.eigenvectors.row_size() != n ||
            data.eigenvectors.column_size() != n) {
            return;
        }
        const auto inv = data.inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        if (!inv) {
            return;
        }
        const Matrix<X> left = data.eigenvectors * (*inv);
        const Matrix<X> right = (*inv) * data.eigenvectors;
        for (SizeType j = 0u; j != n; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(data.eigenvalues[j].get_d() - expected[j]) < 1e-8);
            for (SizeType i = 0u; i != n; ++i) {
                X action(zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += input[i][k] * data.eigenvectors[k][j];
                }
                const X residual = action - data.eigenvalues[j] * data.eigenvectors[i][j];
                const X identity = i == j ? one : zero;
                const X left_error = left[i][j] - identity;
                const X right_error = right[i][j] - identity;
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-8 &&
                                                      std::abs(left_error.get_d()) < 1e-8 &&
                                                      std::abs(right_error.get_d()) < 1e-8);
            }
        }
    };
    const Int repeated_entries[3][3] = {
        {2, 1, -1},
        {1, 2, -1},
        {1, 1,  0}
    };
    Matrix<X> repeated(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            repeated[i][j] = X(repeated_entries[i][j], precision);
        }
    }
    check(repeated, {1.0, 1.0, 2.0});

    const X extent(ExactDouble(std::ldexp(1.0, 1022)), precision);
    const Matrix<X> large = repeated * extent;
    const auto recovered = detail::approximate_squarefree_real_fallback(large, precision);
    auto& ctx = AlgebraTesting::context();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      recovered.status == EigenDecompositionStatus::SUCCESS && recovered.real_data());
    if (const auto* factors = recovered.real_data()) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, factors->eigenvalues.size() == 3u &&
                                                   factors->inverse_eigenvector_matrix().has_value());
        const Matrix<X> action = repeated * factors->eigenvectors;
        for (SizeType j = 0u; j != 3u; ++j) {
            const X eigenvalue = factors->eigenvalues[j] / extent;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(eigenvalue.get_d() - (j == 2u ? 2.0 : 1.0)) < 1e-8);
            for (SizeType i = 0u; i != 3u; ++i) {
                const X residual = action[i][j] - eigenvalue * factors->eigenvectors[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(residual.get_d()) < 1e-8);
            }
        }
    }

    // A complex seed consumer must not pay for certified real recovery.
    // Public approximate diagonalization above must still succeed.
    const auto seed_only = detail::eigen_decomposition_impl<ApproximateTag, PR>(
        repeated, precision, false);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      seed_only.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !seed_only.data);
    // The policy must preserve successful complex numerical candidates.
    Matrix<X> mixed_input(3u, 3u, zero);
    mixed_input[0u][1u] = -one;
    mixed_input[1u][0u] = one;
    mixed_input[2u][2u] = X(2u, precision);
    const auto mixed_full = solver(mixed_input);
    const auto mixed_seed = detail::eigen_decomposition_impl<ApproximateTag, PR>(
        mixed_input, precision, false);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      mixed_full.status == EigenDecompositionStatus::SUCCESS &&
                                          mixed_seed.status == EigenDecompositionStatus::SUCCESS &&
                                          mixed_full.complex_data() && mixed_seed.complex_data());
    if (mixed_full.complex_data() && mixed_seed.complex_data()) {
        const auto& full = *mixed_full.complex_data();
        const auto& seed = *mixed_seed.complex_data();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          full.eigenvalues.size() == 3u && seed.eigenvalues.size() == 3u);
        if (full.eigenvalues.size() == 3u && seed.eigenvalues.size() == 3u) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  full.eigenvalues[j].real_part().raw() == seed.eigenvalues[j].real_part().raw() &&
                                                      full.eigenvalues[j].imaginary_part().raw() == seed.eigenvalues[j].imaginary_part().raw());
                for (SizeType i = 0u; i != 3u; ++i) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      full.eigenvectors[i][j].real_part().raw() == seed.eigenvectors[i][j].real_part().raw() &&
                                                          full.eigenvectors[i][j].imaginary_part().raw() == seed.eigenvectors[i][j].imaginary_part().raw());
                }
            }
        }
    }

    // Same characteristic polynomial, different geometric multiplicity.
    const Int irrational_entries[4][4] = {
        {-2, 7, -3, 7},
        {-2, 5, -1, 3},
        {-4, 8, -2, 8},
        { 0, 1, -1, 3}
    };
    const Int defective_entries[4][4] = {
        {-3,  9, -3, 8},
        {-2,  5, -1, 3},
        {-5, 10, -2, 9},
        {-1,  3, -1, 4}
    };
    Matrix<X> irrational(4u, 4u, zero), defective(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            irrational[i][j] = X(irrational_entries[i][j], precision);
            defective[i][j] = X(defective_entries[i][j], precision);
        }
    }
    // Exercise the new fallback directly, independently of whether
    // the numerical Schur seeds happen to split the repeated root.
    const auto irrational_result = detail::approximate_squarefree_real_fallback(
        irrational, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      irrational_result.status == EigenDecompositionStatus::SUCCESS &&
                                          irrational_result.real_data() != nullptr);
    if (const auto* factors = irrational_result.real_data()) {
        const double expected[4] = {-std::sqrt(2.0), std::sqrt(2.0), 2.0, 2.0};
        const auto inv = factors->inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        for (SizeType j = 0u; j != 4u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(factors->eigenvalues[j].get_d() - expected[j]) < 1e-8);
            for (SizeType i = 0u; i != 4u; ++i) {
                X residual(zero);
                for (SizeType k = 0u; k != 4u; ++k) {
                    residual += irrational[i][k] * factors->eigenvectors[k][j];
                }
                residual -= factors->eigenvalues[j] * factors->eigenvectors[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-8);
            }
        }
    }
    const auto rejected = detail::approximate_squarefree_real_fallback(
        defective, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected.status == EigenDecompositionStatus::INCONCLUSIVE && !rejected.data);
    // Exact Jordan blocks must remain inconclusive through the facade.
    Matrix<X> jordan(3u, 3u, zero);
    jordan[0u][0u] = one;
    jordan[1u][1u] = one;
    jordan[0u][1u] = one;
    jordan[2u][2u] = X(2u, precision);
    const auto jordan_result = solver(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      jordan_result.status == EigenDecompositionStatus::INCONCLUSIVE && !jordan_result.data);
}

//! \brief Certify dense nonsymmetric matrices using actual-midpoint QR seeds.
template<class PR>
Void test_validated_nonsymmetric_qr_seeds(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    // The exact spectrum of this fully coupled nonsymmetric 3x3
    // matrix is {1,3,5}; the symmetric part is not its eigenbasis.
    const Int entries[3][3] = {
        { 0,  1, 0},
        {-2,  3, 1},
        { 3, -3, 6}
    };
    Matrix<X> A(3u, 3u, zero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            A[row][col] = X(entries[row][col], precision);
        }
    }
    const detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);
    const auto verify = [&](const Matrix<X>& matrix) {
        const auto result = solver(matrix);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.data.has_value());
        if (result.data) {
            const auto& data = *result.data;
            const Int expected[3] = {1, 3, 5};
            const auto lhs = matrix * data.eigenvectors;
            const auto rhs = data.eigenvectors * data.diagonal_matrix();
            for (SizeType col = 0u; col != 3u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(data.eigenvalues[col], expected[col], precision));
                for (SizeType row = 0u; row != 3u; ++row) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      lhs[row][col].lower_raw() <= rhs[row][col].upper_raw() &&
                                                          lhs[row][col].upper_raw() >= rhs[row][col].lower_raw());
                }
            }
        }
    };
    verify(A);

    // The exact original matrix belongs to this interval family.
    A[0u][0u] += X(0, 1, precision) / X(1048576u, precision);
    verify(A);
}

//! \brief Interleaved cyclic block with genuine one-way coupling to a scalar.
template<class PR>
Void test_block_triangular_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // Indices {0,2} form a strongly connected 2x2 block with
    // eigenvalues 1,3, and index {1} has eigenvalue 5. The entries
    // A[0,1] and A[2,1] couple the blocks, so this is neither
    // block diagonal nor permutation triangular.
    const Int entries[3][3] = {
        {2, 1, 1},
        {0, 5, 0},
        {1, 1, 2}
    };
    Matrix<AX> a(3u, 3u, azero);
    Matrix<VX> v(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            a[row][col] = AX(entries[row][col], precision);
            v[row][col] = VX(entries[row][col], precision);
        }
    }

    const auto point = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point.status == EigenDecompositionStatus::SUCCESS);

    const auto check = [&](const Matrix<VX>& input) {
        const auto certified = validated(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified.status == EigenDecompositionStatus::SUCCESS);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified.data.has_value());
        if (certified.data) {
            const Int expected[3] = {1, 3, 5};
            const Matrix<VX> left = input * certified.data->eigenvectors;
            const Matrix<VX> right = certified.data->eigenvectors *
                                     certified.data->diagonal_matrix();
            for (SizeType col = 0u; col != 3u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(certified.data->eigenvalues[col], expected[col], precision));
                if (col > 0u) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      certified.data->eigenvalues[col - 1u].upper_raw() <
                                                          certified.data->eigenvalues[col].lower_raw());
                }
                for (SizeType row = 0u; row != 3u; ++row) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      left[row][col].lower_raw() <= right[row][col].upper_raw() &&
                                                          left[row][col].upper_raw() >= right[row][col].lower_raw());
                }
            }
        }
    };
    check(v);
    if (point.data) {
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(point.data->eigenvalues[col].get_d() -
                                                       static_cast<double>(2u * col + 1u)) < 1e-10);
            for (SizeType row = 0u; row != 3u; ++row) {
                AX residual(azero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    residual += a[row][k] * point.data->eigenvectors[k][col];
                }
                residual -= point.data->eigenvalues[col] *
                            point.data->eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-10);
            }
        }
    }

    // The first block's interval uncertainty must propagate through both
    // its eigenvalue enclosures and the shifted inverse used for lifting.
    v[0u][2u] += VX(0, 1, precision) / VX(1048576u, precision);
    check(v);

    // Coupling a repeated eigenvalue to its 2x2 eigenspace produces
    // a defective eigenvalue 3; block lifting must not certify it.
    v[0u][2u] = VX(1u, precision);
    v[1u][1u] = VX(3u, precision);
    const auto defective = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !defective.data.has_value());
}

//! \brief Compatible exact repeated eigenvalues across coupled cyclic blocks.
template<class PR>
Void test_compatible_repeated_block_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // A has an irreducible 2x2 block on {0,2} with spectrum {1,3}
    // and a coupled singleton at {1} with eigenvalue 3. The coupling
    // (1,-1) lies entirely in the eigenvalue-1 subspace, so the
    // repeated eigenvalue 3 is semisimple: A is diagonalizable.
    const Int coefficients[3][3] = {
        {2,  1, 1},
        {0,  3, 0},
        {1, -1, 2}
    };
    Matrix<AX> a(3u, 3u, azero);
    Matrix<VX> v(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            a[row][col] = AX(coefficients[row][col], precision);
            v[row][col] = VX(coefficients[row][col], precision);
        }
    }

    const auto approximate_result = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate_result.status == EigenDecompositionStatus::SUCCESS);
    const auto validated_result = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated_result.status == EigenDecompositionStatus::SUCCESS);

    const Int expected[3] = {1, 3, 3};
    if (approximate_result.data) {
        const auto& data = *approximate_result.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.inverse_eigenvector_matrix().has_value());
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(data.eigenvalues[col].get_d() -
                                                       static_cast<double>(expected[col])) < 1e-10);
            for (SizeType row = 0u; row != 3u; ++row) {
                AX residual(azero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    residual += a[row][k] * data.eigenvectors[k][col];
                }
                residual -= data.eigenvalues[col] * data.eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-10);
            }
        }
    }
    if (validated_result.data) {
        const auto& data = *validated_result.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.inverse_eigenvector_matrix().has_value());
        const Matrix<VX> left = v * data.eigenvectors;
        const Matrix<VX> right = data.eigenvectors * data.diagonal_matrix();
        for (SizeType col = 0u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(data.eigenvalues[col], expected[col], precision));
            for (SizeType row = 0u; row != 3u; ++row) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  left[row][col].lower_raw() <= right[row][col].upper_raw() &&
                                                      left[row][col].upper_raw() >= right[row][col].lower_raw());
            }
        }
    }

    // A different coupling has a nonzero projection onto the
    // eigenvalue-3 subspace. The two eigenvalues at 3 then form a
    // defective Jordan chain; there is no complete eigenbasis.
    a[2u][1u] = AX(1u, precision);
    v[2u][1u] = VX(1u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(a).status == EigenDecompositionStatus::INCONCLUSIVE);
    const auto defective = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !defective.data.has_value());

    // Restore exact compatibility and then perturb one independent
    // coefficient: the interval family contains defective members
    // and must not be certified as uniformly diagonalizable.
    v[2u][1u] = VX(-1, precision);
    v[0u][1u] += VX(0, 1, precision) / VX(1048576u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(v).status == EigenDecompositionStatus::INCONCLUSIVE);
}

//! \brief Nonfinite input must be rejected even by structural fast paths.
template<class PR>
Void test_degenerate_dense_nonsymmetric(PR precision) {
    using X = FloatApproximation<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> solver(precision);
    auto& ctx = AlgebraTesting::context();

    // A directed 3-cycle defeats every structural shortcut; the QR
    // iteration does not converge, so the Schur stage is inconclusive.
    Matrix<X> cyclic(3u, 3u, zero);
    cyclic[0u][0u] = X(2u, precision);
    cyclic[0u][1u] = one;
    cyclic[1u][1u] = X(2u, precision);
    cyclic[1u][2u] = one;
    cyclic[2u][0u] = one;
    cyclic[2u][2u] = X(2u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(cyclic).status == EigenDecompositionStatus::INCONCLUSIVE);

    // Dense similarity of diag(1, 1+gap, 5): with gap below the solver
    // separation threshold the triangular back-substitution of the
    // Schur form is rejected as unresolvable.
    Matrix<X> S(3u, 3u, zero);
    S[0u][0u] = one;
    S[0u][1u] = one;
    S[0u][2u] = one;
    S[1u][0u] = one;
    S[1u][1u] = X(2u, precision);
    S[1u][2u] = X(3u, precision);
    S[2u][0u] = one;
    S[2u][1u] = X(4u, precision);
    S[2u][2u] = X(9u, precision);
    Matrix<X> D(3u, 3u, zero);
    D[0u][0u] = one;
    D[1u][1u] = one + X(1e-12, precision);
    D[2u][2u] = X(5u, precision);
    const Matrix<X> close = S * D * inverse(S);
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(close).status == EigenDecompositionStatus::INCONCLUSIVE);
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(close).status == EigenDecompositionStatus::SUCCESS);
    }

    // Nearly parallel eigenvectors from an ill-conditioned similarity:
    // the refined basis has a component larger than the unit pivot.
    Matrix<X> T(3u, 3u, zero);
    T[0u][0u] = one;
    T[0u][1u] = one;
    T[0u][2u] = one;
    T[1u][0u] = one;
    T[1u][1u] = one + X(1e-7, precision);
    T[1u][2u] = X(3u, precision);
    T[2u][0u] = one;
    T[2u][1u] = X(4u, precision);
    T[2u][2u] = X(9u, precision);
    Matrix<X> E(3u, 3u, zero);
    E[0u][0u] = X(2u, precision);
    E[1u][1u] = X(2u, precision) + X(1e-10, precision);
    E[2u][2u] = X(3u, precision);
    const Matrix<X> near_defective = T * E * inverse(T);
    const auto nd = solver(near_defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, nd.status == EigenDecompositionStatus::SUCCESS);
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // In binary64 the refined basis has a component above the unit pivot.
        bool has_large_component = false;
        if (nd.data) {
            for (SizeType row = 0u; row != 3u; ++row) {
                for (SizeType col = 0u; col != 3u; ++col) {
                    if (abs(nd.data->eigenvectors[row][col]).raw() > one.raw()) {
                        has_large_component = true;
                    }
                }
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, has_large_component);
    }

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // The roots still exist in range even when the determinant
        // overflows. Their offsets round away on this diagonal, while
        // the normalized eigenvector components remain distinct.
        Matrix<X> huge(2u, 2u, zero);
        huge[0u][0u] = X(1e300, precision);
        huge[0u][1u] = X(2u, precision);
        huge[1u][0u] = one;
        huge[1u][1u] = X(1e300, precision);
        const auto result = solver(huge);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == EigenDecompositionStatus::SUCCESS && result.data);
        if (result.data) {
            const double component = std::sqrt(0.5);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.data->eigenvalues[0u].get_d() == 1e300);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.data->eigenvalues[1u].get_d() == 1e300);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(result.data->eigenvectors[1u][0u].get_d() + component) < 1e-14);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(result.data->eigenvectors[1u][1u].get_d() - component) < 1e-14);
        }
    }
}

template<class PR>
Void test_validated_krawczyk_certified_ordering(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    auto& ctx = AlgebraTesting::context();
    detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);

    // Dense similarity of diag(1, 1+1e-5, 5) by an ill-conditioned
    // change of basis, widened into an interval family of width w.
    // The Gershgorin and similarity certificates are too conservative
    // here, so success can only come from the Krawczyk stage, whose
    // certified boxes are then sorted into disjoint columns.
    auto make_family = [&](double width) {
        Matrix<X> S(3u, 3u, zero);
        S[0u][0u] = one;
        S[0u][1u] = one;
        S[0u][2u] = one;
        S[1u][0u] = one;
        S[1u][1u] = one + X(ExactDouble(1e-9), precision);
        S[1u][2u] = X(3u, precision);
        S[2u][0u] = one;
        S[2u][1u] = X(4u, precision);
        S[2u][2u] = X(9u, precision);
        Matrix<X> D(3u, 3u, zero);
        D[0u][0u] = one;
        D[1u][1u] = one + X(ExactDouble(1e-5), precision);
        D[2u][2u] = X(5u, precision);
        Matrix<X> A = S * D * inverse(S);
        for (SizeType row = 0u; row != 3u; ++row) {
            for (SizeType col = 0u; col != 3u; ++col) {
                A[row][col] = A[row][col] +
                              X(ExactDouble(-width), ExactDouble(width), precision);
            }
        }
        return A;
    };

    const auto certified = solver(make_family(1e-13));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, certified.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, certified.data.has_value());
    if (certified.data) {
        // The sorted certified boxes are pairwise disjoint and the
        // middle one sits next to 1.
        for (SizeType col = 1u; col != 3u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              certified.data->eigenvalues[col].lower_raw() >
                                                  certified.data->eigenvalues[col - 1u].upper_raw());
        }
        const auto middle = (certified.data->eigenvalues[1u].lower_raw() +
                             certified.data->eigenvalues[1u].upper_raw()) /
                            2;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, abs(middle - 1.0) < 1e-3);
    }

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // A wider family breaks the Krawczyk certification.
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          solver(make_family(1e-11)).status == EigenDecompositionStatus::INCONCLUSIVE);
    }
}

template<class PR>
Void test_nonfinite_eigen_inputs(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Raw = typename AX::RawType;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);
    const AX ainf(Raw::inf(precision));
    const VX vinf(Raw::inf(precision));
    const AX anan(Raw::nan(precision));
    const VX vnan(Raw::nan(precision));

    Matrix<AX> scalar_a(1u, 1u, azero);
    Matrix<VX> scalar_v(1u, 1u, vzero);
    scalar_a[0u][0u] = ainf;
    scalar_v[0u][0u] = vinf;
    const auto infinite_a = approximate(scalar_a);
    const auto infinite_v = validated(scalar_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      infinite_a.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !infinite_a.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      infinite_v.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !infinite_v.data.has_value());

    scalar_a[0u][0u] = anan;
    scalar_v[0u][0u] = vnan;
    const auto nan_a = approximate(scalar_a);
    const auto nan_v = validated(scalar_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      nan_a.status == EigenDecompositionStatus::INCONCLUSIVE && !nan_a.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      nan_v.status == EigenDecompositionStatus::INCONCLUSIVE && !nan_v.data.has_value());

    // Infinity in an otherwise structurally triangular system must
    // not create an unbounded eigenvector with a SUCCESS status.
    Matrix<AX> three_a(3u, 3u, azero);
    Matrix<VX> three_v(3u, 3u, vzero);
    for (SizeType i = 0u; i != 3u; ++i) {
        three_a[i][i] = AX(static_cast<unsigned>(i + 1u), precision);
        three_v[i][i] = VX(static_cast<unsigned>(i + 1u), precision);
    }
    three_a[0u][2u] = ainf;
    three_v[0u][2u] = vinf;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(three_a).status == EigenDecompositionStatus::INCONCLUSIVE);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(three_v).status == EigenDecompositionStatus::INCONCLUSIVE);

    // The data helper has an explicitly fallible inverse operation. A
    // singular stored basis returns no value in both arithmetic paradigms.
    detail::EigenDecompositionData<ApproximateTag, PR> singular_a{
        Vector<AX>(2u, azero), Matrix<AX>(2u, 2u, azero)};
    detail::EigenDecompositionData<ValidatedTag, PR> singular_v{
        Vector<VX>(2u, vzero), Matrix<VX>(2u, 2u, vzero)};
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !singular_a.inverse_eigenvector_matrix().has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !singular_v.inverse_eigenvector_matrix().has_value());
}

//! \brief Two coupled cyclic diagonal blocks with known real spectrum.
template<class PR>
Void test_two_coupled_cyclic_blocks(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    detail::RealEigenDecomposition<ApproximateTag, PR> approximate(precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> validated(precision);

    // The strongly connected blocks {0,2} and {1,3} have spectra
    // {1,3} and {5,7}; their one-way coupling prevents a block
    // diagonal dispatch. Exact characteristic polynomial:
    // (lambda-1)(lambda-3)(lambda-5)(lambda-7).
    const Int entries[4][4] = {
        {2, 1, 1, 2},
        {0, 6, 0, 1},
        {1, 3, 2, 4},
        {0, 1, 0, 6}
    };
    Matrix<AX> a(4u, 4u, azero);
    Matrix<VX> v(4u, 4u, vzero);
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            a[row][col] = AX(entries[row][col], precision);
            v[row][col] = VX(entries[row][col], precision);
        }
    }

    const auto point = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point.status == EigenDecompositionStatus::SUCCESS);
    if (point.data) {
        const auto& data = *point.data;
        for (SizeType col = 0u; col != 4u; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(data.eigenvalues[col].get_d() -
                                                       static_cast<double>(2u * col + 1u)) < 1e-10);
            for (SizeType row = 0u; row != 4u; ++row) {
                AX residual(azero);
                for (SizeType k = 0u; k != 4u; ++k) {
                    residual += a[row][k] * data.eigenvectors[k][col];
                }
                residual -= data.eigenvalues[col] *
                            data.eigenvectors[row][col];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.get_d()) < 1e-10);
            }
        }
    }

    const auto check = [&](const Matrix<VX>& input) {
        const auto answer = validated(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          answer.status == EigenDecompositionStatus::SUCCESS);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          answer.data.has_value());
        if (answer.data) {
            const auto& data = *answer.data;
            const Matrix<VX> left = input * data.eigenvectors;
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(data.eigenvalues[col],
                                                           static_cast<Int>(2u * col + 1u), precision));
                if (col > 0u) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      data.eigenvalues[col - 1u].upper_raw() <
                                                          data.eigenvalues[col].lower_raw());
                }
                for (SizeType row = 0u; row != 4u; ++row) {
                    const VX rhs = data.eigenvalues[col] *
                                   data.eigenvectors[row][col];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      left[row][col].lower_raw() <= rhs.upper_raw() &&
                                                          left[row][col].upper_raw() >= rhs.lower_raw());
                }
            }
        }
    };
    check(v);

    // Independent uncertainty affects both a diagonal SCC and an
    // inter-block coefficient; the exact point remains in the family.
    const VX delta = VX(0, 1, precision) / VX(1048576u, precision);
    v[0u][0u] += delta;
    v[0u][1u] += delta;
    check(v);
}

//! \brief A finite eigenbasis can have an inverse outside the coefficient range.
Void test_eigenbasis_inverse_overflow() {
    auto& ctx = AlgebraTesting::context();
    const auto check = [&]<class P>(P) {
        using X = FloatType<P, DoublePrecision>;
        const auto point = [](double value) { return X(ExactDouble(value), dp); };
        const double gap = std::ldexp(1.0, -500);
        const auto make_triangular = [&](int exponent) {
            Matrix<X> matrix(3u, 3u, point(0.0));
            matrix[1u][1u] = point(gap);
            matrix[2u][2u] = point(2.0 * gap);
            matrix[0u][1u] = matrix[1u][2u] = point(std::ldexp(gap, exponent));
            matrix[0u][2u] = point(-std::ldexp(gap, 2 * exponent));
            return matrix;
        };
        const EigenDecomposition<P, DoublePrecision> solver(dp);
        // The basis has unit diagonal, equal adjacent entries h, and
        // zero in the upper corner. Inverting it puts h^2 in that corner.
        const auto finite = solver(make_triangular(1));
        ARIADNE_TESTING_REQUIRE_CTX(ctx, finite.status == EigenDecompositionStatus::SUCCESS && finite.real_data());
        const auto inverse = finite.real_data()->inverse_eigenvector_matrix();
        ARIADNE_TESTING_REQUIRE_CTX(ctx, inverse.has_value());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, decide((*inverse)[0u][2u] == point(4.0)));

        const auto input = make_triangular(600);
        const auto overflow = solver(input);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, overflow.status == EigenDecompositionStatus::SUCCESS && overflow.real_data());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !overflow.real_data()->inverse_eigenvector_matrix());

        if constexpr (std::is_same_v<P, ValidatedTag>) {
            // Combining this block with a rotation would require a
            // finite inverse for both blocks of the complex basis.
            Matrix<X> mixed(5u, 5u, point(0.0));
            for (SizeType i = 0u; i != 3u; ++i) {
                for (SizeType j = 0u; j != 3u; ++j) {
                    mixed[i][j] = input[i][j];
                }
            }
            mixed[3u][4u] = point(-1.0);
            mixed[4u][3u] = point(1.0);
            const auto combined = detail::validated_independent_eigen_blocks(mixed, dp, true);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, combined.status == EigenDecompositionStatus::INCONCLUSIVE && !combined.data);
        }
    };
    check(ApproximateTag{});
    check(ValidatedTag{});
}

//! \brief Guard successful spectral results against intermediate overflow.
Void test_eigen_intermediate_overflow() {
    using AX = FloatApproximation<DoublePrecision>;
    using VX = FloatBounds<DoublePrecision>;
    const AX azero(0u, dp);
    const VX vzero(0u, dp);
    const AX atwo(2u, dp);
    const VX vtwo(2u, dp);
    AX large(1u, dp);
    VX rigorous_large(1u, dp);
    for (SizeType exponent = 0u; exponent != 600u; ++exponent) {
        large *= atwo;
        rigorous_large *= vtwo;
    }
    // 2^600 is representable in binary64; its square is not. An upper
    // triangular 3x3 with diagonal 1,2,3 and two adjacent couplings
    // of size 2^600 has the simple real spectrum {1,2,3}, but
    // unit-pivot back-substitution for lambda=3 overflows at row 0.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      is_finite(large.raw()));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      is_finite(rigorous_large.lower_raw()) &&
                                          is_finite(rigorous_large.upper_raw()));
    Matrix<AX> a(3u, 3u, azero);
    Matrix<VX> v(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        a[row][row] = AX(static_cast<unsigned>(row + 1u), dp);
        v[row][row] = VX(static_cast<unsigned>(row + 1u), dp);
    }
    a[0u][1u] = large;
    a[1u][2u] = large;
    v[0u][1u] = rigorous_large;
    v[1u][2u] = rigorous_large;

    detail::RealEigenDecomposition<ApproximateTag, DoublePrecision> approximate(dp);
    detail::RealEigenDecomposition<ValidatedTag, DoublePrecision> validated(dp);
    const auto a_result = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      a_result.status == EigenDecompositionStatus::INCONCLUSIVE && !a_result.data.has_value());
    const auto v_result = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      v_result.status == EigenDecompositionStatus::INCONCLUSIVE && !v_result.data.has_value());

    // Ordinary finite triangular cases still return a complete
    // decomposition; the postcondition is not a blanket rejection.
    a[0u][1u] = AX(1u, dp);
    a[1u][2u] = AX(1u, dp);
    v[0u][1u] = VX(1u, dp);
    v[1u][2u] = VX(1u, dp);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate(a).status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(v).status == EigenDecompositionStatus::SUCCESS);

    // The entries remain finite at 2^1023, while summing two row radii
    // overflows. A fully connected pattern forces the dense Gershgorin gate.
    for (SizeType exponent = 600u; exponent != 1023u; ++exponent) {
        rigorous_large *= vtwo;
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      is_finite(rigorous_large.upper_raw()));
    Matrix<VX> dense_overflow(3u, 3u, vzero);
    for (SizeType row = 0u; row != 3u; ++row) {
        dense_overflow[row][row] = VX(static_cast<unsigned>(row + 1u), dp);
        for (SizeType col = 0u; col != 3u; ++col) {
            if (row != col) {
                dense_overflow[row][col] = rigorous_large;
            }
        }
    }
    const auto overflowed_radius = validated(dense_overflow);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      overflowed_radius.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                          !overflowed_radius.data.has_value());
}

//! \brief Non-normal dense example requiring genuine validated dense certification.
template<class PR>
Void test_dense_nonnormal_validated(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);

    // A=S*(H*diag(1,3,5,7)*H^T/4)*S^{-1} with integer
    // Hadamard H and unimodular S=I+E_01. The matrix is nonnormal
    // and has directed cycles, so structural triangularization cannot
    // bypass dense validated certification. Its Gershgorin disks overlap.
    const Int coefficients[4][4] = {
        { 3,  0, -2, -2},
        {-1,  5,  0, -2},
        {-2,  2,  4, -1},
        { 0, -2, -1,  4}
    };
    Matrix<X> A(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            A[i][j] = X(coefficients[i][j], precision);
        }
    }
    detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);

    const auto check = [&](const Matrix<X>& matrix) {
        const auto result = solver(matrix);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS);
        if (result.data) {
            const auto& data = *result.data;
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(data.eigenvalues[col], static_cast<Int>(2u * col + 1u), precision));
                if (col > 0u) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      data.eigenvalues[col - 1u].upper_raw() <
                                                          data.eigenvalues[col].lower_raw());
                }
            }
            const auto action = matrix * data.eigenvectors;
            for (SizeType row = 0u; row != 4u; ++row) {
                for (SizeType col = 0u; col != 4u; ++col) {
                    const X rhs = data.eigenvalues[col] * data.eigenvectors[row][col];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      action[row][col].lower_raw() <= rhs.upper_raw() &&
                                                          action[row][col].upper_raw() >= rhs.lower_raw());
                }
            }
        }
    };
    check(A);

    // Uniform certification of a nontrivial interval family must
    // still enclose the unperturbed eigenvalues as one family member.
    A[0u][0u] += X(0, 1, precision) / X(1048576u, precision);
    check(A);
}

//! \brief Exercise the fast similarity certificate on a dense Walsh eigenbasis.
template<class PR>
Void test_large_similarity_certificate(PR precision) {
    using X = FloatBounds<PR>;
    using Status = EigenDecompositionStatus;
    constexpr unsigned n = 8u;
    Matrix<X> A(n, n, X(0u, precision));
    // A=H*diag(1,2,...,128)*H^T/8 with H the Walsh matrix. Every
    // diagonal entry is identical, so direct Gershgorin separation fails.
    for (unsigned i = 0u; i != n; ++i) {
        for (unsigned j = 0u; j != n; ++j) {
            Int entry = 0;
            for (unsigned k = 0u; k != n; ++k) {
                const Int eigenvalue = Int(1u << k);
                entry += (std::popcount((i ^ j) & k) % 2 == 0) ? eigenvalue : -eigenvalue;
            }
            A[i][j] = X(entry, precision) / X(n, precision);
        }
    }
    auto& ctx = AlgebraTesting::context();
    detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);
    const auto result = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == Status::SUCCESS && result.data);
    if (result.data) {
        const auto& data = *result.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, data.inverse_eigenvector_matrix().has_value());
        const Matrix<X> action = A * data.eigenvectors;
        for (unsigned j = 0u; j != n; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(data.eigenvalues[j], Int(1u << j), precision));
            for (unsigned i = 0u; i != n; ++i) {
                const X scaled = data.eigenvalues[j] * data.eigenvectors[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, action[i][j].lower_raw() <= scaled.upper_raw() &&
                                                           scaled.lower_raw() <= action[i][j].upper_raw());
            }
        }
    }

    // The widened box contains the nilpotent E_01, so no attempt may
    // certify a full eigenbasis although the midpoint still has one.
    for (unsigned i = 0u; i != n; ++i) {
        for (unsigned j = 0u; j != n; ++j) {
            A[i][j] += X(-128, 128, precision);
        }
    }
    const auto rejected = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejected.status == Status::INCONCLUSIVE && !rejected.data);
}

//! \brief Reject exact interval identities when their symbolic representation exceeds its budget.
template<class PR>
Void test_exact_spectral_polynomial_limits(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X coupling(0, 1, precision);
    auto& ctx = AlgebraTesting::context();
    const auto certify = [&](const Matrix<X>& A) {
        return detail::exact_common_semisimple_spectral_polynomial(A, precision);
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(Matrix<X>(0u, 0u, zero)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(Matrix<X>(1u, 1u, X(1, 0, precision))));

    // The entire family [I C; 0 2I] is annihilated by (t-1)(t-2).
    // A sparse box fits the budget, while a dense C exceeds the term limit.
    constexpr SizeType block_size = 17u;
    Matrix<X> family(2u * block_size, 2u * block_size, zero);
    for (SizeType i = 0u; i != block_size; ++i) {
        family[i][i] = one;
        family[block_size + i][block_size + i] = X(2u, precision);
    }
    family[0u][block_size] = coupling;
    const auto polynomial = certify(family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, polynomial && polynomial->size() == 3u);
    for (SizeType i = 0u; i != block_size; ++i) {
        for (SizeType j = 0u; j != block_size; ++j) {
            family[i][block_size + j] = coupling;
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(family));

    // A single uncertain coupling still requires a coefficient matrix
    // larger than the total storage budget when the order exceeds 256.
    constexpr SizeType large_order = 257u;
    Matrix<X> large_family = Matrix<X>::identity(large_order, precision);
    large_family[large_order - 1u][large_order - 1u] = X(2u, precision);
    large_family[0u][large_order - 1u] = coupling;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(large_family));
}

//! \brief Directed products with a point operand must enclose all interval products.
template<class PR>
Void test_similarity_point_products(PR precision) {
    using X = FloatBounds<PR>;
    using Raw = typename FloatApproximation<PR>::RawType;
    const X zero(0u, precision), one(1u, precision);
    Matrix<X> point(2u, 3u, zero), bounds(3u, 2u, zero);
    point[0u][0u] = X(-2, precision);
    point[0u][1u] = X(3, precision);
    point[1u][1u] = X(-1, precision);
    point[1u][2u] = X(2, precision);
    bounds[0u][0u] = X(-2, 1, precision);
    bounds[0u][1u] = X(1, 3, precision);
    bounds[1u][0u] = X(-3, -1, precision);
    bounds[1u][1u] = X(-1, 2, precision);
    bounds[2u][0u] = X(2, 4, precision);
    bounds[2u][1u] = X(-2, 0, precision);
    const auto equal = [&](const Matrix<X>& a, const Matrix<X>& b) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          a.row_size() == b.row_size() && a.column_size() == b.column_size());
        for (SizeType i = 0u; i != a.row_size(); ++i) {
            for (SizeType j = 0u; j != a.column_size(); ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  a[i][j].lower_raw() == b[i][j].lower_raw() &&
                                                      a[i][j].upper_raw() == b[i][j].upper_raw());
            }
        }
    };
    // Small exact integer products exercise positive, negative, zero
    // and sign-changing intervals, and both rectangular orientations.
    equal(detail::similarity_point_product(point, bounds, true, precision), point * bounds);
    equal(detail::similarity_point_product(bounds, point, false, precision), bounds * point);
    // The designated operand is not a point matrix: preserve generic evaluation.
    equal(detail::similarity_point_product(point, bounds, false, precision), point * bounds);

    const Raw raw_infinity = Raw::inf(precision);
    const Raw bound(1u, precision);
    const Matrix<X> finite_point(1u, 1u, X(2u, precision));
    for (const X& ray: {X(-raw_infinity, bound), X(bound, raw_infinity)}) {
        const Matrix<X> unbounded(1u, 1u, ray);
        equal(detail::similarity_point_product(finite_point, unbounded, true, precision),
              finite_point * unbounded);
        equal(detail::similarity_point_product(unbounded, finite_point, false, precision),
              unbounded * finite_point);
    }
    const Matrix<X> infinite_point(1u, 1u, X(raw_infinity));
    equal(detail::similarity_point_product(infinite_point, finite_point, true, precision),
          infinite_point * finite_point);

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // Both operands are finite, but the result needs an infinite
        // endpoint. Preserve the generic product in both sign cases.
        const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
        const Matrix<X> multiplier(1u, 1u, X(4u, precision));
        for (const X& coefficient: {extent, -extent}) {
            const Matrix<X> large(1u, 1u, coefficient);
            equal(detail::similarity_point_product(large, multiplier, true, precision), large * multiplier);
        }
    }

    // Fused accumulation retains the exact cancellation
    // -1 + (1+eps)*(1-eps) = -eps^2, unlike separate rounding.
    const X eps(Raw::eps(precision));
    Matrix<X> row(1u, 2u, zero), col(2u, 1u, zero);
    row[0u][0u] = -one;
    row[0u][1u] = one + eps;
    col[0u][0u] = one;
    col[1u][0u] = one - eps;
    const X exact = -(eps * eps);
    const auto reference = row * col;
    const auto fused_left = detail::similarity_point_product(row, col, true, precision);
    const auto fused_right = detail::similarity_point_product(row, col, false, precision);
    equal(fused_left, fused_right);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      fused_left[0u][0u].lower_raw() == exact.lower_raw() &&
                                          fused_left[0u][0u].upper_raw() == exact.upper_raw() &&
                                          reference[0u][0u].lower_raw() <= exact.lower_raw() &&
                                          reference[0u][0u].upper_raw() >= exact.upper_raw() &&
                                          (reference[0u][0u].lower_raw() < exact.lower_raw() ||
                                           reference[0u][0u].upper_raw() > exact.upper_raw()));
}

//! \brief Compare the fast enclosure and unchanged Gaussian fallback on dense families.
template<class PR>
Void test_gershgorin_neumann_columns(PR precision, SizeType n) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);
    // Weakly coupled cases at and above the order cutoff must use the
    // fast path; smaller orders and strongly coupled cases must use Gaussian.
    for (unsigned scenario = 0u; scenario != 3u; ++scenario) {
        const bool weak = scenario != 2u;
        // Keep the strongly coupled fixture outside the dominance cutoff
        // at each tested order, with separated eigenvalue disks.
        const X off = one / X(weak ? 512u : (n < 12u ? 16u : 32u), precision);
        Matrix<X> input(n, n, off);
        for (SizeType r = 0u; r != n; ++r) {
            input[r][r] = X(static_cast<unsigned>(4u * r + 1u), precision);
        }
        if (scenario == 1u) {
            input[0u][1u] = X(-off.upper_raw(), off.upper_raw());
            input[2u][2u] += X(0, 1, precision) / X(1024u, precision);
        }

        std::vector<X> radii;
        Vector<X> disks(n, zero);
        for (SizeType r = 0u; r != n; ++r) {
            X radius(zero);
            for (SizeType c = 0u; c != n; ++c) {
                if (r != c) {
                    radius += abs(input[r][c]);
                }
            }
            radii.emplace_back(radius.upper_raw());
            disks[r] = input[r][r] + X(-radius.upper_raw(), radius.upper_raw());
        }
        const auto result = solver(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS && result.data.has_value());
        if (!result.data) {
            continue;
        }
        const auto& data = *result.data;
        for (SizeType pivot = 0u; pivot != n; ++pivot) {
            const auto gaussian = detail::gershgorin_gaussian_column(input, pivot, disks[pivot], precision);
            const auto fast = detail::gershgorin_neumann_column(input, radii, pivot, disks[pivot], precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              gaussian.has_value() && fast.has_value() == weak);
            if (!gaussian || (weak && !fast)) {
                continue;
            }
            const auto& chosen = weak && n >= 8u ? *fast : *gaussian;
            double fast_width = 0.0, gaussian_width = 0.0;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              data.eigenvalues[pivot].lower_raw() == disks[pivot].lower_raw() &&
                                                  data.eigenvalues[pivot].upper_raw() == disks[pivot].upper_raw() &&
                                                  data.eigenvectors[pivot][pivot].lower_raw() == one.lower_raw() &&
                                                  data.eigenvectors[pivot][pivot].upper_raw() == one.upper_raw());
            for (SizeType r = 0u; r != n - 1u; ++r) {
                const SizeType original_row = r < pivot ? r : r + 1u;
                const X& actual = data.eigenvectors[original_row][pivot];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  actual.lower_raw() == chosen[r].lower_raw() &&
                                                      actual.upper_raw() == chosen[r].upper_raw() &&
                                                      actual.lower_raw() <= (*gaussian)[r].upper_raw() &&
                                                      actual.upper_raw() >= (*gaussian)[r].lower_raw());
                fast_width += sub(up, actual.upper_raw(), actual.lower_raw()).get_d();
                gaussian_width += sub(up, (*gaussian)[r].upper_raw(), (*gaussian)[r].lower_raw()).get_d();
            }
            // Width is a quality regression, not part of the proof gate.
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              fast_width <= 2.0 * gaussian_width);
        }
        const auto inv = data.inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        const Matrix<X> action = input * data.eigenvectors;
        for (SizeType r = 0u; r != n; ++r) {
            for (SizeType c = 0u; c != n; ++c) {
                const X residual = action[r][c] - data.eigenvalues[c] * data.eigenvectors[r][c];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  residual.lower_raw() <= zero.lower_raw() &&
                                                      residual.upper_raw() >= zero.upper_raw());
            }
        }
        if (inv) {
            const Matrix<X> left = data.eigenvectors * (*inv);
            const Matrix<X> right = (*inv) * data.eigenvectors;
            for (SizeType r = 0u; r != n; ++r) {
                for (SizeType c = 0u; c != n; ++c) {
                    const X exact = r == c ? one : zero;
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      left[r][c].lower_raw() <= exact.lower_raw() && left[r][c].upper_raw() >= exact.upper_raw() &&
                                                          right[r][c].lower_raw() <= exact.lower_raw() && right[r][c].upper_raw() >= exact.upper_raw());
                }
            }
        }
    }

    // An interval diagonal containing zero cannot be divided by.
    Matrix<X> singular(2u, 2u, one);
    const std::vector<X> radii{one, one};
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::gershgorin_neumann_column(singular, radii, 0u, one, precision));
}

//! \brief Exercise rejection when a weak column is too broad for the basis certificate.
template<class PR>
Void test_gershgorin_column_limits(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X fraction = one / X(32u, precision);
    constexpr SizeType order = 34u;
    Matrix<X> input(order, order, zero);
    std::vector<X> radii(order, zero);
    // All non-pivot rows have the small ratio 1/32, but the normalized
    // eigenvector's off-pivot column sum is 33/32.
    for (SizeType i = 1u; i != order; ++i) {
        input[i][i] = X(static_cast<unsigned>(i), precision);
        input[i][0u] = input[i][i] * fraction;
        radii[i] = input[i][0u];
    }
    auto& ctx = AlgebraTesting::context();
    const auto fast = detail::gershgorin_neumann_column(input, radii, 0u, zero, precision);
    const auto gaussian = detail::gershgorin_gaussian_column(input, 0u, zero, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !fast && gaussian);
    if (gaussian) {
        const X exact = -fraction;
        for (SizeType i = 0u; i != gaussian->size(); ++i) {
            const X entry = (*gaussian)[i];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, entry.lower_raw() <= exact.lower_raw() &&
                                                       entry.upper_raw() >= exact.upper_raw());
        }
    }

    // At lambda=1 the first reduced pivot vanishes.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !detail::gershgorin_gaussian_column(input, 0u, one, precision));
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // A finite negative eigenvalue minus a finite positive diagonal
        // can exceed the enclosure range used by the fast reduction.
        const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
        Matrix<X> separated(2u, 2u, zero);
        separated[0u][0u] = -extent;
        separated[1u][1u] = extent;
        const std::vector<X> point_radii{zero, zero};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !detail::gershgorin_neumann_column(separated, point_radii, 0u, -extent, precision));
    }
}

//! \brief Verify the real-path seed cache and the semantic result of its fallback.
template<class PR>
Void test_eigen_seed_cache(PR precision) {
    using VX = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    const VX zero(0u, precision), one(1u, precision);
    using Status = EigenDecompositionStatus;
    auto& ctx = AlgebraTesting::context();
    detail::RealEigenDecomposition<ValidatedTag, PR> solver(precision);
    detail::RealEigenSeedCache<PR> seeds;
    Matrix<VX> dense(3u, 3u, one / VX(16u, precision));
    dense[0u][0u] = one;
    dense[1u][1u] = VX(3u, precision);
    dense[2u][2u] = VX(5u, precision);
    const auto dense_result = solver(dense, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      dense_result.status == Status::SUCCESS && dense_result.data &&
                                          !seeds.midpoint && !seeds.symmetrized);
    if (dense_result.data) {
        const auto& data = *dense_result.data;
        const auto residual = dense * data.eigenvectors -
                              data.eigenvectors * data.diagonal_matrix();
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  residual[i][j].lower_raw() <= zero.lower_raw() &&
                                                      residual[i][j].upper_raw() >= zero.upper_raw());
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, data.inverse_eigenvector_matrix().has_value());
    }
    const VX tiny = one / VX(64u, precision);
    Matrix<VX> descending(3u, 3u, tiny);
    descending[0u][0u] = VX(9u, precision);
    descending[1u][1u] = VX(5u, precision);
    descending[2u][2u] = one;
    const auto descending_result = solver(descending, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      descending_result.status == Status::SUCCESS && descending_result.data &&
                                          !seeds.midpoint && !seeds.symmetrized);
    if (descending_result.data) {
        const auto& values = descending_result.data->eigenvalues;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          values[0u].upper_raw() < values[1u].lower_raw() &&
                                              values[1u].upper_raw() < values[2u].lower_raw());
    }
    Matrix<VX> rotated(3u, 3u, tiny);
    rotated[0u][0u] = VX(3u, precision);
    rotated[1u][1u] = VX(3u, precision);
    rotated[2u][2u] = VX(7u, precision);
    rotated[0u][1u] = one;
    rotated[1u][0u] = one;
    const auto rotated_result = solver(rotated, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      rotated_result.status == Status::SUCCESS && rotated_result.data &&
                                          seeds.midpoint && seeds.midpoint->status == Status::SUCCESS &&
                                          !seeds.symmetrized);
    if (rotated_result.data) {
        const auto& data = *rotated_result.data;
        const auto residual = rotated * data.eigenvectors -
                              data.eigenvectors * data.diagonal_matrix();
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  residual[i][j].lower_raw() <= zero.lower_raw() &&
                                                      residual[i][j].upper_raw() >= zero.upper_raw());
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, data.inverse_eigenvector_matrix().has_value());
    }
    Matrix<VX> wide_symmetric(3u, 3u, VX(-1, 1, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        wide_symmetric[i][i] = VX(static_cast<unsigned>(i + 1u), precision);
    }
    const auto unresolved = solver(wide_symmetric, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      unresolved.status == Status::INCONCLUSIVE && !unresolved.data &&
                                          seeds.midpoint && !seeds.symmetrized);
    const Int repeated_entries[3][3] = {
        {2, 1, -1},
        {1, 2, -1},
        {1, 1,  0}
    };
    Matrix<VX> repeated(3u, 3u, zero);
    Matrix<AX> repeated_point(3u, 3u, AX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            repeated[i][j] = VX(repeated_entries[i][j], precision);
            repeated_point[i][j] = AX(repeated_entries[i][j], precision);
        }
    }
    const auto unresolved_repeated = solver(repeated, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      unresolved_repeated.status == Status::INCONCLUSIVE && !unresolved_repeated.data &&
                                          seeds.midpoint && seeds.midpoint->status == Status::INCONCLUSIVE &&
                                          seeds.symmetrized && seeds.midpoint_schur);
    const auto recovered = detail::validated_eigen_decomposition_fallback(repeated, precision, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, recovered.status == Status::SUCCESS && recovered.real_data());
    const auto repeated_public = EigenDecomposition<ValidatedTag, PR>(precision)(repeated);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      repeated_public.status == Status::SUCCESS && repeated_public.real_data());
    std::optional<SchurDecompositionData<ApproximateTag, PR>> schur_cache;
    detail::RealEigenSeedCache<PR> point_seeds;
    const auto point_result = detail::RealEigenDecomposition<ApproximateTag, PR>(precision)(
        repeated_point, &schur_cache, &point_seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      point_seeds.independent_components && point_seeds.independent_components->empty());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      point_result.status == Status::INCONCLUSIVE && !point_result.data && schur_cache);
    if (schur_cache) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, schur_cache->block_sizes.size() == 3u);
        for (const SizeType width: schur_cache->block_sizes) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, width == 1u);
        }
    }
    // A subsequent direct certificate clears all previous seed slots.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      solver(descending, nullptr, &seeds).status == Status::SUCCESS &&
                                          !seeds.midpoint && !seeds.symmetrized && !seeds.midpoint_schur);

    // Symmetric approximate fixture formerly used for profiling equivalence.
    Matrix<AX> symmetric(3u, 3u, AX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        symmetric[i][i] = AX(2u, precision);
    }
    symmetric[0u][1u] = AX(1u, precision);
    symmetric[1u][0u] = AX(1u, precision);
    symmetric[1u][2u] = AX(1u, precision);
    symmetric[2u][1u] = AX(1u, precision);
    const auto approximate = detail::RealEigenDecomposition<ApproximateTag, PR>(precision)(symmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate.status == Status::SUCCESS && approximate.data);
    if (approximate.data) {
        const auto& data = *approximate.data;
        const auto residual = symmetric * data.eigenvectors -
                              data.eigenvectors * data.diagonal_matrix();
        const double expected[3] = {2.0 - std::sqrt(2.0), 2.0, 2.0 + std::sqrt(2.0)};
        for (SizeType j = 0u; j != 3u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              std::abs(data.eigenvalues[j].get_d() - expected[j]) < 1e-8);
            for (SizeType i = 0u; i != 3u; ++i) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(residual[i][j].get_d()) < 1e-8);
            }
        }
    }
}

//! \brief Regression for an MP-visible but binary64-invisible coupling.
Void test_jacobi_multiprecision() {
    const MultiplePrecision pr(160u);
    using AX = FloatMPApproximation;
    using Raw = typename AX::RawType;
    const AX zero(0u, pr);
    const AX one(1u, pr);
    const AX two_value(2u, pr);
    AX coupling(one);
    for (SizeType k = 0u; k != 75u; ++k) {
        coupling = coupling / two_value;
    }

    Matrix<AX> A(3u, 3u, zero);
    A[0u][0u] = one;
    A[1u][1u] = two_value;
    A[2u][2u] = AX(4u, pr);
    A[0u][1u] = coupling;
    A[1u][0u] = coupling;

    detail::RealEigenDecomposition<ApproximateTag, MultiplePrecision> solver(pr);
    const auto computed = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      computed.status == EigenDecompositionStatus::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      computed.data.has_value());
    if (computed.data) {
        // A binary64-based stopping rule accepts the identity matrix as
        // an eigenbasis; an MP-aware rule must resolve this coupling.
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          abs(computed.data->eigenvectors[1u][0u]).raw() >
                                              (coupling / two_value).raw());

        const AX tolerance = AX(4096u, pr) * AX(Raw::eps(pr)) *
                             AX(4u, pr) * AX(3u, pr);
        for (SizeType col = 0u; col != 3u; ++col) {
            for (SizeType row = 0u; row != 3u; ++row) {
                AX applied(zero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    applied += A[row][k] * computed.data->eigenvectors[k][col];
                }
                const AX residual = abs(applied -
                                        computed.data->eigenvalues[col] * computed.data->eigenvectors[row][col]);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  residual.raw() <= tolerance.raw());
            }
        }
    }
}

//! \brief Triangular eigenpairs remain representable at extreme binary64 scales.
Void test_extreme_two_by_two_triangular_eigenbasis() {
    auto& ctx = AlgebraTesting::context();
    const auto check = [&]<class P, class PR>(P, PR precision, double lower, double upper,
                                              double coupling, double component, SizeType pivot) {
        using X = FloatType<P, PR>;
        const auto point = [&](double value) { return X(ExactDouble(value), precision); };
        const auto encloses_point = [&](const X& actual, double expected) {
            const X reference = point(expected);
            if constexpr (std::is_same_v<P, ValidatedTag>) {
                return actual.lower_raw() <= reference.lower_raw() &&
                       actual.upper_raw() >= reference.upper_raw();
            } else {
                return actual.raw() == reference.raw();
            }
        };
        Matrix<X> input(2u, 2u, point(0.0));
        input[0u][0u] = point(lower);
        input[1u][1u] = point(upper);
        input[pivot][1u - pivot] = point(coupling);
        const auto result = EigenDecomposition<P, PR>(precision)(input);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, result.status == EigenDecompositionStatus::SUCCESS);
        const auto* basis = result.real_data();
        ARIADNE_TESTING_REQUIRE_CTX(ctx, basis != nullptr);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvalues[0u], lower));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvalues[1u], upper));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvectors[0u][0u], 1.0));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvectors[1u][1u], 1.0));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvectors[pivot][1u - pivot], component));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses_point(basis->eigenvectors[1u - pivot][pivot], 0.0));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, basis->inverse_eigenvector_matrix().has_value());
    };

    // The difference between the large diagonal entries overflows.
    // Squaring the small diagonal difference underflows.
    const double extent = std::ldexp(1.0, 1023);
    const double small = std::ldexp(1.0, -600);
    for (const SizeType pivot: {0u, 1u}) {
        const double sign = pivot == 0u ? 1.0 : -1.0;
        check(ApproximateTag{}, dp, -extent, extent, extent, sign * 0.5, pivot);
        check(ValidatedTag{}, dp, -extent, extent, extent, sign * 0.5, pivot);
        check(ApproximateTag{}, dp, 0.0, small, small, sign, pivot);
        check(ValidatedTag{}, dp, 0.0, small, small, sign, pivot);
        check(ApproximateTag{}, MultiplePrecision(80u), -2.0, 2.0, 2.0, sign * 0.5, pivot);
        check(ValidatedTag{}, MultiplePrecision(80u), -2.0, 2.0, 2.0, sign * 0.5, pivot);
    }

    // A band of couplings containing zero still admits a uniform
    // triangular normalization when the diagonal ranges are separated.
    using X = FloatDPBounds;
    Matrix<X> family(2u, 2u, X(0u, dp));
    family[0u][0u] = X(-3, -2, dp);
    family[1u][1u] = X(2, 3, dp);
    family[0u][1u] = X(-1, 1, dp);
    const auto result = EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(family);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, result.status == EigenDecompositionStatus::SUCCESS);
    const auto* basis = result.real_data();
    ARIADNE_TESTING_REQUIRE_CTX(ctx, basis != nullptr);
    const X expected(-0.25_x, 0.25_x, dp);
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(expected, basis->eigenvectors[0u][1u]));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(basis->eigenvectors[0u][1u], expected));
}

//! \brief Recover both kinds of eigenbasis at a scale where the unscaled discriminant underflows.
Void test_tiny_dense_eigenbasis() {
    auto& ctx = AlgebraTesting::context();
    const auto check = [&]<class P>(P) {
        using X = FloatType<P, DoublePrecision>;
        using CX = Complex<X>;
        const X zero(0u, dp);
        const X scale(ExactDouble(0x1p-600), dp);
        const EigenDecomposition<P, DoublePrecision> solver(dp);
        const auto matches = [&](const X& normalized, Int expected) {
            if constexpr (std::is_same_v<P, ValidatedTag>) {
                return encloses(normalized, expected, dp);
            } else {
                return std::abs(normalized.get_d() - static_cast<double>(expected)) < 1e-12;
            }
        };
        Matrix<X> input(2u, 2u, zero);
        input[0u][1u] = input[1u][0u] = scale;
        const auto real_result = solver(input);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, real_result.status == EigenDecompositionStatus::SUCCESS && real_result.real_data());
        const auto& real = *real_result.real_data();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches(real.eigenvalues[0u] / scale, -1));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches(real.eigenvalues[1u] / scale, 1));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, real.inverse_eigenvector_matrix().has_value());
        for (SizeType col = 0u; col != 2u; ++col) {
            const X relative_root = real.eigenvalues[col] / scale;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              matches(real.eigenvectors[1u][col] - relative_root * real.eigenvectors[0u][col], 0));
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              matches(real.eigenvectors[0u][col] - relative_root * real.eigenvectors[1u][col], 0));
        }

        input[0u][1u] = -scale;
        for (const Int centre: {-1, 0, 1}) {
            const X center(centre, dp);
            input[0u][0u] = input[1u][1u] = center;
            const auto roots = Spectrum<P, DoublePrecision>(dp)(input);
            ARIADNE_TESTING_REQUIRE_CTX(ctx, roots.status == SpectralStatus::SUCCESS && roots.data);
            for (SizeType i = 0u; i != 2u; ++i) {
                const auto& root = roots.data->eigenvalues[i];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches((root.real_part() - center) / scale, 0));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches(root.imaginary_part() / scale, i == 0u ? -1 : 1));
            }
            const auto complex_result = solver(input);
            ARIADNE_TESTING_REQUIRE_CTX(ctx, complex_result.status == EigenDecompositionStatus::SUCCESS && complex_result.complex_data());
            const auto& complex = *complex_result.complex_data();
            SizeType positive = 0u, negative = 0u;
            for (SizeType col = 0u; col != 2u; ++col) {
                const CX relative_root((complex.eigenvalues[col].real_part() - center) / scale,
                                       complex.eigenvalues[col].imaginary_part() / scale);
                positive += matches(relative_root.imaginary_part(), 1) ? 1u : 0u;
                negative += matches(relative_root.imaginary_part(), -1) ? 1u : 0u;
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches(relative_root.real_part(), 0));
                const CX residuals[] = {
                    -complex.eigenvectors[1u][col] - relative_root * complex.eigenvectors[0u][col],
                    complex.eigenvectors[0u][col] - relative_root * complex.eigenvectors[1u][col]};
                for (const CX& residual: residuals) {
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, matches(residual.real_part(), 0) && matches(residual.imaginary_part(), 0));
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, positive == 1u && negative == 1u);
        }

        // This dense nonzero block has square zero and only one
        // independent eigenvector at its repeated eigenvalue.
        input[0u][0u] = input[0u][1u] = scale;
        input[1u][0u] = input[1u][1u] = -scale;
        const auto defective = solver(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, defective.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                                   !defective.data);
    };
    check(ApproximateTag{});
    check(ValidatedTag{});

    // An inverted interval is invalid even at a scale where the valid
    // entries would otherwise qualify for normalization.
    const FloatDP tiny(ExactDouble(0x1p-600), dp);
    Matrix<FloatDPBounds> inverted(2u, 2u, FloatDPBounds(0u, dp));
    inverted[0u][1u] = FloatDPBounds(tiny, -tiny);
    inverted[1u][0u] = FloatDPBounds(tiny);
    const auto rejected = EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(inverted);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejected.status == EigenDecompositionStatus::INCONCLUSIVE && !rejected.data);

    // Each entry must be admissible before a matrix can be translated
    // or scaled. Check both diagonal and off-diagonal positions.
    for (SizeType i = 0u; i != 2u; ++i) {
        for (SizeType j = 0u; j != 2u; ++j) {
            Matrix<FloatDPApproximation> nonfinite(2u, 2u, FloatDPApproximation(tiny));
            nonfinite[i][j] = FloatDPApproximation(FloatDP::nan(dp));
            const auto approximate = EigenDecomposition<ApproximateTag, DoublePrecision>(dp)(nonfinite);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                                       !approximate.data);
            Matrix<FloatDPBounds> unordered(2u, 2u, FloatDPBounds(tiny));
            unordered[i][j] = FloatDPBounds(tiny, -tiny);
            const auto validated = EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(unordered);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                                       !validated.data);
        }
    }
    const Matrix<FloatDPBounds> rectangular(2u, 3u, FloatDPBounds(tiny));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)(EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(rectangular)));

    // Identical non-singleton ranges are independent diagonal entries.
    // Equal diagonals permit a conjugate pair, while diagonals 1 and 2
    // give two real roots. A shared translation would be unsound.
    Matrix<FloatDPBounds> independent(2u, 2u, FloatDPBounds(0u, dp));
    independent[0u][0u] = independent[1u][1u] = FloatDPBounds(1, 2, dp);
    independent[0u][1u] = FloatDPBounds(-tiny);
    independent[1u][0u] = FloatDPBounds(tiny);
    const auto mixed_spectra = Spectrum<ValidatedTag, DoublePrecision>(dp)(independent);
    const auto mixed_bases = EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(independent);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, mixed_spectra.status == SpectralStatus::INCONCLUSIVE &&
                                               !mixed_spectra.data);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, mixed_bases.status == EigenDecompositionStatus::INCONCLUSIVE &&
                                               !mixed_bases.data);

    // Distinct exact diagonals use the original quadratic path and
    // retain the two separated real roots at this precision.
    Matrix<FloatDPApproximation> separated(2u, 2u, FloatDPApproximation(0u, dp));
    separated[0u][0u] = FloatDPApproximation(1u, dp);
    separated[1u][1u] = FloatDPApproximation(2u, dp);
    separated[0u][1u] = FloatDPApproximation(-tiny);
    separated[1u][0u] = FloatDPApproximation(tiny);
    const auto separated_roots = Spectrum<ApproximateTag, DoublePrecision>(dp)(separated);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, separated_roots.status == SpectralStatus::SUCCESS && separated_roots.data);
    for (SizeType i = 0u; i != 2u; ++i) {
        const auto& root = separated_roots.data->eigenvalues[i];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, root.real_part().raw() == separated[i][i].raw() &&
                                                   root.imaginary_part().raw() == FloatDP(0u, dp));
    }

    // One restored real root would be strictly beyond the largest finite
    // binary64 value. Both validated interfaces must reject that result.
    Matrix<FloatDPBounds> overflow(2u, 2u, FloatDPBounds(tiny));
    overflow[0u][0u] = overflow[1u][1u] = FloatDPBounds(FloatDP::max(dp));
    const auto eigenvalues = Spectrum<ValidatedTag, DoublePrecision>(dp)(overflow);
    const auto eigenbasis = EigenDecomposition<ValidatedTag, DoublePrecision>(dp)(overflow);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, eigenvalues.status == SpectralStatus::INCONCLUSIVE && !eigenvalues.data);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, eigenbasis.status == EigenDecompositionStatus::INCONCLUSIVE && !eigenbasis.data);
}

//! \brief The second chart remains valid when the first off-diagonal entry may vanish.
template<class PR>
Void test_uncertain_two_by_two_pivot(PR precision) {
    using X = FloatBounds<PR>;
    auto& ctx = AlgebraTesting::context();
    const X zero(0u, precision), one(1u, precision), two(2u, precision);
    Matrix<X> family(2u, 2u, zero);
    family[0u][1u] = X(0, 1, precision);
    family[1u][0u] = one;
    family[1u][1u] = X(4u, precision);
    const auto result = EigenDecomposition<ValidatedTag, PR>(precision)(family);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, result.status == EigenDecompositionStatus::SUCCESS);
    const auto* basis = result.real_data();
    ARIADNE_TESTING_REQUIRE_CTX(ctx, basis != nullptr);
    const X root = sqrt(X(5u, precision));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(two - root, basis->eigenvalues[0u]));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(two + root, basis->eigenvalues[1u]));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(zero, basis->eigenvectors[0u][1u]));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(root - two, basis->eigenvectors[0u][1u]));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(basis->eigenvectors[1u][0u], one));
    ARIADNE_TESTING_PROVE_CTX(ctx, refines(basis->eigenvectors[1u][1u], one));
}

//! \brief Jacobi and 2x2-analytic overflow/inconclusive paths in binary64.
Void test_eigen_jacobi_and_analytic_overflow() {
    using AX = FloatApproximation<DoublePrecision>;
    using VX = FloatBounds<DoublePrecision>;
    const AX azero(0u, dp);
    const VX vzero(0u, dp);
    detail::RealEigenDecomposition<ApproximateTag, DoublePrecision> approximate(dp);
    detail::RealEigenDecomposition<ValidatedTag, DoublePrecision> validated(dp);

    // A 2x2 interval matrix whose off-diagonal entries are intervals
    // containing zero has no provably nonzero normalization for the
    // analytic eigenvector formula, even with a positive discriminant.
    {
        Matrix<VX> v(2u, 2u, vzero);
        v[0u][0u] = VX(4u, dp);
        v[1u][1u] = VX(1u, dp);
        v[0u][1u] = VX(-1, 1, dp);
        v[1u][0u] = VX(-1, 1, dp);
        const auto result = validated(v);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Subtracting the returned eigenvalue from the diagonal can lose
    // the entire shift. Compute the two eigenvectors in translated
    // coordinates, also when the unshifted determinant overflows.
    for (const int exponent: {332, 520}) {
        const double h = std::ldexp(1.0, exponent);
        const double k = std::ldexp(1.0, exponent == 332 ? 0 : 500);
        Matrix<AX> a(2u, 2u, AX(ExactDouble(k), dp));
        Matrix<VX> v(2u, 2u, VX(ExactDouble(k), dp));
        a[0u][0u] = a[1u][1u] = AX(ExactDouble(h), dp);
        v[0u][0u] = v[1u][1u] = VX(ExactDouble(h), dp);
        const auto ar = approximate(a);
        const auto vr = validated(v);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          ar.status == EigenDecompositionStatus::SUCCESS && ar.data);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          vr.status == EigenDecompositionStatus::SUCCESS && vr.data);
        for (SizeType i = 0u; i != 2u; ++i) {
            const int sign = i == 0u ? -1 : 1;
            if (ar.data) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  ar.data->eigenvalues[i].get_d() == h + sign * k);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  ar.data->eigenvectors[1u][i].get_d() == sign);
            }
            if (vr.data) {
                const VX reference = VX(ExactDouble(h), dp) + VX(sign, dp) * VX(ExactDouble(k), dp);
                const auto& eigenvalue = vr.data->eigenvalues[i];
                const auto& component = vr.data->eigenvectors[1u][i];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  eigenvalue.lower_raw() <= reference.lower_raw() &&
                                                      eigenvalue.upper_raw() >= reference.upper_raw());
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  component.lower_raw() == VX(sign, dp).lower_raw() &&
                                                      component.upper_raw() == VX(sign, dp).upper_raw());
            }
        }
    }

    // With negligible third-coordinate coupling, the two nonzero
    // eigenvalues are +/- hypot(diagonal, coupling). Each test overflows
    // one intermediate of the Jacobi angle while the spectrum is finite.
    for (const bool large_diagonal: {true, false}) {
        const double diagonal = large_diagonal ? 1e308 : 1e307;
        const double coupling = large_diagonal ? 1e307 : 1e308;
        Matrix<AX> a(3u, 3u, azero);
        a[0u][0u] = AX(ExactDouble(diagonal), dp);
        a[1u][1u] = AX(ExactDouble(-diagonal), dp);
        a[0u][1u] = a[1u][0u] = AX(ExactDouble(coupling), dp);
        a[0u][2u] = a[2u][0u] = AX(1u, dp);
        const auto result = approximate(a);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS && result.data);
        if (result.data) {
            const double expected = std::hypot(diagonal, coupling);
            const auto& values = result.data->eigenvalues;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(values[0u].get_d() / expected + 1.0) < 1e-12);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(values[1u].get_d() / expected) < 1e-12);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(values[2u].get_d() / expected - 1.0) < 1e-12);
        }
    }

    // A fully connected symmetric matrix with every entry near the
    // binary64 overflow threshold makes Jacobi rotations produce a
    // non-finite entry, so the sweep is inconclusive.
    {
        Matrix<AX> a(3u, 3u, azero);
        const AX huge(ExactDouble(1.7e308), dp);
        for (SizeType row = 0u; row != 3u; ++row) {
            for (SizeType col = 0u; col != 3u; ++col) {
                a[row][col] = huge;
            }
        }
        const auto result = approximate(a);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Two equal maximal diagonal entries with only tiny couplings to the
    // third coordinate: the Jacobi sweep converges, but a diagonal entry
    // overflows to infinity during the rotation.
    {
        Matrix<AX> a(3u, 3u, azero);
        const AX huge(ExactDouble(1.7e308), dp);
        const AX tiny(ExactDouble(1e-300), dp);
        a[0u][0u] = huge;
        a[0u][1u] = huge;
        a[0u][2u] = tiny;
        a[1u][0u] = huge;
        a[1u][1u] = huge;
        a[1u][2u] = tiny;
        a[2u][0u] = tiny;
        a[2u][1u] = tiny;
        a[2u][2u] = AX(1u, dp);
        const auto result = approximate(a);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }
}

//! \brief Stage-specific rejection paths of the dense solvers in binary64.
Void test_stage_rejection_paths() {
    using AX = FloatApproximation<DoublePrecision>;
    using VX = FloatBounds<DoublePrecision>;
    const AX azero(0u, dp);
    const VX vzero(0u, dp);
    detail::RealEigenDecomposition<ApproximateTag, DoublePrecision> approximate(dp);
    detail::RealEigenDecomposition<ValidatedTag, DoublePrecision> validated(dp);

    // Block-triangular family: the certified eigenvalues of the 2x2 block
    // are wider than the true spectrum, so the singleton block eigenvalue
    // overlaps one of them and the global ascending ordering is rejected.
    {
        Matrix<VX> m(3u, 3u, vzero);
        m[0u][0u] = VX(ExactDouble(0.0), ExactDouble(1.0), dp);
        m[1u][1u] = VX(ExactDouble(9.0), ExactDouble(10.0), dp);
        m[0u][1u] = VX(ExactDouble(1.0), ExactDouble(3.0), dp);
        m[1u][0u] = VX(ExactDouble(1.0), ExactDouble(3.0), dp);
        m[2u][2u] = VX(ExactDouble(-1.04), ExactDouble(-0.95), dp);
        m[0u][2u] = VX(ExactDouble(1.0), dp);
        const auto result = validated(m);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Block-triangular family: the leading 2x2 block has a binary64-singular
    // eigenvector basis and its shifted inverse is inconclusive, so the
    // lifting rejects without a usable inverse basis.
    {
        Matrix<VX> m(3u, 3u, vzero);
        m[0u][0u] = VX(ExactDouble(1.0), dp);
        m[1u][1u] = VX(ExactDouble(1.0), dp);
        m[0u][1u] = VX(ExactDouble(1.0), dp);
        m[1u][0u] = VX(ExactDouble(1e-300), dp);
        m[2u][2u] = VX(ExactDouble(1.0 - 1e-150), ExactDouble(1.0 + 1e-150), dp);
        m[0u][2u] = VX(ExactDouble(1.0), dp);
        const auto result = validated(m);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Every entry just below half the binary64 maximum, slightly
    // nonsymmetric: the midpoint stays finite, but the symmetrized Jacobi
    // seed overflows, so both the similarity and the Krawczyk candidate
    // stages are rejected.
    {
        Matrix<VX> m(3u, 3u, VX(ExactDouble(8.9e307), dp));
        m[1u][0u] = VX(ExactDouble(8.8e307), dp);
        const auto result = validated(m);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Gershgorin disks strictly separated, but an eigenvector column is not
    // strictly diagonally dominant, so the Neumann-series basis certificate
    // is rejected before the similarity stage can succeed.
    {
        Matrix<VX> m(4u, 4u, vzero);
        m[0u][0u] = VX(ExactDouble(0.0), dp);
        m[0u][1u] = VX(ExactDouble(-1.6), ExactDouble(-0.089436166653124982), dp);
        m[0u][2u] = VX(ExactDouble(-1.6), ExactDouble(1.6), dp);
        m[0u][3u] = VX(ExactDouble(1.5816579269663074), ExactDouble(1.6), dp);
        m[1u][0u] = VX(ExactDouble(1.5461826615677674), ExactDouble(1.5637620870114668), dp);
        m[1u][1u] = VX(ExactDouble(10.0), dp);
        m[1u][2u] = VX(ExactDouble(-1.6), ExactDouble(1.6), dp);
        m[1u][3u] = VX(ExactDouble(-1.6), ExactDouble(-0.31011489562411648), dp);
        m[2u][0u] = VX(ExactDouble(0.20732744288759619), ExactDouble(1.6), dp);
        m[2u][1u] = VX(ExactDouble(-1.4411779799255058), ExactDouble(1.6), dp);
        m[2u][2u] = VX(ExactDouble(20.0), dp);
        m[2u][3u] = VX(ExactDouble(-1.6), ExactDouble(1.6), dp);
        m[3u][0u] = VX(ExactDouble(1.2936639888204995), ExactDouble(1.6), dp);
        m[3u][1u] = VX(ExactDouble(0.13360750659076431), ExactDouble(1.6), dp);
        m[3u][2u] = VX(ExactDouble(-1.6), ExactDouble(1.6), dp);
        m[3u][3u] = VX(ExactDouble(30.0), dp);
        const auto result = validated(m);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS && result.data.has_value());
    }

    // Denormal symmetric matrix: the Jacobi convergence tolerance and the
    // residual budget both underflow to zero, so the quality check rejects.
    {
        Matrix<AX> a(3u, 3u, AX(ExactDouble(1e-320), dp));
        const auto result = approximate(a);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }

    // Near-defective approximate matrix: the refined eigenvalues are closer
    // than the required separation, so the sorted gap check rejects.
    {
        Matrix<AX> vm(3u, 3u, azero);
        vm[0u][0u] = AX(ExactDouble(1.0), dp);
        vm[0u][1u] = AX(ExactDouble(1.105506967716442), dp);
        vm[0u][2u] = AX(ExactDouble(-0.40758606550602894), dp);
        vm[1u][0u] = AX(ExactDouble(-4.182155921027879e-09), dp);
        vm[1u][1u] = AX(ExactDouble(1.0), dp);
        vm[1u][2u] = AX(ExactDouble(-0.69843673561391117), dp);
        vm[2u][0u] = AX(ExactDouble(0.66519931991837833), dp);
        vm[2u][1u] = AX(ExactDouble(0.80709103180100517), dp);
        vm[2u][2u] = AX(ExactDouble(1.0), dp);
        Matrix<AX> l(3u, 3u, azero);
        l[0u][0u] = AX(ExactDouble(1.0), dp);
        l[1u][1u] = AX(ExactDouble(1.0 + 8.0328523250616519e-14), dp);
        l[2u][2u] = AX(ExactDouble(2.0), dp);
        const Matrix<AX> m = vm * l * inverse(vm);
        const auto result = approximate(m);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::INCONCLUSIVE && !result.data.has_value());
    }
}

//! \brief The public facade preserves the real result for repeated point spectra.
template<class PR>
Void test_validated_squarefree_real_basis(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const EigenDecomposition<ValidatedTag, PR> solver(precision);
    const auto contains = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };
    const auto check = [&](const Matrix<X>& input, const std::vector<X>& expected) {
        const auto result = solver(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == EigenDecompositionStatus::SUCCESS && result.real_data() != nullptr &&
                                              result.complex_data() == nullptr);
        if (!result.real_data()) {
            return;
        }
        const auto& data = *result.real_data();
        const SizeType n = input.row_size();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.eigenvalues.size() == n && data.eigenvectors.row_size() == n &&
                                              data.eigenvectors.column_size() == n);
        const auto inv = data.inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        if (!inv) {
            return;
        }
        const Matrix<X> left = data.eigenvectors * (*inv);
        const Matrix<X> right = (*inv) * data.eigenvectors;
        for (SizeType j = 0u; j != n; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              contains(data.eigenvalues[j], expected[j]));
            for (SizeType i = 0u; i != n; ++i) {
                X action(zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += input[i][k] * data.eigenvectors[k][j];
                }
                const X residual = action - data.eigenvalues[j] * data.eigenvectors[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(residual, zero) &&
                                                      contains(left[i][j], i == j ? one : zero) &&
                                                      contains(right[i][j], i == j ? one : zero));
            }
        }
    };
    // Preserve the original unresolved dense approximate fixture, now
    // requiring certification through the validated public facade.
    const Int entries[3][3] = {
        {2, 1, -1},
        {1, 2, -1},
        {1, 1,  0}
    };
    Matrix<X> repeated(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            repeated[i][j] = X(entries[i][j], precision);
        }
    }
    check(repeated, {one, one, X(2u, precision)});

    // A dense repeated point block needs the square-free fallback,
    // while a separate scalar varies. The direct sum must be ordered.
    Matrix<X> independent(4u, 4u, zero);
    const std::vector<SizeType> positions{0u, 2u, 3u};
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            independent[positions[i]][positions[j]] = repeated[i][j];
        }
    }
    independent[1u][1u] = X(4, 5, precision);
    const auto block_result = solver(independent);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      block_result.status == EigenDecompositionStatus::SUCCESS &&
                                          block_result.real_data() != nullptr && block_result.complex_data() == nullptr);
    if (const auto* block_data = block_result.real_data()) {
        const std::vector<X> expected{one, one, X(2u, precision), X(4, 5, precision)};
        const auto inv = block_data->inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        for (SizeType j = 0u; j != 4u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              contains(block_data->eigenvalues[j], expected[j]));
            for (SizeType i = 0u; i != 4u; ++i) {
                X action(zero);
                for (SizeType k = 0u; k != 4u; ++k) {
                    action += independent[i][k] * block_data->eigenvectors[k][j];
                }
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(action - block_data->eigenvalues[j] * block_data->eigenvectors[i][j], zero));
            }
        }
    }
    // A variable real root crosses the other block's fixed root 2.
    // The API requires a fixed ascending order of coherent eigenpairs.
    independent[1u][1u] = X(1, 3, precision);
    const auto unordered = solver(independent);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unordered.status == EigenDecompositionStatus::INCONCLUSIVE && !unordered.data);
    // Dense similarity with spectrum {-sqrt(2),sqrt(2),2,2}.
    const Int irrational_entries[4][4] = {
        {-2, 7, -3, 7},
        {-2, 5, -1, 3},
        {-4, 8, -2, 8},
        { 0, 1, -1, 3}
    };
    const Int defective_entries[4][4] = {
        {-3,  9, -3, 8},
        {-2,  5, -1, 3},
        {-5, 10, -2, 9},
        {-1,  3, -1, 4}
    };
    Matrix<X> irrational(4u, 4u, zero), defective(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            irrational[i][j] = X(irrational_entries[i][j], precision);
            defective[i][j] = X(defective_entries[i][j], precision);
        }
    }
    const X root = sqrt(X(2u, precision));
    check(irrational, {-root, root, X(2u, precision), X(2u, precision)});
    // The identical characteristic polynomial does not certify geometric
    // multiplicity for the conjugated Jordan block.
    const auto rejected = solver(defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected.status == EigenDecompositionStatus::INCONCLUSIVE && !rejected.data);
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("eigen_decomposition");
    suite.add("real 1x1 and 2x2 cases", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_real_examples(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_real_examples(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_uncertainty());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_jacobi_multiprecision());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_nonsymmetric_qr_seeds(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_nonsymmetric_qr_seeds(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_dense_nonnormal_validated(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_dense_nonnormal_validated(MultiplePrecision(80u)));
        for (const SizeType n: {7u, 8u, 16u}) {
            ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_gershgorin_neumann_columns(dp, n));
            ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_gershgorin_neumann_columns(MultiplePrecision(80u), n));
        }
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_gershgorin_column_limits(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_gershgorin_column_limits(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_large_similarity_certificate(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_large_similarity_certificate(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exact_spectral_polynomial_limits(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_exact_spectral_polynomial_limits(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_similarity_point_products(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_similarity_point_products(MultiplePrecision(53u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_similarity_point_products(MultiplePrecision(128u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_eigen_seed_cache(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_eigen_seed_cache(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonsymmetric_approximate(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonsymmetric_approximate(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_approximate_squarefree_real_basis(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nearly_defective_inconclusive(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_malformed_schur_data_rejections(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_malformed_schur_data_rejections(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_approximate_squarefree_real_basis(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_degenerate_dense_nonsymmetric(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_degenerate_dense_nonsymmetric(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_krawczyk_certified_ordering(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_krawczyk_certified_ordering(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_repeated_real_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_repeated_real_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_repeated_triangular_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_repeated_triangular_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_structural_ordering_and_failures(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_structural_ordering_and_failures(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_permuted_triangular_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_permuted_triangular_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_block_diagonal_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_block_diagonal_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_block_triangular_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_block_triangular_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_compatible_repeated_block_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_compatible_repeated_block_spectrum(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_two_coupled_cyclic_blocks(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_two_coupled_cyclic_blocks(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonfinite_eigen_inputs(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_nonfinite_eigen_inputs(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_eigen_intermediate_overflow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_eigenbasis_inverse_overflow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_extreme_two_by_two_triangular_eigenbasis());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_tiny_dense_eigenbasis());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_uncertain_two_by_two_pivot(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_uncertain_two_by_two_pivot(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_eigen_jacobi_and_analytic_overflow());
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_stage_rejection_paths());
    });
    suite.add("certified repeated real point spectra", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_squarefree_real_basis(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_squarefree_real_basis(MultiplePrecision(80u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
