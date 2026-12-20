/***************************************************************************
 *            tests/test_schur_decomposition.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file tests/test_schur_decomposition.cpp
 *  @brief Real quasi-triangular factors and independent complex spectra.
 */
#include <cmath>

#include "algebra/schur_decomposition.hpp"
#include "algebra/spectrum.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

template<class PR>
Void test_schur(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX zero_value(0u, precision);
    SchurDecomposition<ApproximateTag, PR> solver(precision);
    SchurDecomposition<ValidatedTag, PR> no_certificate(precision);
    Spectrum<ApproximateTag, PR> spectrum(precision);
    Spectrum<ValidatedTag, PR> rigorous(precision);

    // Similarity of a rotation block and a scalar, with exactly
    // known characteristic polynomial (lambda-9)(lambda^2+9).
    // All three vertices belong to one strongly connected component.
    const Int entries[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<AX> A(3u, 3u, zero_value);
    Matrix<VX> V(3u, 3u, VX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            A[i][j] = AX(entries[i][j], precision);
            V[i][j] = VX(entries[i][j], precision);
        }
    }
    const auto result = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      result.status == SchurStatus::SUCCESS && result.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      no_certificate(V).status == SchurStatus::INCONCLUSIVE);
    if (result.data) {
        const auto& data = *result.data;
        SizeType dimensions = 0u, complex_blocks = 0u;
        for (const auto width: data.block_sizes) {
            // Every Schur block must fit in the original matrix.
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              width > 0u && width <= 3u - dimensions);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              width == 1u || width == 2u);
            dimensions += width;
            if (width == 2u) {
                ++complex_blocks;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          dimensions == 3u && complex_blocks == 1u);
        const Matrix<AX> aq = A * data.orthogonal;
        const Matrix<AX> qt = data.orthogonal * data.quasi_triangular;
        const Matrix<AX> orth = transpose(data.orthogonal) * data.orthogonal;
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs((aq[i][j] - qt[i][j]).get_d()) < 1e-8 &&
                                                      std::abs(orth[i][j].get_d() -
                                                               (i == j ? 1.0 : 0.0)) < 1e-8);
            }
        }
    }
    const auto spec = spectrum(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      spec.status == SpectralStatus::SUCCESS && spec.data.has_value());
    if (spec.data) {
        SizeType real_count = 0u, positive_count = 0u, negative_count = 0u;
        for (const auto& lambda: spec.data->eigenvalues) {
            const double re = lambda.real_part().get_d();
            const double im = lambda.imaginary_part().get_d();
            if (std::abs(re - 9.0) < 1e-8 && std::abs(im) < 1e-8) {
                ++real_count;
            } else if (std::abs(re) < 1e-8 &&
                       std::abs(im - 3.0) < 1e-8) {
                ++positive_count;
            } else if (std::abs(re) < 1e-8 &&
                       std::abs(im + 3.0) < 1e-8) {
                ++negative_count;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          real_count == 1u && positive_count == 1u && negative_count == 1u);
    }
    // Spectrum now certifies dense simple roots independently of any
    // validated Schur factorization. The exact characteristic polynomial
    // above requires one enclosure for each of 9, -3i and +3i.
    const auto certified = rigorous(V);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified.status == SpectralStatus::SUCCESS &&
                                          certified.data.has_value());
    if (certified.data) {
        const Int real_parts[3] = {9, 0, 0};
        const Int imaginary_parts[3] = {0, -3, 3};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified.data->eigenvalues.size() == 3u);
        for (SizeType i = 0u; i != 3u; ++i) {
            const VX real(real_parts[i], precision);
            const VX imaginary(imaginary_parts[i], precision);
            SizeType hits = 0u;
            for (const auto& lambda: certified.data->eigenvalues) {
                if (lambda.real_part().lower_raw() <= real.lower_raw() &&
                    lambda.real_part().upper_raw() >= real.upper_raw() &&
                    lambda.imaginary_part().lower_raw() <= imaginary.lower_raw() &&
                    lambda.imaginary_part().upper_raw() >= imaginary.upper_raw()) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    }

    // Distinct real eigenvalues from a fully coupled symmetric matrix.
    const Int symmetric[3][3] = {
        {2, 1, 1},
        {1, 3, 1},
        {1, 1, 4}
    };
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            A[i][j] = AX(symmetric[i][j], precision);
        }
    }
    const auto symmetric_result = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      symmetric_result.status == SchurStatus::SUCCESS &&
                                          symmetric_result.data.has_value());
    if (symmetric_result.data) {
        for (const auto width: symmetric_result.data->block_sizes) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              width == 1u);
        }
    }

    // A defective Jordan matrix still possesses a real Schur form.
    Matrix<AX> jordan(3u, 3u, zero_value);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = AX(2u, precision);
    }
    jordan[0u][1u] = AX(1u, precision);
    jordan[1u][2u] = AX(1u, precision);
    const auto defective = solver(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == SchurStatus::SUCCESS &&
                                          defective.data.has_value());
    const auto roots = spectrum(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      roots.status == SpectralStatus::SUCCESS && roots.data.has_value());
}

//! \brief Two coupled complex conjugate pairs for implicit Francis QR.
template<class PR>
Void test_francis_two_pairs(PR precision) {
    using AX = FloatApproximation<PR>;
    const AX zero_value(0u, precision);
    // U*diag([[0,-1],[1,0]], [[0,-3],[3,0]])*U with
    // U=I-(1/2)*ones(4,4), an exactly orthogonal matrix.
    // The strongly connected integer input has characteristic
    // polynomial (lambda^2+1)(lambda^2+9).
    const Int coefficients[4][4] = {
        { 0,  0, -1, 2},
        { 0,  0, -2, 1},
        { 1,  2,  0, 0},
        {-2, -1,  0, 0}
    };
    Matrix<AX> A(4u, 4u, zero_value);
    for (SizeType row = 0u; row != 4u; ++row) {
        for (SizeType col = 0u; col != 4u; ++col) {
            A[row][col] = AX(coefficients[row][col], precision);
        }
    }

    const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      schur.status == SchurStatus::SUCCESS && schur.data.has_value());
    if (schur.data) {
        const auto& data = *schur.data;
        SizeType covered = 0u, conjugate_pairs = 0u;
        for (const auto width: data.block_sizes) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              width > 0u && width <= 4u - covered);
            covered += width;
            if (width == 2u) {
                ++conjugate_pairs;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          covered == 4u && conjugate_pairs == 2u);
        const Matrix<AX> aq = A * data.orthogonal;
        const Matrix<AX> qt = data.orthogonal * data.quasi_triangular;
        const Matrix<AX> orth = transpose(data.orthogonal) * data.orthogonal;
        for (SizeType row = 0u; row != 4u; ++row) {
            for (SizeType col = 0u; col != 4u; ++col) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs((aq[row][col] - qt[row][col]).get_d()) < 1e-8 &&
                                                      std::abs(orth[row][col].get_d() -
                                                               (row == col ? 1.0 : 0.0)) < 1e-8);
            }
        }
    }

    const auto roots = Spectrum<ApproximateTag, PR>(precision)(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      roots.status == SpectralStatus::SUCCESS && roots.data.has_value());
    if (roots.data) {
        const double expected[4] = {-3.0, -1.0, 1.0, 3.0};
        SizeType hits[4] = {0u, 0u, 0u, 0u};
        for (const auto& lambda: roots.data->eigenvalues) {
            const double re = lambda.real_part().get_d();
            const double im = lambda.imaginary_part().get_d();
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(re) < 1e-8);
            for (SizeType i = 0u; i != 4u; ++i) {
                if (std::abs(im - expected[i]) < 1e-8) {
                    ++hits[i];
                }
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          roots.data->eigenvalues.size() == 4u);
        for (SizeType i = 0u; i != 4u; ++i) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              hits[i] == 1u);
        }
    }
}

//! \brief Verify the invariant-subspace identity without diagonalizability.
//! \details A U = U B and U^T U = I follow from a complete leading
//! block partition in the real Schur theorem (Wilkinson, 1965).
template<class PR>
Void check_schur_invariant_prefix(
    const Matrix<FloatApproximation<PR>>& A,
    const SchurDecompositionData<ApproximateTag, PR>& factors,
    SizeType block_count, PR precision) {
    const auto subspace = factors.leading_invariant_subspace(
        block_count, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      subspace.has_value());
    if (!subspace) {
        return;
    }
    const SizeType n = A.row_size();
    const SizeType k = subspace->basis.column_size();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      k > 0u && k <= n &&
                                          subspace->basis.row_size() == n &&
                                          subspace->restriction.row_size() == k &&
                                          subspace->restriction.column_size() == k);
    const Matrix<FloatApproximation<PR>> action = A * subspace->basis;
    const Matrix<FloatApproximation<PR>> represented =
        subspace->basis * subspace->restriction;
    const Matrix<FloatApproximation<PR>> gram =
        transpose(subspace->basis) * subspace->basis;
    const Matrix<FloatApproximation<PR>> compressed =
        transpose(subspace->basis) * action;
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs((action[row][col] - represented[row][col]).get_d()) <
                                                  1e-8);
        }
    }
    for (SizeType row = 0u; row != k; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(gram[row][col].get_d() -
                                                       (row == col ? 1.0 : 0.0)) < 1e-8 &&
                                                  std::abs((compressed[row][col] -
                                                            subspace->restriction[row][col])
                                                               .get_d()) < 1e-8);
        }
    }
}

//! \brief Defective, nonreal and malformed Schur prefix cases.
template<class PR>
Void test_leading_invariant_subspaces(PR precision) {
    using AX = FloatApproximation<PR>;
    const AX zero_value(0u, precision);
    SchurDecomposition<ApproximateTag, PR> solver(precision);

    // A defective 3x3 Jordan block has just ONE independent
    // eigenvector, yet three nested invariant Schur prefixes.
    Matrix<AX> jordan(3u, 3u, zero_value);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = AX(2u, precision);
    }
    jordan[0u][1u] = AX(1u, precision);
    jordan[1u][2u] = AX(1u, precision);
    const auto defective = solver(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == SchurStatus::SUCCESS &&
                                          defective.data.has_value());
    if (defective.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          defective.data->block_sizes.size() == 3u);
        for (SizeType blocks = 1u; blocks <= 3u; ++blocks) {
            check_schur_invariant_prefix(jordan, *defective.data,
                                         blocks, precision);
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !defective.data->leading_invariant_subspace(0u, precision) &&
                                              !defective.data->leading_invariant_subspace(4u, precision));

        // The partition is checked independently, not trusted blindly.
        auto malformed = *defective.data;
        malformed.block_sizes = {1u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !malformed.leading_invariant_subspace(1u, precision));
        malformed.block_sizes = {1u, 0u, 2u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !malformed.leading_invariant_subspace(1u, precision));
    }

    // A 2x2 rotation has NO invariant real line. It is one
    // indivisible real Schur block with conjugate eigenvalues.
    Matrix<AX> rotation(2u, 2u, zero_value);
    rotation[0u][1u] = AX(-1, precision);
    rotation[1u][0u] = AX(1u, precision);
    const auto nonreal = solver(rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      nonreal.status == SchurStatus::SUCCESS &&
                                          nonreal.data.has_value());
    if (nonreal.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          nonreal.data->block_sizes.size() == 1u &&
                                              nonreal.data->block_sizes[0u] == 2u);
        check_schur_invariant_prefix(rotation, *nonreal.data, 1u, precision);
        auto invalid = *nonreal.data;
        invalid.block_sizes = {1u, 1u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !invalid.leading_invariant_subspace(1u, precision));
    }

    // Fully coupled 3x3, orthogonally reduced by Schur. A first
    // block may have width 1 or 2; either is invariant, but an
    // incomplete pair is NOT. Also verify the whole space.
    const Int coefficients[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<AX> mixed(3u, 3u, zero_value);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            mixed[row][col] = AX(coefficients[row][col], precision);
        }
    }
    const auto mixed_schur = solver(mixed);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      mixed_schur.status == SchurStatus::SUCCESS &&
                                          mixed_schur.data.has_value());
    if (mixed_schur.data) {
        const auto& factors = *mixed_schur.data;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          factors.block_sizes.size() == 2u);
        check_schur_invariant_prefix(mixed, factors, 1u, precision);
        check_schur_invariant_prefix(mixed, factors, 2u, precision);

        SizeType pair_start = 0u;
        for (const auto width: factors.block_sizes) {
            if (width == 2u) {
                break;
            }
            pair_start += width;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          pair_start < 3u);
        auto split = factors;
        split.block_sizes = {1u, 1u, 1u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !split.leading_invariant_subspace(pair_start + 1u, precision));
    }
}

//! \brief Reorder adjacent Schur blocks and select nonleading subspaces.
//! \details Small Sylvester exchanges follow orthogonal real Schur
//! reordering (Bai-Demmel, LAPACK Working Note 54 / DTREXC).
template<class PR>
Void test_reordered_schur_subspaces(PR precision) {
    using AX = FloatApproximation<PR>;
    const AX zero_value(0u, precision);

    // Two distinct 1x1 blocks. Swapping their invariant graph
    // must expose the nonleading eigenvalue 5 as a leading line.
    Matrix<AX> real(2u, 2u, zero_value);
    real[0u][0u] = AX(2u, precision);
    real[0u][1u] = AX(1u, precision);
    real[1u][1u] = AX(5u, precision);
    const SchurDecompositionData<ApproximateTag, PR> real_factors{
        Matrix<AX>::identity(2u, precision), real, {1u, 1u}
    };
    const std::vector<SizeType> swap_two{1u, 0u};
    const auto swapped = real_factors.reorder_blocks(swap_two, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      swapped.has_value());
    if (swapped) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          swapped->block_sizes.size() == 2u &&
                                              std::abs((swapped->quasi_triangular[0u][0u] -
                                                        AX(5u, precision))
                                                           .get_d()) < 1e-8);
        check_schur_invariant_prefix(real, *swapped, 1u, precision);
        check_schur_invariant_prefix(real, *swapped, 2u, precision);
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      std::abs((real_factors.quasi_triangular[0u][0u] -
                                                AX(2u, precision))
                                                   .get_d()) < 1e-8);

    const std::vector<SizeType> duplicate{0u, 0u};
    const std::vector<SizeType> wrong_size{0u};
    const std::vector<SizeType> out_of_range{0u, 2u};
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !real_factors.reorder_blocks(duplicate, precision) &&
                                          !real_factors.reorder_blocks(wrong_size, precision) &&
                                          !real_factors.reorder_blocks(out_of_range, precision));

    // Equal diagonal eigenvalues with a nonzero coupling give a
    // SINGULAR Sylvester equation. Never certify a block swap.
    Matrix<AX> repeated(real);
    repeated[1u][1u] = AX(2u, precision);
    const SchurDecompositionData<ApproximateTag, PR> repeated_factors{
        Matrix<AX>::identity(2u, precision), repeated, {1u, 1u}
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !repeated_factors.reorder_blocks(swap_two, precision));

    // Interleaved block types 1x1, 2x2 and 1x1. Reorder to
    // last scalar / conjugate pair / first scalar, traversing
    // all combinations of adjacent 1x1 and 2x2 exchanges.
    Matrix<AX> mixed(4u, 4u, zero_value);
    mixed[0u][0u] = AX(7u, precision);
    mixed[1u][2u] = AX(-3, precision);
    mixed[2u][1u] = AX(3u, precision);
    mixed[3u][3u] = AX(9u, precision);
    mixed[0u][1u] = AX(2u, precision);
    mixed[0u][2u] = AX(-1, precision);
    mixed[0u][3u] = AX(3u, precision);
    mixed[1u][3u] = AX(1u, precision);
    mixed[2u][3u] = AX(-2, precision);
    const SchurDecompositionData<ApproximateTag, PR> mixed_factors{
        Matrix<AX>::identity(4u, precision), mixed, {1u, 2u, 1u}
    };
    const std::vector<SizeType> reversed{2u, 1u, 0u};
    const auto mixed_reordered =
        mixed_factors.reorder_blocks(reversed, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      mixed_reordered.has_value());
    if (mixed_reordered) {
        const auto& data = *mixed_reordered;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.block_sizes.size() == 3u &&
                                              data.block_sizes[0u] == 1u &&
                                              data.block_sizes[1u] == 2u &&
                                              data.block_sizes[2u] == 1u &&
                                              std::abs((data.quasi_triangular[0u][0u] -
                                                        AX(9u, precision))
                                                           .get_d()) < 1e-8 &&
                                              std::abs((data.quasi_triangular[3u][3u] -
                                                        AX(7u, precision))
                                                           .get_d()) < 1e-8);
        for (SizeType k = 1u; k <= 3u; ++k) {
            check_schur_invariant_prefix(mixed, data, k, precision);
        }
    }

    // Two different conjugate pairs with a nonzero coupling.
    // Neither 2x2 block may be split by the swap.
    Matrix<AX> pairs(4u, 4u, zero_value);
    pairs[0u][1u] = AX(-1, precision);
    pairs[1u][0u] = AX(1u, precision);
    pairs[2u][3u] = AX(-3, precision);
    pairs[3u][2u] = AX(3u, precision);
    pairs[0u][2u] = AX(1u, precision);
    pairs[0u][3u] = AX(-2, precision);
    pairs[1u][2u] = AX(3u, precision);
    pairs[1u][3u] = AX(1u, precision);
    const SchurDecompositionData<ApproximateTag, PR> pair_factors{
        Matrix<AX>::identity(4u, precision), pairs, {2u, 2u}
    };
    const auto pair_reordered =
        pair_factors.reorder_blocks(swap_two, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      pair_reordered.has_value());
    if (pair_reordered) {
        const auto& data = *pair_reordered;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.block_sizes.size() == 2u &&
                                              data.block_sizes[0u] == 2u && data.block_sizes[1u] == 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            const SizeType k = 2u * i;
            const AX disc =
                sqr(data.quasi_triangular[k][k] -
                    data.quasi_triangular[k + 1u][k + 1u]) +
                AX(4u, precision) * data.quasi_triangular[k][k + 1u] *
                    data.quasi_triangular[k + 1u][k];
            const double imaginary = std::sqrt(-disc.get_d()) / 2.0;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              disc.get_d() < 0.0 &&
                                                  std::abs(imaginary - (i == 0u ? 3.0 : 1.0)) < 1e-8);
        }
        check_schur_invariant_prefix(pairs, data, 1u, precision);
        check_schur_invariant_prefix(pairs, data, 2u, precision);
    }

    // Actual Francis-computed Schur factors, not only synthetic
    // already-triangular matrices: reorder a 3x3 with spectrum
    // {9,-3i,+3i} and verify the first invariant subspace.
    const Int entries[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<AX> coupled(3u, 3u, zero_value);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            coupled[row][col] = AX(entries[row][col], precision);
        }
    }
    const auto schur =
        SchurDecomposition<ApproximateTag, PR>(precision)(coupled);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      schur.status == SchurStatus::SUCCESS && schur.data.has_value());
    if (schur.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          schur.data->block_sizes.size() == 2u);
        const auto reordered =
            schur.data->reorder_blocks(swap_two, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          reordered.has_value());
        if (reordered) {
            check_schur_invariant_prefix(
                coupled, *reordered, 1u, precision);
            check_schur_invariant_prefix(
                coupled, *reordered, 2u, precision);
        }
    }
}

//! \brief Check a selected Schur invariant subspace against the original A.
template<class PR>
Void check_selected_schur_subspace(
    const Matrix<FloatApproximation<PR>>& A,
    const std::optional<SchurInvariantSubspaceData<ApproximateTag, PR>>&
        selected,
    SizeType required_dimension) {
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      selected.has_value());
    if (!selected) {
        return;
    }
    const SizeType n = A.row_size();
    const SizeType k = selected->basis.column_size();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      k == required_dimension && selected->basis.row_size() == n &&
                                          selected->restriction.row_size() == k &&
                                          selected->restriction.column_size() == k);
    const Matrix<FloatApproximation<PR>> action =
        A * selected->basis;
    const Matrix<FloatApproximation<PR>> represented =
        selected->basis * selected->restriction;
    const Matrix<FloatApproximation<PR>> gram =
        transpose(selected->basis) * selected->basis;
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs((action[row][col] -
                                                        represented[row][col])
                                                           .get_d()) < 1e-8);
        }
    }
    for (SizeType row = 0u; row != k; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(gram[row][col].get_d() -
                                                       (row == col ? 1.0 : 0.0)) < 1e-8);
        }
    }
}

//! \brief Select complete conjugate-closed spectral groups in real Schur.
template<class PR>
Void test_selected_schur_spectral_groups(PR precision) {
    using AX = FloatApproximation<PR>;
    const AX zero(0u, precision);
    const AX half = AX(1u, precision) / AX(2u, precision);

    // Three coupled blocks: real 7, conjugates +/-3i, and real 9.
    // The upper couplings make the nonleading invariant subspaces
    // nontrivial: their bases cannot be read as coordinate columns.
    Matrix<AX> A(4u, 4u, zero);
    A[0u][0u] = AX(7u, precision);
    A[1u][2u] = AX(-3, precision);
    A[2u][1u] = AX(3u, precision);
    A[3u][3u] = AX(9u, precision);
    A[0u][1u] = AX(2u, precision);
    A[0u][2u] = AX(-1, precision);
    A[0u][3u] = AX(3u, precision);
    A[1u][3u] = AX(1u, precision);
    A[2u][3u] = AX(-2, precision);
    const SchurDecompositionData<ApproximateTag, PR> factors{
        Matrix<AX>::identity(4u, precision), A, {1u, 2u, 1u}
    };

    // Explicit selection uses block IDs, NOT individual complex roots.
    check_selected_schur_subspace(A,
                                  factors.selected_invariant_subspace({1u}, precision), 2u);
    check_selected_schur_subspace(A,
                                  factors.selected_invariant_subspace({2u}, precision), 1u);
    check_selected_schur_subspace(A,
                                  factors.selected_invariant_subspace({0u, 2u}, precision), 2u);
    check_selected_schur_subspace(A,
                                  factors.selected_invariant_subspace({2u, 1u, 0u}, precision), 4u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !factors.selected_invariant_subspace({}, precision) &&
                                          !factors.selected_invariant_subspace({1u, 1u}, precision) &&
                                          !factors.selected_invariant_subspace({3u}, precision));

    // A real-axis disk is closed under conjugation; +/-3i are
    // selected TOGETHER without any complex matrix operations.
    const auto conjugate_pair = factors.invariant_subspace_in_real_disk(
        zero, AX(4u, precision), precision);
    check_selected_schur_subspace(A, conjugate_pair, 2u);
    if (conjugate_pair) {
        const auto& B = conjugate_pair->restriction;
        const AX block_trace = B[0u][0u] + B[1u][1u];
        const AX block_determinant = B[0u][0u] * B[1u][1u] -
                                     B[0u][1u] * B[1u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          std::abs(block_trace.get_d()) < 1e-8 &&
                                              std::abs((block_determinant - AX(9u, precision)).get_d()) < 1e-8);
    }
    check_selected_schur_subspace(A,
                                  factors.invariant_subspace_in_real_disk(
                                      AX(9u, precision), half, precision),
                                  1u);
    check_selected_schur_subspace(A,
                                  factors.invariant_subspace_in_real_disk(
                                      AX(8u, precision), AX(2u, precision), precision),
                                  2u);
    check_selected_schur_subspace(A,
                                  factors.invariant_subspace_in_real_disk(
                                      zero, AX(20u, precision), precision),
                                  4u);

    // A boundary is INCONCLUSIVE, not a guessed eigenvalue count.
    // The radius 3 touches the conjugate pair, and the disk about
    // 8 of radius 1 touches both real roots 7 and 9.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !factors.invariant_subspace_in_real_disk(
                                          zero, AX(3u, precision), precision) &&
                                          !factors.invariant_subspace_in_real_disk(
                                              AX(8u, precision), AX(1u, precision), precision) &&
                                          !factors.invariant_subspace_in_real_disk(
                                              zero, AX(1u, precision), precision) &&
                                          !factors.invariant_subspace_in_real_disk(
                                              zero, zero, precision) &&
                                          !factors.invariant_subspace_in_real_disk(
                                              zero, AX(-1, precision), precision));

    // Splitting a 2x2 real Schur block via forged metadata must
    // be rejected. No root sorting or hidden scalarization.
    auto invalid = factors;
    invalid.block_sizes = {1u, 1u, 1u, 1u};
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !invalid.invariant_subspace_in_real_disk(
                                          zero, AX(4u, precision), precision));

    // The source factorization is unchanged by extraction/reordering.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      factors.block_sizes.size() == 3u &&
                                          factors.block_sizes[0u] == 1u &&
                                          factors.block_sizes[1u] == 2u &&
                                          factors.block_sizes[2u] == 1u &&
                                          std::abs((factors.quasi_triangular[0u][0u] -
                                                    AX(7u, precision))
                                                       .get_d()) < 1e-8);

    // A defective Jordan block: the selected disk contains all
    // three repeated roots, so its FULL real invariant subspace
    // exists. An arbitrary selected block swap of repeated roots
    // is singular in Sylvester and must be inconclusive.
    Matrix<AX> jordan(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = AX(2u, precision);
    }
    jordan[0u][1u] = AX(1u, precision);
    jordan[1u][2u] = AX(1u, precision);
    const SchurDecompositionData<ApproximateTag, PR> jordan_factors{
        Matrix<AX>::identity(3u, precision), jordan, {1u, 1u, 1u}
    };
    check_selected_schur_subspace(jordan,
                                  jordan_factors.invariant_subspace_in_real_disk(
                                      AX(2u, precision), half, precision),
                                  3u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !jordan_factors.selected_invariant_subspace({1u}, precision));

    // Exercise the same selection against Q,T produced by Francis
    // rather than only against a supplied synthetic Schur matrix.
    const Int coefficients[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<AX> dense(3u, 3u, zero);
    for (SizeType row = 0u; row != 3u; ++row) {
        for (SizeType col = 0u; col != 3u; ++col) {
            dense[row][col] = AX(coefficients[row][col], precision);
        }
    }
    const auto schur =
        SchurDecomposition<ApproximateTag, PR>(precision)(dense);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      schur.status == SchurStatus::SUCCESS && schur.data.has_value());
    if (schur.data) {
        check_selected_schur_subspace(dense,
                                      schur.data->invariant_subspace_in_real_disk(
                                          zero, AX(4u, precision), precision),
                                      2u);
        check_selected_schur_subspace(dense,
                                      schur.data->invariant_subspace_in_real_disk(
                                          AX(9u, precision), half, precision),
                                      1u);
    }
}

//! \brief Malformed factor data and extreme matrices are rejected, not trusted.
template<class PR>
Void test_malformed_and_extreme_inputs(PR precision) {
    using AX = FloatApproximation<PR>;
    using Data = SchurDecompositionData<ApproximateTag, PR>;
    const AX zero(0u, precision);
    const AX one(1u, precision);
    auto& ctx = AlgebraTesting::context();

    // Entry checks of the solver itself.
    SchurDecomposition<ApproximateTag, PR> solver(precision);
    Matrix<AX> empty(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(empty).status == SchurStatus::UNSUPPORTED_DIMENSION);
    // Zero-order factor data is rejected by every accessor.
    {
        const Data empty_factors{Matrix<AX>(0u, 0u, zero), Matrix<AX>(0u, 0u, zero), {}};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !empty_factors.leading_invariant_subspace(1u, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !empty_factors.reorder_blocks({}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !empty_factors.selected_invariant_subspace({0u}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !empty_factors.invariant_subspace_in_real_disk(one, one, precision));
    }
    // A block wider than the remaining rows, and a partition that does
    // not exhaust the matrix, are rejected by reorder and disk selection.
    {
        const Data wide{
            Matrix<AX>::identity(2u, precision), Matrix<AX>(2u, 2u, zero), {1u, 2u}
        };
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !wide.reorder_blocks({0u, 1u}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !wide.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        const Data short_partition{Matrix<AX>::identity(2u, precision), Matrix<AX>(2u, 2u, zero), {1u}};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !short_partition.reorder_blocks({0u}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !short_partition.blocks_in_real_disk(zero, one, precision));
    }
    Matrix<AX> rectangular(2u, 3u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)solver(rectangular));

    // A valid tiny Schur form: T = diag(1, 3), Q = I, blocks {1, 1}.
    Matrix<AX> T(2u, 2u, zero);
    T[0u][0u] = one;
    T[1u][1u] = AX(3u, precision);
    const Data good{
        Matrix<AX>::identity(2u, precision), T, {1u, 1u}
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, good.leading_invariant_subspace(1u, precision).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, good.reorder_blocks({0u, 1u}, precision).has_value());

    // leading_invariant_subspace rejects inconsistent shapes and partitions.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.leading_invariant_subspace(0u, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.leading_invariant_subspace(3u, precision));
    {
        auto bad = good;
        bad.orthogonal = Matrix<AX>(2u, 3u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.leading_invariant_subspace(1u, precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular = Matrix<AX>(3u, 2u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.leading_invariant_subspace(1u, precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular = Matrix<AX>(2u, 3u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.leading_invariant_subspace(1u, precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {3u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.leading_invariant_subspace(1u, precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {1u, 1u, 1u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.leading_invariant_subspace(1u, precision));
    }

    // reorder_blocks rejects bad orders and malformed factors.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.reorder_blocks({0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.reorder_blocks({0u, 0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.reorder_blocks({0u, 5u}, precision));
    {
        auto bad = good;
        bad.orthogonal = Matrix<AX>(2u, 3u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular = Matrix<AX>(3u, 2u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular = Matrix<AX>(2u, 3u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({}, precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {1u, 3u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {2u};
        bad.quasi_triangular[0u][1u] = one;
        bad.quasi_triangular[1u][0u] = one;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u}, precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular[0u][0u] = AX(AX::RawType::nan(precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
    }

    {
        auto bad = good;
        bad.orthogonal[0u][0u] = AX(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));

        // A zero operator makes the reconstruction exact for any basis,
        // so the orthogonality check must reject it independently.
        bad.quasi_triangular = Matrix<AX>(2u, 2u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
        if constexpr (std::is_same_v<PR, DoublePrecision>) {
            bad.orthogonal[0u][0u] = pow(AX(2u, precision), 600);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
        }
    }

    // selected_invariant_subspace rejects empty, oversized and duplicate selections.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.selected_invariant_subspace({}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.selected_invariant_subspace({0u, 1u, 2u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.selected_invariant_subspace({1u, 1u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.selected_invariant_subspace({3u}, precision));

    // invariant_subspace_in_real_disk validation.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      good.invariant_subspace_in_real_disk(one, AX(10u, precision), precision).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !good.invariant_subspace_in_real_disk(AX(AX::RawType::nan(precision)), one, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !good.invariant_subspace_in_real_disk(one, AX(AX::RawType::nan(precision)), precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !good.invariant_subspace_in_real_disk(one, zero, precision));
    {
        auto bad = good;
        bad.quasi_triangular = rectangular;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.blocks_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        auto bad = good;
        bad.orthogonal = Matrix<AX>(2u, 3u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        auto bad = good;
        bad.quasi_triangular[0u][0u] = AX(AX::RawType::nan(precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {3u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        auto bad = good;
        bad.block_sizes = {2u};
        bad.quasi_triangular[0u][1u] = one;
        bad.quasi_triangular[1u][0u] = one;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }
    {
        // The opposite signs alone are insufficient: [[1,-1],[1,5]] has real roots 3 +/- sqrt(3).
        auto bad = good;
        bad.block_sizes = {2u};
        bad.quasi_triangular[0u][1u] = -one;
        bad.quasi_triangular[1u][0u] = one;
        bad.quasi_triangular[1u][1u] = AX(5u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.blocks_in_real_disk(one, AX(10u, precision), precision));
    }
    // A disk containing no eigenvalue selects nothing.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !good.invariant_subspace_in_real_disk(AX(100u, precision), one, precision));

    // Non-finite orthogonal or triangular entries are rejected by the
    // subspace selectors, the reorder and the disk selection.
    {
        auto bad = good;
        bad.orthogonal[0u][0u] = AX(AX::RawType::nan(precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.selected_invariant_subspace({0u}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({0u, 1u}, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !bad.invariant_subspace_in_real_disk(one, AX(10u, precision), precision));
    }

    // The trailing real pair has eigenvalues -1 and 1. Wilkinson's
    // selected shift is exactly 1, equal to the leading scalar block.
    // The first shifted QR column is therefore identically zero:
    // skipping that rank-deficient Householder column must preserve
    // the complete Schur factorization.
    {
        Matrix<AX> rank_deficient_shift(3u, 3u, zero);
        rank_deficient_shift[0u][0u] = one;
        rank_deficient_shift[1u][2u] = one;
        rank_deficient_shift[2u][1u] = one;
        const auto rank_deficient_result = solver(rank_deficient_shift);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          rank_deficient_result.status == SchurStatus::SUCCESS &&
                                              rank_deficient_result.data.has_value());
        if (rank_deficient_result.data) {
            const auto& data = *rank_deficient_result.data;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              data.block_sizes.size() == 3u &&
                                                  data.block_sizes[0u] == 1u &&
                                                  data.block_sizes[1u] == 1u &&
                                                  data.block_sizes[2u] == 1u);
            const Matrix<AX> aq = rank_deficient_shift * data.orthogonal;
            const Matrix<AX> qt = data.orthogonal * data.quasi_triangular;
            const Matrix<AX> gram = transpose(data.orthogonal) * data.orthogonal;
            for (SizeType i = 0u; i != 3u; ++i) {
                for (SizeType j = 0u; j != 3u; ++j) {
                    const double defect = std::abs((aq[i][j] - qt[i][j]).get_d());
                    const double orthogonality =
                        std::abs(gram[i][j].get_d() - (i == j ? 1.0 : 0.0));
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      defect < 1e-8 && orthogonality < 1e-8);
                }
            }
        }
    }

    // A trailing conjugate pair with an above-tolerance subdiagonal and
    // a below-tolerance one above it takes the double-deflation arm.
    // The tiny coupling is below the deflation tolerance at both
    // supported precisions.
    {
        Matrix<AX> A(3u, 3u, zero);
        A[0u][0u] = AX(5u, precision);
        A[0u][1u] = one;
        A[1u][0u] = AX(ExactDouble(1e-30), precision);
        A[1u][2u] = one;
        A[2u][1u] = -one;
        const auto dd = solver(A);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, dd.status == SchurStatus::SUCCESS && dd.data.has_value());
        if (dd.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, dd.data->block_sizes.size() == 2u &&
                                                       dd.data->block_sizes[0u] == 1u && dd.data->block_sizes[1u] == 2u);
        }
    }

    // A large Sylvester solution makes the two normalized graph
    // columns nearly dependent. The trailing conjugate block is valid,
    // but reordering must reject the unresolved change of basis.
    {
        const AX extent(ExactDouble(std::ldexp(1.0, 100)), precision);
        Matrix<AX> strongly_coupled(3u, 3u, zero);
        strongly_coupled[0u][0u] = AX(2u, precision);
        strongly_coupled[0u][1u] = -extent;
        strongly_coupled[0u][2u] = AX(-3, precision) * extent;
        strongly_coupled[1u][2u] = -one;
        strongly_coupled[2u][1u] = one;
        const Data factors{
            Matrix<AX>::identity(3u, precision), strongly_coupled, {1u, 2u}
        };
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.reorder_blocks({1u, 0u}, precision));
    }

    // A disk can be much larger than the conjugate block. Its scale
    // must not erase the negative discriminant of that block.
    const AX wide_radius(ExactDouble(std::ldexp(1.0, 601)), precision);
    Matrix<AX> rotation(2u, 2u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;
    Data rotation_factors{Matrix<AX>::identity(2u, precision), rotation, {2u}};
    const std::vector<SizeType> conjugate_block{0u};
    const auto contains_pair = [&](const AX& radius) {
        return rotation_factors.blocks_in_real_disk(zero, radius, precision) == conjugate_block;
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains_pair(wide_radius));
    const AX large_entry(ExactDouble(std::ldexp(1.0, 600)), precision);
    rotation_factors.quasi_triangular = large_entry * rotation;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains_pair(wide_radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !contains_pair(large_entry));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !contains_pair(large_entry / AX(2u, precision)));

    // Opposite orientation gives the same pair. Setting either
    // coupling to zero gives a real defective block instead.
    rotation_factors.quasi_triangular = -rotation;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains_pair(wide_radius));
    rotation_factors.quasi_triangular[0u][1u] = zero;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !contains_pair(wide_radius));
    rotation_factors.quasi_triangular = rotation;
    rotation_factors.quasi_triangular[1u][0u] = zero;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !contains_pair(wide_radius));

    const Data empty_factors{Matrix<AX>(0u, 0u, zero), Matrix<AX>(0u, 0u, zero), {}};
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !empty_factors.blocks_in_real_disk(zero, one, precision));
    auto wrong_rows = good;
    wrong_rows.orthogonal = Matrix<AX>(1u, 2u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !wrong_rows.blocks_in_real_disk(zero, one, precision));

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        const AX huge = pow(AX(2u, precision), 600);
        const AX half_huge = pow(AX(2u, precision), 511);
        const auto whole_disk = good.invariant_subspace_in_real_disk(one, huge, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, whole_disk && whole_disk->basis.column_size() == 2u);
        // Both roots are outside this small far-away disk.
        {
            auto distant = good;
            distant.quasi_triangular[1u][1u] = half_huge;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !distant.invariant_subspace_in_real_disk(-half_huge, one, precision));
        }
        Matrix<AX> big(3u, 3u, zero);
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                big[i][j] = huge;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(big).status == SchurStatus::INCONCLUSIVE);
        Matrix<AX> big4(4u, 4u, huge);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(big4).status == SchurStatus::INCONCLUSIVE);
        // A column whose reflector norm overflows is inconclusive.
        {
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = one;
            A[0u][1u] = one;
            A[0u][2u] = one;
            A[1u][0u] = AX(1e154, precision);
            A[1u][1u] = one;
            A[1u][2u] = one;
            A[2u][1u] = one;
            A[2u][2u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // A reflector update that overflows T is inconclusive.
        {
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = one;
            A[1u][1u] = AX(1e154, precision);
            A[2u][0u] = AX(9.4e153, precision);
            A[2u][1u] = AX(1e154, precision);
            A[2u][2u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // An overflowing trailing discriminant is inconclusive.
        {
            Matrix<AX> A(2u, 2u, zero);
            A[0u][0u] = AX(9e153, precision);
            A[0u][1u] = one;
            A[1u][0u] = AX(1e154, precision);
            A[1u][1u] = AX(-9e153, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // An overflowing eigenvector norm in the 2x2 finish is inconclusive.
        {
            Matrix<AX> A(2u, 2u, zero);
            A[0u][0u] = one;
            A[0u][1u] = AX(1.5e154, precision);
            A[1u][0u] = AX(1e141, precision);
            A[1u][1u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // The trailing 2x2 block has finite real eigenvalues and an
        // above-tolerance subdiagonal. Its Wilkinson shift is O(1e145),
        // while the first shifted QR column is O(1e155): squaring this
        // finite column overflows binary64 and must be rejected.
        {
            Matrix<AX> shifted_qr_overflow(3u, 3u, zero);
            shifted_qr_overflow[0u][0u] = AX(ExactDouble(1e155), precision);
            shifted_qr_overflow[1u][2u] = AX(ExactDouble(1e145), precision);
            shifted_qr_overflow[2u][1u] = AX(ExactDouble(1e145), precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              solver(shifted_qr_overflow).status ==
                                                  SchurStatus::INCONCLUSIVE);
        }

        // The trailing [[2,2],[1,1]] block has real eigenvalues
        // 0 and 3, with the Wilkinson shift selecting exactly zero.
        // The shifted first column is a positive binary64 subnormal
        // norm: it survives the zero-norm check, but its Householder
        // beta = 2/vnorm overflows and makes the accumulated Q
        // nonfinite. Schur must reject that QR factorization.
        {
            Matrix<AX> subnormal_qr(3u, 3u, zero);
            subnormal_qr[0u][0u] = AX(ExactDouble(1e-155), precision);
            subnormal_qr[1u][1u] = AX(2u, precision);
            subnormal_qr[1u][2u] = AX(2u, precision);
            subnormal_qr[2u][1u] = one;
            subnormal_qr[2u][2u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                ctx, solver(subnormal_qr).status == SchurStatus::INCONCLUSIVE);
        }

        // An overflowing QR reflector on the shifted matrix is inconclusive.
        {
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = AX(1e154, precision);
            A[1u][1u] = one;
            A[1u][2u] = one;
            A[2u][1u] = AX(1e141, precision);
            A[2u][2u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // An overflowing Francis double-shift column is inconclusive.
        {
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = AX(1.5e154, precision);
            A[1u][0u] = AX(1e141, precision);
            A[1u][1u] = one;
            A[1u][2u] = one;
            A[2u][1u] = AX(-1e141, precision);
            A[2u][2u] = one;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        {
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = AX(1e154, precision);
            A[0u][1u] = AX(1e154, precision);
            A[0u][2u] = AX(1e154, precision);
            A[1u][0u] = AX(1e141, precision);
            A[1u][1u] = AX(1e154, precision);
            A[1u][2u] = AX(1e154, precision);
            A[2u][1u] = AX(-1e141, precision);
            A[2u][2u] = AX(1e154, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // A dense matrix near the reflector overflow threshold keeps the
        // Hessenberg reduction finite, but the single-shift QR step forms a
        // shifted column whose squared norm overflows in the QR reflector.
        {
            const AX s(ExactDouble(5e153), precision);
            Matrix<AX> A(3u, 3u, zero);
            A[0u][0u] = s;
            A[0u][1u] = s / AX(2u, precision);
            A[0u][2u] = s / AX(4u, precision);
            A[1u][0u] = s / AX(2u, precision);
            A[1u][1u] = s * AX(3u, precision) / AX(4u, precision);
            A[1u][2u] = s / AX(2u, precision);
            A[2u][0u] = s / AX(4u, precision);
            A[2u][1u] = s / AX(2u, precision);
            A[2u][2u] = s * AX(3u, precision) / AX(2u, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(A).status == SchurStatus::INCONCLUSIVE);
        }
        // A matrix whose QR iteration does not converge is inconclusive.
        Matrix<AX> cyclic(3u, 3u, zero);
        cyclic[0u][0u] = AX(2u, precision);
        cyclic[0u][1u] = one;
        cyclic[1u][1u] = AX(2u, precision);
        cyclic[1u][2u] = one;
        cyclic[2u][0u] = one;
        cyclic[2u][2u] = AX(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, solver(cyclic).status == SchurStatus::INCONCLUSIVE);
        // Reordering factors whose orthogonal factor overflows in the
        // swap, whose reconstruction overflows, or whose swapped 2x2
        // block loses its negative discriminant is rejected.
        {
            Matrix<AX> TT(3u, 3u, zero);
            TT[0u][0u] = one;
            TT[0u][1u] = one;
            TT[0u][2u] = one;
            TT[1u][1u] = one;
            TT[1u][2u] = one;
            TT[2u][1u] = AX(-1.0, precision);
            TT[2u][2u] = one;
            Matrix<AX> Q(3u, 3u, zero);
            Q[0u][0u] = AX(1.5e308, precision);
            Q[0u][1u] = AX(1.5e308, precision);
            Q[0u][2u] = AX(1.5e308, precision);
            Q[1u][1u] = one;
            Q[2u][2u] = one;
            const Data bad{
                Matrix<AX>(Q), TT, {1u, 2u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({1u, 0u}, precision));
        }
        {
            Matrix<AX> TT(2u, 2u, zero);
            TT[0u][0u] = one;
            TT[1u][1u] = AX(3u, precision);
            Matrix<AX> Q(2u, 2u, zero);
            Q[0u][0u] = AX(1e308, precision);
            Q[0u][1u] = AX(1e308, precision);
            Q[1u][0u] = one;
            Q[1u][1u] = one;
            const Data bad{
                Matrix<AX>(Q), TT, {1u, 1u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({1u, 0u}, precision));
        }
        {
            Matrix<AX> TT(3u, 3u, zero);
            TT[0u][0u] = AX(5u, precision);
            TT[0u][1u] = one;
            TT[0u][2u] = AX(0.5, precision);
            TT[1u][1u] = one;
            TT[1u][2u] = one;
            TT[2u][1u] = AX(-1e-17, precision);
            TT[2u][2u] = one;
            const Data bad{
                Matrix<AX>::identity(3u, precision), TT, {1u, 2u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !bad.reorder_blocks({1u, 0u}, precision));
        }
        // A finite diagonal Schur pair can overflow while assembling
        // the Sylvester coefficient A-B. The swap must be inconclusive.
        {
            Matrix<AX> overflow_pair(2u, 2u, zero);
            overflow_pair[0u][0u] = AX(ExactDouble(1e308), precision);
            overflow_pair[1u][1u] = AX(ExactDouble(-1e308), precision);
            const Data factors{
                Matrix<AX>::identity(2u, precision), overflow_pair, {1u, 1u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.reorder_blocks({1u, 0u}, precision));
        }

        // Two separate real Schur blocks have a finite, nonsingular
        // Sylvester coefficient, but its solution exceeds binary64.
        {
            Matrix<AX> overflow_solution(2u, 2u, zero);
            overflow_solution[0u][0u] = one;
            overflow_solution[0u][1u] = AX(ExactDouble(1e308), precision);
            overflow_solution[1u][1u] = AX(ExactDouble(1.125), precision);
            const Data factors{
                Matrix<AX>::identity(2u, precision), overflow_solution, {1u, 1u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.reorder_blocks({1u, 0u}, precision));
        }

        // In the 2x2--1x1 exchange, Gaussian elimination can overflow
        // the right-hand side even though all starting coefficients,
        // multipliers and pivots are finite and nonzero.
        {
            Matrix<AX> overflow_elimination(3u, 3u, zero);
            overflow_elimination[0u][1u] = -one;
            overflow_elimination[1u][0u] = one;
            overflow_elimination[2u][2u] = one;
            overflow_elimination[0u][2u] = AX(ExactDouble(1e308), precision);
            overflow_elimination[1u][2u] = AX(ExactDouble(1e308), precision);
            const Data factors{
                Matrix<AX>::identity(3u, precision), overflow_elimination, {2u, 1u}
            };
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.reorder_blocks({1u, 0u}, precision));
        }

        // A huge coupling that stays finite still reorders successfully.
        Matrix<AX> coupled(2u, 2u, zero);
        coupled[0u][0u] = one;
        coupled[1u][1u] = AX(3u, precision);
        coupled[0u][1u] = huge;
        const Data coupled_factors{
            Matrix<AX>::identity(2u, precision), coupled, {1u, 1u}
        };
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, coupled_factors.reorder_blocks({1u, 0u}, precision).has_value());
    }
}

template<class PR>
void test_schur_disk_scaling(PR precision) {
    using AX = FloatApproximation<PR>;
    using Data = SchurDecompositionData<ApproximateTag, PR>;
    auto& ctx = AlgebraTesting::context();
    const AX zero(0u, precision);
    const AX two_value(2u, precision);
    const AX three(3u, precision);
    const std::vector<SizeType> selected_pair{0u};
    for (const int exponent: {0, -600, 600}) {
        const AX unit(ExactDouble(std::ldexp(1.0, exponent)), precision);
        Matrix<AX> T(3u, 3u, zero);
        T[0u][1u] = -unit;
        T[1u][0u] = unit;
        T[2u][2u] = three * unit;
        const Data factors{
            Matrix<AX>::identity(3u, precision), T, {2u, 1u}
        };

        const auto inside = factors.blocks_in_real_disk(zero, two_value * unit, precision);
        if (inside != selected_pair) {
            ctx.inspect("binary exponent", exponent);
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, inside == selected_pair);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.blocks_in_real_disk(zero, unit, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !factors.blocks_in_real_disk(zero, unit / two_value, precision));
    }
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("schur_decomposition");
    suite.add("approximate real Schur and dense complex spectra",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_francis_two_pairs(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_francis_two_pairs(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_leading_invariant_subspaces(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_leading_invariant_subspaces(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_reordered_schur_subspaces(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_reordered_schur_subspaces(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_selected_schur_spectral_groups(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_selected_schur_spectral_groups(MultiplePrecision(80u)));
              });
    suite.add("malformed factors and extreme inputs", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_malformed_and_extreme_inputs(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_malformed_and_extreme_inputs(MultiplePrecision(80u)));
    });
    suite.add("real-centered disk selection across scales", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        test_schur_disk_scaling(dp);
        test_schur_disk_scaling(MultiplePrecision(80u));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
