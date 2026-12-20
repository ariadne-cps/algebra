/***************************************************************************
 *            tests/test_complex_eigen_decomposition.cpp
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

/** @file tests/test_complex_eigen_decomposition.cpp
 *  @brief Complex Schur eigenvectors, inverse bases and defective refusal.
 */
#include <cmath>
#include <limits>

#include "algebra/eigen_decomposition.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

template<class PR>
Void check_complex_factorization(const Matrix<FloatApproximation<PR>>& A,
                                 PR precision) {
    using X = FloatApproximation<PR>;
    using CX = Complex<X>;
    const SizeType n = A.row_size();
    const detail::ComplexEigenDecomposition<ApproximateTag, PR> solver(precision);
    // Compare the direct method with the shared-Schur overload: both
    // must construct a complete complex eigenbasis, and neither may
    // bypass the original-input residual and inverse-basis checks.
    const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      schur.status == SchurStatus::SUCCESS && schur.data.has_value());
    const auto result = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      result.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                          result.data.has_value());
    if (schur.data) {
        const auto reused = solver(A, *schur.data);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          reused.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                              reused.data.has_value());
        if (reused.data && result.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              reused.data->eigenvalues.size() == result.data->eigenvalues.size());
            for (SizeType k = 0u; k != result.data->eigenvalues.size(); ++k) {
                const auto& first = reused.data->eigenvalues[k];
                const auto& second = result.data->eigenvalues[k];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs((first.real_part() - second.real_part()).get_d()) < 1e-8 &&
                                                      std::abs((first.imaginary_part() - second.imaginary_part()).get_d()) < 1e-8);
            }
        }
    }
    if (!result.data) {
        return;
    }
    const auto& data = *result.data;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      data.eigenvalues.size() == n &&
                                          data.eigenvectors.row_size() == n &&
                                          data.eigenvectors.column_size() == n &&
                                          data.inverse_eigenvectors.row_size() == n &&
                                          data.inverse_eigenvectors.column_size() == n);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            CX action(X(0u, precision), X(0u, precision));
            CX inverse_left(X(0u, precision), X(0u, precision));
            CX inverse_right(X(0u, precision), X(0u, precision));
            for (SizeType k = 0u; k != n; ++k) {
                action += CX(A[i][k]) * data.eigenvectors[k][j];
                inverse_left += data.eigenvectors[i][k] *
                                data.inverse_eigenvectors[k][j];
                inverse_right += data.inverse_eigenvectors[i][k] *
                                 data.eigenvectors[k][j];
            }
            const CX residual = action -
                                data.eigenvalues[j] * data.eigenvectors[i][j];
            const double re = residual.real_part().get_d();
            const double im = residual.imaginary_part().get_d();
            const double left_real = inverse_left.real_part().get_d();
            const double left_imaginary = inverse_left.imaginary_part().get_d();
            const double right_real = inverse_right.real_part().get_d();
            const double right_imaginary = inverse_right.imaginary_part().get_d();
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(re) < 1e-8 && std::abs(im) < 1e-8 &&
                                                  std::abs(left_real - (i == j ? 1.0 : 0.0)) < 1e-8 &&
                                                  std::abs(left_imaginary) < 1e-8 &&
                                                  std::abs(right_real - (i == j ? 1.0 : 0.0)) < 1e-8 &&
                                                  std::abs(right_imaginary) < 1e-8);
        }
    }
}

template<class PR>
Void test_complex_diagonalization(PR precision) {
    using X = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = detail::ComplexEigenDecompositionStatus;
    const X zero(0u, precision);
    detail::ComplexEigenDecomposition<ApproximateTag, PR> solver(precision);

    Matrix<X> scalar(1u, 1u, zero);
    scalar[0u][0u] = X(7u, precision);
    check_complex_factorization(scalar, precision);

    // Real rotation: eigenvalues -i,+i and no complete REAL basis.
    Matrix<X> rotation(2u, 2u, zero);
    rotation[0u][1u] = X(-1, precision);
    rotation[1u][0u] = X(1u, precision);
    check_complex_factorization(rotation, precision);
    const auto rotation_result = solver(rotation);
    if (rotation_result.data) {
        const auto& eigenvalues = rotation_result.data->eigenvalues;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          eigenvalues.size() == 2u);
        if (eigenvalues.size() == 2u) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(eigenvalues[0u].real_part().get_d()) < 1e-8 &&
                                                  std::abs(eigenvalues[1u].real_part().get_d()) < 1e-8 &&
                                                  std::abs(eigenvalues[0u].imaginary_part().get_d() + 1.0) < 1e-8 &&
                                                  std::abs(eigenvalues[1u].imaginary_part().get_d() - 1.0) < 1e-8);
        }
    }

    // Fully connected, nonsymmetric real matrix with one real root
    // and a complex conjugate pair. Exact characteristic polynomial
    // is (lambda-9)(lambda^2+9).
    const Int three[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<X> a3(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            a3[i][j] = X(three[i][j], precision);
        }
    }
    check_complex_factorization(a3, precision);
    const auto a3_result = solver(a3);
    if (a3_result.data) {
        SizeType real_hits = 0u, negative_hits = 0u, positive_hits = 0u;
        for (const auto& lambda: a3_result.data->eigenvalues) {
            const double re = lambda.real_part().get_d();
            const double im = lambda.imaginary_part().get_d();
            if (std::abs(re - 9.0) < 1e-8 && std::abs(im) < 1e-8) {
                ++real_hits;
            } else if (std::abs(re) < 1e-8 && std::abs(im + 3.0) < 1e-8) {
                ++negative_hits;
            } else if (std::abs(re) < 1e-8 && std::abs(im - 3.0) < 1e-8) {
                ++positive_hits;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          real_hits == 1u && negative_hits == 1u && positive_hits == 1u);
    }

    // Two complex pairs in one fully connected real 4x4 matrix.
    // Exact characteristic polynomial (lambda^2+1)(lambda^2+9).
    const Int four[4][4] = {
        { 0,  0, -1, 2},
        { 0,  0, -2, 1},
        { 1,  2,  0, 0},
        {-2, -1,  0, 0}
    };
    Matrix<X> a4(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            a4[i][j] = X(four[i][j], precision);
        }
    }
    check_complex_factorization(a4, precision);

    // A dense nonsymmetric system with a simple REAL spectrum
    // also belongs to the complex-diagonalization domain.
    const Int real_entries[3][3] = {
        {6, 1, 0},
        {1, 3, 1},
        {0, 1, 0}
    };
    Matrix<X> a_real(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            a_real[i][j] = X(real_entries[i][j], precision);
        }
    }
    check_complex_factorization(a_real, precision);

    // A defective Jordan block has a repeated eigenvalue but no
    // full complex eigenbasis: never report numerical success.
    Matrix<X> jordan(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = X(2u, precision);
    }
    jordan[0u][1u] = X(1u, precision);
    jordan[1u][2u] = X(1u, precision);
    const auto defective = solver(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == Status::INCONCLUSIVE &&
                                          !defective.data.has_value());

    // The direct validated engine must certify the rotation independently.
    Matrix<VX> validated_rotation(2u, 2u, VX(0u, precision));
    validated_rotation[0u][1u] = VX(-1, precision);
    validated_rotation[1u][0u] = VX(1u, precision);
    const detail::ComplexEigenDecomposition<ValidatedTag, PR> validated(precision);
    const auto certified = validated(validated_rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified.status == Status::SUCCESS &&
                                          certified.data.has_value());

    Matrix<X> empty(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      solver(empty).status == Status::UNSUPPORTED_DIMENSION);
}

//! \brief Reject malformed Schur metadata without manufacturing an eigenbasis.
template<class PR>
Void test_invalid_complex_schur_factors(PR precision) {
    using X = FloatApproximation<PR>;
    using Raw = typename X::RawType;
    using Status = detail::ComplexEigenDecompositionStatus;
    Matrix<X> rotation(2u, 2u, X(0u, precision));
    rotation[0u][1u] = X(-1, precision);
    rotation[1u][0u] = X(1u, precision);
    const auto original = SchurDecomposition<ApproximateTag, PR>(precision)(rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      original.status == SchurStatus::SUCCESS && original.data.has_value());
    if (!original.data) {
        return;
    }
    const detail::ComplexEigenDecomposition<ApproximateTag, PR> solver(precision);
    auto reject = [&](const auto& factors) {
        const auto result = solver(rotation, factors);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == Status::INCONCLUSIVE && !result.data.has_value());
    };
    auto invalid_T = *original.data;
    invalid_T.quasi_triangular = Matrix<X>(1u, 1u, X(0u, precision));
    reject(invalid_T);
    auto invalid_Q = *original.data;
    invalid_Q.orthogonal = Matrix<X>(1u, 1u, X(0u, precision));
    reject(invalid_Q);
    auto empty = *original.data;
    empty.block_sizes.clear();
    reject(empty);
    auto width = *original.data;
    width.block_sizes = {3u};
    reject(width);
    auto incomplete = *original.data;
    incomplete.block_sizes = {1u};
    reject(incomplete);
    auto overfull = *original.data;
    overfull.block_sizes = {1u, 1u, 1u};
    reject(overfull);

    // Shared-factor entry points must reject an empty problem and every
    // nonfinite value before attempting complex back-substitution.
    Matrix<X> zero_order(0u, 0u, X(0u, precision));
    SchurDecompositionData<ApproximateTag, PR> empty_factors{
        Matrix<X>(0u, 0u, X(0u, precision)),
        Matrix<X>(0u, 0u, X(0u, precision)),
        {}};
    const auto unsupported = solver(zero_order, empty_factors);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unsupported.status == Status::UNSUPPORTED_DIMENSION &&
                                          !unsupported.data.has_value());

    Matrix<X> nonfinite_input(rotation);
    nonfinite_input[0u][0u] = X(Raw::nan(precision));
    const auto rejected_input = solver(nonfinite_input, *original.data);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_input.status == Status::INCONCLUSIVE &&
                                          !rejected_input.data.has_value());
    const auto rejected_direct = solver(nonfinite_input);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_direct.status == Status::INCONCLUSIVE &&
                                          !rejected_direct.data.has_value());

    // Nonfinite roots and subblocks are distinct malformed-metadata cases.
    Matrix<X> scalar(1u, 1u, X(0u, precision));
    scalar[0u][0u] = X(1u, precision);
    SchurDecompositionData<ApproximateTag, PR> nonfinite_root{
        Matrix<X>::identity(1u, precision),
        Matrix<X>(1u, 1u, X(Raw::inf(precision))),
        {1u}};
    const auto rejected_root = solver(scalar, nonfinite_root);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_root.status == Status::INCONCLUSIVE &&
                                          !rejected_root.data.has_value());

    auto nonfinite_pair = *original.data;
    nonfinite_pair.quasi_triangular[0u][0u] = X(Raw::nan(precision));
    reject(nonfinite_pair);

    // A zero or badly scaled similarity factor cannot manufacture valid
    // lifted eigenvectors from otherwise plausible Schur metadata.
    auto zero_Q = *original.data;
    zero_Q.orthogonal = Matrix<X>(2u, 2u, X(0u, precision));
    reject(zero_Q);
    auto nonorthogonal_Q = *original.data;
    nonorthogonal_Q.orthogonal[0u][0u] = X(2u, precision);
    reject(nonorthogonal_Q);
    auto overflowing_Q = *original.data;
    overflowing_Q.orthogonal[0u][0u] = X(Raw::inf(precision));
    reject(overflowing_Q);

    // Two distinct roots can still have an unusably ill-conditioned basis.
    // Keep the gap above the simple-spectrum threshold but below the
    // inverse-basis pivot threshold, so rejection occurs at that contract.
    const X epsilon(Raw::eps(precision));
    const X narrow_gap = X(384u, precision) * epsilon;
    Matrix<X> near_jordan(2u, 2u, X(0u, precision));
    near_jordan[0u][0u] = X(1u, precision);
    near_jordan[0u][1u] = X(1u, precision);
    near_jordan[1u][1u] = X(1u, precision) + narrow_gap;
    SchurDecompositionData<ApproximateTag, PR> ill_conditioned{
        Matrix<X>::identity(2u, precision), near_jordan, {1u, 1u}
    };
    const auto rejected_basis = solver(near_jordan, ill_conditioned);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_basis.status == Status::INCONCLUSIVE &&
                                          !rejected_basis.data.has_value());

    const X zero(0u, precision), one(1u, precision);
    const auto rejects = [&](const Matrix<X>& input, const auto& factors) {
        const auto result = solver(input, factors);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == Status::INCONCLUSIVE && !result.data);
    };
    // The last eigenvalue lies within the grouping tolerance of both
    // earlier representatives, whose gap exceeds that tolerance.
    const X half_gap = X(192u, precision) * epsilon;
    Matrix<X> ambiguous(3u, 3u, zero);
    ambiguous[0u][0u] = one - half_gap;
    ambiguous[1u][1u] = one + half_gap;
    ambiguous[2u][2u] = one;
    using Factors = SchurDecompositionData<ApproximateTag, PR>;
    rejects(ambiguous, Factors{
                           Matrix<X>::identity(3u, precision), ambiguous, {1u, 1u, 1u}
    });

    // Repeated roots enter the eigenspace fallback. Independently
    // reject a wrong reconstruction and a nonorthogonal factor even
    // when it is an exact similarity of the repeated diagonal.
    const Matrix<X> repeated = Matrix<X>::identity(2u, precision);
    auto perturbed = repeated;
    perturbed[0u][1u] = one;
    rejects(perturbed, Factors{
                           repeated, repeated, {1u, 1u}
    });
    rejects(repeated, Factors{
                          X(2u, precision) * repeated, repeated, {1u, 1u}
    });

    // A repeated zero eigenvalue makes the reconstruction residual
    // identically zero, so a nonfinite Gram matrix must fail on its own.
    const Matrix<X> null_operator(2u, 2u, zero);
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        Matrix<X> bad_gram(repeated);
        bad_gram[0u][0u] = pow(X(2u, precision), 600);
        rejects(null_operator, Factors{
                                   bad_gram, null_operator, {1u, 1u}
        });
    }
    auto nonfinite_repeated_basis = repeated;
    nonfinite_repeated_basis[0u][0u] = X(Raw::inf(precision));
    rejects(null_operator, Factors{
                               nonfinite_repeated_basis, null_operator, {1u, 1u}
    });

    // Reconstructing the zero matrix with this tiny false eigenvalue
    // passes the loose Schur residual tolerance. The separated third
    // root still requires a rank-one shifted matrix at the repeated zero
    // root, so the rank check must independently reject the factors.
    const Matrix<X> null_three(3u, 3u, zero);
    Matrix<X> false_root(null_three);
    false_root[2u][2u] = X(512u, precision) * epsilon;
    rejects(null_three, Factors{
                            Matrix<X>::identity(3u, precision), false_root, {1u, 1u, 1u}
    });

    // Opposite-sign eigenvalues can differ by more than the largest
    // finite binary64 value. Both this separated spectrum and its
    // repeated-root counterpart still have exact coordinate bases.
    const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        auto inconsistent = repeated;
        inconsistent[0u][0u] = extent;
        rejects(repeated, Factors{
                              repeated, inconsistent, {1u, 1u}
        });
    }
    Matrix<X> wide(3u, 3u, zero);
    wide[0u][0u] = -extent;
    wide[1u][1u] = one;
    wide[2u][2u] = extent;
    check_complex_factorization(wide, precision);
    wide[1u][1u] = extent;
    check_complex_factorization(wide, precision);
}

//! \brief Verify automatic real/complex dispatch through one public API.
template<class PR>
Void test_unified_eigen_decomposition(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Raw = typename AX::RawType;
    using Status = EigenDecompositionStatus;
    const AX zero(0u, precision);
    const EigenDecomposition<ApproximateTag, PR> solver(precision);

    // A symmetric matrix with only real eigenvalues must use
    // the real representation and must never allocate a
    // ComplexMatrix on the successful fast path.
    Matrix<AX> real_symmetric(2u, 2u, zero);
    real_symmetric[0u][0u] = AX(2u, precision);
    real_symmetric[1u][1u] = AX(3u, precision);
    real_symmetric[0u][1u] = AX(1u, precision);
    real_symmetric[1u][0u] = AX(1u, precision);
    const auto real_result = solver(real_symmetric);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_result.status == Status::SUCCESS &&
                                          real_result.real_data() != nullptr &&
                                          real_result.complex_data() == nullptr);

    // The same class is also used for matrices with nonreal
    // eigenvalues. These require complex vectors and inverse.
    Matrix<AX> rotation(2u, 2u, zero);
    rotation[0u][1u] = AX(-1, precision);
    rotation[1u][0u] = AX(1u, precision);
    const auto complex_result = solver(rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      complex_result.status == Status::SUCCESS &&
                                          complex_result.real_data() == nullptr &&
                                          complex_result.complex_data() != nullptr);

    if (complex_result.complex_data()) {
        const auto& data = *complex_result.complex_data();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          data.eigenvalues.size() == 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            for (SizeType j = 0u; j != 2u; ++j) {
                Complex<AX> action(AX(0u, precision), AX(0u, precision));
                for (SizeType k = 0u; k != 2u; ++k) {
                    action += Complex<AX>(AX(rotation[i][k])) * data.eigenvectors[k][j];
                }
                const auto residual = action - data.eigenvalues[j] *
                                                   data.eigenvectors[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  std::abs(residual.real_part().get_d()) < 1e-8 &&
                                                      std::abs(residual.imaginary_part().get_d()) < 1e-8);
            }
        }
    }

    // A defective Jordan block does not have a complex basis:
    // neither result representation may claim success.
    Matrix<AX> jordan(2u, 2u, zero);
    jordan[0u][0u] = AX(2u, precision);
    jordan[0u][1u] = AX(1u, precision);
    jordan[1u][1u] = AX(2u, precision);
    const auto defective = solver(jordan);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.status == Status::INCONCLUSIVE &&
                                          !defective.data.has_value() &&
                                          defective.real_data() == nullptr &&
                                          defective.complex_data() == nullptr);

    // Two independent identical conjugate pairs have a complete
    // complex eigenbasis. Numerical nullity must match multiplicity.
    Matrix<AX> repeated_pairs(4u, 4u, zero);
    repeated_pairs[0u][1u] = AX(-1, precision);
    repeated_pairs[1u][0u] = AX(1u, precision);
    repeated_pairs[2u][3u] = AX(-1, precision);
    repeated_pairs[3u][2u] = AX(1u, precision);
    const auto repeated = solver(repeated_pairs);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated.status == Status::SUCCESS &&
                                          repeated.data.has_value() &&
                                          repeated.real_data() == nullptr &&
                                          repeated.complex_data() != nullptr);
    check_complex_factorization(repeated_pairs, precision);
    if (repeated.complex_data()) {
        SizeType positive = 0u, negative = 0u;
        for (const auto& root: repeated.complex_data()->eigenvalues) {
            if (std::abs(root.real_part().get_d()) < 1e-8 &&
                std::abs(root.imaginary_part().get_d() - 1.0) < 1e-8) {
                ++positive;
            }
            if (std::abs(root.real_part().get_d()) < 1e-8 &&
                std::abs(root.imaginary_part().get_d() + 1.0) < 1e-8) {
                ++negative;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), positive == 2u && negative == 2u);
    }

    // Coupling equal rotation blocks by the identity produces a
    // defective complex Jordan pair: nullity one rather than two.
    Matrix<AX> defective_pairs(repeated_pairs);
    defective_pairs[0u][2u] = AX(1u, precision);
    defective_pairs[1u][3u] = AX(1u, precision);
    const auto rejected_pairs = solver(defective_pairs);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_pairs.status == Status::INCONCLUSIVE &&
                                          !rejected_pairs.data.has_value());

    // Order zero has its own unsupported status; querying either
    // absent representation must remain safe.
    Matrix<AX> empty(0u, 0u, zero);
    const auto unsupported = solver(empty);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unsupported.status == Status::UNSUPPORTED_DIMENSION &&
                                          !unsupported.data.has_value() &&
                                          unsupported.real_data() == nullptr &&
                                          unsupported.complex_data() == nullptr);

    // Preserve validated real-basis certificates as real data.
    Matrix<VX> certified(2u, 2u, VX(0u, precision));
    certified[0u][0u] = VX(1u, precision);
    certified[1u][1u] = VX(3u, precision);
    const EigenDecomposition<ValidatedTag, PR> validated(precision);
    const auto validated_empty = validated(Matrix<VX>(0u, 0u, VX(0u, precision)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated_empty.status == Status::UNSUPPORTED_DIMENSION &&
                                          !validated_empty.real_data() && !validated_empty.complex_data());
    const auto valid_result = validated(certified);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      valid_result.status == Status::SUCCESS &&
                                          valid_result.real_data() != nullptr &&
                                          valid_result.complex_data() == nullptr);

    Matrix<VX> validated_rotation(2u, 2u, VX(0u, precision));
    validated_rotation[0u][1u] = VX(-1, precision);
    validated_rotation[1u][0u] = VX(1u, precision);
    const auto validated_complex = validated(validated_rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated_complex.status == Status::SUCCESS &&
                                          validated_complex.data.has_value() &&
                                          validated_complex.real_data() == nullptr &&
                                          validated_complex.complex_data() != nullptr);

    // If both real and Schur attempts reject a nonfinite input, the facade
    // must preserve INCONCLUSIVE.
    Matrix<AX> nonfinite(1u, 1u, AX(Raw::nan(precision)));
    const auto rejected_plain = solver(nonfinite);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_plain.status == Status::INCONCLUSIVE &&
                                          !rejected_plain.data.has_value());
}

//! \brief Reuse real nonsymmetric Schur factors on complex fallback.
template<class PR>
Void test_cached_complex_schur_fallback(PR precision) {
    using AX = FloatApproximation<PR>;
    using Status = EigenDecompositionStatus;
    // A strongly connected nonsymmetric 3x3 with spectrum
    // {9,-3i,+3i}; the real QR path reaches Schur's 2x2 block.
    const Int entries[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<AX> A(3u, 3u, AX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            A[i][j] = AX(entries[i][j], precision);
        }
    }
    std::optional<SchurDecompositionData<ApproximateTag, PR>> cached;
    const detail::RealEigenDecomposition<ApproximateTag, PR> real(precision);
    const auto real_result = real(A, &cached);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_result.status == Status::INCONCLUSIVE &&
                                          !real_result.data.has_value() && cached.has_value());
    if (cached) {
        SizeType covered = 0u, pairs = 0u;
        for (const auto width: cached->block_sizes) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              width > 0u && width <= 3u - covered);
            covered += width;
            if (width == 2u) {
                ++pairs;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          covered == 3u && pairs == 1u);
        const auto extracted =
            detail::ComplexEigenDecomposition<ApproximateTag, PR>(precision)(
                A, *cached);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          extracted.status ==
                                                  detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                              extracted.data.has_value());
    }

    const auto unified = EigenDecomposition<ApproximateTag, PR>(precision)(
        A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unified.status == Status::SUCCESS &&
                                          unified.real_data() == nullptr &&
                                          unified.complex_data() != nullptr);

    // The cache is cleared by the next invocation and is NOT
    // populated by a real success (here a symmetric example).
    const Int real_entries[3][3] = {
        {6, 1, 0},
        {1, 3, 1},
        {0, 1, 0}
    };
    Matrix<AX> real_matrix(3u, 3u, AX(0u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            real_matrix[i][j] = AX(real_entries[i][j], precision);
        }
    }
    const auto real_success = real(real_matrix, &cached);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_success.status == Status::SUCCESS &&
                                          real_success.data.has_value() && !cached.has_value());
    const auto unified_real =
        EigenDecomposition<ApproximateTag, PR>(precision)(real_matrix);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unified_real.status == Status::SUCCESS &&
                                          unified_real.real_data() != nullptr &&
                                          unified_real.complex_data() == nullptr);
}
//! \brief Check validated complex eigenpairs and inverse enclosures.
template<class PR>
Void test_validated_complex_basis(PR precision) {
    using X = FloatBounds<PR>;
    using Status = EigenDecompositionStatus;
    const X zero(0u, precision);
    const X one(1u, precision);
    const EigenDecomposition<ValidatedTag, PR> solver(precision);
    const auto contains = [](const X& value, const X& exact) {
        return value.lower_raw() <= exact.lower_raw() &&
               value.upper_raw() >= exact.upper_raw();
    };
    const auto dimensions_match = [](const auto& factors, SizeType dimension) {
        return factors.eigenvalues.size() == dimension &&
               factors.eigenvectors.row_size() == dimension &&
               factors.eigenvectors.column_size() == dimension &&
               factors.inverse_eigenvectors.row_size() == dimension &&
               factors.inverse_eigenvectors.column_size() == dimension;
    };
    const auto check_factors = [&](const Matrix<X>& input, const auto& factors,
                                   const std::vector<std::pair<Int, Int>>& expected) {
        const SizeType n = input.row_size();
        for (const auto& root: expected) {
            SizeType hits = 0u;
            for (const auto& lambda: factors.eigenvalues) {
                if (contains(lambda.real_part(), X(root.first, precision)) && contains(lambda.imaginary_part(), X(root.second, precision))) {
                    ++hits;
                }
            }
            SizeType multiplicity = 0u;
            for (const auto& other: expected) {
                if (other == root) {
                    ++multiplicity;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == multiplicity);
        }
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                Complex<X> action(zero, zero), left(zero, zero), right(zero, zero);
                for (SizeType k = 0u; k != n; ++k) {
                    action += Complex<X>(input[i][k], zero) * factors.eigenvectors[k][j];
                    left += factors.eigenvectors[i][k] * factors.inverse_eigenvectors[k][j];
                    right += factors.inverse_eigenvectors[i][k] * factors.eigenvectors[k][j];
                }
                const auto residual = action - factors.eigenvalues[j] * factors.eigenvectors[i][j];
                const X identity(i == j ? 1u : 0u, precision);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), contains(residual.real_part(), zero) && contains(residual.imaginary_part(), zero));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), contains(left.real_part(), identity) && contains(left.imaginary_part(), zero));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), contains(right.real_part(), identity) && contains(right.imaginary_part(), zero));
            }
        }
    };
    const auto check_direct = [&](const Matrix<X>& input,
                                  const std::vector<std::pair<Int, Int>>& expected,
                                  auto certificate) {
        const auto result = detail::validated_complex_eigen_decomposition(input, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                              result.data);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), certificate(input));
        if (result.data) {
            const bool dimensions_ok = dimensions_match(*result.data, input.row_size());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), dimensions_ok);
            if (dimensions_ok) {
                check_factors(input, *result.data, expected);
            }
        }
    };
    const auto check = [&](const Matrix<X>& input, const std::vector<std::pair<Int, Int>>& expected, bool check_conjugates = true) {
        const auto result = solver(input);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), result.status == Status::SUCCESS && result.real_data() == nullptr && result.complex_data() != nullptr);
        if (!result.complex_data()) {
            return;
        }
        const auto& factors = *result.complex_data();
        const SizeType n = input.row_size();
        const bool dimensions_ok = dimensions_match(factors, n);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), dimensions_ok);
        if (!dimensions_ok) {
            return;
        }
        if (check_conjugates) {
            // Compare against the original independent certification on
            // exactly the same input and precision, with reuse disabled.
            const auto reference = detail::validated_simple_complex_eigen_decomposition<PR>(
                input, precision, nullptr, false);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              reference.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                                  reference.data.has_value());
            const auto equal_box = [](const X& a, const X& b) {
                return a.lower_raw() == b.lower_raw() && a.upper_raw() == b.upper_raw();
            };
            const auto overlaps = [](const X& a, const X& b) {
                return a.lower_raw() <= b.upper_raw() && b.lower_raw() <= a.upper_raw();
            };
            for (SizeType i = 0u; i != n; ++i) {
                const auto& root = factors.eigenvalues[i];
                if (reference.data) {
                    const auto& original = reference.data->eigenvalues[i];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      overlaps(root.real_part(), original.real_part()) &&
                                                          overlaps(root.imaginary_part(), original.imaginary_part()));
                }
                if (!(root.imaginary_part().lower_raw() > zero.upper_raw())) {
                    continue;
                }
                SizeType hits = 0u;
                for (SizeType j = 0u; j != n; ++j) {
                    const auto& other = factors.eigenvalues[j];
                    if (equal_box(root.real_part(), other.real_part()) &&
                        equal_box(root.imaginary_part(), -other.imaginary_part())) {
                        ++hits;
                        for (SizeType row = 0u; row != n; ++row) {
                            const auto& v = factors.eigenvectors[row][i];
                            const auto& w = factors.eigenvectors[row][j];
                            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                              equal_box(v.real_part(), w.real_part()) &&
                                                                  equal_box(v.imaginary_part(), -w.imaginary_part()));
                        }
                    }
                }
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
            }
        }
        check_factors(input, factors, expected);
    };

    Matrix<X> rotation(2u, 2u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;
    check(rotation, {
                        {0, -1},
                        {0,  1}
    });

    // Nontrivial interval family includes exact endpoint spectra +/-i
    // and +/-i*(1+1/1024). Check both endpoints, not just the midpoint.
    Matrix<X> family(rotation);
    const X endpoint = one + one / X(1024u, precision);
    const X width = sqr(endpoint) - one;
    family[0u][1u] -= X(zero.lower_raw(), width.upper_raw());
    check(family, {
                      {0, -1},
                      {0,  1}
    });
    const auto family_result = solver(family);
    if (const auto* factors = family_result.complex_data()) {
        for (const X& imaginary: {-endpoint, endpoint}) {
            SizeType hits = 0u;
            for (const auto& lambda: factors->eigenvalues) {
                if (contains(lambda.real_part(), zero) && contains(lambda.imaginary_part(), imaginary)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    }

    // Reuse the known, irreducible nonsymmetric point-matrix workloads.
    const Int three[3][3] = {
        { 4, 5,  0},
        { 3, 4, -4},
        {-4, 0,  1}
    };
    Matrix<X> mixed(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            mixed[i][j] = X(three[i][j], precision);
        }
    }
    check(mixed, {
                     {9,  0},
                     {0, -3},
                     {0,  3}
    });
    // Compare the shared-seed certificate with the uncached complex
    // certificate, including every interval endpoint of the factors.
    detail::RealEigenSeedCache<PR> seeds;
    detail::RealEigenDecomposition<ValidatedTag, PR> real_solver(precision);
    const auto mixed_real = real_solver(mixed, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      mixed_real.status == Status::INCONCLUSIVE && seeds.midpoint && seeds.midpoint_schur);
    const auto cached = solver(mixed);
    const auto uncached = detail::validated_simple_complex_eigen_decomposition(
        mixed, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      cached.status == Status::SUCCESS && cached.complex_data() != nullptr &&
                                          uncached.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                          uncached.data.has_value());
    if (cached.complex_data() && uncached.data) {
        const auto& left = *cached.complex_data();
        const auto& right = *uncached.data;
        const auto equal_box = [](const X& a, const X& b) {
            return a.lower_raw() == b.lower_raw() && a.upper_raw() == b.upper_raw();
        };
        const auto equal_complex = [&](const Complex<X>& a, const Complex<X>& b) {
            return equal_box(a.real_part(), b.real_part()) &&
                   equal_box(a.imaginary_part(), b.imaginary_part());
        };
        for (SizeType j = 0u; j != 3u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              equal_complex(left.eigenvalues[j], right.eigenvalues[j]));
            for (SizeType i = 0u; i != 3u; ++i) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  equal_complex(left.eigenvectors[i][j], right.eigenvectors[i][j]) &&
                                                      equal_complex(left.inverse_eigenvectors[i][j], right.inverse_eigenvectors[i][j]));
            }
        }
    }
    // Structural zeros at the midpoint can hide cross-block couplings
    // from the real seed solver. The original family is connected, but
    // its midpoint needs an on-demand Schur solve for the complex pair.
    Matrix<X> joined(3u, 3u, zero);
    joined[0u][1u] = -one;
    joined[1u][0u] = one;
    joined[2u][2u] = X(4u, precision);
    const X small_coupling = X(-1, 1, precision) * X(ExactDouble(std::ldexp(1.0, -40)), precision);
    joined[0u][2u] = joined[2u][0u] = small_coupling;
    check(joined, {
                      {0, -1},
                      {0,  1},
                      {4,  0}
    });
    const auto joined_real = real_solver(joined, nullptr, &seeds);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      joined_real.status == Status::INCONCLUSIVE && seeds.midpoint && !seeds.midpoint_schur);
    const auto joined_result = solver(joined);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      joined_result.status == Status::SUCCESS && joined_result.complex_data());

    // A real midpoint alone cannot prove a common real basis. The
    // family also contains a matrix with a leading nonreal conjugate pair.
    Matrix<X> real_midpoint(3u, 3u, X(-4, 4, precision));
    real_midpoint[0u][0u] = one;
    real_midpoint[1u][1u] = X(2u, precision);
    real_midpoint[2u][2u] = X(3u, precision);
    const auto uncertified = solver(real_midpoint);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      uncertified.status == Status::INCONCLUSIVE && !uncertified.data);

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // The large finite Householder column prevents a usable Schur
        // seed. The structural and interval fallbacks still reject safely.
        const X extent(ExactDouble(std::ldexp(1.0, 600)), precision);
        Matrix<X> wide(3u, 3u, extent);
        wide[0u][1u] = -extent;
        const auto rejected_wide = solver(wide);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          rejected_wide.status == Status::INCONCLUSIVE && !rejected_wide.data);
    }

    const Int four[4][4] = {
        { 0,  0, -1, 2},
        { 0,  0, -2, 1},
        { 1,  2,  0, 0},
        {-2, -1,  0, 0}
    };
    Matrix<X> pairs(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            pairs[i][j] = X(four[i][j], precision);
        }
    }
    check(pairs, {
                     {0, -1},
                     {0,  1},
                     {0, -3},
                     {0,  3}
    });

    // Independent repeated rotation blocks now use the direct-sum
    // certificate first. The dense cases below exercise the quadratic proof.
    Matrix<X> repeated(4u, 4u, zero);
    repeated[0u][1u] = -one;
    repeated[1u][0u] = one;
    repeated[2u][3u] = -one;
    repeated[3u][2u] = one;
    check(repeated, {
                        {0, -1},
                        {0, -1},
                        {0,  1},
                        {0,  1}
    },
          false);
    // A numerical candidate has a complete basis, but every numerical
    // complex root has two conjugate matches. A simple-root proof may
    // not reuse that ambiguous pairing or certify a repeated root.
    using AX = FloatApproximation<PR>;
    const auto repeated_midpoint = detail::ComplexEigenDecomposition<ApproximateTag, PR>(precision)(
        Matrix<AX>(midpoint(repeated)));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      repeated_midpoint.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                          repeated_midpoint.data);
    const auto simple_repeated = detail::validated_simple_complex_eigen_decomposition(
        repeated, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      simple_repeated.status == detail::ComplexEigenDecompositionStatus::INCONCLUSIVE &&
                                          !simple_repeated.data);
    const auto quadratic_repeated = detail::validated_quadratic_complex_eigen_decomposition(
        repeated, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      quadratic_repeated.status == detail::ComplexEigenDecompositionStatus::SUCCESS &&
                                          quadratic_repeated.data.has_value());

    // Dense similarity of repeated rotations: A^2=-I.
    const Int dense_entries[4][4] = {
        {0, 0,  0, -1},
        {3, 1, -2, -1},
        {1, 1, -1, -2},
        {1, 0,  0,  0}
    };
    Matrix<X> dense(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            dense[i][j] = X(dense_entries[i][j], precision);
        }
    }
    check(dense, {
                     {0, -1},
                     {0, -1},
                     {0,  1},
                     {0,  1}
    },
          false);
    check_direct(dense, {
                            {0, -1},
                            {0, -1},
                            {0,  1},
                            {0,  1}
    },
                 [&](const Matrix<X>& a) {
                     const auto direct = detail::validated_quadratic_complex_eigen_decomposition(a, precision);
                     return direct.status == detail::ComplexEigenDecompositionStatus::SUCCESS && direct.data.has_value();
                 });
    // B^2=-I with very different coordinate scales. The certificate
    // uses the direction of B*e_j, whose unscaled norm can underflow.
    const X large_coordinate(ExactDouble(std::ldexp(1.0, 600)), precision);
    Matrix<X> unbalanced_rotation(4u, 4u, zero);
    unbalanced_rotation[0u][1u] = -large_coordinate;
    unbalanced_rotation[1u][0u] = one / large_coordinate;
    unbalanced_rotation[2u][3u] = -one;
    unbalanced_rotation[3u][2u] = one;
    const auto unbalanced = detail::validated_quadratic_complex_eigen_decomposition(
        unbalanced_rotation, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      unbalanced.status == detail::ComplexEigenDecompositionStatus::SUCCESS && unbalanced.data);
    if (unbalanced.data) {
        check_factors(unbalanced_rotation, *unbalanced.data, {
                                                                 {0, -1},
                                                                 {0, -1},
                                                                 {0,  1},
                                                                 {0,  1}
        });
    }

    // Shifted and scaled identity (A-2I)^2=-9I.
    dense = X(3u, precision) * dense;
    for (SizeType i = 0u; i != 4u; ++i) {
        dense[i][i] += X(2u, precision);
    }
    check(dense, {
                     {2, -3},
                     {2, -3},
                     {2,  3},
                     {2,  3}
    },
          false);

    // Mixed repeated semisimple spectra with square-free polynomial
    // (t-2)(t^2+1), in dense integer similarity coordinates.
    const Int mixed_repeated_entries[5][5] = {
        {3,  2, -5, -2, -1},
        {1,  4, -3, -1, -2},
        {2, -1, -2, -1,  0},
        {1,  2, -2, -1,  0},
        {0,  5, -2, -1, -2}
    };
    Matrix<X> mixed_repeated(5u, 5u, zero);
    for (SizeType i = 0u; i != 5u; ++i) {
        for (SizeType j = 0u; j != 5u; ++j) {
            mixed_repeated[i][j] = X(mixed_repeated_entries[i][j], precision);
        }
    }
    check(mixed_repeated, {
                              {0, -1},
                              {0, -1},
                              {0,  1},
                              {0,  1},
                              {2,  0}
    },
          false);
    check_direct(mixed_repeated, {
                                     {0, -1},
                                     {0, -1},
                                     {0,  1},
                                     {0,  1},
                                     {2,  0}
    },
                 [&](const Matrix<X>& a) {
                     const auto direct = detail::validated_squarefree_eigen_decomposition(a, precision, false);
                     return direct.status == Status::SUCCESS && direct.complex_data() != nullptr;
                 });
    const Int repeated_real_entries[4][4] = {
        { 1,  4, -3, 4},
        {-2,  5, -1, 3},
        { 2,  2, -2, 2},
        { 3, -2, -1, 0}
    };
    Matrix<X> repeated_real(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            repeated_real[i][j] = X(repeated_real_entries[i][j], precision);
        }
    }
    check(repeated_real, {
                             {2,  0},
                             {2,  0},
                             {0, -1},
                             {0,  1}
    },
          false);

    // Same characteristic polynomial as mixed_repeated but defective.
    const Int mixed_defective_entries[5][5] = {
        {2,  1, -3, -1,  0},
        {1,  4, -3, -1, -2},
        {1, -1, -1,  0,  0},
        {1,  1, -1, -1,  1},
        {1,  5, -3, -2, -2}
    };
    Matrix<X> mixed_defective(5u, 5u, zero);
    for (SizeType i = 0u; i != 5u; ++i) {
        for (SizeType j = 0u; j != 5u; ++j) {
            mixed_defective[i][j] = X(mixed_defective_entries[i][j], precision);
        }
    }
    const auto rejected_mixed = solver(mixed_defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_mixed.status == Status::INCONCLUSIVE && !rejected_mixed.data);

    // Nonrational roots: p=(t-2)(t^2+2).
    const Int irrational_entries[5][5] = {
        {5,  1, -7, -4,  0},
        {2,  4, -4, -2, -2},
        {3, -1, -3, -2,  0},
        {2,  1, -3, -2,  1},
        {1,  5, -3, -2, -2}
    };
    Matrix<X> irrational(5u, 5u, zero);
    for (SizeType i = 0u; i != 5u; ++i) {
        for (SizeType j = 0u; j != 5u; ++j) {
            irrational[i][j] = X(irrational_entries[i][j], precision);
        }
    }
    const auto irrational_result = solver(irrational);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      irrational_result.status == Status::SUCCESS && irrational_result.complex_data());
    if (const auto* factors = irrational_result.complex_data()) {
        const X magnitude = sqrt(X(2u, precision));
        for (const X& imaginary: {-magnitude, magnitude}) {
            SizeType hits = 0u;
            for (const auto& root: factors->eigenvalues) {
                if (contains(root.real_part(), zero) &&
                    contains(root.imaginary_part(), imaginary)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 2u);
        }
        SizeType real_hits = 0u;
        for (const auto& root: factors->eigenvalues) {
            if (contains(root.real_part(), X(2u, precision)) &&
                contains(root.imaginary_part(), zero)) {
                ++real_hits;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), real_hits == 1u);
    }

    // A nondegenerate interval family with fixed spectrum and moving
    // eigenvectors. Two independent couplings from a scalar block to
    // the two rotation blocks preserve semisimplicity, although
    // ordinary interval Horner evaluation loses their cancellations.
    Matrix<X> fixed_spectrum_family(5u, 5u, zero);
    fixed_spectrum_family[0u][1u] = -one;
    fixed_spectrum_family[1u][0u] = one;
    fixed_spectrum_family[2u][3u] = -one;
    fixed_spectrum_family[3u][2u] = one;
    fixed_spectrum_family[4u][4u] = X(2u, precision);
    const X coupling = X(0, 1, precision) / X(1024u, precision);
    fixed_spectrum_family[0u][4u] = coupling;
    fixed_spectrum_family[2u][4u] = coupling;
    check(fixed_spectrum_family, {
                                     {0, -1},
                                     {0, -1},
                                     {0,  1},
                                     {0,  1},
                                     {2,  0}
    },
          false);
    // An additional independent coupling between equal-eigenvalue
    // rotation blocks can create a defective member.
    fixed_spectrum_family[0u][2u] = coupling;
    const auto rejected_fixed_family = solver(fixed_spectrum_family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_fixed_family.status == Status::INCONCLUSIVE &&
                                          !rejected_fixed_family.data);

    // Two independent interleaved rotation blocks have overlapping
    // variable eigenvalues; no common fixed annihilator is possible.
    // The fifth coordinate is an independently varying real root.
    Matrix<X> varying_blocks(5u, 5u, zero);
    const X upper_frequency_squared = one + one / X(1024u, precision);
    const X frequency_squared(one.lower_raw(), upper_frequency_squared.upper_raw());
    varying_blocks[0u][2u] = -frequency_squared;
    varying_blocks[2u][0u] = one;
    varying_blocks[1u][3u] = -frequency_squared;
    varying_blocks[3u][1u] = one;
    varying_blocks[4u][4u] = X(2, 3, precision);
    check(varying_blocks, {
                              {0, -1},
                              {0, -1},
                              {0,  1},
                              {0,  1},
                              {2,  0}
    },
          false);
    check_direct(varying_blocks, {
                                     {0, -1},
                                     {0, -1},
                                     {0,  1},
                                     {0,  1},
                                     {2,  0}
    },
                 [&](const Matrix<X>& a) {
                     const auto direct = detail::validated_independent_eigen_blocks(a, precision, false);
                     return direct.status == Status::SUCCESS && direct.complex_data() != nullptr;
                 });
    const auto varying_result = solver(varying_blocks);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      varying_result.status == Status::SUCCESS && varying_result.complex_data());
    if (const auto* factors = varying_result.complex_data()) {
        const X upper_frequency = sqrt(upper_frequency_squared);
        for (const X& imaginary: {-upper_frequency, upper_frequency}) {
            SizeType hits = 0u;
            for (const auto& lambda: factors->eigenvalues) {
                if (contains(lambda.real_part(), zero) &&
                    contains(lambda.imaginary_part(), imaginary)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 2u);
        }
        SizeType real_hits = 0u;
        for (const auto& lambda: factors->eigenvalues) {
            if (contains(lambda.real_part(), X(2, 3, precision)) &&
                contains(lambda.imaginary_part(), zero)) {
                ++real_hits;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), real_hits == 1u);
    }

    // The same supports are no longer independent if uncertain
    // off-block entries may be nonzero. Equal rotations with a nonzero
    // identity coupling form a defective member of this family.
    Matrix<X> coupled_blocks(varying_blocks);
    coupled_blocks[0u][1u] = coupling;
    coupled_blocks[2u][3u] = coupling;
    // A cached partition must not hide an uncertain off-block coupling.
    const std::vector<std::vector<SizeType>> original_partition{
        {0u, 2u},
        {1u, 3u},
        {4u}
    };
    const auto reject_partition = [&](const Matrix<X>& input,
                                      const std::vector<std::vector<SizeType>>& partition) {
        const auto result = detail::validated_independent_eigen_blocks(
            input, precision, true, &partition);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == Status::INCONCLUSIVE && !result.data);
    };
    reject_partition(coupled_blocks, original_partition);
    reject_partition(varying_blocks, {
                                         {0u, 1u, 2u, 3u, 4u}
    });
    reject_partition(varying_blocks, {
                                         {0u, 2u},
                                         {},
                                         {1u, 3u, 4u}
    });
    reject_partition(varying_blocks, {
                                         {0u, 2u},
                                         {1u, 3u, 4u},
                                         {5u}
    });
    reject_partition(varying_blocks, {
                                         {0u, 2u},
                                         {1u, 3u, 4u},
                                         {0u}
    });
    reject_partition(varying_blocks, {
                                         {0u, 2u},
                                         {1u, 3u}
    });
    Matrix<X> real_partition(3u, 3u, zero);
    real_partition[0u][0u] = X(5u, precision);
    real_partition[1u][1u] = X(-2, precision);
    real_partition[2u][2u] = X(1u, precision);
    const auto real_blocks = detail::validated_independent_eigen_blocks(real_partition, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_blocks.status == Status::SUCCESS && real_blocks.real_data());
    if (const auto* factors = real_blocks.real_data()) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          contains(factors->eigenvalues[0u], X(-2, precision)) &&
                                              contains(factors->eigenvalues[1u], X(1u, precision)) &&
                                              contains(factors->eigenvalues[2u], X(5u, precision)));
        const Matrix<X> residual = real_partition * factors->eigenvectors -
                                   factors->eigenvectors * factors->diagonal_matrix();
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), contains(residual[i][j], zero));
            }
        }
    }
    const auto real_only = detail::validated_independent_eigen_blocks(real_partition, precision, false);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_only.status == Status::INCONCLUSIVE && !real_only.data);

    // Discover a lower and an upper triangular block with interleaved
    // coordinates. Equal singleton eigenvalues in separate blocks retain
    // independent vectors and a common ascending order.
    Matrix<X> opposite_orientation(4u, 4u, zero);
    opposite_orientation[0u][0u] = opposite_orientation[1u][1u] = X(3u, precision);
    opposite_orientation[2u][2u] = opposite_orientation[3u][3u] = one;
    opposite_orientation[2u][0u] = opposite_orientation[1u][3u] = one;
    const auto equal_roots = detail::validated_independent_eigen_blocks(opposite_orientation, precision, true);
    auto& ctx = AlgebraTesting::context();
    ARIADNE_TESTING_REQUIRE_CTX(ctx, equal_roots.status == Status::SUCCESS && equal_roots.real_data());
    const auto& factors = *equal_roots.real_data();
    const Matrix<X> residual = opposite_orientation * factors.eigenvectors -
                               factors.eigenvectors * factors.diagonal_matrix();
    for (SizeType col = 0u; col != 4u; ++col) {
        const X expected(col < 2u ? 1u : 3u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(factors.eigenvalues[col], expected));
        for (SizeType row = 0u; row != 4u; ++row) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(residual[row][col], zero));
        }
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, factors.inverse_eigenvector_matrix().has_value());

    // Independently varying one of the repeated roots removes the fixed
    // order, even though each block still has its own valid basis.
    opposite_orientation[1u][1u] = X(2, 4, precision);
    const auto overlapping_roots = detail::validated_independent_eigen_blocks(opposite_orientation, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, overlapping_roots.status == Status::INCONCLUSIVE &&
                                               !overlapping_roots.data);

    const Matrix<X> empty(0u, 0u, zero);
    const auto empty_simple = detail::validated_simple_complex_eigen_decomposition(empty, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      empty_simple.status == detail::ComplexEigenDecompositionStatus::UNSUPPORTED_DIMENSION && !empty_simple.data);
    const Matrix<X> one_coordinate(1u, 1u, zero);
    const auto single_block = detail::validated_independent_eigen_blocks(one_coordinate, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      single_block.status == Status::INCONCLUSIVE && !single_block.data);
    const Matrix<X> rectangular(2u, 3u, zero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(AlgebraTesting::context(),
                                         (void)detail::validated_independent_eigen_blocks(rectangular, precision, true));

    const Matrix<X> inverted_scalar(1u, 1u, X(2, 1, precision));
    const auto invalid_scalar = solver(inverted_scalar);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      invalid_scalar.status == Status::INCONCLUSIVE && !invalid_scalar.data);
    Matrix<X> inverted_rotation(rotation);
    inverted_rotation[0u][1u] = X(-1, -2, precision);
    const auto invalid_rotation = solver(inverted_rotation);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      invalid_rotation.status == Status::INCONCLUSIVE && !invalid_rotation.data);

    // Unbounded input cannot certify a finite basis by any fallback.
    using Raw = typename X::RawType;
    Matrix<X> unbounded(dense);
    unbounded[0u][0u] = X(Raw::inf(precision));
    const auto invalid = solver(unbounded);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), invalid.status == Status::INCONCLUSIVE && !invalid.data);

    const auto rejected_coupled_blocks = solver(coupled_blocks);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_coupled_blocks.status == Status::INCONCLUSIVE &&
                                          !rejected_coupled_blocks.data);

    // Independent blocks do not excuse an uncertifiable local basis.
    varying_blocks[0u][2u] = X(-1, 0, precision);
    const auto rejected_local_block = solver(varying_blocks);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected_local_block.status == Status::INCONCLUSIVE && !rejected_local_block.data);

    // Defective coupled rotations do not satisfy the identity.
    Matrix<X> defective(repeated);
    defective[0u][2u] = one;
    defective[1u][3u] = one;
    const auto rejected_defective = solver(defective);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), rejected_defective.status == Status::INCONCLUSIVE && !rejected_defective.data);
    // Independent interval coupling includes that defective member.
    Matrix<X> uncertain(repeated);
    uncertain[0u][2u] = X(0, 1, precision);
    uncertain[1u][3u] = X(0, 1, precision);
    const auto rejected_uncertain = solver(uncertain);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), rejected_uncertain.status == Status::INCONCLUSIVE && !rejected_uncertain.data);

    // The midpoint has a complex pair but the family includes a defective
    // matrix at A01=0. A midpoint-only check would be unsound.
    Matrix<X> singular_family(rotation);
    singular_family[0u][1u] = X(-2, 0, precision);
    const auto rejected = solver(singular_family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), rejected.status == Status::INCONCLUSIVE && !rejected.data);
}

//! \brief Exercise exact polynomial division independently of root isolation.
template<class PR>
Void test_exact_semisimple_spectral_polynomial(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const auto check_polynomial = [&](const Matrix<X>& matrix,
                                      const std::vector<Rational>& expected) {
        const auto result = detail::exact_semisimple_spectral_polynomial(matrix);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.has_value());
        if (!result) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result->size() == expected.size());
        if (result->size() != expected.size()) {
            return;
        }
        for (SizeType i = 0u; i != expected.size(); ++i) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              (*result)[i] == expected[i]);
        }
    };

    // c(t)=t^3; exact division trims its zero remainder to an empty vector.
    Matrix<X> null_matrix(3u, 3u, zero);
    check_polynomial(null_matrix, {Rational(0), Rational(1)});

    // c(t)=(t-2)^2(t^2+1); p(t)=(t-2)(t^2+1).
    Matrix<X> mixed(4u, 4u, zero);
    mixed[0u][0u] = X(2u, precision);
    mixed[1u][1u] = X(2u, precision);
    mixed[2u][3u] = -one;
    mixed[3u][2u] = one;
    check_polynomial(mixed,
                     {Rational(-2), Rational(1), Rational(-2), Rational(1)});

    // The same characteristic polynomial, but a defective Jordan block.
    mixed[0u][1u] = one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::exact_semisimple_spectral_polynomial(mixed));

    // A nondegenerate family is outside the exact point-matrix proof.
    mixed[0u][1u] = X(0, 1, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::exact_semisimple_spectral_polynomial(mixed));

    // No repeated roots: the gcd is constant.
    Matrix<X> distinct(3u, 3u, zero);
    distinct[1u][1u] = one;
    distinct[2u][2u] = X(2u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::exact_semisimple_spectral_polynomial(distinct));
}

//! \brief Prove common polynomial identities, including mixed-variable terms.
template<class PR>
Void test_exact_common_semisimple_spectral_polynomial(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const X coupling = X(0, 1, precision) / X(1024u, precision);
    const auto verify = [&](const Matrix<X>& matrix) {
        const auto result = detail::exact_common_semisimple_spectral_polynomial(matrix, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), result.has_value());
        if (!result) {
            return;
        }
        const std::vector<Rational> expected{Rational(2), Rational(-3), Rational(1)};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result->size() == expected.size());
        if (result->size() != expected.size()) {
            return;
        }
        for (SizeType i = 0u; i != expected.size(); ++i) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              (*result)[i] == expected[i]);
        }
    };
    Matrix<X> family(3u, 3u, zero);
    family[0u][0u] = one;
    family[1u][1u] = one;
    family[2u][2u] = two_value;
    family[0u][2u] = coupling;
    family[1u][2u] = coupling;
    verify(family);

    // Exercise the new real fallback directly; the public fast path
    // already recognizes this particular triangular family.
    const auto result = detail::validated_squarefree_eigen_decomposition(
        family, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      result.status == EigenDecompositionStatus::SUCCESS &&
                                          result.real_data() != nullptr && result.complex_data() == nullptr);
    if (const auto* factors = result.real_data()) {
        const auto inv = factors->inverse_eigenvector_matrix();
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        const auto encloses = [](const X& box, const X& value) {
            return box.lower_raw() <= value.lower_raw() &&
                   box.upper_raw() >= value.upper_raw();
        };
        for (SizeType j = 0u; j != 3u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(factors->eigenvalues[j], j == 2u ? two_value : one));
            for (SizeType i = 0u; i != 3u; ++i) {
                X action(zero);
                for (SizeType k = 0u; k != 3u; ++k) {
                    action += family[i][k] * factors->eigenvectors[k][j];
                }
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(action - factors->eigenvalues[j] * factors->eigenvectors[i][j], zero));
            }
        }
    }

    // Both coordinate slices are semisimple, but the joint family is
    // not: p(A) has the mixed term x*y in position (0,2).
    Matrix<X> slices(3u, 3u, zero);
    slices[0u][0u] = one;
    slices[1u][1u] = two_value;
    slices[2u][2u] = one;
    slices[0u][1u] = coupling;
    verify(slices);
    slices[0u][1u] = zero;
    slices[1u][2u] = coupling;
    verify(slices);
    slices[0u][1u] = coupling;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::exact_common_semisimple_spectral_polynomial(slices, precision));
    const auto rejected = EigenDecomposition<ValidatedTag, PR>(precision)(slices);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      rejected.status == EigenDecompositionStatus::INCONCLUSIVE && !rejected.data);

    // Varying eigenvalues cannot be inferred to remain fixed from one
    // point of the family, even when that point is semisimple.
    family[0u][0u] = one + coupling;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::exact_common_semisimple_spectral_polynomial(family, precision));
}

//! \brief Repeated-root certificates must not depend on global matrix magnitude.
template<class PR>
Void test_scaled_squarefree_certificates(PR precision) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const auto contains = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };
    const Int mixed_entries[5][5] = {
        {3,  2, -5, -2, -1},
        {1,  4, -3, -1, -2},
        {2, -1, -2, -1,  0},
        {1,  2, -2, -1,  0},
        {0,  5, -2, -1, -2}
    };
    const Int real_entries[3][3] = {
        {2, 1, -1},
        {1, 2, -1},
        {1, 1,  0}
    };
    // These are exact dyadic scale factors in both DP and MP. For a
    // cubic annihilator, the unscaled constant coefficient at 2^400
    // overflows DP; at 2^-400 it underflows. The normalized problem
    // retains the same moderate-size eigenvectors in both cases.
    std::vector<X> factors{X(ExactDouble(std::ldexp(1.0, -400)), precision),
                           X(ExactDouble(std::ldexp(1.0, 400)), precision)};
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        // The power-of-two search exhausts its budget at this exponent.
        using Raw = typename X::RawType;
        factors.emplace_back(shft(Raw(1u, precision), Int(2050)));
        factors.emplace_back(shft(Raw(1u, precision), Int(-2050)));
    } else {
        // Leave room for the largest entry while exercising both
        // subnormal scaling and the top of the binary64 normal range.
        factors.emplace_back(ExactDouble(std::ldexp(1.0, -1072)), precision);
        factors.emplace_back(ExactDouble(std::ldexp(1.0, 1021)), precision);
    }
    for (const X& factor: factors) {
        const X twice_factor = two_value * factor;
        const auto check_complex = [&](const Matrix<X>& input) {
            const auto result = detail::validated_squarefree_eigen_decomposition(
                input, precision, true);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              result.status == EigenDecompositionStatus::SUCCESS &&
                                                  result.complex_data() != nullptr);
            if (!result.complex_data()) {
                return;
            }
            const auto& data = *result.complex_data();
            const SizeType n = input.row_size();
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              data.eigenvalues.size() == n && data.eigenvectors.row_size() == n &&
                                                  data.eigenvectors.column_size() == n &&
                                                  data.inverse_eigenvectors.row_size() == n &&
                                                  data.inverse_eigenvectors.column_size() == n);
            if (data.eigenvalues.size() != n || data.eigenvectors.row_size() != n ||
                data.eigenvectors.column_size() != n ||
                data.inverse_eigenvectors.row_size() != n ||
                data.inverse_eigenvectors.column_size() != n) {
                return;
            }
            for (const X& imaginary: {-factor, factor}) {
                SizeType hits = 0u;
                for (const auto& root: data.eigenvalues) {
                    if (contains(root.real_part(), zero) &&
                        contains(root.imaginary_part(), imaginary)) {
                        ++hits;
                    }
                }
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 2u);
            }
            SizeType real_hits = 0u;
            for (const auto& root: data.eigenvalues) {
                if (contains(root.real_part(), twice_factor) &&
                    contains(root.imaginary_part(), zero)) {
                    ++real_hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), real_hits == 1u);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    CX action(zero, zero), left(zero, zero), right(zero, zero);
                    for (SizeType k = 0u; k != n; ++k) {
                        action += CX(input[i][k], zero) * data.eigenvectors[k][j];
                        left += data.eigenvectors[i][k] * data.inverse_eigenvectors[k][j];
                        right += data.inverse_eigenvectors[i][k] * data.eigenvectors[k][j];
                    }
                    const CX residual = action - data.eigenvalues[j] * data.eigenvectors[i][j];
                    const X identity(i == j ? 1u : 0u, precision);
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      contains(residual.real_part(), zero) && contains(residual.imaginary_part(), zero) &&
                                                          contains(left.real_part(), identity) && contains(left.imaginary_part(), zero) &&
                                                          contains(right.real_part(), identity) && contains(right.imaginary_part(), zero));
                }
            }
        };
        Matrix<X> mixed(5u, 5u, zero);
        for (SizeType i = 0u; i != 5u; ++i) {
            for (SizeType j = 0u; j != 5u; ++j) {
                mixed[i][j] = X(mixed_entries[i][j], precision) * factor;
            }
        }
        check_complex(mixed);

        // A non-singleton family with the same fixed eigenvalues:
        // the proof is on the original box, not an independently
        // rounded box after scaling.
        Matrix<X> family(5u, 5u, zero);
        family[0u][1u] = -factor;
        family[1u][0u] = factor;
        family[2u][3u] = -factor;
        family[3u][2u] = factor;
        family[4u][4u] = twice_factor;
        const X uncertain = X(0, 1, precision) * factor / X(1024u, precision);
        family[0u][4u] = uncertain;
        family[2u][4u] = uncertain;
        check_complex(family);
        family[0u][2u] = uncertain;
        const auto defective = detail::validated_squarefree_eigen_decomposition(
            family, precision, true);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          defective.status == EigenDecompositionStatus::INCONCLUSIVE && !defective.data);

        Matrix<X> real_matrix(3u, 3u, zero);
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                real_matrix[i][j] = X(real_entries[i][j], precision) * factor;
            }
        }
        const auto real_result = detail::validated_squarefree_eigen_decomposition(
            real_matrix, precision, true);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          real_result.status == EigenDecompositionStatus::SUCCESS &&
                                              real_result.real_data() != nullptr);
        if (const auto* data = real_result.real_data()) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              data->eigenvalues.size() == 3u);
            if (data->eigenvalues.size() != 3u) {
                continue;
            }
            const auto inv = data->inverse_eigenvector_matrix();
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
            if (!inv) {
                continue;
            }
            const Matrix<X> product = (*inv) * data->eigenvectors;
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(data->eigenvalues[j], j == 2u ? twice_factor : factor));
                for (SizeType i = 0u; i != 3u; ++i) {
                    X action(zero);
                    for (SizeType k = 0u; k != 3u; ++k) {
                        action += real_matrix[i][k] * data->eigenvectors[k][j];
                    }
                    const X residual = action - data->eigenvalues[j] * data->eigenvectors[i][j];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      contains(residual, zero) &&
                                                          contains(product[i][j], i == j ? one : zero));
                }
            }
        }
    }
}

//! \brief Scale-independent selection of genuine repeated-root eigenvectors.
template<class PR>
Void test_scaled_squarefree_column_selection(PR precision) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    const X zero(0u, precision), one(1u, precision);
    const X large_column_scale(ExactDouble(std::ldexp(1.0, 600)), precision);
    const X small_column_scale(ExactDouble(std::ldexp(1.0, -600)), precision);
    const X uncertain(-1, 1, precision);
    const auto contains = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };

    // Eigenvectors of diag(1,1,2), with arbitrary exact column scales.
    // The last column's box contains zero and cannot be a member of
    // an independently verified nonsingular interval basis.
    Matrix<X> real_candidates(3u, 4u, zero);
    real_candidates[0u][0u] = large_column_scale;
    real_candidates[1u][1u] = small_column_scale;
    real_candidates[2u][2u] = one;
    real_candidates[0u][3u] = uncertain;
    const auto real_selected = detail::select_squarefree_basis_columns(
        real_candidates, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_selected.has_value());
    if (real_selected) {
        Matrix<X> basis(3u, 3u, zero);
        for (SizeType j = 0u; j != 3u; ++j) {
            const SizeType source = real_selected->columns[j];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), source < 3u);
            for (SizeType i = 0u; i != 3u; ++i) {
                const X entry = real_candidates[i][source];
                basis[i][j] = entry / real_selected->divisors[source];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(basis[i][j], i == source ? one : zero));
            }
        }
        const Matrix<X> basis_inverse = inverse(basis);
        const Matrix<X> product = basis * basis_inverse;
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(product[i][j], i == j ? one : zero));
            }
        }
    }

    // Two copies of the real rotation [0,-1;1,0] have two
    // independent eigenvectors for each of +i and -i. Their scales
    // range over 1200 binary exponents, so squaring the unscaled
    // complex components overflows binary64.
    detail::ComplexMatrix<X> complex_candidates(4u, 5u, CX(zero, zero));
    complex_candidates[0u][0u] = CX(large_column_scale, zero);
    complex_candidates[1u][0u] = CX(zero, -large_column_scale);
    complex_candidates[0u][1u] = CX(small_column_scale, zero);
    complex_candidates[1u][1u] = CX(zero, small_column_scale);
    complex_candidates[2u][2u] = CX(small_column_scale, zero);
    complex_candidates[3u][2u] = CX(zero, -small_column_scale);
    complex_candidates[2u][3u] = CX(large_column_scale, zero);
    complex_candidates[3u][3u] = CX(zero, large_column_scale);
    complex_candidates[0u][4u] = CX(uncertain, uncertain);
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        const auto unscaled = detail::select_squarefree_basis_columns(
            complex_candidates, precision, false);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !unscaled);
    }
    const auto complex_selected = detail::select_squarefree_basis_columns(
        complex_candidates, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      complex_selected.has_value());
    if (complex_selected) {
        detail::ComplexMatrix<X> basis(4u, 4u, CX(zero, zero));
        for (SizeType j = 0u; j != 4u; ++j) {
            const SizeType source = complex_selected->columns[j];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), source < 4u);
            for (SizeType i = 0u; i != 4u; ++i) {
                const auto& entry = complex_candidates[i][source];
                const X& divisor_value = complex_selected->divisors[source];
                basis[i][j] = CX(entry.real_part() / divisor_value,
                                 entry.imaginary_part() / divisor_value);
            }
            const CX lambda(zero, source % 2u == 0u ? one : -one);
            for (SizeType i = 0u; i != 4u; ++i) {
                const CX action = i % 2u == 0u
                                    ? CX(zero, zero) - basis[i + 1u][j]
                                    : basis[i - 1u][j];
                const CX residual = action - lambda * basis[i][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  contains(residual.real_part(), zero) &&
                                                      contains(residual.imaginary_part(), zero));
            }
        }
        const auto inv = detail::validated_complex_basis_inverse(basis, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), inv.has_value());
        if (inv) {
            for (SizeType i = 0u; i != 4u; ++i) {
                for (SizeType j = 0u; j != 4u; ++j) {
                    CX left(zero, zero), right(zero, zero);
                    for (SizeType k = 0u; k != 4u; ++k) {
                        left += basis[i][k] * (*inv)[k][j];
                        right += (*inv)[i][k] * basis[k][j];
                    }
                    const X identity(i == j ? 1u : 0u, precision);
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                      contains(left.real_part(), identity) && contains(left.imaginary_part(), zero) &&
                                                          contains(right.real_part(), identity) && contains(right.imaginary_part(), zero));
                }
            }
        }
    }
    // Two identical coordinate columns cannot have a verified inverse.
    const detail::ComplexMatrix<X> singular_basis(2u, 2u, CX(one, zero));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::validated_complex_basis_inverse(singular_basis, precision));

    // Eliminate the only direction for the third coordinate. Scaling
    // must not invent a basis out of an interval containing zero.
    real_candidates[2u][2u] = uncertain;
    const auto deficient = detail::select_squarefree_basis_columns(
        real_candidates, precision, true);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !deficient);

    // A scaled search is still a search for a basis of the whole space.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(Matrix<X>(0u, 0u, zero), precision, true));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(Matrix<X>(3u, 2u, zero), precision, true));
    auto malformed = complex_candidates;
    malformed[0u][0u] = CX(one, X(1, 0, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(malformed, precision, true));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(malformed, precision, false));

    using Raw = typename X::RawType;
    real_candidates[2u][2u] = X(Raw::inf(precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(real_candidates, precision, true));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !detail::select_squarefree_basis_columns(real_candidates, precision, false));
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        const X least(ExactDouble(std::numeric_limits<double>::denorm_min()), precision);
        real_candidates[2u][2u] = least;
        const auto subnormal = detail::select_squarefree_basis_columns(real_candidates, precision, true);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), subnormal.has_value());
        if (subnormal) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              contains(subnormal->divisors[2u], least));
        }
    }
}

//! \brief Nearly parallel real eigenvectors make the complex Schur eigenbasis
//! ill-conditioned, so the inverse-basis identity check fails in binary64.
Void test_complex_illconditioned_basis() {
    using AX = FloatApproximation<DoublePrecision>;
    using Status = detail::ComplexEigenDecompositionStatus;
    const AX azero(0u, dp);
    // Vandermonde eigenvector matrix for the clustered spectrum
    // {1, 1.001, 1.002}: eigenvalues are separated, but the basis
    // condition number is large enough that V*V^-1 misses the identity
    // by more than the allowed tolerance.
    Matrix<AX> Vm(3u, 3u, azero);
    const double ls[3] = {1.0, 1.001, 1.002};
    for (SizeType j = 0u; j != 3u; ++j) {
        Vm[0u][j] = AX(ExactDouble(1.0), dp);
        Vm[1u][j] = AX(ExactDouble(ls[j]), dp);
        Vm[2u][j] = AX(ExactDouble(ls[j] * ls[j]), dp);
    }
    Matrix<AX> L(3u, 3u, azero);
    L[0u][0u] = AX(ExactDouble(ls[0]), dp);
    L[1u][1u] = AX(ExactDouble(ls[1]), dp);
    L[2u][2u] = AX(ExactDouble(ls[2]), dp);
    const Matrix<AX> A = Vm * L * inverse(Vm);
    const detail::ComplexEigenDecomposition<ApproximateTag, DoublePrecision> solver(dp);
    const auto result = solver(A);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      result.status == Status::INCONCLUSIVE && !result.data.has_value());
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("complex_eigen_decomposition");
    suite.add("complex Schur eigenvectors and inverse bases",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_complex_diagonalization(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_complex_diagonalization(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_unified_eigen_decomposition(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_unified_eigen_decomposition(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invalid_complex_schur_factors(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invalid_complex_schur_factors(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_cached_complex_schur_fallback(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_cached_complex_schur_fallback(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_validated_complex_basis(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_validated_complex_basis(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_complex_illconditioned_basis());
              });
    suite.add("exact square-free spectral polynomial",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_semisimple_spectral_polynomial(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_semisimple_spectral_polynomial(MultiplePrecision(80u)));
              });
    suite.add("exact common square-free spectral polynomial",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_common_semisimple_spectral_polynomial(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_common_semisimple_spectral_polynomial(MultiplePrecision(80u)));
              });
    suite.add("square-free certificates at extreme scales",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_scaled_squarefree_certificates(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_scaled_squarefree_certificates(MultiplePrecision(80u)));
              });
    suite.add("scale-independent square-free column selection",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_scaled_squarefree_column_selection(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_scaled_squarefree_column_selection(MultiplePrecision(80u)));
              });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
