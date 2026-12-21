/***************************************************************************
 *            tests/test_spectrum.cpp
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

/** @file tests/test_spectrum.cpp
 *  @brief Independently test complex spectra and defective eigenvalues.
 */
#include <cmath>
#include <tuple>

#include "algebra/spectrum.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

template<class PR>
bool encloses(const FloatBounds<PR>& x, Int value, PR precision) {
    const FloatBounds<PR> exact(value, precision);
    return x.lower_raw() <= exact.lower_raw() &&
           x.upper_raw() >= exact.upper_raw();
}

template<class PR>
Void test_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = SpectralStatus;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    Spectrum<ApproximateTag, PR> approximate(precision);
    Spectrum<ValidatedTag, PR> validated(precision);

    // Real matrices with nonreal conjugate eigenvalues are not
    // real-diagonalizable but do have a complete spectrum.
    Matrix<AX> rotation(2u, 2u, azero);
    Matrix<VX> rotation_v(2u, 2u, vzero);
    rotation[0u][1u] = AX(-1, precision);
    rotation[1u][0u] = AX(1u, precision);
    rotation_v[0u][1u] = VX(-1, precision);
    rotation_v[1u][0u] = VX(1u, precision);
    const auto a = approximate(rotation);
    const auto v = validated(rotation_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      a.status == Status::SUCCESS && a.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      v.status == Status::SUCCESS && v.data.has_value());
    if (a.data && v.data) {
        const Int signs[2] = {-1, 1};
        for (SizeType k = 0u; k != 2u; ++k) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(a.data->eigenvalues[k].imaginary_part().get_d() -
                                                       static_cast<double>(signs[k])) < 1e-10);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(v.data->eigenvalues[k].real_part(), 0, precision) &&
                                                  encloses(v.data->eigenvalues[k].imaginary_part(),
                                                           signs[k], precision));
        }
    }
    // Certified complex conjugate pair across an interval family.
    rotation_v[0u][1u] -= VX(0, 1, precision) / VX(1024u, precision);
    const auto family = validated(rotation_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      family.status == Status::SUCCESS && family.data.has_value());
    if (family.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(family.data->eigenvalues[0u].imaginary_part(), -1, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          encloses(family.data->eigenvalues[1u].imaginary_part(), 1, precision));
    }

    // Defective 2x2 Jordan block: two eigenvalues, only one eigenvector.
    Matrix<AX> jordan(2u, 2u, azero);
    Matrix<VX> jordan_v(2u, 2u, vzero);
    jordan[0u][0u] = AX(2u, precision);
    jordan[1u][1u] = AX(2u, precision);
    jordan[0u][1u] = AX(1u, precision);
    jordan_v[0u][0u] = VX(2u, precision);
    jordan_v[1u][1u] = VX(2u, precision);
    jordan_v[0u][1u] = VX(1u, precision);
    const auto ja = approximate(jordan);
    const auto jv = validated(jordan_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      ja.status == Status::SUCCESS && ja.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      jv.status == Status::SUCCESS && jv.data.has_value());
    if (ja.data && jv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          ja.data->eigenvalues.size() == 2u &&
                                              jv.data->eigenvalues.size() == 2u);
        for (SizeType k = 0u; k != 2u; ++k) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(ja.data->eigenvalues[k].real_part().get_d() - 2.0) < 1e-10);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(jv.data->eigenvalues[k].real_part(), 2, precision) &&
                                                  encloses(jv.data->eigenvalues[k].imaginary_part(), 0, precision));
        }
    }

    // Higher-order triangular families also include defective matrices.
    Matrix<AX> triangular(3u, 3u, azero);
    Matrix<VX> triangular_v(3u, 3u, vzero);
    for (SizeType i = 0u; i != 3u; ++i) {
        const unsigned diagonal = i == 2u ? 5u : 2u;
        triangular[i][i] = AX(diagonal, precision);
        triangular_v[i][i] = VX(diagonal, precision);
    }
    triangular[0u][1u] = AX(1u, precision);
    triangular_v[0u][1u] = VX(1u, precision);
    triangular[1u][2u] = AX(1u, precision);
    triangular_v[1u][2u] = VX(1u, precision);
    const auto tri = approximate(triangular);
    const auto tri_v = validated(triangular_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      tri.status == Status::SUCCESS && tri.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      tri_v.status == Status::SUCCESS && tri_v.data.has_value());
    if (tri.data && tri_v.data) {
        const Int expected[3] = {2, 2, 5};
        for (SizeType i = 0u; i != 3u; ++i) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(tri_v.data->eigenvalues[i].real_part(),
                                                       expected[i], precision));
        }
    }
    // Diagonal intervals may cross; coordinate ordering remains valid.
    triangular_v[1u][1u] += VX(0, 1, precision) / VX(64u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      validated(triangular_v).status == Status::SUCCESS);

    // Closing the 3x3 cycle produces a dense, non-triangular real
    // matrix with characteristic polynomial
    // lambda^3 - 9*lambda^2 + 24*lambda - 21.
    // Its independently computed roots are one real and one
    // nonreal conjugate pair. The new approximate Schur backend
    // must report the complete spectrum, without eigenvectors.
    triangular[2u][0u] = AX(1u, precision);
    triangular_v[2u][0u] = VX(1u, precision);
    const auto dense = approximate(triangular);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      dense.status == Status::SUCCESS && dense.data.has_value());
    if (dense.data) {
        const double expected_real = 5.10380340273554;
        const double expected_pair_real = 1.94809829863223;
        const double expected_pair_imag = 0.565235851677171;
        SizeType real_count = 0u;
        SizeType negative_count = 0u;
        SizeType positive_count = 0u;
        for (const auto& eigenvalue: dense.data->eigenvalues) {
            const double real_part = eigenvalue.real_part().get_d();
            const double imaginary_part = eigenvalue.imaginary_part().get_d();
            if (std::abs(real_part - expected_real) < 1e-8 &&
                std::abs(imaginary_part) < 1e-8) {
                ++real_count;
            } else if (std::abs(real_part - expected_pair_real) < 1e-8 &&
                       std::abs(imaginary_part + expected_pair_imag) < 1e-8) {
                ++negative_count;
            } else if (std::abs(real_part - expected_pair_real) < 1e-8 &&
                       std::abs(imaginary_part - expected_pair_imag) < 1e-8) {
                ++positive_count;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          dense.data->eigenvalues.size() == 3u &&
                                              real_count == 1u && negative_count == 1u && positive_count == 1u);
    }
    // The original interval family now has a certified dense spectrum.
    // The point matrix is a member of the family; its independently
    // computed roots must lie inside the respective certified enclosures.
    const auto dense_v = validated(triangular_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      dense_v.status == Status::SUCCESS && dense_v.data.has_value());
    if (dense_v.data) {
        const double real[3] = {5.10380340273554, 1.94809829863223, 1.94809829863223};
        const double imag[3] = {0.0, -0.565235851677171, 0.565235851677171};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), dense_v.data->eigenvalues.size() == 3u);
        for (SizeType i = 0u; i != 3u; ++i) {
            SizeType hits = 0u;
            const VX re(ExactDouble(real[i]), precision), im(ExactDouble(imag[i]), precision);
            for (const auto& root: dense_v.data->eigenvalues) {
                if (root.real_part().lower_raw() <= re.lower_raw() && root.real_part().upper_raw() >= re.upper_raw() &&
                    root.imaginary_part().lower_raw() <= im.lower_raw() && root.imaginary_part().upper_raw() >= im.upper_raw()) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    }
}

//! \brief Complex spectra of coupled, interleaved 2x2 structural blocks.
template<class PR>
Void test_structural_complex_spectrum(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    Spectrum<ApproximateTag, PR> approximate(precision);
    Spectrum<ValidatedTag, PR> validated(precision);

    // The directed cycle {0,2} represents a real rotation with
    // spectrum {-i,+i}; the scalar components {1},{3} have 3,5.
    // Nonzero entries from the cyclic block into both scalar blocks
    // prevent the matrix from being block diagonal or triangular in
    // its stored order; nevertheless its spectrum is complete.
    const Int entries[4][4] = {
        {0, 1, -1, 0},
        {0, 3,  0, 1},
        {1, 1,  0, 0},
        {0, 0,  0, 5}
    };
    Matrix<AX> a(4u, 4u, azero);
    Matrix<VX> v(4u, 4u, vzero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            a[i][j] = AX(entries[i][j], precision);
            v[i][j] = VX(entries[i][j], precision);
        }
    }
    const auto point = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      point.status == SpectralStatus::SUCCESS && point.data.has_value());
    const auto check = [&](const Matrix<VX>& family) {
        const auto certified = validated(family);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified.status == SpectralStatus::SUCCESS &&
                                              certified.data.has_value());
        if (certified.data) {
            const auto& eigenvalues = certified.data->eigenvalues;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              eigenvalues.size() == 4u);
            const Int imaginary[2] = {-1, 1};
            for (SizeType k = 0u; k != 2u; ++k) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  encloses(eigenvalues[k].real_part(), 0, precision) &&
                                                      encloses(eigenvalues[k].imaginary_part(),
                                                               imaginary[k], precision));
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              encloses(eigenvalues[2u].real_part(), 3, precision) &&
                                                  encloses(eigenvalues[2u].imaginary_part(), 0, precision) &&
                                                  encloses(eigenvalues[3u].real_part(), 5, precision));
        }
    };
    check(v);
    if (point.data) {
        const auto& eigenvalues = point.data->eigenvalues;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          eigenvalues.size() == 4u);
        const Int imaginary[2] = {-1, 1};
        for (SizeType k = 0u; k != 2u; ++k) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              std::abs(eigenvalues[k].real_part().get_d()) < 1e-12 &&
                                                  std::abs(eigenvalues[k].imaginary_part().get_d() -
                                                           static_cast<double>(imaginary[k])) < 1e-12);
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          std::abs(eigenvalues[2u].real_part().get_d() - 3.0) < 1e-12 &&
                                              std::abs(eigenvalues[3u].real_part().get_d() - 5.0) < 1e-12);
    }

    // Independent family uncertainty in a cross-block edge and scalar
    // diagonal leaves the conjugate block and full root multiplicity sound.
    v[0u][1u] += VX(0, 1, precision) / VX(1024u, precision);
    v[1u][1u] += VX(0, 1, precision) / VX(1024u, precision);
    check(v);

    // A closing edge makes all four vertices strongly connected.
    // It is no longer a structural 1x1/2x2 case, but the new
    // approximate Schur backend must still compute the spectrum.
    // Characteristic polynomial:
    // lambda^4-8*lambda^3+16*lambda^2-9*lambda+16.
    a[3u][0u] = AX(1u, precision);
    v[3u][0u] = VX(1u, precision);
    const auto dense = approximate(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      dense.status == SpectralStatus::SUCCESS && dense.data.has_value());
    if (dense.data) {
        const double expected_real[2] = {2.90371299040682, 5.07346898592983};
        const double pair_real = 0.0114090118316761;
        const double pair_imag = 1.04208853101622;
        SizeType real_count = 0u, positive_count = 0u, negative_count = 0u;
        for (const auto& eigenvalue: dense.data->eigenvalues) {
            const double re = eigenvalue.real_part().get_d();
            const double im = eigenvalue.imaginary_part().get_d();
            if (std::abs(im) < 1e-8 &&
                (std::abs(re - expected_real[0u]) < 1e-8 ||
                 std::abs(re - expected_real[1u]) < 1e-8)) {
                ++real_count;
            } else if (std::abs(re - pair_real) < 1e-8 &&
                       std::abs(im - pair_imag) < 1e-8) {
                ++positive_count;
            } else if (std::abs(re - pair_real) < 1e-8 &&
                       std::abs(im + pair_imag) < 1e-8) {
                ++negative_count;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          dense.data->eigenvalues.size() == 4u &&
                                              real_count == 2u && negative_count == 1u && positive_count == 1u);
    }
    // A dense interval family containing the original point matrix.
    const auto dense_v = validated(v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      dense_v.status == SpectralStatus::SUCCESS && dense_v.data.has_value());
    if (dense_v.data) {
        const double real[4] = {2.90371299040682, 5.07346898592983, 0.0114090118316761, 0.0114090118316761};
        const double imag[4] = {0.0, 0.0, -1.04208853101622, 1.04208853101622};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), dense_v.data->eigenvalues.size() == 4u);
        for (SizeType i = 0u; i != 4u; ++i) {
            SizeType hits = 0u;
            const VX re(ExactDouble(real[i]), precision), im(ExactDouble(imag[i]), precision);
            for (const auto& root: dense_v.data->eigenvalues) {
                if (root.real_part().lower_raw() <= re.lower_raw() && root.real_part().upper_raw() >= re.upper_raw() &&
                    root.imaginary_part().lower_raw() <= im.lower_raw() && root.imaginary_part().upper_raw() >= im.upper_raw()) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    }
}

//! \brief Mixed SCCs: an irreducible 3x3, a 2x2, and a scalar.
template<class PR>
Void test_mixed_schur_components(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    Matrix<AX> a(6u, 6u, AX(0u, precision));
    Matrix<VX> v(6u, 6u, VX(0u, precision));

    // Interleave coordinates so the matrix is not triangular in its
    // stored order. SCC {0,2,5} has characteristic polynomial
    // (lambda-9)(lambda^2+9); SCC {1,4} is a rotation with
    // eigenvalues {-i,+i}; SCC {3} has eigenvalue 7.
    // Directed cross-block edges {0,2,5}->{1,4}->{3} do not
    // alter the determinant of lambda*I-A.
    const Int coefficients[6][6] = {
        { 4, 2, 5,  0,  0,  0},
        { 0, 0, 0,  3, -1,  0},
        { 3, 0, 4, -2,  0, -4},
        { 0, 0, 0,  7,  0,  0},
        { 0, 1, 0,  0,  0,  0},
        {-4, 0, 0,  0, -1,  1}
    };
    for (SizeType i = 0u; i != 6u; ++i) {
        for (SizeType j = 0u; j != 6u; ++j) {
            a[i][j] = AX(coefficients[i][j], precision);
            v[i][j] = VX(coefficients[i][j], precision);
        }
    }

    const auto approximate = Spectrum<ApproximateTag, PR>(precision)(a);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      approximate.status == SpectralStatus::SUCCESS &&
                                          approximate.data.has_value());
    if (approximate.data) {
        const auto& eigenvalues = approximate.data->eigenvalues;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          eigenvalues.size() == 6u);
        const double expected_real[2] = {7.0, 9.0};
        const double expected_imag[4] = {-3.0, -1.0, 1.0, 3.0};
        SizeType real_hits[2] = {0u, 0u};
        SizeType imaginary_hits[4] = {0u, 0u, 0u, 0u};
        for (const auto& eigenvalue: eigenvalues) {
            const double re = eigenvalue.real_part().get_d();
            const double im = eigenvalue.imaginary_part().get_d();
            for (SizeType k = 0u; k != 2u; ++k) {
                if (std::abs(re - expected_real[k]) < 1e-8 &&
                    std::abs(im) < 1e-8) {
                    ++real_hits[k];
                }
            }
            for (SizeType k = 0u; k != 4u; ++k) {
                if (std::abs(re) < 1e-8 &&
                    std::abs(im - expected_imag[k]) < 1e-8) {
                    ++imaginary_hits[k];
                }
            }
        }
        for (SizeType k = 0u; k != 2u; ++k) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              real_hits[k] == 1u);
        }
        for (SizeType k = 0u; k != 4u; ++k) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              imaginary_hits[k] == 1u);
        }
    }

    // The dense 3x3 component is certified independently, together
    // with the exact scalar and quadratic components.
    const Spectrum<ValidatedTag, PR> validated(precision);
    const auto check = [&](const Matrix<VX>& family) {
        const auto certified = validated(family);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified.status == SpectralStatus::SUCCESS && certified.data.has_value());
        if (!certified.data) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), certified.data->eigenvalues.size() == 6u);
        const Int re[6] = {9, 0, 0, 0, 0, 7};
        const Int im[6] = {0, -3, 3, -1, 1, 0};
        for (SizeType i = 0u; i != 6u; ++i) {
            SizeType hits = 0u;
            for (const auto& root: certified.data->eigenvalues) {
                if (encloses(root.real_part(), re[i], precision) &&
                    encloses(root.imaginary_part(), im[i], precision)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    };
    check(v);

    // Uncertainty in a forward cross-block coefficient cannot change
    // the spectrum of the diagonal SCCs.
    v[0u][1u] += VX(-1, 1, precision);
    check(v);
}

//! \brief Dense real roots, separated complex pairs, and unresolved families.
template<class PR>
Void test_validated_dense_spectrum(PR precision) {
    using X = FloatBounds<PR>;
    using Status = SpectralStatus;
    const X zero(0u, precision);
    const Spectrum<ValidatedTag, PR> solver(precision);
    const auto check = [&](const Matrix<X>& A, const std::vector<std::pair<Int, Int>>& expected,
                           const X& scale) {
        const auto result = solver(A);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == Status::SUCCESS && result.data.has_value());
        if (!result.data) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.data->eigenvalues.size() == A.row_size());
        for (const auto& root: expected) {
            const X real = X(root.first, precision) * scale;
            const X imaginary = X(root.second, precision) * scale;
            SizeType hits = 0u;
            for (const auto& lambda: result.data->eigenvalues) {
                if (lambda.real_part().lower_raw() <= real.lower_raw() &&
                    lambda.real_part().upper_raw() >= real.upper_raw() &&
                    lambda.imaginary_part().lower_raw() <= imaginary.lower_raw() &&
                    lambda.imaginary_part().upper_raw() >= imaginary.upper_raw()) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == 1u);
        }
    };

    // Characteristic polynomial (t-3)((t-3)^2-4); irreducible SCC.
    const Int real[3][3] = {
        {3, 1, 1},
        {2, 3, 0},
        {2, 0, 3}
    };
    Matrix<X> real_matrix(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            real_matrix[i][j] = X(real[i][j], precision);
        }
    }
    const X unit_scale(1u, precision);
    const std::vector<std::pair<Int, Int>> real_roots{
        {1, 0},
        {3, 0},
        {5, 0}
    };
    check(real_matrix, real_roots, unit_scale);
    // The scaled coefficients and their shifted moduli still fit in
    // binary64, even though some of their squares do not.
    const X real_scale(ExactDouble(std::ldexp(1.0, 200)), precision);
    check(real_matrix * real_scale, real_roots, real_scale);

    // Two separated conjugate pairs with exact roots +/-i and +/-3i.
    const Int four[4][4] = {
        { 0,  0, -1, 2},
        { 0,  0, -2, 1},
        { 1,  2,  0, 0},
        {-2, -1,  0, 0}
    };
    Matrix<X> complex_matrix(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            complex_matrix[i][j] = X(four[i][j], precision);
        }
    }
    const std::vector<std::pair<Int, Int>> complex_roots{
        {0, -1},
        {0,  1},
        {0, -3},
        {0,  3}
    };
    check(complex_matrix, complex_roots, unit_scale);
    const X complex_scale(ExactDouble(std::ldexp(1.0, 160)), precision);
    check(complex_matrix * complex_scale, complex_roots, complex_scale);

    // The midpoint has roots 0,1,2. The interval family is irreducible
    // structurally and includes the defective double root 1/2 (choose
    // A01=1, A10=-1/4 and all other off-diagonals zero). Disjoint
    // one-root disks cannot uniformly certify this family.
    Matrix<X> unresolved(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        for (SizeType j = 0u; j != 3u; ++j) {
            unresolved[i][j] = i == j ? X(static_cast<unsigned>(i), precision)
                                      : X(-1, 1, precision);
        }
    }
    const auto failure = solver(unresolved);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      failure.status == Status::INCONCLUSIVE && !failure.data.has_value());
}

//! \brief Certify dense repeated and defective spectra without assuming eigenvectors.
template<class PR>
Void test_validated_root_clusters(PR precision) {
    using X = FloatBounds<PR>;
    using Status = SpectralStatus;
    const X zero(0u, precision);
    const Spectrum<ValidatedTag, PR> solver(precision);
    const auto check = [&](const Matrix<X>& A, const std::vector<std::tuple<Int, Int, SizeType>>& expected) {
        const auto result = solver(A);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.status == Status::SUCCESS && result.data.has_value());
        if (!result.data) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          result.data->eigenvalues.size() == A.row_size());
        for (const auto& [re, im, multiplicity]: expected) {
            SizeType hits = 0u;
            for (const auto& root: result.data->eigenvalues) {
                if (encloses(root.real_part(), re, precision) &&
                    encloses(root.imaginary_part(), im, precision)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), hits == multiplicity);
        }
    };

    // I+uu^T, u=(1,1,1): eigenvalues 1,1,4, diagonalizable.
    Matrix<X> semisimple(3u, 3u, X(1u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        semisimple[i][i] = X(2u, precision);
    }
    check(semisimple, {
                          {1, 0, 2u},
                          {4, 0, 1u}
    });

    // All entries are nonzero. A=u*v^T, v^T*u=0, hence A^2=0
    // but A!=0. Its zero eigenvalue has algebraic multiplicity 3
    // and geometric multiplicity 2. Schur need not supply candidates.
    Matrix<X> nilpotent(3u, 3u, X(1u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        nilpotent[i][2u] = X(-2, precision);
    }
    check(nilpotent, {
                         {0, 0, 3u}
    });

    // An irreducible real matrix with A^2=-I: each of +/-i has
    // algebraic multiplicity two, not four unrelated simple roots.
    const Int coefficients[4][4] = {
        {0, 0,  0, -1},
        {3, 1, -2, -1},
        {1, 1, -1, -2},
        {1, 0,  0,  0}
    };
    Matrix<X> repeated_complex(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        for (SizeType j = 0u; j != 4u; ++j) {
            repeated_complex[i][j] = X(coefficients[i][j], precision);
        }
    }
    check(repeated_complex, {
                                {0, -1, 2u},
                                {0,  1, 2u}
    });

    // Every member is close to the defective nilpotent point matrix.
    // The rank-one matrix itself belongs to the family; the three
    // certified labels must enclose its triple zero. A perturbation
    // of A00 to delta has polynomial t(t^2-delta*t-delta).
    // For delta=-1/1024 the nonzero roots are genuinely nonreal.
    Matrix<X> family(nilpotent);
    family[0u][0u] += X(-1, 0, precision) / X(1024u, precision);
    check(family, {
                      {0, 0, 3u}
    });
    const auto perturbed = solver(family);
    if (perturbed.data) {
        const X delta = -X(1u, precision) / X(1024u, precision);
        const X real = delta / X(2u, precision);
        const X imaginary = sqrt(-sqr(delta) - X(4u, precision) * delta) / X(2u, precision);
        SizeType positive = 0u, negative = 0u;
        for (const auto& root: perturbed.data->eigenvalues) {
            const bool encloses_real = root.real_part().lower_raw() <= real.lower_raw() &&
                                       root.real_part().upper_raw() >= real.upper_raw();
            if (encloses_real && root.imaginary_part().lower_raw() <= imaginary.lower_raw() &&
                root.imaginary_part().upper_raw() >= imaginary.upper_raw()) {
                ++positive;
            }
            if (encloses_real && root.imaginary_part().lower_raw() <= (-imaginary).lower_raw() &&
                root.imaginary_part().upper_raw() >= (-imaginary).upper_raw()) {
                ++negative;
            }
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          positive == 3u && negative == 3u);
    }

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // The midpoint sum of the large coefficient overflows binary64.
        // The weighted three-cycle still has characteristic polynomial
        // t^3-2^-15 and admits a certified full cluster.
        using Raw = typename X::RawType;
        Matrix<X> cycle(3u, 3u, zero);
        cycle[0u][1u] = X(ExactDouble(std::ldexp(1.0, 1023)), precision);
        cycle[1u][2u] = X(ExactDouble(std::ldexp(1.0, -1022)), precision);
        cycle[2u][0u] = X(ExactDouble(std::ldexp(1.0, -16)), precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), !is_finite(cycle[0u][1u].value_raw()));
        const auto cluster = solver(cycle);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), cluster.status == Status::SUCCESS && cluster.data);
        if (cluster.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(), cluster.data->eigenvalues.size() == 3u);
            const Raw radius(ExactDouble(std::ldexp(1.0, -5)), precision);
            for (const auto& value: cluster.data->eigenvalues) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  value.real_part().upper_raw() >= radius && value.real_part().lower_raw() <= -radius / Raw(2u, precision));
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  value.imaginary_part().lower_raw() <= -radius && value.imaginary_part().upper_raw() >= radius);
            }
        }
    }
}

//! \brief A small initial radius must not exhaust the complete cluster search.
Void test_high_precision_cluster_search() {
    const MultiplePrecision precision(256u);
    using X = FloatBounds<MultiplePrecision>;
    const X zero(0u, precision);
    const X divisor(1024u, precision);
    // A=u*v^T at the midpoint and A^2=0 since v^T*u=0. Perturbing
    // A00 by delta gives t(t^2-delta*t-delta). All roots stay in the
    // fallback disk of radius 1/4, but exceed the tiny trial radii
    // from the midpoint and the 256-bit precision slack.
    Matrix<X> family(3u, 3u, X(1u, precision));
    for (SizeType i = 0u; i != 3u; ++i) {
        family[i][2u] = X(-2, precision);
    }
    family[0u][0u] += X(-1, 1, precision) / divisor;
    auto& ctx = AlgebraTesting::context();
    const auto result = Spectrum<ValidatedTag, MultiplePrecision>(precision)(family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.status == SpectralStatus::SUCCESS && result.data);
    if (result.data) {
        const X delta = X(1u, precision) / divisor;
        const X largest = (delta + sqrt(sqr(delta) + X(4u, precision) * delta)) / X(2u, precision);
        const X imaginary = sqrt(X(4u, precision) * delta - sqr(delta)) / X(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.data->eigenvalues.size() == 3u);
        for (const auto& root: result.data->eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, root.real_part().lower_raw() <= zero.lower_raw() &&
                                                       root.real_part().upper_raw() >= largest.upper_raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, root.imaginary_part().lower_raw() <= (-imaginary).lower_raw() &&
                                                       root.imaginary_part().upper_raw() >= imaginary.upper_raw());
        }
    }
}

//! \brief In-place translation preserves the original two-buffer enclosure.
template<class PR>
Void test_shifted_spectral_coefficients(PR precision) {
    using X = FloatBounds<PR>;
    using CX = Complex<X>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const auto same_interval = [](const X& a, const X& b) -> bool {
        return a.lower_raw() == b.lower_raw() && a.upper_raw() == b.upper_raw();
    };
    const auto same_complex = [&](const CX& a, const CX& b) -> bool {
        return same_interval(a.real_part(), b.real_part()) &&
               same_interval(a.imaginary_part(), b.imaginary_part());
    };
    const auto check_translation = [&](const std::vector<X>& coefficients,
                                       const CX& center) {
        const auto actual = detail::shifted_spectral_coefficients(
            coefficients, center, precision);
        // Original allocation-heavy recurrence, independent of the
        // new in-place indexing. Compare both endpoints, not just
        // overlap, to detect any change in interval evaluation order.
        std::vector<CX> expected{CX(coefficients.back(), zero)};
        for (SizeType j = coefficients.size() - 1u; j != 0u; --j) {
            std::vector<CX> next(expected.size() + 1u, CX(zero, zero));
            next[0u] = expected[0u] * center + CX(coefficients[j - 1u], zero);
            for (SizeType k = 1u; k != expected.size(); ++k) {
                next[k] = expected[k - 1u] + expected[k] * center;
            }
            next.back() = expected.back();
            expected = std::move(next);
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          actual.size() == expected.size());
        if (actual.size() == expected.size()) {
            for (SizeType j = 0u; j != actual.size(); ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  same_complex(actual[j], expected[j]));
            }
        }
        return actual;
    };

    // p(t)=(t-2)(t^2+1); p(i+w)=(-2-4i)w+(-2+3i)w^2+w^3.
    const std::vector<X> polynomial{-two_value, one, -two_value, one};
    const auto shifted = check_translation(polynomial, CX(zero, one));
    const std::vector<CX> exact{
        CX(zero, zero), CX(-two_value, X(-4, precision)),
        CX(-two_value, X(3u, precision)), CX(one, zero)};
    if (shifted.size() == exact.size()) {
        for (SizeType j = 0u; j != shifted.size(); ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              same_complex(shifted[j], exact[j]));
        }
    }

    // Uncertain polynomial coefficients at a nonreal singleton center.
    // The irrational enclosure ensures nontrivial directed rounding.
    const X root = sqrt(two_value);
    const CX rounded_center(X(root.lower_raw()), X(-root.upper_raw()));
    const std::vector<X> family{
        X(-2, -1, precision), X(0, 1, precision), -root,
        X(2, 3, precision), zero, one};
    check_translation(family, rounded_center);
    check_translation(family, CX(zero, zero));
    check_translation({X(-1, 1, precision)}, rounded_center);
    const std::vector<X> empty;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      detail::shifted_spectral_coefficients(empty, rounded_center, precision).empty());
}

//! \brief Root counts must not depend on representability of a common power of r.
template<class PR>
Void test_rouche_monomial_scaling(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const X large_radius(ExactDouble(std::ldexp(1.0, 600)), precision);
    const X small_radius(ExactDouble(std::ldexp(1.0, -600)), precision);
    const X four_value(4u, precision);
    const X half = one / two_value;
    const auto proves = [&](const std::vector<X>& magnitudes,
                            const X& radius, SizeType count) {
        return detail::certifies_rouche_monomial(magnitudes, radius, count, precision);
    };

    // p(w)=1+w+w^2: both roots lie inside the large disk. For
    // p(w)=w^2+w^3, precisely the double zero lies in the small disk.
    // In binary64 the direct r^2 is respectively nonfinite or
    // underflows, although the relative dominance is unambiguous.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({one, one, one}, large_radius, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({zero, zero, one, one}, small_radius, 2u));

    // Both sides of the dominant term contribute. Their magnitudes
    // are chosen so the relative sums stay moderate.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({large_radius, one, two_value, small_radius / four_value},
                                             large_radius, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({zero, small_radius / four_value, two_value, large_radius},
                                             small_radius, 2u));

    // Exact equality cannot certify a count: these polynomials
    // include a root on the boundary of the corresponding disk.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({zero, large_radius, one}, large_radius, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({zero, zero, one, large_radius}, small_radius, 2u));

    // Multiple nonzero terms on both sides: at r=2 the relative
    // remainder is 1+1+2+2=6, and at r=1/2 it is 1+1+1+1=4.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({four_value, two_value, X(7u, precision), one, half},
                                             two_value, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({four_value, two_value, X(6u, precision), one, half},
                                              two_value, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({half * half, half, X(5u, precision), two_value, four_value},
                                             half, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({half * half, half, four_value, two_value, four_value},
                                              half, 2u));

    // Interval magnitudes require the lower bound of the dominant
    // coefficient to exceed the sum of all other upper bounds.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({zero, X(0, 1, precision) * small_radius / four_value,
                                              X(1, 2, precision), zero},
                                             small_radius, 2u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({zero, X(0, 2, precision) * small_radius,
                                               X(1, 3, precision), zero},
                                              small_radius, 2u));

    // Invalid inputs and a zero dominant lower bound are never proofs.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({}, one, 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one}, one, 1u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one}, zero, 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one}, -one, 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one}, X(1, 2, precision), 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one, -one}, one, 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({zero, X(0, 1, precision)}, one, 1u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one, X(0.0_x, inf, precision)}, one, 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({one}, X(0.0_x, inf, precision), 0u));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !proves({X(2, 1, precision)}, one, 0u));
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        // Overflow of either relative sum or their addition must
        // never turn an inconclusive comparison into a root count.
        const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !proves({extent, one}, one / four_value, 1u));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !proves({one, extent}, four_value, 0u));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          !proves({extent, extent, extent}, one, 1u));
    }
    // The constant term can also dominate, certifying zero roots.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      proves({two_value, one}, half, 0u));
}

//! \brief Degenerate dimensions, definite/indefinite 2x2 discriminants,
//! non-finite input and overflow paths of the exact small-matrix solver.
template<class PR>
Void test_small_and_degenerate_cases(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Status = SpectralStatus;
    const AX azero(0u, precision);
    const VX vzero(0u, precision);
    const AX aone(1u, precision);
    const VX vone(1u, precision);
    Spectrum<ApproximateTag, PR> approximate(precision);
    Spectrum<ValidatedTag, PR> validated(precision);
    auto& ctx = AlgebraTesting::context();

    // A non-square matrix violates the precondition.
    Matrix<AX> rectangular(2u, 3u, azero);
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx, (void)approximate(rectangular));

    // The empty matrix has no spectrum; the 1x1 matrix has its entry.
    Matrix<AX> empty(0u, 0u, azero);
    Matrix<VX> empty_v(0u, 0u, vzero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate(empty).status == Status::UNSUPPORTED_DIMENSION);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(empty_v).status == Status::UNSUPPORTED_DIMENSION);
    Matrix<AX> single(1u, 1u, azero);
    single[0u][0u] = AX(5, precision);
    Matrix<VX> single_v(1u, 1u, vzero);
    single_v[0u][0u] = VX(5, precision);
    const auto sa = approximate(single);
    const auto sv = validated(single_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sa.status == Status::SUCCESS && sa.data->eigenvalues.size() == 1u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sv.status == Status::SUCCESS && sv.data->eigenvalues.size() == 1u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, sa.data->eigenvalues[0u].real_part().get_d() == 5.0);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(sv.data->eigenvalues[0u].real_part(), 5, precision));

    // Positive discriminant, positive trace: two distinct real roots.
    Matrix<AX> diagonal(2u, 2u, azero);
    diagonal[0u][0u] = AX(2u, precision);
    diagonal[1u][1u] = AX(3u, precision);
    Matrix<VX> diagonal_v(2u, 2u, vzero);
    diagonal_v[0u][0u] = VX(2u, precision);
    diagonal_v[1u][1u] = VX(3u, precision);
    const auto da = approximate(diagonal);
    const auto dv = validated(diagonal_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, da.status == Status::SUCCESS && dv.status == Status::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(da.data->eigenvalues[0u].real_part().get_d() - 2.0) < 1e-10);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(da.data->eigenvalues[1u].real_part().get_d() - 3.0) < 1e-10);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(dv.data->eigenvalues[0u].real_part(), 2, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(dv.data->eigenvalues[1u].real_part(), 3, precision));

    // Positive discriminant, negative trace.
    Matrix<AX> negative_trace(2u, 2u, azero);
    negative_trace[0u][0u] = AX(-2, precision);
    negative_trace[1u][1u] = AX(-3, precision);
    const auto na = approximate(negative_trace);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, na.status == Status::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(na.data->eigenvalues[0u].real_part().get_d() + 3.0) < 1e-10);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(na.data->eigenvalues[1u].real_part().get_d() + 2.0) < 1e-10);

    // The validated quadratic formula must also take the stable
    // negative-trace branch. These exact interval entries enclose the
    // distinct eigenvalues -3 and -2 without a Schur approximation.
    Matrix<VX> negative_trace_v(2u, 2u, vzero);
    negative_trace_v[0u][0u] = VX(-2, precision);
    negative_trace_v[1u][1u] = VX(-3, precision);
    const auto nv = validated(negative_trace_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, nv.status == Status::SUCCESS && nv.data.has_value());
    if (nv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, nv.data->eigenvalues.size() == 2u);
        if (nv.data->eigenvalues.size() == 2u) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(nv.data->eigenvalues[0u].real_part(), -3, precision) && encloses(nv.data->eigenvalues[0u].imaginary_part(), 0, precision));
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(nv.data->eigenvalues[1u].real_part(), -2, precision) && encloses(nv.data->eigenvalues[1u].imaginary_part(), 0, precision));
        }
    }

    // Positive discriminant, zero trace.
    Matrix<AX> zero_trace(2u, 2u, azero);
    zero_trace[0u][1u] = aone;
    zero_trace[1u][0u] = aone;
    const auto za = approximate(zero_trace);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, za.status == Status::SUCCESS);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(za.data->eigenvalues[0u].real_part().get_d() + 1.0) < 1e-10);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(za.data->eigenvalues[1u].real_part().get_d() - 1.0) < 1e-10);

    // A validated 2x2 matrix with positive discriminant and zero trace
    // exercises the nonpositive, nonnegative trace alternative in the
    // cancellation-resistant quadratic formula. Both roots are exact.
    Matrix<VX> zero_trace_v(2u, 2u, vzero);
    zero_trace_v[0u][1u] = vone;
    zero_trace_v[1u][0u] = vone;
    const auto zv = validated(zero_trace_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, zv.status == Status::SUCCESS && zv.data.has_value());
    if (zv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, zv.data->eigenvalues.size() == 2u);
        if (zv.data->eigenvalues.size() == 2u) {
            const bool negative_root = encloses(zv.data->eigenvalues[0u].real_part(), -1, precision) && encloses(zv.data->eigenvalues[0u].imaginary_part(), 0, precision);
            const bool positive_root = encloses(zv.data->eigenvalues[1u].real_part(), 1, precision) && encloses(zv.data->eigenvalues[1u].imaginary_part(), 0, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, negative_root && positive_root);
        }
    }

    // A dense symmetric pair exercises both signs of the trace in the
    // stable quadratic formula. The roots are exactly centre +/- 1.
    for (const Int centre: {-3, 3}) {
        Matrix<AX> dense_point(2u, 2u, aone);
        Matrix<VX> dense_bounds(2u, 2u, vone);
        dense_point[0u][0u] = dense_point[1u][1u] = AX(centre, precision);
        dense_bounds[0u][0u] = dense_bounds[1u][1u] = VX(centre, precision);
        const auto point = approximate(dense_point);
        const auto enclosure = validated(dense_bounds);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, point.status == Status::SUCCESS && point.data);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, enclosure.status == Status::SUCCESS && enclosure.data);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, point.data->eigenvalues[0u].real_part().raw() == AX(centre - 1, precision).raw());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, point.data->eigenvalues[1u].real_part().raw() == AX(centre + 1, precision).raw());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(enclosure.data->eigenvalues[0u].real_part(), centre - 1, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(enclosure.data->eigenvalues[1u].real_part(), centre + 1, precision));
    }

    // The full spectrum exists with multiplicity even for a defective
    // dense matrix. This shift of a square-zero matrix has two roots at 3.
    Matrix<AX> defective_point(2u, 2u, aone);
    Matrix<VX> defective_bounds(2u, 2u, vone);
    defective_point[0u][0u] = AX(2u, precision);
    defective_point[1u][1u] = AX(4u, precision);
    defective_point[1u][0u] = -aone;
    defective_bounds[0u][0u] = VX(2u, precision);
    defective_bounds[1u][1u] = VX(4u, precision);
    defective_bounds[1u][0u] = -vone;
    const auto repeated_point = approximate(defective_point);
    const auto repeated_bounds = validated(defective_bounds);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, repeated_point.status == Status::SUCCESS && repeated_point.data);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, repeated_bounds.status == Status::SUCCESS && repeated_bounds.data);
    for (const auto& root: repeated_point.data->eigenvalues) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, root.real_part().raw() == AX(3u, precision).raw() && root.imaginary_part().raw() == azero.raw());
    }
    for (const auto& root: repeated_bounds.data->eigenvalues) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(root.real_part(), 3, precision) && encloses(root.imaginary_part(), 0, precision));
    }

    // A fixed labelling by coordinate remains valid for overlapping
    // diagonal ranges of a triangular interval family.
    Matrix<VX> overlapping_diagonal(2u, 2u, vzero);
    overlapping_diagonal[0u][0u] = VX(0, 2, precision);
    overlapping_diagonal[1u][1u] = VX(1, 3, precision);
    overlapping_diagonal[0u][1u] = vone;
    const auto overlapping_roots = validated(overlapping_diagonal);
    ARIADNE_TESTING_REQUIRE_CTX(ctx, overlapping_roots.status == Status::SUCCESS && overlapping_roots.data);
    for (SizeType i = 0u; i != 2u; ++i) {
        const auto& root = overlapping_roots.data->eigenvalues[i];
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(overlapping_diagonal[i][i], root.real_part()));
        ARIADNE_TESTING_PROVE_CTX(ctx, refines(root.real_part(), overlapping_diagonal[i][i]));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(root.imaginary_part(), 0, precision));
    }

    // Uncertain discriminant (interval straddling zero) is inconclusive.
    Matrix<VX> uncertain(2u, 2u, vzero);
    uncertain[0u][1u] = vone;
    uncertain[1u][0u] = VX(-1, 1, precision) / VX(4u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(uncertain).status == Status::INCONCLUSIVE);

    // Non-finite entries are inconclusive.
    Matrix<AX> overflow(2u, 2u, azero);
    overflow[0u][0u] = AX(AX::RawType::nan(precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate(overflow).status == Status::INCONCLUSIVE);
    Matrix<VX> nonfinite_entry(1u, 1u, VX(0u, precision));
    nonfinite_entry[0u][0u] = VX(-inf, 0.0_x, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(nonfinite_entry).status == Status::INCONCLUSIVE);
    Matrix<VX> nonfinite_entry2(1u, 1u, VX(0u, precision));
    nonfinite_entry2[0u][0u] = VX(0.0_x, inf, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(nonfinite_entry2).status == Status::INCONCLUSIVE);

    const Matrix<VX> inverted(1u, 1u, VX(1, 0, precision));
    const auto rejected_bounds = validated(inverted);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejected_bounds.status == Status::INCONCLUSIVE && !rejected_bounds.data);

    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        Matrix<AX> overflow_disc(2u, 2u, azero);
        overflow_disc[0u][1u] = pow(AX(2u, precision), 600);
        overflow_disc[1u][0u] = pow(AX(2u, precision), 600);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate(overflow_disc).status == Status::INCONCLUSIVE);

        Matrix<VX> interval_overflow_disc(2u, 2u, vzero);
        interval_overflow_disc[0u][1u] = pow(VX(2u, precision), 600);
        interval_overflow_disc[1u][0u] = interval_overflow_disc[0u][1u];
        const auto uncertain_overflow = validated(interval_overflow_disc);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, uncertain_overflow.status == Status::INCONCLUSIVE && !uncertain_overflow.data);

        // The large diagonal difference overflows and the small one
        // squares to zero in binary64. Both diagonal roots remain exact.
        const auto check_triangular = [&](double value) {
            const ExactDouble magnitude(value);
            const AX magnitude_point(magnitude, precision);
            const VX magnitude_bounds(magnitude, precision);
            for (const SizeType row: {0u, 1u}) {
                const SizeType col = 1u - row;
                Matrix<AX> triangular_point(2u, 2u, azero);
                Matrix<VX> triangular_bounds(2u, 2u, vzero);
                triangular_point[row][row] = magnitude_point;
                triangular_point[col][col] = -magnitude_point;
                triangular_point[row][col] = aone;
                triangular_bounds[row][row] = magnitude_bounds;
                triangular_bounds[col][col] = -magnitude_bounds;
                triangular_bounds[row][col] = VX(-1, 1, precision);
                const auto point_roots = approximate(triangular_point);
                const auto bounds_roots = validated(triangular_bounds);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, point_roots.status == Status::SUCCESS && point_roots.data);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, bounds_roots.status == Status::SUCCESS && bounds_roots.data);
                if (point_roots.data && bounds_roots.data) {
                    const auto& point = point_roots.data->eigenvalues;
                    const auto& bounds = bounds_roots.data->eigenvalues;
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, point.size() == 2u && bounds.size() == 2u);
                    if (point.size() == 2u && bounds.size() == 2u) {
                        const AX expected[2] = {-magnitude_point, magnitude_point};
                        for (SizeType i = 0u; i != 2u; ++i) {
                            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, point[i].real_part().raw() == expected[i].raw() && point[i].imaginary_part().raw() == azero.raw());
                            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, bounds[i].real_part().lower_raw() == expected[i].raw() && bounds[i].real_part().upper_raw() == expected[i].raw() && encloses(bounds[i].imaginary_part(), 0, precision));
                        }
                    }
                }
            }
        };
        check_triangular(std::ldexp(1.0, 1023));
        check_triangular(std::ldexp(1.0, -600));

        // The coupling product underflows while its square root is representable.
        // The second pair includes a subnormal coupling and limits the scaling
        // to keep the larger coupling in range when squared.
        const auto check_asymmetric = [&](int small_exponent, int large_exponent, Int center) {
            const ExactDouble small_coupling(std::ldexp(1.0, small_exponent));
            const ExactDouble large_coupling(std::ldexp(1.0, large_exponent));
            const ExactDouble expected_offset(std::ldexp(1.0, (small_exponent + large_exponent) / 2));
            for (const Int sign: {-1, 1}) {
                Matrix<AX> point(2u, 2u, azero);
                Matrix<VX> bounds(2u, 2u, vzero);
                point[0u][0u] = point[1u][1u] = AX(center, precision);
                bounds[0u][0u] = bounds[1u][1u] = VX(center, precision);
                point[0u][1u] = AX(small_coupling, precision);
                bounds[0u][1u] = VX(small_coupling, precision);
                point[1u][0u] = AX(sign, precision) * AX(large_coupling, precision);
                bounds[1u][0u] = VX(sign, precision) * VX(large_coupling, precision);
                const auto point_roots = approximate(point);
                const auto bounds_roots = validated(bounds);
                ARIADNE_TESTING_REQUIRE_CTX(ctx, point_roots.status == Status::SUCCESS && point_roots.data);
                ARIADNE_TESTING_REQUIRE_CTX(ctx, bounds_roots.status == Status::SUCCESS && bounds_roots.data);
                for (SizeType i = 0u; i != 2u; ++i) {
                    const Int direction = i == 0u ? -1 : 1;
                    const AX point_offset = AX(direction, precision) * AX(expected_offset, precision);
                    const VX bounds_offset = VX(direction, precision) * VX(expected_offset, precision);
                    const auto& point_root = point_roots.data->eigenvalues[i];
                    const auto& bounds_root = bounds_roots.data->eigenvalues[i];
                    const AX point_real = sign > 0 ? AX(center, precision) + point_offset : AX(center, precision);
                    const VX bounds_real = sign > 0 ? VX(center, precision) + bounds_offset : VX(center, precision);
                    ARIADNE_TESTING_PROVE_CTX(ctx, point_root.real_part().raw() == point_real.raw());
                    ARIADNE_TESTING_PROVE_CTX(ctx, point_root.imaginary_part().raw() == (sign < 0 ? point_offset : azero).raw());
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(bounds_real, bounds_root.real_part()));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(sign < 0 ? bounds_offset : vzero, bounds_root.imaginary_part()));
                }
            }
        };
        for (const Int center: {0, 1}) {
            check_asymmetric(-700, -500, center);
            check_asymmetric(-1070, -20, center);
        }

        // The rotation has eigenvalues +/-i*s and the symmetric pair
        // has eigenvalues +/-s, even when s*s is below the binary64 range.
        for (const double scale: {std::ldexp(1.0, -600), 0x1p-1074}) {
            const AX point_scale(ExactDouble(scale), precision);
            const VX bounds_scale(ExactDouble(scale), precision);
            for (const Int sign: {-1, 1}) {
                Matrix<AX> dense_point(2u, 2u, azero);
                Matrix<VX> dense_bounds(2u, 2u, vzero);
                dense_point[0u][1u] = AX(sign, precision) * point_scale;
                dense_point[1u][0u] = point_scale;
                dense_bounds[0u][1u] = VX(sign, precision) * bounds_scale;
                dense_bounds[1u][0u] = bounds_scale;
                const auto point = approximate(dense_point);
                const auto bounds = validated(dense_bounds);
                ARIADNE_TESTING_REQUIRE_CTX(ctx, point.status == Status::SUCCESS && point.data);
                ARIADNE_TESTING_REQUIRE_CTX(ctx, bounds.status == Status::SUCCESS && bounds.data);
                ARIADNE_TESTING_REQUIRE_CTX(ctx, point.data->eigenvalues.size() == 2u && bounds.data->eigenvalues.size() == 2u);
                for (SizeType i = 0u; i != 2u; ++i) {
                    const AX expected = i == 0u ? -point_scale : point_scale;
                    const auto& p = point.data->eigenvalues[i];
                    const auto& v = bounds.data->eigenvalues[i];
                    const AX point_real = sign < 0 ? azero : expected;
                    const AX point_imag = sign < 0 ? expected : azero;
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, p.real_part().raw() == point_real.raw() && p.imaginary_part().raw() == point_imag.raw());
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(VX(point_real.raw()), v.real_part()));
                    ARIADNE_TESTING_PROVE_CTX(ctx, refines(VX(point_imag.raw()), v.imaginary_part()));
                }
            }
        }

        // Independently varying tiny couplings can still span both real
        // and nonreal spectra. Scaling cannot certify a uniform sign.
        const FloatDP radius(ExactDouble(std::ldexp(1.0, -600)), precision);
        Matrix<VX> ambiguous_tiny(2u, 2u, vzero);
        ambiguous_tiny[0u][1u] = VX(-radius, radius);
        ambiguous_tiny[1u][0u] = VX(radius);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(ambiguous_tiny).status == Status::INCONCLUSIVE);

        // Multiplying the large off-diagonal by four first overflows;
        // the product of the two opposite scales is exactly +/-1.
        const ExactDouble near_limit(std::ldexp(1.0, 1022));
        const ExactDouble reciprocal(std::ldexp(1.0, -1022));
        for (const Int sign: {-1, 1}) {
            Matrix<AX> a(2u, 2u, azero);
            Matrix<VX> v(2u, 2u, vzero);
            a[0u][1u] = AX(near_limit, precision);
            a[1u][0u] = AX(sign, precision) * AX(reciprocal, precision);
            v[0u][1u] = VX(near_limit, precision);
            v[1u][0u] = VX(sign, precision) * VX(reciprocal, precision);
            const auto ar = approximate(a);
            const auto vr = validated(v);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, ar.status == Status::SUCCESS && ar.data);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, vr.status == Status::SUCCESS && vr.data);
            for (SizeType i = 0u; i != 2u; ++i) {
                const Int expected = i == 0u ? -1 : 1;
                const Int real = sign > 0 ? expected : 0;
                const Int imaginary = sign < 0 ? expected : 0;
                if (ar.data) {
                    const auto& value = ar.data->eigenvalues[i];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      value.real_part().raw() == AX(real, precision).raw() &&
                                                          value.imaginary_part().raw() == AX(imaginary, precision).raw());
                }
                if (vr.data) {
                    const auto& value = vr.data->eigenvalues[i];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      encloses(value.real_part(), real, precision) &&
                                                          encloses(value.imaginary_part(), imaginary, precision));
                }
            }
        }

        // The determinant h^2-1 overflows, while both roots h +/- 1
        // round to h in an approximate binary64 decomposition.
        const AX large_diagonal = pow(AX(2u, precision), 664);
        Matrix<AX> overflow_det(2u, 2u, aone);
        overflow_det[0u][0u] = overflow_det[1u][1u] = large_diagonal;
        const auto approx_det = approximate(overflow_det);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approx_det.status == Status::SUCCESS && approx_det.data);
        if (approx_det.data) {
            for (const auto& root: approx_det.data->eigenvalues) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  root.real_part().raw() == large_diagonal.raw() && root.imaginary_part().raw() == azero.raw());
            }
        }
        Matrix<VX> validated_overflow_det(2u, 2u, vone);
        const VX finite_large(ExactDouble(1e200), precision);
        validated_overflow_det[0u][0u] = validated_overflow_det[1u][1u] = finite_large;
        const auto validated_det = validated(validated_overflow_det);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated_det.status == Status::SUCCESS && validated_det.data);
        if (validated_det.data) {
            const VX expected[]{finite_large - vone, finite_large + vone};
            for (SizeType i = 0u; i != 2u; ++i) {
                const auto& root = validated_det.data->eigenvalues[i];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  root.real_part().lower_raw() <= expected[i].lower_raw() &&
                                                      root.real_part().upper_raw() >= expected[i].upper_raw() &&
                                                      encloses(root.imaginary_part(), 0, precision));
            }
        }
        // Both repeated roots fit even when their sum does not.
        const AX large_trace(ExactDouble(1.7e308), precision);
        Matrix<AX> overflow_trace(2u, 2u, azero);
        overflow_trace[0u][0u] = overflow_trace[1u][1u] = large_trace;
        const auto trace_result = approximate(overflow_trace);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, trace_result.status == Status::SUCCESS && trace_result.data);
        if (trace_result.data) {
            for (const auto& root: trace_result.data->eigenvalues) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  root.real_part().raw() == large_trace.raw() && root.imaginary_part().raw() == azero.raw());
            }
        }

        // A dense rotation shifted by the same large centre has
        // representable roots even though the trace overflows.
        overflow_trace[0u][1u] = -aone;
        overflow_trace[1u][0u] = aone;
        const auto shifted_rotation = approximate(overflow_trace);
        ARIADNE_TESTING_REQUIRE_CTX(ctx, shifted_rotation.status == Status::SUCCESS && shifted_rotation.data);
        for (const auto& root: shifted_rotation.data->eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, root.real_part().raw() == large_trace.raw() && abs(root.imaginary_part()).raw() == aone.raw());
        }

        // A positive discriminant also works with an overflowing trace.
        Matrix<VX> real_trace_overflow(2u, 2u, vone);
        const VX large_center(ExactDouble(1.7e308), precision);
        real_trace_overflow[0u][0u] = real_trace_overflow[1u][1u] = large_center;
        const auto real_trace_result = validated(real_trace_overflow);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, real_trace_result.status == Status::SUCCESS && real_trace_result.data);
        if (real_trace_result.data) {
            const VX expected[]{large_center - vone, large_center + vone};
            for (SizeType i = 0u; i != 2u; ++i) {
                const auto& root = real_trace_result.data->eigenvalues[i];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  root.real_part().lower_raw() <= expected[i].lower_raw() &&
                                                      root.real_part().upper_raw() >= expected[i].upper_raw() &&
                                                      encloses(root.imaginary_part(), 0, precision));
            }
        }

        // A finite dense matrix can have a real eigenvalue just beyond
        // the largest finite coefficient. Bounds must reject that output.
        Matrix<VX> unrepresentable_roots(2u, 2u, vone);
        unrepresentable_roots[0u][0u] = unrepresentable_roots[1u][1u] = VX(FloatDP::max(precision));
        const auto rejected_root = validated(unrepresentable_roots);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, rejected_root.status == Status::INCONCLUSIVE && !rejected_root.data);

        // A weighted three-cycle has p(t)=t^3-h^3. The matrix and
        // its roots are finite, but its certified coefficients overflow.
        const VX weight(ExactDouble(std::ldexp(1.0, 400)), precision);
        Matrix<VX> cycle(3u, 3u, vzero);
        cycle[0u][1u] = cycle[1u][2u] = cycle[2u][0u] = weight;
        const auto rejected_cycle = validated(cycle);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          rejected_cycle.status == Status::INCONCLUSIVE && !rejected_cycle.data);

        // A 3x3 strongly connected matrix can have a successful real
        // Schur factorization whose trailing conjugate 2x2 block has
        // finite discriminant but an overflowing binary64 trace.
        // Its mean and the imaginary parts are still representable.
        Matrix<AX> schur_pair_overflow(3u, 3u, azero);
        const AX large(ExactDouble(1e308), precision);
        for (SizeType i = 0u; i != 3u; ++i) {
            schur_pair_overflow[i][i] = large;
        }
        // 0 -> 2 -> 1 -> 0 forms a single SCC; the tiny closing edge
        // is negligible at Schur's scale but nonzero structurally.
        schur_pair_overflow[0u][2u] = AX(1u, precision);
        schur_pair_overflow[1u][0u] = AX(ExactDouble(1e-200), precision);
        schur_pair_overflow[1u][2u] = AX(-1e10, precision);
        schur_pair_overflow[2u][1u] = AX(ExactDouble(1e295), precision);
        const auto schur_pair = SchurDecomposition<ApproximateTag, PR>(precision)(schur_pair_overflow);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, schur_pair.status == SchurStatus::SUCCESS && schur_pair.data.has_value());
        if (schur_pair.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, schur_pair.data->block_sizes.size() == 2u && schur_pair.data->block_sizes[0u] == 1u && schur_pair.data->block_sizes[1u] == 2u);
        }
        const auto recovered_pair = approximate(schur_pair_overflow);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, recovered_pair.status == Status::SUCCESS && recovered_pair.data);
        if (recovered_pair.data) {
            SizeType nonreal = 0u;
            for (const auto& root: recovered_pair.data->eigenvalues) {
                if (root.imaginary_part().raw() != azero.raw()) {
                    ++nonreal;
                    const double relative_real = (root.real_part() / large).get_d();
                    const double relative_imaginary = std::abs(root.imaginary_part().get_d()) / std::sqrt(1e305);
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(relative_real - 1.0) < 1e-12);
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(relative_imaginary - 1.0) < 1e-12);
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, nonreal == 2u);
        }
    }

    // A lower-triangular matrix is handled through the diagonal path.
    Matrix<AX> lower(3u, 3u, azero);
    lower[0u][0u] = AX(1u, precision);
    lower[1u][0u] = aone;
    lower[1u][1u] = AX(2u, precision);
    lower[2u][1u] = aone;
    lower[2u][2u] = AX(3u, precision);
    const auto lo = approximate(lower);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, lo.status == Status::SUCCESS && lo.data->eigenvalues.size() == 3u);

    // A triangular interval family has an exactly known complete spectrum
    // even with nonzero subdiagonal coupling. This exercises the structural
    // triangular path in both validated precision instantiations.
    Matrix<VX> lower_v(3u, 3u, vzero);
    lower_v[0u][0u] = VX(1u, precision);
    lower_v[1u][0u] = vone;
    lower_v[1u][1u] = VX(2u, precision);
    lower_v[2u][1u] = vone;
    lower_v[2u][2u] = VX(3u, precision);
    const auto lv = validated(lower_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, lv.status == Status::SUCCESS && lv.data.has_value());
    if (lv.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, lv.data->eigenvalues.size() == 3u);
        if (lv.data->eigenvalues.size() == 3u) {
            for (SizeType i = 0u; i != 3u; ++i) {
                const auto& eigenvalue = lv.data->eigenvalues[i];
                const bool valid_root = encloses(eigenvalue.real_part(), static_cast<Int>(i + 1u), precision) && encloses(eigenvalue.imaginary_part(), 0, precision);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, valid_root);
            }
        }
    }

    // The dependency graph 2 -> 0 -> 1 is acyclic, but its stored
    // matrix is neither upper nor lower triangular. Topological ordering
    // must skip positive-indegree components before choosing component 2.
    Matrix<AX> acyclic(3u, 3u, azero);
    Matrix<VX> acyclic_v(3u, 3u, vzero);
    for (SizeType i = 0u; i != 3u; ++i) {
        acyclic[i][i] = AX(static_cast<Int>(i + 1u), precision);
        acyclic_v[i][i] = VX(static_cast<Int>(i + 1u), precision);
    }
    acyclic[0u][1u] = aone;
    acyclic[2u][0u] = aone;
    // [0,1] is not structurally zero even though its lower endpoint is 0.
    // Every point matrix in this interval family still has eigenvalues
    // 1, 2 and 3, with a consistent topological block ordering.
    acyclic_v[0u][1u] = VX(0, 1, precision);
    acyclic_v[2u][0u] = vone;
    const auto aa = approximate(acyclic);
    const auto av = validated(acyclic_v);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, aa.status == Status::SUCCESS && aa.data.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, av.status == Status::SUCCESS && av.data.has_value());
    if (aa.data && av.data) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, aa.data->eigenvalues.size() == 3u && av.data->eigenvalues.size() == 3u);
        if (aa.data->eigenvalues.size() == 3u && av.data->eigenvalues.size() == 3u) {
            const Int expected[3] = {3, 1, 2};
            for (SizeType i = 0u; i != 3u; ++i) {
                const auto& approximate_root = aa.data->eigenvalues[i];
                const auto& validated_root = av.data->eigenvalues[i];
                const bool approximate_ok = std::abs(approximate_root.real_part().get_d() - static_cast<double>(expected[i])) < 1e-10 && std::abs(approximate_root.imaginary_part().get_d()) < 1e-10;
                const bool validated_ok = encloses(validated_root.real_part(), expected[i], precision) && encloses(validated_root.imaginary_part(), 0, precision);
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate_ok && validated_ok);
            }
        }
    }

    // A reducible matrix whose 2x2 block has an uncertain discriminant
    // cannot be certified.
    Matrix<VX> reducible(3u, 3u, vzero);
    reducible[0u][1u] = vone;
    reducible[1u][0u] = VX(-1, 1, precision) / VX(4u, precision);
    reducible[2u][2u] = VX(5, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, validated(reducible).status == Status::INCONCLUSIVE);

    // An irreducible matrix whose Schur reduction does not converge is
    // inconclusive for the approximate paradigm too.
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        Matrix<AX> cyclic(3u, 3u, azero);
        cyclic[0u][0u] = AX(2u, precision);
        cyclic[0u][1u] = aone;
        cyclic[1u][1u] = AX(2u, precision);
        cyclic[1u][2u] = aone;
        cyclic[2u][0u] = aone;
        cyclic[2u][2u] = AX(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, approximate(cyclic).status == Status::INCONCLUSIVE);
    }
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("spectrum");
    suite.add("complex, defective, and triangular spectra",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectrum(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectrum(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_structural_complex_spectrum(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_structural_complex_spectrum(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_mixed_schur_components(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_mixed_schur_components(MultiplePrecision(80u)));
              });
    suite.add("validated dense spectra", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_dense_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_dense_spectrum(MultiplePrecision(80u)));
    });
    suite.add("validated dense root clusters", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_root_clusters(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_validated_root_clusters(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_high_precision_cluster_search());
    });
    suite.add("small and degenerate cases", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_small_and_degenerate_cases(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_small_and_degenerate_cases(MultiplePrecision(80u)));
    });
    suite.add("scale-robust Rouche monomial counts", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rouche_monomial_scaling(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_rouche_monomial_scaling(MultiplePrecision(80u)));
    });
    suite.add("in-place spectral Taylor translation", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_shifted_spectral_coefficients(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_shifted_spectral_coefficients(MultiplePrecision(80u)));
    });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
