/***************************************************************************
 *            tests/test_invariant_subspace.cpp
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

/** @file tests/test_invariant_subspace.cpp
 *  @brief Exact interval-family coordinate invariant-subspace certificates.
 */
#include <cmath>

#include "algebra/invariant_subspace.hpp"
#include "algebra_testing_context.hpp"

using namespace Ariadne;

namespace {

//! \brief Check the full interval invariance identity, not a midpoint.
template<class PR>
Void check_certificate(const Matrix<FloatBounds<PR>>& A,
                       const CertifiedCoordinateInvariantSubspaceData<PR>&
                           certificate,
                       PR precision) {
    using X = FloatBounds<PR>;
    const SizeType n = A.row_size();
    const SizeType k = certificate.coordinates.size();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      k > 0u && certificate.basis.row_size() == n &&
                                          certificate.basis.column_size() == k &&
                                          certificate.restriction.row_size() == k &&
                                          certificate.restriction.column_size() == k);
    // U is a point coordinate basis, so the interval product A*U
    // equals U*B entrywise for the entire matrix family.
    const Matrix<X> action = A * certificate.basis;
    const Matrix<X> represented =
        certificate.basis * certificate.restriction;
    const X exact_zero(0u, precision);
    const X exact_one(1u, precision);
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            const X lhs = action[row][col];
            const X rhs = represented[row][col];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              lhs.lower_raw() <= rhs.upper_raw() &&
                                                  rhs.lower_raw() <= lhs.upper_raw());
            const X expected_basis =
                certificate.coordinates[col] == row ? exact_one : exact_zero;
            const X observed = certificate.basis[row][col];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              observed.lower_raw() == expected_basis.lower_raw() &&
                                                  observed.upper_raw() == expected_basis.upper_raw());
        }
    }
    for (SizeType row = 0u; row != k; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            const X original =
                A[certificate.coordinates[row]][certificate.coordinates[col]];
            const X restricted = certificate.restriction[row][col];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              original.lower_raw() == restricted.lower_raw() &&
                                                  original.upper_raw() == restricted.upper_raw());
        }
    }
}

template<class PR>
Void test_coordinate_certificates(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);

    // A reducible 4x4 interval family. Coordinates 0 and 2 form
    // a NONCONSECUTIVE invariant subspace because all entries
    // from exterior rows 1,3 into columns 0,2 are exact zeros.
    // Its restriction is an uncertain upper triangular matrix.
    Matrix<X> A(4u, 4u, zero);
    A[0u][0u] = X(1, 2, precision);
    A[0u][2u] = X(1, 3, precision);
    A[2u][2u] = X(4, 5, precision);
    A[1u][1u] = X(6u, precision);
    A[3u][3u] = X(7u, precision);
    A[0u][1u] = one;
    A[2u][1u] = one;
    A[1u][3u] = one;

    const std::vector<SizeType> selected{2u, 0u};
    const auto certificate = certified_coordinate_invariant_subspace(
        A, selected, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certificate.has_value());
    if (certificate) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certificate->coordinates.size() == 2u &&
                                              certificate->coordinates[0u] == 2u &&
                                              certificate->coordinates[1u] == 0u);
        check_certificate(A, *certificate, precision);
    }

    // Merely containing zero is insufficient for a uniform proof.
    auto uncertain = A;
    uncertain[1u][2u] = X(-1, 1, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(
                                          uncertain, selected, precision));
    // A certain NONZERO cross-block entry also destroys invariance.
    uncertain[1u][2u] = one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(
                                          uncertain, selected, precision));

    // Other couplings may be uncertain: they only influence the
    // restriction and do not invalidate the structural certificate.
    A[2u][0u] = X(-1, 1, precision);
    const auto coupled = certified_coordinate_invariant_subspace(
        A, selected, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      coupled.has_value());
    if (coupled) {
        check_certificate(A, *coupled, precision);
    }

    const std::vector<SizeType> duplicate{0u, 0u};
    const std::vector<SizeType> nonexistent{0u, 4u};
    const std::vector<SizeType> none;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(A, duplicate, precision) &&
                                          !certified_coordinate_invariant_subspace(A, nonexistent, precision) &&
                                          !certified_coordinate_invariant_subspace(A, none, precision));

    // All coordinates always span an invariant space for finite A.
    const std::vector<SizeType> everything{3u, 1u, 0u, 2u};
    const auto whole = certified_coordinate_invariant_subspace(
        A, everything, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      whole.has_value());
    if (whole) {
        check_certificate(A, *whole, precision);
    }

    // Defective Jordan 3x3: span(e0,e1) is invariant even though
    // no complete eigenvector basis exists.
    Matrix<X> jordan(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = X(2u, precision);
    }
    jordan[0u][1u] = one;
    jordan[1u][2u] = one;
    const auto defective = certified_coordinate_invariant_subspace(
        jordan, {0u, 1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      defective.has_value());
    if (defective) {
        check_certificate(jordan, *defective, precision);
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(
                                          jordan, {1u, 2u}, precision));

    // Rotation has a nonreal conjugate pair but its full real plane
    // remains invariant with an exact real basis.
    Matrix<X> rotation(2u, 2u, zero);
    rotation[0u][1u] = X(-1, precision);
    rotation[1u][0u] = one;
    const auto full_rotation = certified_coordinate_invariant_subspace(
        rotation, {0u, 1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      full_rotation.has_value());
    if (full_rotation) {
        check_certificate(rotation, *full_rotation, precision);
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(
                                          rotation, {0u}, precision));

    // Nonfinite inputs cannot be certified even when their
    // problematic coefficient lies outside the requested blocks.
    // Test zero order, too: there is no nonempty coordinate basis.
    Matrix<X> empty(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_coordinate_invariant_subspace(
                                          empty, {0u}, precision));
}

//! \brief Test exact fixed invariant graphs for entire interval families.
//! \details Use the graph Riccati identity, NOT midpoint residuals.
//! Only singleton-zero interval enclosures can prove SUCCESS.
template<class PR>
Void test_invariant_graph_certificates(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three_value(3u, precision);

    // Noncoordinate invariant line span((1,1)) for the point
    // triangular matrix [2 1; 0 3], eigenvalue 3.
    Matrix<X> A(2u, 2u, zero);
    A[0u][0u] = two_value;
    A[0u][1u] = one;
    A[1u][1u] = three_value;
    Matrix<X> graph(1u, 1u, one);
    const auto line = certified_invariant_graph(A, graph, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      line.has_value());
    if (line) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          line->basis.row_size() == 2u &&
                                              line->basis.column_size() == 1u &&
                                              line->restriction.row_size() == 1u &&
                                              line->restriction.column_size() == 1u);
        const Matrix<X> action = A * line->basis;
        const Matrix<X> represented =
            line->basis * line->restriction;
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                              action[i][0u].lower_raw() <=
                                                      represented[i][0u].upper_raw() &&
                                                  represented[i][0u].lower_raw() <=
                                                      action[i][0u].upper_raw());
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          line->restriction[0u][0u].lower_raw() ==
                                                  three_value.lower_raw() &&
                                              line->restriction[0u][0u].upper_raw() ==
                                                  three_value.upper_raw());
    }

    // Exact zero residual is essential. Perturbing the exterior
    // coupling, or admitting an uncertain graph coefficient,
    // must not be passed off as an interval-family certificate.
    Matrix<X> perturbed(A);
    perturbed[1u][0u] = one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(perturbed, graph, precision));
    Matrix<X> uncertain_graph(1u, 1u, X(0, 1, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(A, uncertain_graph, precision));
    const Matrix<X> inverted_graph(1u, 1u, X(1, 0, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(A, inverted_graph, precision));
    const Matrix<X> wrong_graph(2u, 1u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(A, wrong_graph, precision));

    // A noncoordinate TWO-dimensional invariant graph even for a
    // defective Jordan matrix. The restriction remains defective:
    // a certificate of an invariant plane is NOT a full eigenbasis.
    // A=[2 1 0;0 2 0;0 0 2], X=[0 1] and U=[I2;X].
    Matrix<X> jordan(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        jordan[i][i] = two_value;
    }
    jordan[0u][1u] = one;
    Matrix<X> plane_graph(1u, 2u, zero);
    plane_graph[0u][1u] = one;
    const auto plane = certified_invariant_graph(
        jordan, plane_graph, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      plane.has_value());
    if (plane) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          plane->basis.row_size() == 3u &&
                                              plane->basis.column_size() == 2u &&
                                              plane->restriction.row_size() == 2u &&
                                              plane->restriction.column_size() == 2u &&
                                              plane->basis[2u][1u].lower_raw() == one.lower_raw() &&
                                              plane->restriction[0u][1u].lower_raw() ==
                                                  one.lower_raw());
        const Matrix<X> action = jordan * plane->basis;
        const Matrix<X> represented =
            plane->basis * plane->restriction;
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 2u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                                  action[i][j].lower_raw() <=
                                                          represented[i][j].upper_raw() &&
                                                      represented[i][j].lower_raw() <=
                                                          action[i][j].upper_raw());
            }
        }
    }

    // This uncertainty is INTERNAL to the invariant plane's
    // restriction and has no effect on the graph Riccati equation:
    // A[0][2] affects only the first row of B and X=[0,1]
    // selects its second row in X*B.
    Matrix<X> family(jordan);
    family[0u][2u] = X(1, 2, precision);
    const auto uniform = certified_invariant_graph(
        family, plane_graph, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      uniform.has_value());
    if (uniform) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          uniform->restriction[0u][1u].lower_raw() <=
                                                  X(2u, precision).lower_raw() &&
                                              uniform->restriction[0u][1u].upper_raw() >=
                                                  X(3u, precision).upper_raw());
    }
    // But an uncertain cross-graph block with a genuine effect
    // cannot be certified merely because its interval includes 0.
    family[2u][0u] = X(-1, 1, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(family, plane_graph, precision));

    Matrix<X> empty(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(empty, graph, precision));
}

//! \brief Check a Krawczyk-certified graph family, not merely midpoint.
template<class PR>
Void test_certified_invariant_graph_near(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);
    const X three_value(3u, precision);
    const X four_value(4u, precision);
    const X seventh(7u, precision);
    const X radius = X(-1, 1, precision) / X(16u, precision);
    const X small = X(-1, 1, precision) / X(1024u, precision);

    // A noncoordinate invariant line for a point matrix, with
    // the nonlinear Riccati equation F(x)=x-x^2, isolated at x=1.
    Matrix<X> A(2u, 2u, zero);
    A[0u][0u] = two_value;
    A[0u][1u] = one;
    A[1u][1u] = three_value;
    Matrix<X> center(1u, 1u, one);
    Matrix<X> box(1u, 1u, one + radius);
    Matrix<X> inverse_jacobian(1u, 1u, X(-1, precision));
    const auto exact = certified_invariant_graph_near(
        A, center, box, inverse_jacobian, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      exact.has_value());
    if (exact) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          exact->basis_enclosure.row_size() == 2u &&
                                              exact->basis_enclosure.column_size() == 1u &&
                                              exact->graph_enclosure.row_size() == 1u &&
                                              exact->graph_enclosure.column_size() == 1u &&
                                              exact->graph_enclosure[0u][0u].lower_raw() <
                                                  one.lower_raw() &&
                                              one.upper_raw() <
                                                  exact->graph_enclosure[0u][0u].upper_raw() &&
                                              exact->restriction_enclosure.row_size() == 1u &&
                                              exact->restriction_enclosure.column_size() == 1u);
    }

    // A whole input family changes A21 independently. The graph
    // is NOT constant across the family, yet Krawczyk proves an
    // individually existing and locally unique x(A) in the box.
    A[1u][0u] = small;
    const auto family = certified_invariant_graph_near(
        A, center, box, inverse_jacobian, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      family.has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph(A, center, precision));

    // A false numerical seed must never be accepted without
    // strictly interior Krawczyk inclusion; no result on a box
    // that misses the original nearby root.
    Matrix<X> wrong_center(1u, 1u, X(4u, precision));
    Matrix<X> wrong_box(1u, 1u, X(4u, precision) + radius);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_near(
                                          A, wrong_center, wrong_box, inverse_jacobian, precision));
    Matrix<X> uncertain_center(1u, 1u, one + radius);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_near(
                                          A, uncertain_center, box, inverse_jacobian, precision));
    Matrix<X> flat_box(1u, 1u, one);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_near(
                                          A, center, flat_box, inverse_jacobian, precision));

    // Two coupled unknown graph coefficients. The graph is
    // X=[1,1], A11=diag(2,3), A12=[1,0]^T,
    // A21=[-4,-3], A22=7. The Jacobian is nonsingular
    // but not diagonal: its offdiagonal coupling is essential.
    Matrix<X> coupled(3u, 3u, zero);
    coupled[0u][0u] = two_value;
    coupled[1u][1u] = three_value;
    coupled[0u][2u] = one;
    coupled[2u][0u] = X(-4, precision);
    coupled[2u][1u] = X(-3, precision);
    coupled[2u][2u] = seventh;
    Matrix<X> pair_center(1u, 2u, one);
    Matrix<X> pair_box(1u, 2u, one + radius);
    Matrix<X> pair_preconditioner(2u, 2u, zero);
    pair_preconditioner[0u][0u] = one / four_value;
    pair_preconditioner[1u][1u] = one / four_value;
    const auto two_variables = certified_invariant_graph_near(
        coupled, pair_center, pair_box, pair_preconditioner,
        precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      two_variables.has_value());
    if (two_variables) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          two_variables->basis_enclosure.row_size() == 3u &&
                                              two_variables->basis_enclosure.column_size() == 2u &&
                                              two_variables->restriction_enclosure.row_size() == 2u &&
                                              two_variables->restriction_enclosure.column_size() == 2u);
    }
    coupled[2u][0u] += small;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified_invariant_graph_near(
                                          coupled, pair_center, pair_box, pair_preconditioner,
                                          precision)
                                          .has_value());

    // Four unknown graph entries (m=k=2), with a genuinely
    // coupled 4-by-4 Jacobian. This tests row-major indexing
    // rather than only the scalar or one-row graph cases.
    // At X=ones(2,2), B=[[3,1],[0,4]] and F_A(X)=0.
    Matrix<X> four_unknowns(4u, 4u, zero);
    four_unknowns[0u][0u] = two_value;
    four_unknowns[1u][1u] = four_value;
    four_unknowns[0u][2u] = one;
    four_unknowns[2u][0u] = X(-6, precision);
    four_unknowns[2u][1u] = X(-4, precision);
    four_unknowns[3u][0u] = X(-8, precision);
    four_unknowns[3u][1u] = X(-6, precision);
    four_unknowns[2u][2u] = X(9u, precision);
    four_unknowns[3u][3u] = X(11u, precision);
    Matrix<X> square_center(2u, 2u, one);
    Matrix<X> square_box(2u, 2u, one + radius);
    Matrix<X> square_preconditioner(4u, 4u, zero);
    for (SizeType i = 0u; i != 4u; ++i) {
        square_preconditioner[i][i] = one / X(8u, precision);
    }
    const auto four_variables = certified_invariant_graph_near(
        four_unknowns, square_center, square_box,
        square_preconditioner, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      four_variables.has_value());
    if (four_variables) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          four_variables->graph_enclosure.row_size() == 2u &&
                                              four_variables->graph_enclosure.column_size() == 2u &&
                                              four_variables->basis_enclosure.row_size() == 4u &&
                                              four_variables->basis_enclosure.column_size() == 2u &&
                                              four_variables->restriction_enclosure.row_size() == 2u &&
                                              four_variables->restriction_enclosure.column_size() == 2u);
    }
    four_unknowns[2u][0u] += small;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified_invariant_graph_near(
                                          four_unknowns, square_center, square_box,
                                          square_preconditioner, precision)
                                          .has_value());

    // C=0 makes the Krawczyk defect I, which has norm exactly
    // one. A center with zero residual MUST NOT be accepted
    // without the independent strict contraction predicate.
    const Matrix<X> zero_preconditioner(4u, 4u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_near(
                                          four_unknowns, square_center, square_box,
                                          zero_preconditioner, precision));

    // Wrong dimensions: the preconditioner is in graph-variable
    // space, not in the n-by-n original matrix space.
    Matrix<X> wrong_preconditioner(3u, 3u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_near(
                                          coupled, pair_center, pair_box, wrong_preconditioner,
                                          precision));
}

//! \brief From numerical Schur graphs to rigorous family certification.
//! \details These tests keep approximate candidates separate from the
//! Krawczyk interval proof (Stewart-Sun, Bai-Demmel, Krawczyk).
template<class PR>
Void test_schur_graph_candidates(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision);
    const AX aone(1u, precision);
    const VX vzero(0u, precision);
    const VX vone(1u, precision);

    // Select the NONLEADING 1x1 Schur block with eigenvalue 3.
    // Its eigenvector for [[2,1],[0,3]] is (1,1), yielding
    // a noncoordinate graph X=[1] over the first coordinate.
    Matrix<AX> A(2u, 2u, azero);
    A[0u][0u] = AX(2u, precision);
    A[0u][1u] = aone;
    A[1u][1u] = AX(3u, precision);
    const auto candidate = approximate_invariant_graph_from_schur(
        A, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      candidate.has_value());
    if (candidate) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          candidate->row_size() == 1u &&
                                              candidate->column_size() == 1u &&
                                              std::abs(((*candidate)[0u][0u] - aone).get_d()) < 1e-8);
    }

    // The same center is generated from the midpoint of a
    // genuinely uncertain matrix family. A21 varies freely
    // around 0, so its invariant graph MUST vary with A.
    // The certificate must be obtained on the ORIGINAL
    // interval family rather than the midpoint matrix.
    Matrix<VX> family(2u, 2u, vzero);
    family[0u][0u] = VX(2u, precision);
    family[0u][1u] = vone;
    family[1u][1u] = VX(3u, precision);
    family[1u][0u] =
        VX(-1, 1, precision) / VX(1024u, precision);
    Matrix<VX> box(1u, 1u, vone + VX(-1, 1, precision) / VX(16u, precision));
    const Matrix<VX> preconditioner(1u, 1u, VX(-1, precision));
    const auto certified = certified_invariant_graph_from_schur(
        family, {1u}, box, preconditioner, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified.has_value());
    if (certified) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          certified->graph_enclosure.row_size() == 1u &&
                                              certified->graph_enclosure.column_size() == 1u &&
                                              certified->graph_enclosure[0u][0u].lower_raw() <
                                                  vone.lower_raw() &&
                                              vone.upper_raw() <
                                                  certified->graph_enclosure[0u][0u].upper_raw());
    }

    // The supplied box must describe exactly the selected graph: here
    // it has one row and one column, and the block selection is nonempty.
    const Matrix<VX> extra_column(1u, 2u, box[0u][0u]);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(family, {1u}, extra_column, preconditioner, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(family, {}, box, preconditioner, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(family, {2u}, box, preconditioner, precision));

    // A candidate alone cannot certify an uncertain family.
    // A box that excludes the true graph for some input A
    // must fail the strict inclusion test.
    const Matrix<VX> narrow_box(
        1u, 1u, vone + VX(-1, 1, precision) / VX(8192u, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          family, {1u}, narrow_box, preconditioner, precision));

    // Invalid permutations, missing spectral blocks and a
    // singular graph chart are numerical INCONCLUSIVE outcomes.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !approximate_invariant_graph_from_schur(
                                          A, {0u, 1u}, precision) &&
                                          !approximate_invariant_graph_from_schur(
                                              A, {2u}, precision));

    // The repeated-eigenvalue Jordan case cannot swap its
    // coincident 1x1 Schur blocks via a singular Sylvester
    // equation, so it cannot produce this candidate.
    Matrix<AX> jordan(A);
    jordan[1u][1u] = AX(2u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !approximate_invariant_graph_from_schur(
                                          jordan, {1u}, precision));

    // A pure complex pair occupies one indivisible real
    // 2x2 Schur block. There is no proper real invariant
    // graph subspace to return from such a selection.
    Matrix<AX> rotation(2u, 2u, azero);
    rotation[0u][1u] = AX(-1, precision);
    rotation[1u][0u] = aone;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !approximate_invariant_graph_from_schur(
                                          rotation, {0u}, precision));
}

//! \brief Fully automatic Schur candidate and Krawczyk box for a cluster.
//! \details The numerical Schur candidate MUST pass the interval
//! inclusion/contractivity proof on each original input family.
template<class PR>
Void test_automatic_schur_graph_certificate(PR precision) {
    using VX = FloatBounds<PR>;
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const VX small = VX(-1, 1, precision) / VX(1024u, precision);

    // A=[2 1;0 3] has a non-coordinate eigenline span((1,1)).
    // The second original Schur block is moved to the front.
    Matrix<VX> A(2u, 2u, zero);
    A[0u][0u] = VX(2u, precision);
    A[0u][1u] = one;
    A[1u][1u] = VX(3u, precision);
    const auto exact = certified_invariant_graph_from_schur(
        A, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      exact.has_value());
    if (exact) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          exact->graph_enclosure.row_size() == 1u &&
                                              exact->graph_enclosure.column_size() == 1u &&
                                              exact->graph_enclosure[0u][0u].lower_raw() <
                                                  one.lower_raw() &&
                                              exact->graph_enclosure[0u][0u].upper_raw() >
                                                  one.upper_raw());
    }

    // An actual interval family with varying A21 has different
    // exact invariant graph X(A) for different point matrices.
    // An approximate midpoint eigenvector is NOT a certificate:
    // the automatic routine must prove existence for the family.
    A[1u][0u] = small;
    const auto family = certified_invariant_graph_from_schur(
        A, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      family.has_value());
    if (family) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          family->graph_enclosure[0u][0u].lower_raw() <
                                                  one.lower_raw() &&
                                              family->graph_enclosure[0u][0u].upper_raw() >
                                                  one.upper_raw() &&
                                              family->basis_enclosure.row_size() == 2u);
    }
    const auto lower_root = certified_invariant_graph_from_schur(
        A, {0u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      lower_root.has_value());
    if (lower_root) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          lower_root->graph_enclosure[0u][0u].lower_raw() < zero.lower_raw() &&
                                              lower_root->graph_enclosure[0u][0u].upper_raw() > zero.upper_raw());
    }

    // Repeat with two graph coordinates (m=2, k=1), testing the
    // row-major Riccati Jacobian and numerical inverse.
    Matrix<VX> three_by_three(3u, 3u, zero);
    three_by_three[0u][0u] = VX(2u, precision);
    three_by_three[0u][1u] = one;
    three_by_three[1u][1u] = VX(3u, precision);
    three_by_three[2u][2u] = VX(5u, precision);
    const auto higher = certified_invariant_graph_from_schur(
        three_by_three, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      higher.has_value());
    if (higher) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          higher->graph_enclosure.row_size() == 2u &&
                                              higher->graph_enclosure.column_size() == 1u &&
                                              higher->basis_enclosure.row_size() == 3u &&
                                              higher->restriction_enclosure.row_size() == 1u);
    }
    three_by_three[1u][0u] = small;
    const auto higher_family = certified_invariant_graph_from_schur(
        three_by_three, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      higher_family.has_value());

    // The interval family now contains point matrices for
    // which a real invariant line with eigenvalue near 3
    // does not exist. The proof must REFUSE the family.
    A[1u][0u] = VX(-1, 1, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(A, {1u}, precision));

    // Zero-order, absent blocks, and a full Schur selection
    // cannot yield a proper real graph chart.
    const Matrix<VX> empty(0u, 0u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(empty, {0u}, precision) &&
                                          !certified_invariant_graph_from_schur(A, {}, precision) &&
                                          !certified_invariant_graph_from_schur(A, {0u, 1u}, precision));

    // A defective Jordan block is not a simple isolated graph
    // chart for its repeated second scalar Schur block.
    Matrix<VX> jordan(2u, 2u, zero);
    jordan[0u][0u] = VX(2u, precision);
    jordan[0u][1u] = one;
    jordan[1u][1u] = VX(2u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          jordan, {1u}, precision));

    // The conjugate pair of a real rotation is a single
    // indivisible 2x2 Schur block, not a real invariant line.
    Matrix<VX> rotation(2u, 2u, zero);
    rotation[0u][1u] = VX(-1, precision);
    rotation[1u][0u] = one;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          rotation, {0u}, precision));
}

//! \brief Certify the REAL invariant plane of a conjugate Schur pair.
//! \details Although the eigenvalues are nonreal, the conjugate pair
//! spans a real invariant graph. Schur block selection uses the
//! Bai-Demmel/Wilkinson real Schur theorem; the verification is
//! the original-input interval Riccati/Krawczyk theorem (1969).
template<class PR>
Void test_automatic_schur_conjugate_plane(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    // 2 is a scalar Schur root; the trailing 2x2 rotation has
    // +/-i. The nonleading invariant plane has the exact
    // graph X=[1,0], so U=[e0+e2,e1] and A*U=U*[0 1;-1 0].
    Matrix<X> matrix(3u, 3u, zero);
    matrix[0u][0u] = X(2u, precision);
    matrix[0u][1u] = one;
    matrix[0u][2u] = X(-2, precision);
    matrix[1u][2u] = X(-1, precision);
    matrix[2u][1u] = one;

    const auto real_plane = certified_invariant_graph_from_schur(
        matrix, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      real_plane.has_value());
    if (real_plane) {
        const auto& graph = real_plane->graph_enclosure;
        const auto& basis = real_plane->basis_enclosure;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          graph.row_size() == 1u && graph.column_size() == 2u &&
                                              basis.row_size() == 3u && basis.column_size() == 2u &&
                                              graph[0u][0u].lower_raw() < one.lower_raw() &&
                                              graph[0u][0u].upper_raw() > one.upper_raw() &&
                                              graph[0u][1u].lower_raw() < zero.lower_raw() &&
                                              graph[0u][1u].upper_raw() > zero.upper_raw());
    }

    // Perturb an UPPER coupling independently in the original
    // interval family. The real invariant plane changes with
    // A; a Schur midpoint basis alone cannot certify it.
    matrix[0u][1u] +=
        X(-1, 1, precision) / X(1048576u, precision);
    const auto family = certified_invariant_graph_from_schur(
        matrix, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      family.has_value());
    if (family) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          family->graph_enclosure.row_size() == 1u &&
                                              family->graph_enclosure.column_size() == 2u &&
                                              family->graph_enclosure[0u][0u].lower_raw() < one.lower_raw() &&
                                              family->graph_enclosure[0u][0u].upper_raw() > one.upper_raw());
    }

    // Selecting the scalar block describes another subspace,
    // not the requested conjugate plane. Reject a whole-space
    // selection as an inappropriate graph chart.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          matrix, {0u, 1u}, precision));
}

//! \brief Distinguish isolated near-Jordan roots from an uncertain
//! family containing point matrices with NONREAL eigenvalues.
//! \details Krawczyk must establish a uniformly existing real
//! graph, not merely converge on the midpoint (Stewart-Sun 1990).
template<class PR>
Void test_automatic_schur_nearly_defective(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const X two_value(2u, precision);

    // The two eigenvalues of [[2,1],[0,2+delta]] are separated
    // by delta=1/64. The nonleading real eigenvector has graph
    // x=delta; a sufficiently thin input family preserves a
    // locally unique real invariant graph.
    const X separation = one / X(64u, precision);
    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = two_value;
    matrix[0u][1u] = one;
    matrix[1u][1u] = two_value + separation;
    const auto isolated = certified_invariant_graph_from_schur(
        matrix, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      isolated.has_value());
    if (isolated) {
        const X& graph = isolated->graph_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                          graph.lower_raw() < separation.lower_raw() &&
                                              graph.upper_raw() > separation.upper_raw());
    }
    matrix[1u][0u] =
        X(-1, 1, precision) / X(4194304u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      certified_invariant_graph_from_schur(
                                          matrix, {1u}, precision)
                                          .has_value());

    // With delta=1/1024 and an independent A21 interval
    // [-delta^2,delta^2], the characteristic discriminant
    // delta^2+4*A21 is negative for some point matrices.
    // Those members admit NO invariant real line, so an
    // enclosure common to the whole family cannot be proved.
    const X narrow_separation = one / X(1024u, precision);
    matrix[1u][1u] = two_value + narrow_separation;
    matrix[1u][0u] =
        X(-1, 1, precision) / X(1048576u, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          matrix, {1u}, precision));

    // Exactly coalesced Jordan roots remain INCONCLUSIVE for
    // the nonleading Schur-block swap, not SUCCESS by tolerance.
    matrix[1u][1u] = two_value;
    matrix[1u][0u] = zero;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(AlgebraTesting::context(),
                                      !certified_invariant_graph_from_schur(
                                          matrix, {1u}, precision));
}

template<class PR>
Void test_rejected_invariant_subspace_inputs(PR precision) {
    using AX = FloatApproximation<PR>;
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const AX approximate_zero(0u, precision);
    const AX approximate_one(1u, precision);
    auto& ctx = AlgebraTesting::context();

    // Degenerate shapes are rejected before any Schur call.
    {
        Matrix<AX> A(1u, 1u, AX(1u, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {0u}, precision).has_value());
        Matrix<AX> B(2u, 2u, AX(1u, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(B, {}, precision).has_value());
    }

    // A non-finite approximate entry is rejected up front.
    {
        Matrix<AX> A(2u, 2u, AX(1u, precision));
        A[0u][0u] = AX(AX::RawType::inf(precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {0u}, precision).has_value());
    }

    // The 4-arg from_schur rejects n < 2 before touching the box.
    {
        Matrix<X> A(1u, 1u, one);
        Matrix<X> b(1u, 1u, X(ExactDouble(-1.0), ExactDouble(1.0), precision));
        Matrix<X> P(1u, 1u, one);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, b, P, precision).has_value());
    }

    // An inverted interval in a coupling coefficient is rejected.
    {
        Matrix<X> A(2u, 2u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(2u, precision);
        A[1u][0u] = X(1u, 0u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_coordinate_invariant_subspace(A, {0u}, precision));
        const Matrix<X> box(1u, 1u, X(-1, 1, precision));
        const Matrix<X> preconditioner(1u, 1u, one);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, box, preconditioner, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, precision));
    }

    // Degenerate dimensions are rejected by the near-variant gate.
    {
        Matrix<X> A(1u, 1u, zero);
        A[0u][0u] = X(1u, precision);
        Matrix<X> C(1u, 1u, zero);
        Matrix<X> B(1u, 1u, zero);
        Matrix<X> P(1u, 1u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_near(A, C, B, P, precision));
    }
    {
        Matrix<X> A(3u, 3u, zero);
        for (SizeType i = 0u; i != 3u; ++i) {
            A[i][i] = X(static_cast<unsigned>(i + 1u), precision);
        }
        Matrix<X> C(2u, 0u, zero);
        Matrix<X> B(2u, 0u, zero);
        Matrix<X> P(0u, 0u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_near(A, C, B, P, precision));
    }

    // A directed 3-cycle makes the Schur stage inconclusive, so no
    // approximate graph candidate exists.
    {
        Matrix<AX> A(3u, 3u, approximate_zero);
        A[0u][0u] = AX(2u, precision);
        A[0u][1u] = approximate_one;
        A[1u][1u] = AX(2u, precision);
        A[1u][2u] = approximate_one;
        A[2u][0u] = approximate_one;
        A[2u][2u] = AX(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {0u}, precision));
    }

    // A graph box whose shape disagrees with the candidate is rejected.
    {
        Matrix<X> A(2u, 2u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(3u, precision);
        Matrix<X> bad_box(2u, 2u, zero);
        Matrix<X> P(1u, 1u, zero);
        P[0u][0u] = one;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, bad_box, P, precision));
    }

    // An inverted interval entry is rejected by the graph certificate
    // when the graph itself has the expected shape.
    {
        Matrix<X> A(3u, 3u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(2u, precision);
        A[2u][2u] = X(3u, precision);
        A[0u][1u] = X(2u, 1u, precision);
        Matrix<X> G(2u, 1u, zero);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(A, G, precision));
    }

    // Interval entries whose midpoint overflows binary64 are rejected
    // by both from_schur overloads.
    {
        Matrix<X> A(2u, 2u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(3u, precision);
        A[0u][1u] = X(ExactDouble(1.7e308), ExactDouble(1.79e308), precision);
        Matrix<X> box(1u, 1u, zero);
        Matrix<X> P(1u, 1u, zero);
        P[0u][0u] = one;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, box, P, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, precision));
    }

    // A selection whose leading basis block is numerically vertical is
    // rejected by the chart scale limit (binary64 only: multiple
    // precision does not overflow here).
    {
        Matrix<AX> A(3u, 3u, approximate_zero);
        A[0u][0u] = AX(1u, precision);
        A[1u][1u] = AX(2u, precision);
        A[1u][2u] = AX(1u, precision);
        A[2u][0u] = AX(1u, precision);
        A[2u][2u] = AX(3u, precision);
        const auto rejected = approximate_invariant_graph_from_schur(A, {0u}, precision);
        const auto accepted = approximate_invariant_graph_from_schur(A, {0u, 1u}, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, accepted.has_value());
        if constexpr (std::is_same_v<PR, DoublePrecision>) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !rejected.has_value());
        }
    }

    // Non-finite interval entries are rejected before any Schur call.
    {
        Matrix<X> A(2u, 2u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(3u, precision);
        A[0u][1u] = X(X::RawType::nan(precision), precision);
        Matrix<X> box(1u, 1u, zero);
        Matrix<X> P(1u, 1u, zero);
        P[0u][0u] = one;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, box, P, precision));
    }
}

//! Rejection paths inside the Schur-based graph machinery: a singular or
//! ill-conditioned leading basis block, a singular or denormal-pivot
//! Riccati Jacobian, and heuristic radii that overflow binary64.
template<class PR>
Void test_schur_graph_rejection_paths(PR precision) {
    using AX = FloatApproximation<PR>;
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const AX approximate_zero(0u, precision);
    const AX approximate_one(1u, precision);
    auto& ctx = AlgebraTesting::context();

    // Selecting the lone real eigenvalue of a rotation-plus-scalar matrix
    // gives the vertical basis vector e3, so the leading 1x1 chart block
    // is exactly zero and its inverse is undefined.
    {
        Matrix<AX> A(3u, 3u, approximate_zero);
        A[0u][1u] = approximate_one;
        A[1u][0u] = -approximate_one;
        A[2u][2u] = AX(5u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {1u}, precision).has_value());
    }

    // Selecting the two trailing diagonal blocks gives leading block
    // [[0,0],[1,0]], which is singular.
    {
        Matrix<AX> A(3u, 3u, approximate_zero);
        A[0u][0u] = AX(5u, precision);
        A[1u][1u] = AX(1u, precision);
        A[2u][2u] = AX(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {1u, 2u}, precision).has_value());
    }

    // Two eigenvectors whose top two coordinates are nearly proportional
    // make the leading 2x2 chart block invertible but so ill-conditioned
    // that leading*inverse(leading) misses the identity by far more than
    // the chart tolerance.
    {
        const double delta = 4.2e-8;
        double u[3] = {1 / std::sqrt(3.0), 1 / std::sqrt(3.0), 1 / std::sqrt(3.0)};
        double v[3] = {1.0, 1.0 + delta, -2.0 - delta};
        const double nn = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        for (int i = 0; i != 3; ++i) {
            v[i] /= nn;
        }
        double w[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
        Matrix<AX> Q(3u, 3u, approximate_zero);
        for (SizeType i = 0u; i != 3u; ++i) {
            Q[i][0] = AX(ExactDouble(u[i]), precision);
            Q[i][1] = AX(ExactDouble(v[i]), precision);
            Q[i][2] = AX(ExactDouble(w[i]), precision);
        }
        Matrix<AX> D(3u, 3u, approximate_zero);
        D[0u][0u] = AX(1u, precision);
        D[1u][1u] = AX(2u, precision);
        D[2u][2u] = AX(3u, precision);
        Matrix<AX> A = Q * D * transpose(Q);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !approximate_invariant_graph_from_schur(A, {1u, 2u}, precision).has_value());
    }

    // A repeated eigenvalue across the selected/trailing split makes the
    // midpoint Riccati Jacobian exactly singular, so its numerical
    // inverse is undefined.
    {
        Matrix<X> A(3u, 3u, zero);
        A[0u][0u] = X(1u, precision);
        A[1u][1u] = X(1u, precision);
        A[2u][2u] = X(2u, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          !certified_invariant_graph_from_schur(A, {0u}, precision).has_value());
    }

    // A nonzero subnormal gap has a reciprocal outside the binary64
    // range. MP still has a nonsingular scalar Riccati Jacobian and
    // can certify the invariant line spanned by the first coordinate.
    {
        Matrix<X> A(2u, 2u, zero);
        A[1u][1u] = X(ExactDouble(std::ldexp(1.0, -1070)), precision);
        const auto result = certified_invariant_graph_from_schur(A, {0u}, precision);
        if constexpr (std::is_same_v<PR, MultiplePrecision>) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
            if (result) {
                const X& image = result->graph_enclosure[0u][0u];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  image.lower_raw() < zero.lower_raw() &&
                                                      zero.upper_raw() < image.upper_raw());
                const X& restriction = result->restriction_enclosure[0u][0u];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  restriction.lower_raw() == zero.lower_raw() &&
                                                      restriction.upper_raw() == zero.upper_raw());
            }
        } else {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !result);
        }
    }

    // A21 moves the first graph coefficient through [-extent, extent].
    // The proposed proof radius overflows in DP, while MP can enclose
    // both endpoints of the family with a finite box.
    {
        const X extent(ExactDouble(std::ldexp(1.0, 1022)), precision);
        Matrix<X> A(3u, 3u, zero);
        A[1u][0u] = X(-extent.upper_raw(), extent.upper_raw());
        A[1u][1u] = X(1u, precision);
        A[2u][2u] = X(2u, precision);
        const auto result = certified_invariant_graph_from_schur(A, {0u}, precision);
        if constexpr (std::is_same_v<PR, MultiplePrecision>) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
            if (result) {
                const X& image = result->graph_enclosure[0u][0u];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  image.lower_raw() <= -extent.upper_raw() &&
                                                      extent.upper_raw() <= image.upper_raw());
            }
        } else {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !result);
        }
    }
}

//! Overflow guards on interval intermediates in binary64: each crafted
//! family makes one intermediate computation non-finite, and every such
//! guard rejects with no value.
template<class PR>
Void test_invariant_graph_overflow_guards(PR precision) {
    using AX = FloatApproximation<PR>;
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X one(1u, precision);
    const AX approximate_zero(0u, precision);
    auto& ctx = AlgebraTesting::context();
    if constexpr (std::is_same_v<PR, DoublePrecision>) {
        const X huge(ExactDouble(1e308), precision);
        const X inf_bound = X(ExactDouble(1e308), ExactDouble(1e308), precision) +
                            X(ExactDouble(1e308), ExactDouble(1e308), precision);

        // A huge top-right block times a moderate graph makes the
        // restriction entry B=A11+A12*X overflow.
        {
            Matrix<X> A(3u, 3u, huge);
            Matrix<X> G(2u, 1u, X(ExactDouble(10.0), precision));
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(A, G, precision));
        }

        // A non-finite input entry is rejected before any computation.
        {
            Matrix<X> A(2u, 2u, one);
            A[0u][0u] = inf_bound;
            Matrix<X> c(1u, 1u, zero);
            Matrix<X> b(1u, 1u, X(ExactDouble(-1.0), ExactDouble(1.0), precision));
            Matrix<X> P(1u, 1u, one);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_near(A, c, b, P, precision).has_value());
        }

        // A non-finite preconditioner entry is rejected as well.
        {
            Matrix<X> A(2u, 2u, one);
            Matrix<X> c(1u, 1u, zero);
            Matrix<X> b(1u, 1u, X(ExactDouble(-1.0), ExactDouble(1.0), precision));
            Matrix<X> P(1u, 1u, inf_bound);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_near(A, c, b, P, precision).has_value());
        }

        // Huge A12 with a moderate center overflows the base center/box.
        {
            Matrix<X> A(2u, 2u, huge);
            Matrix<X> c(1u, 1u, X(ExactDouble(10.0), precision));
            Matrix<X> b(1u, 1u, X(ExactDouble(9.0), ExactDouble(11.0), precision));
            Matrix<X> P(1u, 1u, one);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_near(A, c, b, P, precision).has_value());
        }

        // The Riccati base is finite for a zero center and a box
        // [-1,1], but the Jacobian subtracts two finite intervals of
        // radius 1e308 and thus overflows binary64. The family must
        // be rejected before the Krawczyk certification step.
        {
            Matrix<X> A(2u, 2u, zero);
            A[0u][1u] = huge;
            Matrix<X> center(1u, 1u, zero);
            Matrix<X> box(
                1u, 1u, X(ExactDouble(-1.0), ExactDouble(1.0), precision));
            Matrix<X> preconditioner(1u, 1u, one);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                ctx,
                !certified_invariant_graph_near(
                     A, center, box, preconditioner, precision)
                     .has_value());
        }

        // Huge bottom rows overflow the Riccati residual F(X0).
        {
            Matrix<X> A(2u, 2u, one);
            A[1u][0u] = huge;
            A[1u][1u] = huge;
            Matrix<X> c(1u, 1u, X(ExactDouble(10.0), precision));
            Matrix<X> b(1u, 1u, X(ExactDouble(9.0), ExactDouble(11.0), precision));
            Matrix<X> P(1u, 1u, one);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_near(A, c, b, P, precision).has_value());
        }

        // A non-finite input bound is rejected by the 3-arg from_schur.
        {
            Matrix<X> A(2u, 2u, one);
            A[0u][0u] = inf_bound;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_from_schur(A, {0u}, precision).has_value());
        }

        // Schur can provide a well-conditioned graph X=2 for the
        // midpoint [[3,0],[1,2.5]]. Widening only A12 preserves that
        // midpoint but makes the original-family restriction
        // B(A)=A11+A12*X nonfinite. It cannot be certified.
        {
            Matrix<AX> midpoint(2u, 2u, approximate_zero);
            midpoint[0u][0u] = AX(3u, precision);
            midpoint[1u][0u] = AX(1u, precision);
            midpoint[1u][1u] = AX(ExactDouble(2.5), precision);
            const auto candidate = approximate_invariant_graph_from_schur(
                midpoint, {0u}, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, candidate.has_value());
            if (candidate) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                    ctx, std::abs(((*candidate)[0u][0u] - AX(2u, precision)).get_d()) <
                             1e-8);
            }

            Matrix<X> family(2u, 2u, zero);
            family[0u][0u] = X(3u, precision);
            family[0u][1u] =
                X(ExactDouble(-1e308), ExactDouble(1e308), precision);
            family[1u][0u] = one;
            family[1u][1u] = X(ExactDouble(2.5), precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                ctx, !certified_invariant_graph_from_schur(
                          family, {0u}, precision)
                          .has_value());
        }

        // The midpoint [[0.25,0],[1,0]] similarly has a finite graph
        // X=4 for its leading eigenvalue. An uncertain A22 does not
        // affect the restriction, but overflows the original-family
        // Riccati residual A21+A22*X-X*B(A).
        {
            Matrix<AX> midpoint(2u, 2u, approximate_zero);
            midpoint[0u][0u] = AX(ExactDouble(0.25), precision);
            midpoint[1u][0u] = AX(1u, precision);
            const auto candidate = approximate_invariant_graph_from_schur(
                midpoint, {0u}, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, candidate.has_value());
            if (candidate) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                    ctx, std::abs(((*candidate)[0u][0u] - AX(4u, precision)).get_d()) <
                             1e-8);
            }

            Matrix<X> family(2u, 2u, zero);
            family[0u][0u] = X(ExactDouble(0.25), precision);
            family[1u][0u] = one;
            family[1u][1u] =
                X(ExactDouble(-1e308), ExactDouble(1e308), precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(
                ctx, !certified_invariant_graph_from_schur(
                          family, {0u}, precision)
                          .has_value());
        }

        // Very wide off-diagonal intervals make the eighth trial radius
        // overflow binary64 while every earlier intermediate stays finite.
        {
            const double w = 1e307;
            Matrix<X> A(3u, 3u, zero);
            A[0u][0u] = X(1u, precision);
            A[1u][1u] = X(2u, precision);
            A[2u][2u] = X(3u, precision);
            A[0u][1u] = X(ExactDouble(1.0 - w), ExactDouble(1.0 + w), precision);
            A[1u][0u] = X(ExactDouble(0.5 - w), ExactDouble(0.5 + w), precision);
            A[1u][2u] = X(ExactDouble(1.0 - w), ExactDouble(1.0 + w), precision);
            A[2u][1u] = X(ExactDouble(0.2 - w), ExactDouble(0.2 + w), precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              !certified_invariant_graph_from_schur(A, {0u}, precision).has_value());
        }
    }
    (void)approximate_zero;
}

//! \brief Certify the full disk-selected generalized eigenspace, not just invariance.
template<class PR>
Void test_certified_spectral_subspace(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), five(5u, precision);
    const X half = one / two_value;
    const auto encloses = [](const X& box, const X& point) {
        return box.lower_raw() <= point.lower_raw() &&
               box.upper_raw() >= point.upper_raw();
    };
    auto& ctx = AlgebraTesting::context();

    // A defective double root 2 and a separated scalar root 5.
    // The full generalized eigenspace is two-dimensional. With
    // A12=0 the restriction stays exactly Jordan even when A21 varies.
    Matrix<X> jordan(3u, 3u, zero);
    jordan[0u][0u] = two_value;
    jordan[0u][1u] = one;
    jordan[1u][1u] = two_value;
    jordan[2u][2u] = five;
    const auto check_jordan = [&](const Matrix<X>& A) {
        const auto result = certified_spectral_subspace_from_schur(
            A, {0u, 1u}, two_value, half, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
        if (!result) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          result->graph.basis_enclosure.row_size() == 3u &&
                                              result->graph.basis_enclosure.column_size() == 2u &&
                                              result->inside_eigenvalues.size() == 2u &&
                                              result->outside_eigenvalues.size() == 1u &&
                                              encloses(result->graph.restriction_enclosure[0u][1u], one) &&
                                              encloses(result->quotient_enclosure[0u][0u], five));
        for (const auto& root: result->inside_eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(root.real_part(), two_value) &&
                                                  encloses(root.imaginary_part(), zero));
        }
        for (const auto& root: result->outside_eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(root.real_part(), five) &&
                                                  encloses(root.imaginary_part(), zero));
        }
    };
    check_jordan(jordan);
    jordan[2u][0u] = X(-1, 1, precision) / X(1024u, precision);
    check_jordan(jordan);

    // A vertical Jordan subspace: the first two coordinate rows are
    // singular, but rows 1 and 2 give a valid graph chart.
    Matrix<X> vertical(3u, 3u, zero);
    vertical[0u][0u] = five;
    vertical[1u][1u] = two_value;
    vertical[1u][2u] = one;
    vertical[2u][2u] = two_value;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph_from_schur(vertical, {1u, 2u}, precision));
    const auto check_vertical = [&](const Matrix<X>& A) {
        const auto result = certified_spectral_subspace_from_schur(
            A, {1u, 2u}, two_value, half, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
        if (!result) {
            return;
        }
        const std::vector<SizeType> expected_order{1u, 2u, 0u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          result->coordinate_order == expected_order &&
                                              result->inside_eigenvalues.size() == 2u &&
                                              result->outside_eigenvalues.size() == 1u &&
                                              encloses(result->quotient_enclosure[0u][0u], five) &&
                                              encloses(result->graph.restriction_enclosure[0u][1u], one));
        for (SizeType j = 0u; j != 2u; ++j) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(result->basis_enclosure[0u][j], zero));
            for (SizeType i = 0u; i != 2u; ++i) {
                const X expected = i == j ? one : zero;
                const X& value = result->basis_enclosure[i + 1u][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  value.lower_raw() == expected.lower_raw() &&
                                                      value.upper_raw() == expected.upper_raw());
            }
        }
        for (const auto& root: result->inside_eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(root.real_part(), two_value) &&
                                                  encloses(root.imaginary_part(), zero));
        }
    };
    check_vertical(vertical);
    vertical[0u][1u] = X(-1, 1, precision) / X(1024u, precision);
    check_vertical(vertical);

    // Non-coordinate real conjugate plane, with interval coupling.
    Matrix<X> rotation(3u, 3u, zero);
    rotation[0u][0u] = two_value;
    rotation[0u][1u] = one;
    rotation[0u][2u] = -two_value;
    rotation[1u][2u] = -one;
    rotation[2u][1u] = one;
    rotation[0u][1u] += X(-1, 1, precision) / X(1048576u, precision);
    const X radius = X(3u, precision) / two_value;
    const auto plane = certified_spectral_subspace_from_schur(
        rotation, {1u}, zero, radius, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, plane.has_value());
    if (plane) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          plane->inside_eigenvalues.size() == 2u &&
                                              plane->outside_eigenvalues.size() == 1u &&
                                              plane->graph.basis_enclosure.column_size() == 2u);
        for (const X& imaginary: {-one, one}) {
            SizeType hits = 0u;
            for (const auto& root: plane->inside_eigenvalues) {
                if (encloses(root.real_part(), zero) &&
                    encloses(root.imaginary_part(), imaginary)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, hits == 1u);
        }
    }

    // A locally certified graph is not enough: reject the wrong disk,
    // a disk containing the quotient, or touching the conjugate pair.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {1u}, zero, half, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {1u}, zero, five, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {1u}, zero, one, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {0u}, zero, radius, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {}, zero, radius, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {1u}, zero, zero, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(rotation, {1u}, X(-1, 1, precision), radius, precision));
}

//! \brief Verify the outside spectral basis and coherent block similarity.
template<class PR>
Void test_certified_spectral_decomposition(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const X three(3u, precision), five(5u, precision);
    const auto encloses = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };
    auto& ctx = AlgebraTesting::context();
    Matrix<X> A(3u, 3u, zero);
    A[0u][0u] = two_value;
    A[0u][1u] = one;
    A[1u][1u] = two_value;
    A[2u][2u] = five;
    A[0u][2u] = one;
    A[1u][2u] = one;
    const auto check = [&](const Matrix<X>& input, const X& c) {
        // The graph is exactly zero for the whole family, including
        // uncertain upper-right coupling. Preserve that structural fact
        // before asking Spectrum to certify the defective restriction.
        const auto spectral = certified_spectral_subspace_from_schur(
            input, {0u, 1u}, two_value, one, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, spectral.has_value());
        if (spectral) {
            for (SizeType j = 0u; j != 2u; ++j) {
                const X& g = spectral->graph.graph_enclosure[0u][j];
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  g.lower_raw() == zero.lower_raw() &&
                                                      g.upper_raw() == zero.upper_raw());
                for (SizeType i = 0u; i != 2u; ++i) {
                    const X& entry = spectral->graph.restriction_enclosure[i][j];
                    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                      entry.lower_raw() == input[i][j].lower_raw() &&
                                                          entry.upper_raw() == input[i][j].upper_raw());
                }
            }
        }
        const auto result = certified_spectral_decomposition_from_schur(
            input, {0u, 1u}, two_value, one, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
        if (!result) {
            return;
        }
        const X h1 = one / three;
        const X h0 = (c + h1) / three;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          encloses(result->sylvester_enclosure[0u][0u], h0) &&
                                              encloses(result->sylvester_enclosure[1u][0u], h1) &&
                                              encloses(result->complementary_basis_enclosure[0u][0u], h0) &&
                                              encloses(result->complementary_basis_enclosure[1u][0u], h1) &&
                                              encloses(result->complementary_basis_enclosure[2u][0u], one) &&
                                              encloses(result->inverse_basis_enclosure[0u][2u], -h0) &&
                                              encloses(result->inverse_basis_enclosure[1u][2u], -h1));
        const Matrix<X> product = result->inverse_basis_enclosure * result->basis_enclosure;
        Matrix<X> diagonal(3u, 3u, zero);
        diagonal[0u][0u] = two_value;
        diagonal[0u][1u] = one;
        diagonal[1u][1u] = two_value;
        diagonal[2u][2u] = five;
        const Matrix<X> defect =
            input * result->basis_enclosure - result->basis_enclosure * diagonal;
        for (SizeType i = 0u; i != 3u; ++i) {
            for (SizeType j = 0u; j != 3u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses(product[i][j], i == j ? one : zero) &&
                                                      encloses(defect[i][j], zero));
            }
        }
    };
    check(A, one);
    const X delta = one / X(1024u, precision);
    A[0u][2u] = one + X(-1, 1, precision) * delta;
    check(A, one - delta);
    check(A, one + delta);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_decomposition_from_schur(A, {0u, 1u}, two_value, three, precision));

    // The inside basis requires a nonidentity chart permutation.
    Matrix<X> vertical(3u, 3u, zero);
    vertical[0u][0u] = five;
    vertical[1u][1u] = two_value;
    vertical[1u][2u] = one;
    vertical[2u][2u] = two_value;
    const auto split = certified_spectral_decomposition_from_schur(
        vertical, {1u, 2u}, two_value, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, split.has_value());
    if (split) {
        const std::vector<SizeType> order{1u, 2u, 0u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          split->subspace.coordinate_order == order &&
                                              encloses(split->complementary_basis_enclosure[0u][0u], one) &&
                                              encloses(split->complementary_basis_enclosure[1u][0u], zero) &&
                                              encloses(split->complementary_basis_enclosure[2u][0u], zero) &&
                                              encloses(split->inverse_basis_enclosure[2u][0u], one) &&
                                              encloses(split->inverse_basis_enclosure[0u][1u], one));
    }

    // Both graph factors nonzero: eigenvalues 2 and 5, eigenvectors (2,1),(1,2).
    Matrix<X> dense(2u, 2u, zero);
    dense[0u][0u] = one;
    dense[0u][1u] = two_value;
    dense[1u][0u] = -two_value;
    dense[1u][1u] = X(6u, precision);
    const auto first = certified_spectral_decomposition_from_schur(
        dense, {0u}, two_value, one, precision);
    const auto second = certified_spectral_decomposition_from_schur(
        dense, {1u}, two_value, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, first.has_value() != second.has_value());
    const auto& pair = first ? first : second;
    if (pair) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          pair->subspace.coordinate_order[0u] == 0u &&
                                              encloses(pair->subspace.graph.graph_enclosure[0u][0u], one / two_value) &&
                                              encloses(pair->sylvester_enclosure[0u][0u], two_value / three) &&
                                              encloses(pair->complementary_basis_enclosure[0u][0u], two_value / three) &&
                                              encloses(pair->complementary_basis_enclosure[1u][0u], X(4u, precision) / three) &&
                                              encloses(pair->inverse_basis_enclosure[0u][0u], X(4u, precision) / three) &&
                                              encloses(pair->inverse_basis_enclosure[1u][0u], -one / two_value));
    }
}

//! \brief Certify a complete spectral partition and compose its similarities.
template<class PR>
Void test_certified_spectral_clusters(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const X three(3u, precision), five(5u, precision), eight(8u, precision);
    const auto encloses = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };
    auto& ctx = AlgebraTesting::context();
    Matrix<X> A(4u, 4u, zero);
    A[0u][0u] = two_value;
    A[1u][1u] = two_value;
    A[2u][2u] = five;
    A[3u][3u] = eight;
    A[0u][1u] = one;
    A[0u][2u] = one;
    A[1u][2u] = one;
    A[2u][3u] = one;
    const Disks disks{
        {two_value, one},
        {     five, one},
        {    eight, one}
    };
    const auto check = [&](const Matrix<X>& input) {
        const auto result = certified_spectral_clusters_from_schur(input, disks, precision);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
        if (!result) {
            return;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          result->restrictions.size() == 3u && result->eigenvalues.size() == 3u);
        if (result->restrictions.size() != 3u || result->eigenvalues.size() != 3u) {
            return;
        }
        SizeType offset = 0u;
        Matrix<X> diagonal(4u, 4u, zero);
        for (SizeType i = 0u; i != 3u; ++i) {
            const auto& R = result->restrictions[i];
            const SizeType width = i == 0u ? 2u : 1u;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              R.row_size() == width && R.column_size() == width &&
                                                  result->eigenvalues[i].size() == width);
            if (R.row_size() != width || R.column_size() != width) {
                return;
            }
            for (SizeType row = 0u; row != width; ++row) {
                for (SizeType col = 0u; col != width; ++col) {
                    diagonal[offset + row][offset + col] = R[row][col];
                }
            }
            for (const auto& root: result->eigenvalues[i]) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses(root.real_part(), disks[i].first) &&
                                                      encloses(root.imaginary_part(), zero));
            }
            offset += width;
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          encloses(diagonal[0u][1u], one) &&
                                              encloses(result->basis_enclosure[0u][2u], X(4u, precision) / X(9u, precision)) &&
                                              encloses(result->basis_enclosure[0u][3u], X(7u, precision) / X(108u, precision)) &&
                                              encloses(result->basis_enclosure[1u][3u], one / X(18u, precision)) &&
                                              encloses(result->basis_enclosure[2u][3u], one / three));
        const Matrix<X> residual = input * result->basis_enclosure -
                                   result->basis_enclosure * diagonal;
        const Matrix<X> product = result->inverse_basis_enclosure * result->basis_enclosure;
        for (SizeType i = 0u; i != 4u; ++i) {
            for (SizeType j = 0u; j != 4u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses(residual[i][j], zero) &&
                                                      encloses(product[i][j], i == j ? one : zero));
            }
        }
    };
    check(A);
    A[0u][2u] = one + X(-1, 1, precision) / X(1024u, precision);
    check(A);

    // One disk is a valid trivial partition; incomplete, overlapping,
    // boundary-touching and empty selections cannot certify a partition.
    const auto whole = certified_spectral_clusters_from_schur(
        A, Disks{
               {five, X(4u, precision)}
    },
        precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      whole && whole->restrictions.size() == 1u && whole->eigenvalues[0u].size() == 4u);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(A, Disks{
    },
                                                                              precision) &&
                                          !certified_spectral_clusters_from_schur(A, Disks{{two_value, one}, {five, one}}, precision) && !certified_spectral_clusters_from_schur(A, Disks{{two_value, three}, {five, one}}, precision) && !certified_spectral_clusters_from_schur(A, Disks{{zero, one}, {five, one}, {eight, one}}, precision) && !certified_spectral_clusters_from_schur(A, Disks{{two_value, zero}}, precision) && !certified_spectral_clusters_from_schur(A, Disks{{five, three}}, precision));

    // A conjugate pair stays together, even when its disk is requested
    // after a scalar block. Check a nontrivial ordering of the clusters.
    Matrix<X> rotation(4u, 4u, zero);
    rotation[0u][1u] = -one;
    rotation[1u][0u] = one;
    rotation[2u][2u] = five;
    rotation[3u][3u] = eight;
    const X radius = three / two_value;
    const auto reordered = certified_spectral_clusters_from_schur(
        rotation, Disks{
                      { five,    one},
                      { zero, radius},
                      {eight,    one}
    },
        precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, reordered.has_value());
    if (reordered && reordered->eigenvalues.size() == 3u) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          reordered->restrictions[0u].row_size() == 1u &&
                                              reordered->restrictions[1u].row_size() == 2u &&
                                              reordered->restrictions[2u].row_size() == 1u &&
                                              reordered->eigenvalues[1u].size() == 2u);
        for (const X& imaginary: {-one, one}) {
            SizeType hits = 0u;
            for (const auto& root: reordered->eigenvalues[1u]) {
                if (encloses(root.real_part(), zero) &&
                    encloses(root.imaginary_part(), imaginary)) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, hits == 1u);
        }
    }
}

//! \brief Distinguish graph, spectrum and complementary-basis proof obligations.
template<class PR>
Void test_spectral_certificate_boundaries(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), one(1u, precision), two_value(2u, precision);
    const X three(3u, precision), five(5u, precision);
    auto& ctx = AlgebraTesting::context();
    const auto encloses = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };

    // R=2I+N, N[0,1]=t, N[0,2]=u; D=5 and C=(1,1,1).
    // For every t,u the exact graph is zero and the restriction has
    // three roots equal to two, even when it is defective. At midpoint
    // t=u=0 the graph Jacobian is 3I; its uncertain off-diagonal part
    // is N^T. The complementary Sylvester operator is -3I+N.
    // Thus for |t|,|u|<=2 the graph defect has infinity norm <=2/3,
    // while the Sylvester defect can have infinity norm 4/3.
    Matrix<X> family(4u, 4u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        family[i][i] = two_value;
        family[i][3u] = one;
    }
    family[3u][3u] = five;
    const std::vector<SizeType> blocks{0u, 1u, 2u};
    const Disks disks{
        {two_value, one},
        {     five, one}
    };
    family[0u][1u] = X(-1, 1, precision);
    family[0u][2u] = X(-1, 1, precision);
    const auto narrow = certified_spectral_decomposition_from_schur(
        family, blocks, two_value, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, narrow.has_value());
    if (narrow) {
        // H=( (1+(t+u)/3)/3, 1/3, 1/3 )^T.
        const X third = one / three;
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          encloses(narrow->sylvester_enclosure[0u][0u], one / X(9u, precision)) &&
                                              encloses(narrow->sylvester_enclosure[0u][0u], five / X(9u, precision)) &&
                                              encloses(narrow->sylvester_enclosure[1u][0u], third) &&
                                              encloses(narrow->sylvester_enclosure[2u][0u], third));
        const auto inverse_product = narrow->inverse_basis_enclosure * narrow->basis_enclosure;
        Matrix<X> block_diagonal(family);
        for (SizeType i = 0u; i != 3u; ++i) {
            block_diagonal[i][3u] = zero;
        }
        const auto residual = family * narrow->basis_enclosure -
                              narrow->basis_enclosure * block_diagonal;
        for (SizeType i = 0u; i != 4u; ++i) {
            for (SizeType j = 0u; j != 4u; ++j) {
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  encloses(inverse_product[i][j], i == j ? one : zero) &&
                                                      encloses(residual[i][j], zero));
            }
        }
    }
    family[0u][1u] = X(-2, 2, precision);
    family[0u][2u] = X(-2, 2, precision);
    const auto subspace = certified_spectral_subspace_from_schur(
        family, blocks, two_value, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace.has_value());
    if (subspace) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          subspace->inside_eigenvalues.size() == 3u &&
                                              subspace->outside_eigenvalues.size() == 1u);
        for (const auto& root: subspace->inside_eigenvalues) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(root.real_part(), two_value) &&
                                                  encloses(root.imaginary_part(), zero));
        }
        for (SizeType j = 0u; j != 3u; ++j) {
            const X& g = subspace->graph.graph_enclosure[0u][j];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              g.lower_raw() == zero.lower_raw() &&
                                                  g.upper_raw() == zero.upper_raw());
        }
    }
    // A conservative failure of the sufficient Sylvester contraction
    // is not a failure of the already certified spectral subspace.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_decomposition_from_schur(
                                          family, blocks, two_value, one, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(family, disks, precision));
    const auto whole = certified_spectral_clusters_from_schur(
        family, Disks{
                    {three, three}
    },
        precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      whole.has_value() && whole->eigenvalues.size() == 1u &&
                                          whole->eigenvalues[0u].size() == 4u);

    // An exact coordinate graph need not give a certified spectrum:
    // the 2x2 restriction crosses from real roots to conjugate roots.
    // Its discriminant changes sign over the interval family.
    Matrix<X> crossing(3u, 3u, zero);
    crossing[0u][0u] = two_value;
    crossing[1u][1u] = two_value;
    crossing[2u][2u] = five;
    crossing[0u][1u] = one;
    crossing[1u][0u] = X(-1, 1, precision);
    const auto graph = certified_invariant_graph_from_schur(
        crossing, {0u, 1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, graph.has_value());
    if (graph) {
        const auto roots = Spectrum<ValidatedTag, PR>(precision)(graph->restriction_enclosure);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          roots.status == SpectralStatus::INCONCLUSIVE && !roots.data);
    }
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(
                                          crossing, {0u, 1u}, two_value, three / two_value, precision));
}

//! \brief The inside graph can be certified when the quotient spectrum cannot.
template<class PR>
Void test_unresolved_quotient_spectrum(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), three(3u, precision), five(5u, precision);
    auto& ctx = AlgebraTesting::context();

    // Direct sum of the isolated scalar 5 and D(t)=[2,1;t,2].
    // The outside roots 2 +/- sqrt(t) stay outside the disk (5,1)
    // for -1 <= t <= 1, but the discriminant changes sign.
    Matrix<X> family(3u, 3u, zero);
    family[0u][0u] = five;
    family[1u][1u] = two_value;
    family[2u][2u] = two_value;
    family[1u][2u] = one;
    family[2u][1u] = one;
    const std::vector<SizeType> blocks{0u};
    const auto resolved = certified_spectral_subspace_from_schur(
        family, blocks, five, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, resolved.has_value());
    if (resolved) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          resolved->inside_eigenvalues.size() == 1u &&
                                              resolved->outside_eigenvalues.size() == 2u);
        for (const X& expected: {one, three}) {
            SizeType hits = 0u;
            for (const auto& root: resolved->outside_eigenvalues) {
                if (root.real_part().lower_raw() <= expected.lower_raw() &&
                    root.real_part().upper_raw() >= expected.upper_raw() &&
                    root.imaginary_part().lower_raw() <= zero.lower_raw() &&
                    root.imaginary_part().upper_raw() >= zero.upper_raw()) {
                    ++hits;
                }
            }
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, hits == 1u);
        }
    }

    family[2u][1u] = X(-1, 1, precision);
    // Verify the exact invariant graph independently, so a failed
    // spectral certificate cannot be attributed to an invalid graph.
    Matrix<X> zero_graph(2u, 1u, zero);
    const auto graph = certified_invariant_graph(family, zero_graph, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, graph.has_value());
    const auto automatic_graph = certified_invariant_graph_from_schur(
        family, blocks, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, automatic_graph.has_value());
    if (automatic_graph) {
        const auto inside = Spectrum<ValidatedTag, PR>(precision)(
            automatic_graph->restriction_enclosure);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          inside.status == SpectralStatus::SUCCESS && inside.data.has_value());
        if (inside.data) {
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              inside.data->eigenvalues.size() == 1u &&
                                                  inside.data->eigenvalues[0u].real_part().lower_raw() <= five.lower_raw() &&
                                                  inside.data->eigenvalues[0u].real_part().upper_raw() >= five.upper_raw());
        }
    }
    Matrix<X> quotient(2u, 2u, zero);
    for (SizeType i = 0u; i != 2u; ++i) {
        for (SizeType j = 0u; j != 2u; ++j) {
            quotient[i][j] = family[i + 1u][j + 1u];
        }
    }
    const auto outside = Spectrum<ValidatedTag, PR>(precision)(quotient);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      outside.status == SpectralStatus::INCONCLUSIVE && !outside.data);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(
                                          family, blocks, five, one, precision));

    // The whole spectrum is mathematically within (3,3). Even a
    // one-disk partition must not report success without certified roots.
    const auto whole_spectrum = Spectrum<ValidatedTag, PR>(precision)(family);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      whole_spectrum.status == SpectralStatus::INCONCLUSIVE && !whole_spectrum.data);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(
                                          family, Disks{
                                                      {three, three}
    },
                                          precision));
}

//! \brief Separated scalar spectra with a large complementary graph.
template<class PR>
Void test_large_complementary_graph(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), five(5u, precision), four(4u, precision);
    auto& ctx = AlgebraTesting::context();
    // A=[2,c;0,5]. The inside graph is exactly zero and the
    // complementary graph is H=c/3. Unlike the small-coupling
    // fixtures, c in [12,15] requires |H|>1 throughout the family.
    // The Sylvester operator is the constant -3, so its inverse
    // remains well conditioned despite the nonorthogonal basis.
    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = two_value;
    family[1u][1u] = five;
    family[0u][1u] = X(12, 15, precision);
    const auto result = certified_spectral_decomposition_from_schur(
        family, {0u}, two_value, one, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
    if (!result) {
        return;
    }
    const auto encloses = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               box.upper_raw() >= value.upper_raw();
    };
    const X& h = result->sylvester_enclosure[0u][0u];
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      encloses(h, four) && encloses(h, five) &&
                                          encloses(result->basis_enclosure[0u][1u], four) &&
                                          encloses(result->basis_enclosure[0u][1u], five) &&
                                          encloses(result->inverse_basis_enclosure[0u][1u], -four) &&
                                          encloses(result->inverse_basis_enclosure[0u][1u], -five));
    Matrix<X> diagonal(2u, 2u, zero);
    diagonal[0u][0u] = two_value;
    diagonal[1u][1u] = five;
    const auto residual = family * result->basis_enclosure -
                          result->basis_enclosure * diagonal;
    const auto left = result->inverse_basis_enclosure * result->basis_enclosure;
    const auto right = result->basis_enclosure * result->inverse_basis_enclosure;
    for (SizeType i = 0u; i != 2u; ++i) {
        for (SizeType j = 0u; j != 2u; ++j) {
            const X expected = i == j ? one : zero;
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              encloses(residual[i][j], zero) &&
                                                  encloses(left[i][j], expected) &&
                                                  encloses(right[i][j], expected));
        }
    }
}

//! \brief Certify the same steep eigenline in the fixed and pivoted charts.
template<class PR>
Void test_steep_negative_invariant_graph(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), three(3u, precision);
    const X half = one / two_value;
    const X lower(-3, precision);
    const X upper = X(-47, precision) / X(16u, precision);
    auto& ctx = AlgebraTesting::context();
    const auto encloses = [](const X& box, const X& value) {
        return box.lower_raw() <= value.lower_raw() &&
               value.upper_raw() <= box.upper_raw();
    };

    // [3,0;t,2] has the eigenline span((1,t)) for eigenvalue 3.
    // The automatic fixed-chart radius must scale with |t|. Pivoting
    // normalizes the second coordinate instead, producing graphs 1/t < 0.
    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = three;
    family[1u][0u] = X(lower.lower_raw(), upper.upper_raw());
    family[1u][1u] = two_value;
    const auto fixed = certified_invariant_graph_from_schur(family, {0u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, fixed.has_value());
    if (fixed) {
        const X& graph = fixed->graph_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(graph, lower) && encloses(graph, upper));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, encloses(fixed->restriction_enclosure[0u][0u], three));
    }

    const auto pivoted = certified_spectral_subspace_from_schur(
        family, {0u}, three, half, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, pivoted.has_value());
    if (pivoted) {
        const std::vector<SizeType> order{1u, 0u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, pivoted->coordinate_order == order);
        const X& graph = pivoted->graph.graph_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          graph.upper_raw() < zero.lower_raw() &&
                                              encloses(graph, one / lower) && encloses(graph, one / upper));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          encloses(pivoted->graph.restriction_enclosure[0u][0u], three) &&
                                              encloses(pivoted->quotient_enclosure[0u][0u], two_value));
    }
}

//! \brief Every disk needs a nonempty cluster after the preceding splits.
template<class PR>
Void test_spectral_partition_exhausts_remainder(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), five(5u, precision), eight(8u, precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(3u, 3u, zero);
    matrix[0u][0u] = two_value;
    matrix[1u][1u] = two_value;
    matrix[2u][2u] = five;
    const Disks complete{
        {two_value, radius},
        {     five, radius}
    };
    const auto partition = certified_spectral_clusters_from_schur(matrix, complete, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      partition && partition->eigenvalues.size() == 2u);
    if (partition && partition->eigenvalues.size() == 2u) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          partition->eigenvalues[0u].size() == 2u &&
                                              partition->eigenvalues[1u].size() == 1u);
    }

    // The disk count fits the original dimension, but the first disk
    // consumes both copies of 2. The scalar remainder cannot be split.
    Disks extra(complete);
    extra.emplace_back(eight, radius);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(matrix, extra, precision));
}

//! \brief The supplied Krawczyk box and inverse must match the graph chart.
template<class PR>
Void test_invariant_graph_near_domain(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = one;
    matrix[1u][1u] = X(2u, precision);
    const Matrix<X> center(1u, 1u, zero);
    const Matrix<X> box(1u, 1u, X(-1, 1, precision));
    const Matrix<X> inverse_jacobian(1u, 1u, one);
    const auto certify = [&](const Matrix<X>& at, const Matrix<X>& domain,
                             const Matrix<X>& inverse) {
        return certified_invariant_graph_near(matrix, at, domain, inverse, precision);
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, certify(center, box, inverse_jacobian));

    // A full-width chart has no complement. A proper chart requires one
    // graph row, one graph column, and one preconditioner column here.
    const Matrix<X> full_chart(0u, 2u, zero);
    const Matrix<X> wrong_center_rows(2u, 1u, zero);
    const Matrix<X> wrong_box_rows(2u, 1u, box[0u][0u]);
    const Matrix<X> wrong_box_columns(1u, 2u, box[0u][0u]);
    const Matrix<X> rectangular_inverse(1u, 2u, one);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(full_chart, box, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(wrong_center_rows, box, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, wrong_box_rows, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, wrong_box_columns, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, box, rectangular_inverse));

    // The true graph is zero. It must lie strictly inside the box,
    // including when it sits on the upper rather than the lower face.
    const Matrix<X> upper_face(1u, 1u, X(-1, 0, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, upper_face, inverse_jacobian));

    const Matrix<X> nonfinite(1u, 1u, X(X::RawType::nan(precision), precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(nonfinite, box, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, nonfinite, inverse_jacobian));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certify(center, box, nonfinite));
}

//! \brief The Schur and graph entry points reject nonsquare inputs.
template<class PR>
Void test_spectral_matrix_domain(PR precision) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    const X zero(0u, precision), radius(1u, precision);
    const Matrix<X> rectangular(2u, 3u, zero);
    const Matrix<AX> approximate_rectangular(2u, 3u, AX(0u, precision));
    const Matrix<X> graph(1u, 1u, zero);
    const Matrix<X> box(1u, 1u, X(-1, 1, precision));
    const Matrix<X> preconditioner(1u, 1u, radius);
    const std::vector<SizeType> selection{0u};
    const std::vector<std::pair<X, X>> disks{
        {zero, radius}
    };
    auto& ctx = AlgebraTesting::context();
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_coordinate_invariant_subspace(rectangular, selection, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_invariant_graph(rectangular, graph, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_invariant_graph_near(rectangular, graph, box, preconditioner, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)approximate_invariant_graph_from_schur(approximate_rectangular, selection, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_invariant_graph_from_schur(rectangular, selection, box, preconditioner, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_invariant_graph_from_schur(rectangular, selection, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_spectral_subspace_from_schur(rectangular, selection, zero, radius, precision));
    ARIADNE_TESTING_EXPECT_EXCEPTION_CTX(ctx,
                                         (void)certified_spectral_clusters_from_schur(rectangular, disks, precision));

    Matrix<X> invalid = Matrix<X>::identity(2u, precision);
    invalid[1u][0u] = X(1, 0, precision);
    const auto rejects = [&](const Matrix<X>& input) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph_near(input, graph, box, preconditioner, precision));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(input, graph, precision));
    };
    rejects(invalid);
    invalid[1u][0u] = X(zero.lower_raw(), X::RawType::inf(precision));
    rejects(invalid);
}

//! \brief Spectral separation requires finite singleton disks.
template<class PR>
Void test_spectral_disk_parameters(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), five(5u, precision);
    const X center_range(2, 3, precision), radius_range(1, 2, precision);
    const X inverted_disk(2, 1, precision);
    const auto infinite_endpoint = X::RawType::inf(precision);
    const X unbounded_above(two_value.lower_raw(), infinite_endpoint);
    const X unbounded_below(-infinite_endpoint, two_value.upper_raw());
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = two_value;
    matrix[1u][1u] = five;
    const auto subspace = [&](const X& center, const X& width) {
        return certified_spectral_subspace_from_schur(matrix, {0u}, center, width, precision);
    };
    const auto clusters = [&](const X& center, const X& width) {
        return certified_spectral_clusters_from_schur(
            matrix, Disks{
                        {center,  width},
                        {  five, radius}
        },
            precision);
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace(two_value, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, clusters(two_value, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(center_range, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(center_range, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(two_value, radius_range));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(two_value, radius_range));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(unbounded_below, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(unbounded_below, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(two_value, unbounded_above));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(two_value, unbounded_above));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(inverted_disk, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(inverted_disk, radius));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !subspace(two_value, inverted_disk));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters(two_value, inverted_disk));
}

//! \brief A zero lower endpoint alone cannot prove exact invariance.
template<class PR>
Void test_exact_zero_required_for_invariance(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = X(2u, precision);
    family[1u][1u] = X(5u, precision);
    const Matrix<X> zero_graph(1u, 1u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      certified_coordinate_invariant_subspace(family, {0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      certified_invariant_graph(family, zero_graph, precision));

    // The chosen coordinate spans an invariant subspace when the
    // coupling is zero, but fails for every positive member of [0,1].
    // The corresponding Riccati residual for X=0 is exactly [0,1].
    family[1u][0u] = X(0, 1, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_coordinate_invariant_subspace(family, {0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph(family, zero_graph, precision));
}

//! \brief Squaring a finite positive disk radius must preserve a usable bound.
template<class PR>
Void test_spectral_disk_radius_range(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), two_value(2u, precision);
    const X tiny(ExactDouble(std::ldexp(1.0, -600)), precision);
    const X huge(ExactDouble(std::ldexp(1.0, 600)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> separated(2u, 2u, zero);
    separated[0u][0u] = two_value;
    separated[1u][1u] = X(ExactDouble(std::ldexp(1.0, 601)), precision);
    const auto subspace = [&](const X& radius) {
        return certified_spectral_subspace_from_schur(separated, {0u}, two_value, radius, precision);
    };
    const Matrix<X> scalar(1u, 1u, two_value);
    const auto whole_spectrum = [&](const X& radius) {
        return certified_spectral_clusters_from_schur(scalar, Disks{
                                                                  {two_value, radius}
        },
                                                      precision);
    };

    // Both disks contain 2 strictly, and even the larger disk excludes
    // the other root. Neither proof requires representing radius^2.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace(tiny).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace(huge).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, whole_spectrum(tiny).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, whole_spectrum(huge).has_value());

    separated[1u][1u] = X(5u, precision);
    const X least_radius(ExactDouble(std::ldexp(1.0, -537)), precision);
    const X half_radius(ExactDouble(std::ldexp(1.0, -538)), precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace(least_radius).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, whole_spectrum(least_radius).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace(half_radius).has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, whole_spectrum(half_radius).has_value());
}

//! \brief Pivoting can certify an eigenline that is nearly vertical in the fixed chart.
template<class PR>
Void test_spectral_subspace_pivots_near_vertical_graph(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), three(3u, precision);
    const X coupling = X(16u, precision) * X(X::RawType::eps(precision));
    auto& ctx = AlgebraTesting::context();

    // The eigenvector for 3 is (coupling, 1). Its slope in the fixed chart
    // exceeds the chart's precision-scaled limit. Pivoting produces the
    // reciprocal slope, which can still be certified.
    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = two_value;
    matrix[0u][1u] = coupling;
    matrix[1u][1u] = three;
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph_from_schur(matrix, {1u}, precision));
    const auto result = certified_spectral_subspace_from_schur(
        matrix, {1u}, three, radius / two_value, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
    if (result) {
        const std::vector<SizeType> order{1u, 0u};
        const X& graph = result->graph.graph_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result->coordinate_order == order);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          graph.lower_raw() <= coupling.lower_raw() && coupling.upper_raw() <= graph.upper_raw());
        const X& restriction = result->graph.restriction_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          restriction.lower_raw() <= three.lower_raw() && three.upper_raw() <= restriction.upper_raw());
    }
}

//! \brief A split needs Schur candidates even when a whole-spectrum proof succeeds.
template<class PR>
Void test_spectral_partition_inconclusive_schur(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), eight(8u, precision), nine(9u, precision);
    auto& ctx = AlgebraTesting::context();

    // The directed three-cycle plus 8I has roots 9 and
    // 15/2 +/- sqrt(3)i/2. Repeating the midpoint QR shift on this
    // cycle cannot resolve the proper split; the single-disk
    // certificate uses a validated root count without that split. The
    // shift to 8 puts the cycle inside the trace-centered search radius.
    Matrix<X> matrix(3u, 3u, zero);
    for (SizeType i = 0u; i != 3u; ++i) {
        matrix[i][i] = eight;
        matrix[i][(i + 1u) % 3u] = one;
    }
    const auto whole = certified_spectral_clusters_from_schur(
        matrix, Disks{
                    {eight, X(4u, precision)}
    },
        precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      whole && whole->eigenvalues.size() == 1u && whole->eigenvalues[0u].size() == 3u);
    const Disks split{
        {nine, one / X(4u, precision)},
        {eight - one / two_value, one}
    };
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(matrix, split, precision));
}

//! \brief A finite eigenvalue can have an unrepresentable squared distance.
template<class PR>
Void test_spectral_squared_distance_range(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), radius(1u, precision), two_value(2u, precision);
    const X far_root(ExactDouble(std::ldexp(1.0, 600)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> separated(2u, 2u, zero);
    separated[0u][0u] = two_value;
    separated[1u][1u] = far_root;
    const auto near_disk = certified_spectral_subspace_from_schur(
        separated, {0u}, two_value, radius, precision);

    // The chosen root is at the center. The other root is excluded
    // even though its unscaled squared distance overflows binary64.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, near_disk.has_value());
    if (near_disk) {
        const X& quotient = near_disk->quotient_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          quotient.lower_raw() <= far_root.lower_raw() &&
                                              far_root.upper_raw() <= quotient.upper_raw());
    }

    const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
    const Matrix<X> distant_scalar(1u, 1u, extent);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(distant_scalar, Disks{
                                                                                                  {-extent, extent}
    },
                                                                              precision));

    // Center 2 excludes the chosen far root itself. A proof must
    // reject it whether the distance can be represented or not.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_subspace_from_schur(separated, {1u}, two_value, radius, precision));
    const Matrix<X> scalar(1u, 1u, far_root);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(scalar, Disks{
                                                                                          {two_value, radius}
    },
                                                                              precision));
}

//! \brief A finite Sylvester gap may overflow its midpoint sum.
template<class PR>
Void test_sylvester_midpoint_recovery(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X inside(ExactDouble(std::ldexp(1.0, 1023)), precision);
    const X outside = -inside / X(4u, precision);
    const X radius = inside / X(8u, precision);
    Matrix<X> diagonal(2u, 2u, zero);
    diagonal[0u][0u] = inside;
    diagonal[1u][1u] = outside;
    auto& ctx = AlgebraTesting::context();
    const auto split = certified_spectral_decomposition_from_schur(diagonal, {0u}, inside, radius, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, split.has_value());
    if (split) {
        const X& image = split->sylvester_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          image.lower_raw() <= zero.lower_raw() && image.upper_raw() >= zero.upper_raw());
        const Matrix<X> identity = split->basis_enclosure * split->inverse_basis_enclosure;
        for (SizeType i = 0u; i != 2u; ++i) {
            for (SizeType j = 0u; j != 2u; ++j) {
                const X exact = i == j ? one : zero;
                ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                                  identity[i][j].lower_raw() <= exact.lower_raw() && identity[i][j].upper_raw() >= exact.upper_raw());
            }
        }
    }
    const std::vector<std::pair<X, X>> disks{
        { inside, radius},
        {outside, radius}
    };
    const auto partition = certified_spectral_clusters_from_schur(diagonal, disks, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, partition && partition->eigenvalues.size() == 2u);
}

//! \brief A requested split needs nonempty subspaces on both sides.
template<class PR>
Void test_certificate_dimension_limits(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), five(5u, precision), eight(8u, precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = two_value;
    matrix[1u][1u] = five;
    const Matrix<X> empty(0u, 0u, zero);
    const Matrix<X> no_columns(2u, 0u, zero);
    const Matrix<X> no_rows(0u, 2u, zero);

    // All coordinates may be selected once, but selecting more than the
    // dimension cannot describe a coordinate basis. The fixed graph API
    // instead requires a proper, nonempty subspace.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      certified_coordinate_invariant_subspace(matrix, {0u, 1u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_coordinate_invariant_subspace(matrix, {0u, 1u, 0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(matrix, no_columns, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(matrix, no_rows, precision));

    // The disks are pairwise disjoint. The failure here is the number
    // of roots available to fill them, including the zero-order case.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      certified_spectral_clusters_from_schur(matrix, Disks{
                                                                                         {two_value, radius},
                                                                                         {     five, radius}
    },
                                                                             precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(
                                          matrix, Disks{
                                                      {two_value, radius},
                                                      {     five, radius},
                                                      {    eight, radius}
    },
                                          precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(empty, Disks{
                                                                                         {two_value, radius}
    },
                                                                              precision));
}

//! \brief A finite lower endpoint does not make an unbounded input admissible.
template<class PR>
Void test_unbounded_invariant_subspace_input(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), one(1u, precision);
    const X two_value(2u, precision), five(5u, precision);
    const auto infinite_endpoint = X::RawType::inf(precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = two_value;
    family[1u][1u] = X(five.lower_raw(), infinite_endpoint);
    const Matrix<X> center(1u, 1u, zero);
    const Matrix<X> box(1u, 1u, X(-1, 1, precision));
    const Matrix<X> preconditioner(1u, 1u, one);

    // The certificate APIs require finite bounds even when the
    // unbounded entry lies entirely in the complementary block.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_coordinate_invariant_subspace(family, {0u}, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !certified_invariant_graph(family, center, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph_near(family, center, box, preconditioner, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph_from_schur(family, {0u}, box, preconditioner, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(family, Disks{
                                                                                          {two_value, one},
                                                                                          {     five, one}
    },
                                                                              precision));

    family[1u][1u] = X(-infinite_endpoint, five.upper_raw());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_coordinate_invariant_subspace(family, {0u}, precision));
}

//! \brief An exact invariant line can need a wider exponent range to certify.
template<class PR>
Void test_fixed_graph_residual_range(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), two_value(2u, precision);
    const X diagonal(ExactDouble(std::ldexp(1.0, 1023)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = diagonal;
    matrix[1u][1u] = diagonal;
    const Matrix<X> coordinate_graph(1u, 1u, zero);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      certified_invariant_graph(matrix, coordinate_graph, precision));

    // The scalar matrix leaves the line (1,2) invariant. The two
    // residual products both equal 2^1024 and cannot be cancelled by
    // binary64 interval arithmetic. Multiprecision certifies the line.
    const Matrix<X> inclined_graph(1u, 1u, two_value);
    const auto result = certified_invariant_graph(matrix, inclined_graph, precision);
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, result.has_value());
        if (result) {
            const X& restriction = result->restriction[0u][0u];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              restriction.lower_raw() == diagonal.lower_raw() &&
                                                  restriction.upper_raw() == diagonal.upper_raw());
        }
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !result);
    }
}

//! \brief Pairwise separation may exceed the exponent range of finite parameters.
template<class PR>
Void test_spectral_disk_geometry_range(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), two_value(2u, precision), five(5u, precision);
    const X limit(ExactDouble(std::ldexp(1.0, 1023)), precision);
    const X narrow(ExactDouble(std::ldexp(1.0, 1000)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][0u] = two_value;
    matrix[1u][1u] = five;
    // The disks overlap. Their centers have finite separation even
    // in binary64, but summing the radii overflows in that precision.
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_spectral_clusters_from_schur(matrix, Disks{
                                                                                          {two_value, limit},
                                                                                          {     five, limit}
    },
                                                                              precision));

    // Here the radii sum is representable but the gap between the
    // two centers exceeds binary64's range. Both disks truly are
    // disjoint and each contains one root, which MP can certify.
    matrix[0u][0u] = -limit;
    matrix[1u][1u] = limit;
    const auto separated = certified_spectral_clusters_from_schur(
        matrix, Disks{
                    {-limit, narrow},
                    { limit, narrow}
    },
        precision);
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          separated && separated->eigenvalues.size() == 2u &&
                                              separated->eigenvalues[0u].size() == 1u && separated->eigenvalues[1u].size() == 1u);
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !separated);
    }
}

//! \brief Scaling a matrix preserves its eigenline, including in a steep chart.
template<class PR>
Void test_schur_graph_residual_limit_range(PR precision) {
    using AX = FloatApproximation<PR>;
    const AX approximate_zero(0u, precision);
    const double expected_slope = std::ldexp(1.0, 42);
    auto& ctx = AlgebraTesting::context();

    Matrix<AX> matrix(2u, 2u, approximate_zero);
    matrix[0u][1u] = AX(1u, precision);
    matrix[1u][1u] = AX(ExactDouble(expected_slope), precision);
    const auto check_slope = [&](const Matrix<AX>& graph) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          std::abs(graph[0u][0u].get_d() / expected_slope - 1.0) < 1e-8);
    };
    const auto normalized = approximate_invariant_graph_from_schur(matrix, {1u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, normalized.has_value());
    if (normalized) {
        check_slope(*normalized);
    }

    // The Schur block itself remains finite. In binary64 the residual
    // tolerance, which includes both the matrix norm and the graph slope,
    // overflows after replacing the matrix by 2^979 times itself.
    matrix[0u][1u] = AX(ExactDouble(std::ldexp(1.0, 979)), precision);
    matrix[1u][1u] = AX(ExactDouble(std::ldexp(1.0, 1021)), precision);
    const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(matrix);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, schur.status == SchurStatus::SUCCESS);
    const auto graph = approximate_invariant_graph_from_schur(matrix, {1u}, precision);
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, graph.has_value());
        if (graph) {
            check_slope(*graph);
        }
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !graph);
    }
}

//! \brief The Riccati residual at the center need not bound the full box.
template<class PR>
Void test_invariant_graph_box_restriction_range(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision);
    const X scale_value(ExactDouble(std::ldexp(1.0, 1022)), precision);
    const X reciprocal_scale(ExactDouble(std::ldexp(1.0, -1022)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> matrix(2u, 2u, zero);
    matrix[0u][1u] = scale_value;
    matrix[1u][1u] = scale_value;
    const Matrix<X> center(1u, 1u, zero);
    const Matrix<X> preconditioner(1u, 1u, reciprocal_scale);
    const Matrix<X> tight_box(1u, 1u, X(-1, 1, precision) / X(8u, precision));
    const auto unique_graph = certified_invariant_graph_near(matrix, center, tight_box, preconditioner, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, unique_graph.has_value());
    if (unique_graph) {
        const X& image = unique_graph->graph_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          image.lower_raw() < zero.lower_raw() && zero.upper_raw() < image.upper_raw());
    }

    // F(g) = scale_value * g * (1 - g). The wide box contains both
    // roots. In binary64 it also overflows the restriction on the
    // box, although that restriction at the center is exactly zero.
    const Matrix<X> wide_box(1u, 1u, X(-8, 8, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                      !certified_invariant_graph_near(matrix, center, wide_box, preconditioner, precision));
}

//! \brief The inverse of a nonzero chart coefficient may exceed binary64.
template<class PR>
Void test_schur_graph_inverse_range(PR precision) {
    using AX = FloatApproximation<PR>;
    using X = FloatBounds<PR>;
    const AX approximate_zero(0u, precision);
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), five(5u, precision);
    const ExactDouble coupling_value(std::ldexp(3.0, -1070));
    const X coupling(coupling_value, precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<AX> midpoint(2u, 2u, approximate_zero);
    midpoint[0u][0u] = AX(two_value);
    midpoint[0u][1u] = AX(coupling_value, precision);
    midpoint[1u][1u] = AX(five);
    const auto fixed = approximate_invariant_graph_from_schur(midpoint, {1u}, precision);
    // The eigenvector for 5 is (2^-1070, 1). Its fixed-chart slope
    // 2^1070 fits MP at this precision but exceeds binary64's range.
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, fixed.has_value());
        if (fixed) {
            const AX normalized = (*fixed)[0u][0u] * AX(coupling_value, precision) / AX(3u, precision);
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, std::abs(normalized.get_d() - 1.0) < 1e-8);
        }
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !fixed);
    }

    // Pivoting still certifies the subspace using the reciprocal slope.
    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = two_value;
    family[0u][1u] = coupling;
    family[1u][1u] = five;
    const auto pivoted = certified_spectral_subspace_from_schur(family, {1u}, five, radius, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, pivoted.has_value());
    if (pivoted) {
        const X exact_coordinate = coupling / X(3u, precision);
        const X& image = pivoted->graph.graph_enclosure[0u][0u];
        const std::vector<SizeType> order{1u, 0u};
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          pivoted->coordinate_order == order &&
                                              image.lower_raw() <= exact_coordinate.lower_raw() &&
                                              exact_coordinate.upper_raw() <= image.upper_raw());
    }
}

//! \brief Left and right preconditioning of a nonnormal block have different range limits.
template<class PR>
Void test_sylvester_defect_range(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), two_value(2u, precision);
    const X outside_root(ExactDouble(1.5), precision);
    const X far_inside_root(ExactDouble(17.5), precision);
    const X disk_center(10u, precision);
    const X disk_radius(ExactDouble(8.25), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> family(5u, 5u, zero);
    family[0u][0u] = two_value;
    family[1u][1u] = two_value;
    family[2u][2u] = far_inside_root;
    family[3u][3u] = far_inside_root;
    family[4u][4u] = outside_root;
    family[0u][1u] = X(ExactDouble(std::ldexp(1.0, 1020)), precision);
    const std::vector<SizeType> blocks{0u, 1u, 2u, 3u};
    const auto set_uncertainty = [&](const X& width) {
        const X uncertain(-width.upper_raw(), width.upper_raw());
        family[1u][2u] = uncertain;
        family[1u][3u] = uncertain;
    };
    const auto subspace = [&] {
        return certified_spectral_subspace_from_schur(family, blocks, disk_center, disk_radius, precision);
    };
    const auto split = [&] {
        return certified_spectral_decomposition_from_schur(family, blocks, disk_center, disk_radius, precision);
    };

    // The Schur graph G and the complementary graph H are exactly zero
    // because the matrix is block diagonal. In the first two coordinates
    // the inverse of the midpoint Sylvester operator has a 2^1022
    // off-diagonal magnitude. Left preconditioning amplifies each
    // uncertain entry by that factor. On the right these entries are
    // divided by 16, which permits the graph certificate in all cases.
    set_uncertainty(X(ExactDouble(std::ldexp(1.0, -1025)), precision));
    const auto narrow = split();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, narrow.has_value());
    if (narrow) {
        const auto& complementary = narrow->sylvester_enclosure;
        for (SizeType i = 0u; i != 4u; ++i) {
            const X& image = complementary[i][0u];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              image.lower_raw() < zero.lower_raw() &&
                                                  zero.upper_raw() < image.upper_raw());
        }
        const X& quotient = narrow->subspace.quotient_enclosure[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          quotient.lower_raw() == outside_root.lower_raw() &&
                                              quotient.upper_raw() == outside_root.upper_raw());
    }

    // Width 3 keeps each entry finite in binary64, but summing the
    // two amplified absolute bounds overflows. Width 8 overflows an
    // individual entry. MP can form both defects and rejects them
    // through the same contraction requirement.
    set_uncertainty(X(3u, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace().has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !split());
    set_uncertainty(X(8u, precision));
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, subspace().has_value());
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !split());
}

//! \brief A norm strictly below one need not give an interior rounded image.
template<class PR>
Void test_sylvester_inclusion_roundoff(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), two_value(2u, precision);
    const X disk_center(10u, precision);
    const X disk_radius(ExactDouble(8.25), precision);
    const X span(ExactDouble(0.125), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> family(4u, 4u, zero);
    family[0u][0u] = two_value;
    family[1u][1u] = two_value;
    family[2u][2u] = X(ExactDouble(17.5), precision);
    family[3u][3u] = X(ExactDouble(1.5), precision);
    family[0u][1u] = X(ExactDouble(std::ldexp(1.0, 30)), precision);
    family[0u][3u] = X(ExactDouble(-0.0625), ExactDouble(0.0625), precision);
    const std::vector<SizeType> blocks{0u, 1u, 2u};
    const auto set_uncertainty = [&](double width) {
        family[1u][2u] = X(ExactDouble(-width), ExactDouble(width), precision);
    };
    const auto split = [&] {
        return certified_spectral_decomposition_from_schur(family, blocks, disk_center, disk_radius, precision);
    };
    const auto check_endpoints = [&](const Matrix<X>& complementary) {
        const X& image = complementary[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          image.lower_raw() <= -span.upper_raw() &&
                                              span.upper_raw() <= image.upper_raw());
    };

    // The true first complementary coefficient is -2*A[0][3].
    // The midpoint preconditioner multiplies the uncertain A[1][2]
    // by 2^32. With width 2^-33 the defect norm is 1/2.
    set_uncertainty(std::ldexp(1.0, -33));
    const auto narrow = split();
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, narrow.has_value());
    if (narrow) {
        check_endpoints(narrow->sylvester_enclosure);
    }

    // One binary64 step below 2^-32 yields norm 1 - 2^-53.
    // The proposed radius then rounds the image up to the box
    // boundary in binary64, while MP retains strict inclusion.
    set_uncertainty(std::nextafter(std::ldexp(1.0, -32), 0.0));
    const auto separated = certified_spectral_subspace_from_schur(
        family, blocks, disk_center, disk_radius, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, separated.has_value());
    const auto borderline = split();
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, borderline.has_value());
        if (borderline) {
            check_endpoints(borderline->sylvester_enclosure);
        }
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !borderline);
    }
}

//! \brief A finite Schur midpoint can be recovered when its endpoint sum overflows.
template<class PR>
Void test_schur_midpoint_recovery(PR precision) {
    using X = FloatBounds<PR>;
    const X zero(0u, precision), one(1u, precision);
    const X extent(ExactDouble(std::ldexp(1.0, 1023)), precision);
    const X tiny(ExactDouble(std::ldexp(1.0, -1026)), precision);
    const X half = extent / X(2u, precision);
    const X third = one / X(3u, precision);
    auto& ctx = AlgebraTesting::context();
    const auto contains = [](const X& enclosure, const X& value) {
        return enclosure.lower_raw() <= value.lower_raw() && enclosure.upper_raw() >= value.upper_raw();
    };

    Matrix<X> diagonal(2u, 2u, zero);
    diagonal[0u][0u] = extent;
    diagonal[1u][1u] = half;
    const auto automatic = certified_invariant_graph_from_schur(diagonal, {0u}, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, automatic.has_value());
    if (automatic) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(automatic->graph_enclosure[0u][0u], zero));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(automatic->restriction_enclosure[0u][0u], extent));
    }

    // A very small chart box still gives contraction when the off-diagonal
    // entry is enormous. The certified graph is the first coordinate line.
    Matrix<X> triangular(2u, 2u, zero);
    triangular[0u][0u] = X(2u, precision);
    triangular[0u][1u] = extent;
    triangular[1u][1u] = X(5u, precision);
    const Matrix<X> box(1u, 1u, X((-tiny).lower_raw(), tiny.upper_raw()));
    const Matrix<X> preconditioner(1u, 1u, third);
    const auto supplied = certified_invariant_graph_from_schur(triangular, {0u}, box, preconditioner, precision);
    ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, supplied.has_value());
    if (supplied) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(supplied->graph_enclosure[0u][0u], zero));
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, contains(supplied->restriction_enclosure[0u][0u], X(2u, precision)));
    }
}

//! \brief Finite input endpoints can overflow the binary64 midpoint sum.
template<class PR>
Void test_spectral_partition_midpoint_range(PR precision) {
    using X = FloatBounds<PR>;
    using Disks = std::vector<std::pair<X, X>>;
    const X zero(0u, precision), radius(1u, precision);
    const X two_value(2u, precision), five(5u, precision);
    const X three(3u, precision);
    const X lower_coupling(ExactDouble(std::ldexp(1.125, 1023)), precision);
    const X upper_coupling(ExactDouble(std::ldexp(1.25, 1023)), precision);
    auto& ctx = AlgebraTesting::context();

    Matrix<X> family(2u, 2u, zero);
    family[0u][0u] = two_value;
    family[0u][1u] = X(lower_coupling.lower_raw(), upper_coupling.upper_raw());
    family[1u][1u] = five;
    const auto clusters = certified_spectral_clusters_from_schur(
        family, Disks{
                    {two_value, radius},
                    {     five, radius}
    },
        precision);

    // The automatic and caller-supplied Schur graph paths use the
    // same input midpoint. The supplied box is narrow enough for
    // the Riccati proof at the multiprecision working precision.
    const X graph_radius = X(4096u, precision) * X(X::RawType::eps(precision));
    const Matrix<X> graph_box(1u, 1u, X(-graph_radius.upper_raw(), graph_radius.upper_raw()));
    const Matrix<X> inverse_jacobian(1u, 1u, radius / three);
    const auto supplied = certified_invariant_graph_from_schur(
        family, {0u}, graph_box, inverse_jacobian, precision);
    const auto automatic = certified_invariant_graph_from_schur(family, {0u}, precision);
    const auto check_zero_graph = [&](const Matrix<X>& graph) {
        const X& image = graph[0u][0u];
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          image.lower_raw() < zero.lower_raw() &&
                                              zero.upper_raw() < image.upper_raw());
    };

    // Every matrix has eigenvalues 2 and 5. The MP precision keeps
    // the norm-squared Schur block tolerance small enough to select
    // the first root. The complementary column has top entry c/3.
    if constexpr (std::is_same_v<PR, MultiplePrecision>) {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, supplied.has_value());
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, automatic.has_value());
        if (supplied) {
            check_zero_graph(supplied->graph_enclosure);
        }
        if (automatic) {
            check_zero_graph(automatic->graph_enclosure);
        }
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                          clusters && clusters->eigenvalues.size() == 2u &&
                                              clusters->eigenvalues[0u].size() == 1u &&
                                              clusters->eigenvalues[1u].size() == 1u);
        if (clusters) {
            const X lower_graph = lower_coupling / three;
            const X upper_graph = upper_coupling / three;
            const X& image = clusters->basis_enclosure[0u][1u];
            const X& inverse_image = clusters->inverse_basis_enclosure[0u][1u];
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              image.lower_raw() <= lower_graph.lower_raw() &&
                                                  upper_graph.upper_raw() <= image.upper_raw());
            ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx,
                                              inverse_image.lower_raw() <= -upper_graph.upper_raw() &&
                                                  -lower_graph.lower_raw() <= inverse_image.upper_raw());
        }
    } else {
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !supplied);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !automatic);
        ARIADNE_ALGEBRA_LEGACY_ASSERT_CTX(ctx, !clusters);
    }
}

} // namespace

int main(int argc, char** argv) {
    Ariadne::Testing::Suite suite("invariant_subspace");
    suite.add("exact interval-family coordinate invariant subspaces",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_coordinate_certificates(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_coordinate_certificates(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_certificates(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_certificates(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_certified_invariant_graph_near(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_certified_invariant_graph_near(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_candidates(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_candidates(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_graph_certificate(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_graph_certificate(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_conjugate_plane(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_conjugate_plane(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_nearly_defective(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_automatic_schur_nearly_defective(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_rejected_invariant_subspace_inputs(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_rejected_invariant_subspace_inputs(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_rejection_paths(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_rejection_paths(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_overflow_guards(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_overflow_guards(MultiplePrecision(80u)));
              });
    suite.add("certified spectral subspaces", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_subspace(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_subspace(MultiplePrecision(80u)));
    });
    suite.add("certified spectral decompositions", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_decomposition(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_decomposition(MultiplePrecision(80u)));
    });
    suite.add("certified spectral clusters", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_clusters(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_certified_spectral_clusters(MultiplePrecision(80u)));
    });
    suite.add("spectral certificate proof boundaries", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_spectral_certificate_boundaries(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_spectral_certificate_boundaries(MultiplePrecision(80u)));
    });
    suite.add("unresolved outside and final spectra", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_unresolved_quotient_spectrum(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_unresolved_quotient_spectrum(MultiplePrecision(80u)));
    });
    suite.add("large complementary spectral graph", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_large_complementary_graph(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_large_complementary_graph(MultiplePrecision(80u)));
    });
    suite.add("steep negative invariant graph in fixed and pivoted charts",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_steep_negative_invariant_graph(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_steep_negative_invariant_graph(MultiplePrecision(80u)));
              });
    suite.add("spectral partition exhausts the remaining cluster dimension",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_exhausts_remainder(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_exhausts_remainder(MultiplePrecision(80u)));
              });
    suite.add("supplied invariant graph proof domain", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                            test_invariant_graph_near_domain(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                            test_invariant_graph_near_domain(MultiplePrecision(80u)));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_spectral_matrix_domain(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_spectral_matrix_domain(MultiplePrecision(80u)));
    });
    suite.add("spectral disk parameters must be finite singletons",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_parameters(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_parameters(MultiplePrecision(80u)));
              });
    suite.add("exact invariance requires both residual endpoints to vanish",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_zero_required_for_invariance(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_exact_zero_required_for_invariance(MultiplePrecision(80u)));
              });
    suite.add("spectral disk squared radius at exponent limits",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_radius_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_radius_range(MultiplePrecision(80u)));
              });
    suite.add("pivoted spectral chart for a nearly vertical eigenline",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_subspace_pivots_near_vertical_graph(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_subspace_pivots_near_vertical_graph(MultiplePrecision(80u)));
              });
    suite.add("spectral partition with inconclusive midpoint Schur",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_inconclusive_schur(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_inconclusive_schur(MultiplePrecision(80u)));
              });
    suite.add("spectral squared distances beyond binary64 range",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_squared_distance_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_squared_distance_range(MultiplePrecision(80u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sylvester_midpoint_recovery(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_sylvester_midpoint_recovery(MultiplePrecision(80u)));
              });
    suite.add("dimension limits for subspace and partition certificates",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_certificate_dimension_limits(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_certificate_dimension_limits(MultiplePrecision(80u)));
              });
    suite.add("unbounded input in the complementary block", [](Ariadne::Testing::Context& ctx) {
        AlgebraTesting::CaseScope capture(ctx);
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                            test_unbounded_invariant_subspace_input(dp));
        ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                            test_unbounded_invariant_subspace_input(MultiplePrecision(80u)));
    });
    suite.add("exact invariant graph with unrepresentable residual products",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_fixed_graph_residual_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_fixed_graph_residual_range(MultiplePrecision(80u)));
              });
    suite.add("spectral disk gap and radius sum at exponent limits",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_geometry_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_disk_geometry_range(MultiplePrecision(80u)));
              });
    suite.add("Schur graph residual tolerance at exponent limits",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_residual_limit_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_residual_limit_range(MultiplePrecision(80u)));
              });
    suite.add("finite graph center with unbounded box restriction in binary64",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_box_restriction_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_invariant_graph_box_restriction_range(MultiplePrecision(80u)));
              });
    suite.add("Schur near-vertical chart inverse at the binary64 exponent limit",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_inverse_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_schur_graph_inverse_range(MultiplePrecision(1152u)));
              });
    suite.add("Sylvester defect entry and row sum at exponent limits",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_sylvester_defect_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_sylvester_defect_range(MultiplePrecision(80u)));
              });
    suite.add("Sylvester strict inclusion when the defect is almost one",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_sylvester_inclusion_roundoff(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_sylvester_inclusion_roundoff(MultiplePrecision(80u)));
              });
    suite.add("spectral partition midpoint sum at the binary64 exponent limit",
              [](Ariadne::Testing::Context& ctx) {
                  AlgebraTesting::CaseScope capture(ctx);
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_midpoint_range(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(),
                                                      test_spectral_partition_midpoint_range(MultiplePrecision(2200u)));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_schur_midpoint_recovery(dp));
                  ARIADNE_TESTING_EXPECT_NO_THROW_CTX(AlgebraTesting::context(), test_schur_midpoint_recovery(MultiplePrecision(80u)));
              });
    return Ariadne::Testing::run_suite(suite, argc, argv);
}
