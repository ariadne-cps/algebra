/***************************************************************************
 *            algebra/invariant_subspace.hpp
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

/** @file algebra/invariant_subspace.hpp
 *  @brief Exact structural certification of coordinate invariant subspaces.
 */
#ifndef ARIADNE_INVARIANT_SUBSPACE_HPP
#define ARIADNE_INVARIANT_SUBSPACE_HPP

#include <exception>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/matrix.hpp"
#include "algebra/schur_decomposition.hpp"
#include "algebra/spectrum.hpp"
#include "algebra/validated_root_contractors.hpp"

namespace Ariadne {

//! \brief A certified coordinate subspace for a family of real matrices.
//! \details Every member A of the input interval matrix family preserves
//! the REAL subspace spanned by the indicated coordinate basis columns.
//! The n-by-k matrix U has EXACT coordinate columns (zeros and ones),
//! so U^T U=I and A*U=U*B hold for every member A, where B is its
//! corresponding k-by-k restriction. The interval matrix stored in
//! restriction encloses all such B; the same quantified A occurs on
//! both sides of the equality. This is a structural, not numerical,
//! certificate and does not assert anything about individual eigenpairs.
template<class PR>
struct CertifiedCoordinateInvariantSubspaceData {
    using X = FloatBounds<PR>;
    Matrix<X> basis;                   //!< Exact n-by-k coordinate basis.
    Matrix<X> restriction;             //!< Interval family of k-by-k restrictions.
    std::vector<SizeType> coordinates; //!< Basis-column coordinate indices.
};

//! \brief Certify a coordinate invariant subspace for an interval family.
//! \param A Square interval matrix describing independent entry bounds.
//! \param coordinates Nonempty distinct coordinate indices, in the
//! requested order. Ordering changes the coordinate basis, not its span.
//! \param precision Precision for EXACT zero and one basis entries.
//! \return Certified basis and interval restriction if the whole family
//! preserves the subspace; no value otherwise.
//!
//! \details For a set of coordinates S, let U consist of the columns
//! e_j of the identity for j in S, in the requested order. Then
//! \f[ A U = U B \quad\Longleftrightarrow\quad
//!     A_{S^c,S}=0,\qquad B=A_{S,S}. \f]
//! The equality is algebraic and requires no eigenvalue separation,
//! no diagonalizability, no Schur computation and NO floating tolerance.
//! It holds uniformly for EVERY point matrix in the input interval
//! family exactly when all cross-block coefficients A(i,j), with
//! i outside S and j inside S, are the singleton interval [0,0].
//! If a cross-block interval merely CONTAINS zero, invariance for
//! the whole family is NOT proven and the function returns no result.
//!
//! This works for nonconsecutive coordinate sets, repeated eigenvalues,
//! defective Jordan matrices and blocks with nonreal conjugate spectra.
//! A full coordinate set always spans the full real space, provided
//! the supplied matrix is finite. An empty set is deliberately not
//! returned. Finite bounds are required throughout the input.
//!
//! This is an elementary block-invariance theorem (see the reducible
//! block triangular forms in Wilkinson, The Algebraic Eigenvalue
//! Problem, 1965, and Stewart & Sun, Matrix Perturbation Theory,
//! 1990, for the broader invariant-subspace context). It is distinct
//! from the approximate Schur invariant subspaces, which cannot be
//! promoted to validated certificates by checking small residuals.
//! Arbitrary NON-coordinate invariant subspace certificates and
//! rigorous spectral cluster projectors remain future work.
template<class PR>
std::optional<CertifiedCoordinateInvariantSubspaceData<PR>>
    certified_coordinate_invariant_subspace(
        const Matrix<FloatBounds<PR>>& A,
        const std::vector<SizeType>& coordinates, PR precision) {
    using X = FloatBounds<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    const SizeType k = coordinates.size();
    if (n == 0u || k == 0u || k > n) {
        return std::nullopt;
    }

    const X exact_zero(0u, precision);
    const X exact_one(1u, precision);
    std::vector<bool> included(n, false);
    for (const SizeType j: coordinates) {
        if (j >= n || included[j]) {
            return std::nullopt;
        }
        included[j] = true;
    }

    // A nonsingleton interval containing zero is NOT an exact zero
    // coefficient. All cross-block coefficients must be identically
    // zero for every matrix in the interval family.
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            const X& coefficient = A[row][col];
            if (!is_finite(coefficient.lower_raw()) ||
                !is_finite(coefficient.upper_raw()) ||
                coefficient.lower_raw() > coefficient.upper_raw()) {
                return std::nullopt;
            }
            if (!included[row] && included[col] &&
                (coefficient.lower_raw() != exact_zero.lower_raw() ||
                 coefficient.upper_raw() != exact_zero.upper_raw())) {
                return std::nullopt;
            }
        }
    }

    Matrix<X> basis(n, k, exact_zero);
    Matrix<X> restriction(k, k, exact_zero);
    for (SizeType col = 0u; col != k; ++col) {
        basis[coordinates[col]][col] = exact_one;
        for (SizeType row = 0u; row != k; ++row) {
            restriction[row][col] =
                A[coordinates[row]][coordinates[col]];
        }
    }
    return CertifiedCoordinateInvariantSubspaceData<PR>{
        std::move(basis), std::move(restriction), coordinates};
}

//! \brief Rigorous invariant graph subspace, with exact fixed basis.
//! \details U=[I;X] is an n-by-k FULL-COLUMN-RANK point basis, because
//! its leading k-by-k block is the identity. X consists of singleton
//! intervals whose values are the same for every input matrix.
//! For each A in the interval input family, A*U=U*B(A) holds exactly,
//! where B(A) is the restriction in these fixed graph coordinates.
//! The stored interval restriction encloses all these B(A); its
//! elements must not be treated as independently chosen witnesses.
template<class PR>
struct CertifiedInvariantGraphData {
    using X = FloatBounds<PR>;
    Matrix<X> basis;       //!< Exact fixed graph columns [I;X].
    Matrix<X> restriction; //!< Enclosure for B(A) for each A.
    Matrix<X> graph;       //!< Fixed singleton (n-k)-by-k graph.
};

//! \brief Certify that a prescribed non-coordinate graph is invariant.
//! \param A Finite n-by-n real interval matrix representing a family.
//! \param graph Finite singleton (n-k)-by-k matrix, with 0<k<n.
//! \param precision Precision used to build the exact identity basis.
//! \return A rigorous, full-column-rank graph subspace and interval
//! restriction, or no value if the interval proof is inconclusive.
//!
//! \details Split the coordinates into the first k and the last n-k:
//! \f[ A=\begin{pmatrix}A_{11}&A_{12}\\A_{21}&A_{22}\end{pmatrix},
//! \qquad U=\begin{pmatrix}I_k\\X\end{pmatrix}. \f]
//! For a FIXED real point matrix X, define
//! \f[ B(A)=A_{11}+A_{12}X. \f]
//! The graph is invariant for each A precisely when
//! \f[ A_{21}+A_{22}X-X(A_{11}+A_{12}X)=0. \f]
//! Evaluate this expression with directed-rounding interval arithmetic
//! on the ORIGINAL input family, using no midpoint or floating Schur
//! residual. SUCCESS requires the interval enclosure of EVERY entry
//! to be the exact singleton [0,0]. That condition implies the
//! equation for every represented A, including all dependent uses
//! of the same coefficient within the expression. The converse need
//! not be detected: natural interval evaluation loses correlations,
//! so valid graphs may be reported INCONCLUSIVE.
//!
//! The fixed graph is supplied as singleton intervals, not an interval
//! family of candidate bases. If graph entries are uncertain, returning
//! an invariant subspace for ALL matrices would require a quantified
//! existence proof and a coherent X(A); this routine never makes
//! that unsupported assertion. U has full column rank independently
//! of the spectrum because it contains I_k. B(A) may vary with A.
//!
//! In contrast to coordinate-subspace certification, this method can
//! establish non-axis-aligned invariant lines and higher-dimensional
//! graphs without requiring real eigenvalue simplicity, complex
//! eigenvectors or diagonalizability. It is nevertheless a SUFFICIENT,
//! conservative proof for a caller-provided FIXED graph, not a
//! validated algorithm for discovering unknown invariant graphs or
//! spectral-cluster enclosures.
//!
//! \par Mathematical provenance
//! Graph subspaces and the matrix Riccati invariance equation are
//! standard in invariant-subspace perturbation theory; see
//! G. W. Stewart and J.-G. Sun, Matrix Perturbation Theory,
//! Academic Press (1990), chapters on invariant subspaces; see
//! also J. H. Wilkinson, The Algebraic Eigenvalue Problem (1965).
//! The rigorous certificate here is the exact graph-block identity
//! combined with outward interval evaluation of its residual.
template<class PR>
std::optional<CertifiedInvariantGraphData<PR>>
    certified_invariant_graph(const Matrix<FloatBounds<PR>>& A,
                              const Matrix<FloatBounds<PR>>& graph,
                              PR precision) {
    using X = FloatBounds<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    const SizeType k = graph.column_size();
    if (n < 2u || k == 0u || k >= n ||
        graph.row_size() != n - k) {
        return std::nullopt;
    }
    const SizeType m = n - k;
    const X exact_zero(0u, precision);
    const X exact_one(1u, precision);

    const auto valid_bounds = [](const X& value) {
        return is_finite(value.lower_raw()) &&
               is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    for (SizeType row = 0u; row != n; ++row) {
        for (SizeType col = 0u; col != n; ++col) {
            if (!valid_bounds(A[row][col])) {
                return std::nullopt;
            }
        }
    }
    for (SizeType row = 0u; row != m; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            const X& value = graph[row][col];
            if (!valid_bounds(value) ||
                value.lower_raw() != value.upper_raw()) {
                return std::nullopt;
            }
        }
    }

    // B(A)=A11+A12*X. The interval matrix encloses restrictions
    // coherently induced by each point matrix A in the input family.
    // On finite operands, FloatMP returns finite arithmetic results
    // or throws on exponent overflow. Binary64 can instead return
    // a nonfinite enclosure, which cannot certify a restriction.
    Matrix<X> restriction(k, k, exact_zero);
    for (SizeType row = 0u; row != k; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            X entry(A[row][col]);
            for (SizeType j = 0u; j != m; ++j) {
                entry += A[row][k + j] * graph[j][col];
            }
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!valid_bounds(entry)) {
                    return std::nullopt;
                }
            }
            restriction[row][col] = entry;
        }
    }

    // An EXACT singleton-zero interval extension is a rigorous
    // sufficient condition for every represented A. An interval
    // merely containing zero cannot be used as a proof.
    for (SizeType row = 0u; row != m; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            X residual(A[k + row][col]);
            for (SizeType j = 0u; j != m; ++j) {
                residual += A[k + row][k + j] * graph[j][col];
            }
            for (SizeType j = 0u; j != k; ++j) {
                residual -= graph[row][j] * restriction[j][col];
            }
            if (residual.lower_raw() != exact_zero.lower_raw() ||
                residual.upper_raw() != exact_zero.upper_raw()) {
                return std::nullopt;
            }
        }
    }

    Matrix<X> basis(n, k, exact_zero);
    for (SizeType col = 0u; col != k; ++col) {
        basis[col][col] = exact_one;
    }
    for (SizeType row = 0u; row != m; ++row) {
        for (SizeType col = 0u; col != k; ++col) {
            basis[k + row][col] = graph[row][col];
        }
    }
    return CertifiedInvariantGraphData<PR>{
        std::move(basis), std::move(restriction), graph};
}

//! \brief A uniformly certified family of invariant graph subspaces.
//! \details For EVERY point matrix A from the input interval family,
//! exactly one graph X(A) exists in graph_enclosure within the
//! specified Krawczyk box, and A*[I;X(A)]=[I;X(A)]*B(A).
//! Unlike CertifiedInvariantGraphData, the basis here may depend on A.
//! The displayed interval matrices are correlated enclosures, NOT
//! independent choices of U, B and A that satisfy literal interval
//! matrix equality.
template<class PR>
struct CertifiedInvariantGraphEnclosureData {
    using X = FloatBounds<PR>;
    Matrix<X> graph_enclosure;       //!< Unique local graph X(A), n-k by k.
    Matrix<X> basis_enclosure;       //!< [I;X(A)] in each family member.
    Matrix<X> restriction_enclosure; //!< A11+A12*X(A), enclosed for all A.
};

//! \brief Prove local existence of an invariant graph for each interval A.
//! \param A Original square interval family, with independent entries.
//! \param graph_center Singleton (n-k)-by-k approximate graph matrix.
//! \param graph_box Finite interval search box, containing every center
//! entry in its STRICT interior; each graph entry is a separate unknown.
//! \param preconditioner k(n-k)-by-k(n-k) interval enclosure of a
//! fixed numerical approximate inverse of the graph Riccati Jacobian.
//! \param precision Precision for verified interval arithmetic.
//! \return Uniformly verified graph enclosures, or inconclusive.
//!
//! \details The unknown X is a real (n-k)-by-k matrix, vectorized in
//! row-major order, and
//! \f[ F_A(X)=A_{21}+A_{22}X-X(A_{11}+A_{12}X). \f]
//! For a variable X_ab, the (i,j) Jacobian component is
//! \f[ \frac{\partial F_{ij}}{\partial X_{ab}}=
//!   \delta_{jb}(A_{22,ia}-(XA_{12})_{ia})
//!   -\delta_{ia}(A_{11}+A_{12}X)_{bj}. \f]
//! These formulas generate interval enclosures of F_A(X0), and of
//! D_X F_A throughout the whole graph_box, for EVERY input A.
//! The existing krawczyk_certifies_unique_root operation then checks
//! (a) strict enclosure of the Krawczyk image inside the graph box
//! and (b) strict infinity-norm contraction ||I-C*J|| < 1.
//! By the parameter-uniform interval fixed-point argument, every
//! represented A admits ONE real graph X(A) in the specified box,
//! and that graph is unique IN THIS BOX. No spectral simplicity,
//! eigenvector basis or non-defectiveness is assumed.
//!
//! The graph is NOT asserted to be the same for different A, and
//! neither this proof nor the point-graph structural certificate
//! establishes spectral-cluster separation or eigenvalue multiplicity.
//! All failures are inconclusive (never a nonexistence proof).
//! Input graph boxes are caller-provided: this routine CERTIFIES
//! candidates but does not yet discover or optimize a midpoint graph.
//! This preserves the conceptual separation of candidate generation
//! and rigorous interval proof, as in the existing validated eigenpair
//! Krawczyk pipeline.
//!
//! \par Mathematical provenance
//! The matrix Riccati graph equation is standard in invariant
//! subspace perturbation theory (G. W. Stewart and J.-G. Sun,
//! Matrix Perturbation Theory, Academic Press, 1990).
//! The validated fixed-point step builds on R. Krawczyk,
//! "Newton-Algorithmen zur Bestimmung von Nullstellen mit
//! Fehlerschranken", Computing 4, 187-201 (1969).
//! The shared contraction-and-inclusion theorem is documented
//! on krawczyk_certifies_unique_root.
template<class PR>
std::optional<CertifiedInvariantGraphEnclosureData<PR>>
    certified_invariant_graph_near(
        const Matrix<FloatBounds<PR>>& A,
        const Matrix<FloatBounds<PR>>& graph_center,
        const Matrix<FloatBounds<PR>>& graph_box,
        const Matrix<FloatBounds<PR>>& preconditioner,
        PR precision) {
    using X = FloatBounds<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    const SizeType k = graph_center.column_size();
    if (n < 2u || k == 0u || k >= n) {
        return std::nullopt;
    }
    const SizeType m = n - k;
    const SizeType count = m * k;
    if (graph_center.row_size() != m ||
        graph_box.row_size() != m ||
        graph_box.column_size() != k ||
        preconditioner.row_size() != count ||
        preconditioner.column_size() != count) {
        return std::nullopt;
    }
    const X zero(0u, precision);
    const X one(1u, precision);
    const auto finite = [](const X& x) {
        return is_finite(x.lower_raw()) &&
               is_finite(x.upper_raw()) &&
               x.lower_raw() <= x.upper_raw();
    };
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!finite(A[i][j])) {
                return std::nullopt;
            }
        }
    }
    for (SizeType i = 0u; i != count; ++i) {
        for (SizeType j = 0u; j != count; ++j) {
            if (!finite(preconditioner[i][j])) {
                return std::nullopt;
            }
        }
    }

    Vector<X> center(count, zero);
    Vector<X> box(count, zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            const SizeType index = i * k + j;
            const X& at = graph_center[i][j];
            const X& domain = graph_box[i][j];
            if (!finite(at) || !finite(domain) ||
                at.lower_raw() != at.upper_raw() ||
                !(domain.lower_raw() < at.lower_raw() &&
                  at.upper_raw() < domain.upper_raw())) {
                return std::nullopt;
            }
            center[index] = at;
            box[index] = domain;
        }
    }

    // B0=A11+A12*X0 and Bbox=A11+A12*Xbox. Both are computed
    // from the ORIGINAL interval family (no midpoint substitution).
    // The inputs above are finite and ordered. FloatMP sums and products
    // return finite values or throw, so only the binary64 path needs to
    // reject a returned nonfinite Riccati intermediate.
    Matrix<X> base_center(k, k, zero);
    Matrix<X> base_box(k, k, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            X c(A[i][j]);
            X b(A[i][j]);
            for (SizeType a = 0u; a != m; ++a) {
                c += A[i][k + a] * graph_center[a][j];
                b += A[i][k + a] * graph_box[a][j];
            }
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(c) || !finite(b)) {
                    return std::nullopt;
                }
            }
            base_center[i][j] = c;
            base_box[i][j] = b;
        }
    }

    Vector<X> residual(count, zero);
    Matrix<X> jacobian(count, count, zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            const SizeType row = i * k + j;
            X value(A[k + i][j]);
            for (SizeType a = 0u; a != m; ++a) {
                value += A[k + i][k + a] * graph_center[a][j];
            }
            for (SizeType b = 0u; b != k; ++b) {
                value -= graph_center[i][b] * base_center[b][j];
            }
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(value)) {
                    return std::nullopt;
                }
            }
            residual[row] = value;

            // dF_ij / dX_ab =
            // delta_jb*(A22_ia - (X*A12)_ia) - delta_ia*B_bj.
            for (SizeType a = 0u; a != m; ++a) {
                for (SizeType b = 0u; b != k; ++b) {
                    X derivative(zero);
                    if (j == b) {
                        derivative += A[k + i][k + a];
                        for (SizeType c = 0u; c != k; ++c) {
                            derivative -= graph_box[i][c] * A[c][k + a];
                        }
                    }
                    if (i == a) {
                        derivative -= base_box[b][j];
                    }
                    if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                        if (!finite(derivative)) {
                            return std::nullopt;
                        }
                    }
                    jacobian[row][a * k + b] = derivative;
                }
            }
        }
    }

    // THIS is the proof gate. A small midpoint residual alone
    // is never sufficient to create a validated result.
    if (!krawczyk_certifies_unique_root(
            center, residual, jacobian, box, preconditioner)) {
        return std::nullopt;
    }

    Matrix<X> basis(n, k, zero);
    for (SizeType i = 0u; i != k; ++i) {
        basis[i][i] = one;
    }
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            basis[k + i][j] = graph_box[i][j];
        }
    }
    return CertifiedInvariantGraphEnclosureData<PR>{
        graph_box, std::move(basis), std::move(base_box)};
}

//! \brief Approximate a Schur-selected invariant subspace as a graph.
//! \param A Real point matrix used for the real Schur decomposition.
//! \param selected_blocks Complete diagonal Schur blocks, indexed in
//! their original real Schur ordering.
//! \param precision Working double or multiple precision.
//! \return Approximate (n-k)-by-k graph X, or no value if selection
//! is unstable, the leading chart is singular, or the residual fails.
//!
//! \details The real Schur solver produces an orthonormal basis
//! Q1 (n-by-k) of the selected invariant subspace after orthogonal
//! block reordering. Partition Q1=[R;S] into its top k and bottom
//! n-k rows. If R is nonsingular then the SAME subspace is the graph
//! of X=S*R^{-1}, because Q1*R^{-1}=[I;X]. The numerical inverse
//! and original-matrix Riccati residual are both checked before
//! returning the candidate; a nearly vertical chart is INCONCLUSIVE.
//!
//! This is candidate generation ONLY, in real approximate arithmetic,
//! even if the selected Schur block represents a conjugate pair.
//! It is not a validated invariant-subspace enclosure. A validated
//! proof can be attempted with certified_invariant_graph_near,
//! using a caller-supplied box and preconditioner. Schur block swaps
//! follow Bai-Demmel (LAWN 54 / LAPACK DTREXC); see also Stewart and
//! Sun, Matrix Perturbation Theory (1990), on invariant graph charts.
template<class PR>
std::optional<Matrix<FloatApproximation<PR>>>
    approximate_invariant_graph_from_schur_impl(
        const Matrix<FloatApproximation<PR>>& A,
        const std::vector<SizeType>& selected_blocks,
        PR precision, std::vector<SizeType>* coordinate_order) {
    using AX = FloatApproximation<PR>;
    using Raw = typename AX::RawType;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    if (n < 2u || selected_blocks.empty()) {
        return std::nullopt;
    }
    const AX zero(0u, precision);
    const AX one(1u, precision);
    const auto finite = [](const AX& x) { return is_finite(x.raw()); };
    AX scale(one);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!finite(A[i][j])) {
                return std::nullopt;
            }
            if (abs(A[i][j]).raw() > scale.raw()) {
                scale = abs(A[i][j]);
            }
        }
    }
    const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(A);
    if (schur.status != SchurStatus::SUCCESS) {
        return std::nullopt;
    }
    const auto subspace = schur.data->selected_invariant_subspace(
        selected_blocks, precision);
    if (!subspace) {
        return std::nullopt;
    }
    // A selected Schur prefix has n rows and positive dimension.
    const SizeType k = subspace->basis.column_size();
    if (k >= n) {
        return std::nullopt;
    }
    const SizeType m = n - k;
    std::vector<SizeType> order(n);
    for (SizeType i = 0u; i != n; ++i) {
        order[i] = i;
    }
    if (coordinate_order) {
        // Complete-pivot elimination on Q1 selects k independent rows.
        // This is only a numerical heuristic; the verified graph and
        // spectral separation gates below remain mandatory.
        Matrix<AX> work(subspace->basis);
        std::vector<SizeType> columns(k);
        for (SizeType j = 0u; j != k; ++j) {
            columns[j] = j;
        }
        for (SizeType p = 0u; p != k; ++p) {
            SizeType pivot_row = p, pivot_column = p;
            AX best(zero);
            for (SizeType i = p; i != n; ++i) {
                for (SizeType j = p; j != k; ++j) {
                    const AX magnitude = abs(work[order[i]][columns[j]]);
                    if (!finite(magnitude)) {
                        return std::nullopt;
                    }
                    if (magnitude.raw() > best.raw()) {
                        best = magnitude;
                        pivot_row = i;
                        pivot_column = j;
                    }
                }
            }
            if (!(best.raw() > zero.raw())) {
                return std::nullopt;
            }
            std::swap(order[p], order[pivot_row]);
            std::swap(columns[p], columns[pivot_column]);
            for (SizeType i = p + 1u; i != n; ++i) {
                const AX factor = work[order[i]][columns[p]] /
                                  work[order[p]][columns[p]];
                for (SizeType j = p + 1u; j != k; ++j) {
                    work[order[i]][columns[j]] -=
                        factor * work[order[p]][columns[j]];
                }
            }
        }
        // Keep the relative original coordinate order within both blocks.
        // This also avoids gratuitous permutations of coordinate subspaces.
        for (SizeType i = 0u; i != k; ++i) {
            for (SizeType j = i + 1u; j != k; ++j) {
                if (order[j] < order[i]) {
                    std::swap(order[i], order[j]);
                }
            }
        }
        for (SizeType i = k; i != n; ++i) {
            for (SizeType j = i + 1u; j != n; ++j) {
                if (order[j] < order[i]) {
                    std::swap(order[i], order[j]);
                }
            }
        }
    }
    Matrix<AX> leading(k, k, zero);
    Matrix<AX> trailing(m, k, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            leading[i][j] = subspace->basis[order[i]][j];
        }
    }
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            trailing[i][j] = subspace->basis[order[k + i]][j];
        }
    }

    Matrix<AX> inverse_chart(k, k, zero);
    try {
        inverse_chart = inverse(leading);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    // The Schur factors have finite entries and LU rejects zero
    // pivots. A returned FloatMP result stays finite through the
    // chart products and residual. Binary64 can overflow instead.
    const Matrix<AX> identity_check = leading * inverse_chart;
    const AX eps(Raw::eps(precision));
    const AX chart_limit =
        AX(4096u, precision) * eps *
        AX(static_cast<unsigned>(n * n), precision);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(inverse_chart[i][j]) || !finite(identity_check[i][j])) {
                    return std::nullopt;
                }
            }
            if (abs(identity_check[i][j] - (i == j ? one : zero)).raw() > chart_limit.raw()) {
                return std::nullopt;
            }
        }
    }
    Matrix<AX> graph = trailing * inverse_chart;
    AX graph_scale(one);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(graph[i][j])) {
                    return std::nullopt;
                }
            }
            if (abs(graph[i][j]).raw() > graph_scale.raw()) {
                graph_scale = abs(graph[i][j]);
            }
        }
    }
    // Reject a numerically vertical chart even if the matrix
    // inverse happened not to raise an exception.
    // The limit is a finite power of two derived from machine epsilon.
    const AX chart_scale_limit = one / (AX(128u, precision) * eps);
    if (graph_scale.raw() > chart_scale_limit.raw()) {
        return std::nullopt;
    }

    Matrix<AX> restriction(k, k, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            AX value(A[order[i]][order[j]]);
            for (SizeType a = 0u; a != m; ++a) {
                value += A[order[i]][order[k + a]] * graph[a][j];
            }
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(value)) {
                    return std::nullopt;
                }
            }
            restriction[i][j] = value;
        }
    }
    const AX residual_limit =
        AX(8192u, precision) * eps * scale * graph_scale *
        AX(static_cast<unsigned>(n * n), precision);
    if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
        if (!finite(residual_limit)) {
            return std::nullopt;
        }
    }
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            AX residual(A[order[k + i]][order[j]]);
            for (SizeType a = 0u; a != m; ++a) {
                residual += A[order[k + i]][order[k + a]] * graph[a][j];
            }
            for (SizeType b = 0u; b != k; ++b) {
                residual -= graph[i][b] * restriction[b][j];
            }
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(residual)) {
                    return std::nullopt;
                }
            }
            if (abs(residual).raw() > residual_limit.raw()) {
                return std::nullopt;
            }
        }
    }
    if (coordinate_order) {
        *coordinate_order = std::move(order);
    }
    return graph;
}

//! \brief Approximate the graph in the original first-k coordinate chart.
template<class PR>
std::optional<Matrix<FloatApproximation<PR>>>
    approximate_invariant_graph_from_schur(
        const Matrix<FloatApproximation<PR>>& A,
        const std::vector<SizeType>& selected_blocks, PR precision) {
    return approximate_invariant_graph_from_schur_impl(
        A, selected_blocks, precision, nullptr);
}

//! \brief Generate a real Schur graph candidate and certify its enclosure.
//! \param A ORIGINAL interval matrix family.
//! \param selected_blocks Whole blocks of the midpoint real Schur form.
//! \param graph_box Supplied interval box for the selected invariant
//! graph; it must strictly contain the generated singleton center.
//! \param preconditioner Supplied interval preconditioner for the
//! row-major graph Riccati Jacobian.
//! \param precision Precision for approximate and verified arithmetic.
//!
//! \details Convert the interval matrix midpoint to a real approximate
//! matrix, compute and reorder real Schur, form the graph chart X0,
//! then call certified_invariant_graph_near on the ORIGINAL interval
//! matrix A. A small approximate residual is NEVER a certificate:
//! SUCCESS requires the same strict Krawczyk inclusion and contraction
//! for every represented A as the underlying validated verifier.
//! The box and preconditioner remain caller-supplied; this function
//! does not run an iterative equation solver or depend on the
//! equation-solving repository. Failure is inconclusive.
//! Mathematical sources: real Schur reordering (Bai-Demmel, 1993),
//! invariant graph/Riccati equations (Stewart-Sun, 1990), and
//! Krawczyk's validated inclusion theorem (1969).
template<class PR>
std::optional<CertifiedInvariantGraphEnclosureData<PR>>
    certified_invariant_graph_from_schur(
        const Matrix<FloatBounds<PR>>& A,
        const std::vector<SizeType>& selected_blocks,
        const Matrix<FloatBounds<PR>>& graph_box,
        const Matrix<FloatBounds<PR>>& preconditioner,
        PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    if (n < 2u || selected_blocks.empty()) {
        return std::nullopt;
    }
    const AX zero(0u, precision);
    // The midpoint sum of finite bounds can return infinity in
    // binary64. FloatMP reports exponent overflow by throwing.
    Matrix<AX> midpoint(n, n, zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!is_finite(A[i][j].lower_raw()) ||
                !is_finite(A[i][j].upper_raw()) ||
                A[i][j].lower_raw() > A[i][j].upper_raw()) {
                return std::nullopt;
            }
            midpoint[i][j] = AX(A[i][j]);
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!is_finite(midpoint[i][j].raw())) {
                    return std::nullopt;
                }
            }
        }
    }
    const auto candidate = approximate_invariant_graph_from_schur(
        midpoint, selected_blocks, precision);
    if (!candidate || graph_box.row_size() != candidate->row_size() ||
        graph_box.column_size() != candidate->column_size()) {
        return std::nullopt;
    }
    const VX verified_zero(0u, precision);
    Matrix<VX> center(candidate->row_size(), candidate->column_size(),
                      verified_zero);
    for (SizeType i = 0u; i != center.row_size(); ++i) {
        for (SizeType j = 0u; j != center.column_size(); ++j) {
            center[i][j] = VX((*candidate)[i][j].raw());
        }
    }
    return certified_invariant_graph_near(
        A, center, graph_box, preconditioner, precision);
}

//! \brief Discover and certify a local real invariant graph using Schur.
//! \param A Original n-by-n interval family.
//! \param selected_blocks Complete blocks in the midpoint real Schur form.
//! \param precision Arithmetic precision for candidate and certificate.
//! \return A locally unique graph enclosure for EACH represented A,
//! or no result when numerical generation or rigorous proof fails.
//!
//! \details First obtain a REAL approximate graph X0 from Schur (with
//! selected 1x1 and conjugate 2x2 blocks kept intact). Construct the
//! midpoint Jacobian of the Riccati equation
//! \f[ F_A(X)=A_{21}+A_{22}X-X(A_{11}+A_{12}X), \f]
//! in row-major graph coordinates, and invert it numerically to form
//! a fixed interval preconditioner. An initial interval graph box is
//! centered at the singleton X0. Its radius is scaled by an enclosure
//! of the predicted Newton correction C*F_A(X0), with an additional
//! precision-dependent floor; a few successively larger trial boxes
//! are allowed. The approximate inverse and heuristic radii are ONLY
//! candidate data: each attempted box is accepted exclusively by
//! certified_invariant_graph_near, which verifies strict Krawczyk
//! inclusion and contraction using the ORIGINAL interval family.
//!
//! No general equation solver is invoked, and no dependency on
//! equation-solving is introduced. No spectral separation certificate
//! or diagonalization is inferred from the proof of a local invariant
//! graph. Failure is inconclusive. The method is called explicitly,
//! leaving the ordinary real eigendecomposition fast path unchanged.
//!
//! \par Mathematical sources
//! The Schur reordering uses the Bai-Demmel adjacent-block method
//! (LAPACK Working Note 54). Graph Riccati invariance and perturbation
//! theory: Stewart and Sun, Matrix Perturbation Theory (1990).
//! Rigorous local existence: Krawczyk, Computing 4 (1969), 187-201.
template<class PR>
std::optional<CertifiedInvariantGraphEnclosureData<PR>>
    certified_invariant_graph_from_schur_impl(
        const Matrix<FloatBounds<PR>>& input,
        const std::vector<SizeType>& selected_blocks, PR precision,
        std::vector<SizeType>* coordinate_order) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    using Raw = typename AX::RawType;
    ARIADNE_PRECONDITION(input.row_size() == input.column_size());
    const SizeType n = input.row_size();
    if (n < 2u || selected_blocks.empty()) {
        return std::nullopt;
    }

    const AX approximate_zero(0u, precision);
    const VX zero(0u, precision);
    const VX one(1u, precision);
    const auto finite = [](const VX& x) {
        return is_finite(x.lower_raw()) &&
               is_finite(x.upper_raw()) &&
               x.lower_raw() <= x.upper_raw();
    };
    Matrix<AX> midpoint(n, n, approximate_zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != n; ++j) {
            if (!finite(input[i][j])) {
                return std::nullopt;
            }
            midpoint[i][j] = AX(input[i][j]);
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!is_finite(midpoint[i][j].raw())) {
                    return std::nullopt;
                }
            }
        }
    }
    std::vector<SizeType> order;
    const auto candidate = approximate_invariant_graph_from_schur_impl(
        midpoint, selected_blocks, precision, coordinate_order ? &order : nullptr);
    if (!candidate) {
        return std::nullopt;
    }
    Matrix<VX> A(input);
    if (coordinate_order) {
        Matrix<AX> permuted_midpoint(midpoint);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                A[i][j] = input[order[i]][order[j]];
                permuted_midpoint[i][j] = midpoint[order[i]][order[j]];
            }
        }
        midpoint = std::move(permuted_midpoint);
    }
    const SizeType k = candidate->column_size();
    const SizeType m = candidate->row_size();
    // The candidate is built by approximate_invariant_graph_from_schur,
    // which returns a graph only for 0 < k < n with m = n - k rows, so
    // k >= 1, m >= 1 and k + m == n always hold here.
    const SizeType unknowns = m * k;

    // The numerical Jacobian is used ONLY for an approximate
    // inverse, never as an interval enclosure of the family.
    Matrix<AX> base(k, k, approximate_zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            AX value(midpoint[i][j]);
            for (SizeType a = 0u; a != m; ++a) {
                value += midpoint[i][k + a] * (*candidate)[a][j];
            }
            if (!is_finite(value.raw())) {
                return std::nullopt;
            }
            base[i][j] = value;
        }
    }
    Matrix<AX> jacobian(unknowns, unknowns, approximate_zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            for (SizeType a = 0u; a != m; ++a) {
                for (SizeType b = 0u; b != k; ++b) {
                    AX value(approximate_zero);
                    if (j == b) {
                        value += midpoint[k + i][k + a];
                        for (SizeType c = 0u; c != k; ++c) {
                            value -= (*candidate)[i][c] *
                                     midpoint[c][k + a];
                        }
                    }
                    if (i == a) {
                        value -= base[b][j];
                    }
                    if (!is_finite(value.raw())) {
                        return std::nullopt;
                    }
                    jacobian[i * k + j][a * k + b] = value;
                }
            }
        }
    }

    Matrix<AX> numerical_inverse(unknowns, unknowns, approximate_zero);
    try {
        numerical_inverse = inverse(jacobian);
    } catch (const std::exception&) {
        return std::nullopt;
    }

    Matrix<VX> preconditioner(unknowns, unknowns, zero);
    Matrix<VX> center(m, k, zero);
    for (SizeType i = 0u; i != unknowns; ++i) {
        for (SizeType j = 0u; j != unknowns; ++j) {
            if (!is_finite(numerical_inverse[i][j].raw())) {
                return std::nullopt;
            }
            preconditioner[i][j] = VX(numerical_inverse[i][j].raw());
        }
    }
    // Candidate entries are finite: approximate_invariant_graph_from_schur
    // rejects non-finite graph entries before returning.
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            center[i][j] = VX((*candidate)[i][j].raw());
        }
    }

    // F_A(X0) and C*F_A(X0) use the ORIGINAL interval family.
    // Even if the midpoint residual is zero, an uncertain A can
    // require a nonzero box containing the moving graph X(A).
    Matrix<VX> restriction(k, k, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            VX value(A[i][j]);
            for (SizeType a = 0u; a != m; ++a) {
                value += A[i][k + a] * center[a][j];
            }
            if (!finite(value)) {
                return std::nullopt;
            }
            restriction[i][j] = value;
        }
    }
    Vector<VX> residual(unknowns, zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            VX value(A[k + i][j]);
            for (SizeType a = 0u; a != m; ++a) {
                value += A[k + i][k + a] * center[a][j];
            }
            for (SizeType b = 0u; b != k; ++b) {
                value -= center[i][b] * restriction[b][j];
            }
            if (!finite(value)) {
                return std::nullopt;
            }
            residual[i * k + j] = value;
        }
    }
    const Vector<VX> correction = preconditioner * residual;
    const VX eps(Raw::eps(precision));
    // Scaling machine epsilon by a power of two gives a finite positive floor.
    const VX roundoff = VX(4096u, precision) * eps;

    Matrix<VX> base_radii(m, k, zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            const VX magnitude = abs(center[i][j]);
            const VX coordinate_scale =
                magnitude.upper_raw() > one.upper_raw() ? magnitude : one;
            const VX predicted = abs(correction[i * k + j]);
            base_radii[i][j] = VX(4u, precision) * predicted +
                               roundoff * coordinate_scale;
            if (!finite(base_radii[i][j]) ||
                !(base_radii[i][j].upper_raw() > zero.upper_raw())) {
                return std::nullopt;
            }
        }
    }

    // Radius choices are heuristics. ONLY the validated proof gate
    // below can return a successful certificate. Retry a few
    // increasing boxes without iterative root searching.
    for (SizeType attempt = 0u; attempt != 4u; ++attempt) {
        const VX multiplier(1u << attempt, precision);
        Matrix<VX> box(m, k, zero);
        for (SizeType i = 0u; i != m; ++i) {
            for (SizeType j = 0u; j != k; ++j) {
                const VX radius = multiplier * base_radii[i][j];
                if (!finite(radius)) {
                    return std::nullopt;
                }
                // base_radii has a positive upper bound (checked above)
                // and the multiplier is at least one, so a finite radius
                // always has a positive upper bound.
                const auto upper = radius.upper_raw();
                box[i][j] = center[i][j] + VX(-upper, upper);
            }
        }
        if (auto result = certified_invariant_graph_near(
                A, center, box, preconditioner, precision)) {
            if (coordinate_order) {
                // In the spectral path, retain an exact coordinate graph
                // whenever it is the already certified local root. A
                // nonzero-width enclosure of an exactly zero graph can
                // spuriously perturb a defective restriction via A12*G.
                // Neither a small candidate nor a box containing zero is
                // sufficient: the fixed graph verifier must prove the
                // exact residual on the original (permuted) family.
                bool contains_zero = true;
                for (SizeType i = 0u; i != m; ++i) {
                    for (SizeType j = 0u; j != k; ++j) {
                        if (box[i][j].lower_raw() > zero.lower_raw() ||
                            box[i][j].upper_raw() < zero.upper_raw()) {
                            contains_zero = false;
                        }
                    }
                }
                if (contains_zero) {
                    const Matrix<VX> zero_graph(m, k, zero);
                    if (auto exact = certified_invariant_graph(A, zero_graph, precision)) {
                        // By uniqueness in the verified box this fixed
                        // graph is the same coherent root for every A.
                        result->graph_enclosure = std::move(exact->graph);
                        result->basis_enclosure = std::move(exact->basis);
                        result->restriction_enclosure = std::move(exact->restriction);
                    }
                }
                *coordinate_order = std::move(order);
            }
            return result;
        }
    }
    return std::nullopt;
}

//! \brief Discover and certify an invariant graph in the first-k coordinate chart.
template<class PR>
std::optional<CertifiedInvariantGraphEnclosureData<PR>>
    certified_invariant_graph_from_schur(
        const Matrix<FloatBounds<PR>>& A,
        const std::vector<SizeType>& selected_blocks, PR precision) {
    return certified_invariant_graph_from_schur_impl(
        A, selected_blocks, precision, nullptr);
}

//! \brief Uniformly certified proper spectral subspace inside a real-centered disk.
//! \details The graph certificate uses permuted coordinates with U=[I;G].
//! basis_enclosure restores the original coordinate order; restriction R
//! is unchanged. The quotient enclosure describes
//! the remaining eigenvalues with algebraic multiplicity, not a second
//! invariant basis. The disk boundary is free of eigenvalues for every A.
template<class PR>
struct CertifiedSpectralSubspaceData {
    using X = FloatBounds<PR>;
    CertifiedInvariantGraphEnclosureData<PR> graph; //!< Graph in chart coordinates.
    std::vector<SizeType> coordinate_order; //!< Original row index of each chart coordinate.
    Matrix<X> basis_enclosure; //!< Invariant basis in original coordinates.
    Matrix<X> quotient_enclosure;
    std::vector<Complex<X>> inside_eigenvalues;
    std::vector<Complex<X>> outside_eigenvalues;
};

//! \brief Certify a Schur-selected invariant graph as the full spectral
//! subspace inside a conjugation-closed disk.
//! \param A Original real interval family.
//! \param selected_blocks Whole midpoint Schur blocks used as candidates.
//! \param center Finite singleton real center.
//! \param radius Finite positive singleton radius.
//! \param precision Arithmetic precision.
//! \details For each A, the graph G is certified on the original family.
//! Under the exact invertible similarity S=[I,0;G,I],
//! S^{-1} A S=[R,A12;0,D], where R=A11+A12*G and D=A22-G*A12.
//! Validated Spectrum encloses all roots of both blocks. Strict inclusion
//! of every R root and strict exclusion of every D root in the specified
//! disk imply that U=[I;G] spans the full generalized spectral subspace
//! of the inside roots, including defective or repeated eigenvalues.
//! The proof does not require either block to be diagonalizable. The
//! enclosing restriction and quotient can be overestimated independently;
//! failure to establish separation is inconclusive, never a proof of
//! nonexistence. Complete-pivot elimination on the selected Schur basis
//! chooses a coordinate chart; coordinate_order maps chart rows to
//! original rows. The returned basis_enclosure uses original rows.
template<class PR>
std::optional<CertifiedSpectralSubspaceData<PR>>
certified_spectral_subspace_from_schur(
    const Matrix<FloatBounds<PR>>& A,
    const std::vector<SizeType>& selected_blocks,
    const FloatBounds<PR>& center,
    const FloatBounds<PR>& radius, PR precision) {
    using X = FloatBounds<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const X zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    if (!finite(center) || center.lower_raw() != center.upper_raw() ||
        !finite(radius) || radius.lower_raw() != radius.upper_raw() ||
        !(radius.lower_raw() > zero.upper_raw())) {
        return std::nullopt;
    }
    // A positive singleton radius has a positive finite MP square
    // whenever the arithmetic returns. Binary64 can underflow or overflow.
    const X radius_squared = sqr(radius);
    if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
        if (!finite(radius_squared) ||
            !(radius_squared.lower_raw() > zero.upper_raw())) {
            return std::nullopt;
        }
    }
    std::vector<SizeType> order;
    auto graph = certified_invariant_graph_from_schur_impl(
        A, selected_blocks, precision, &order);
    if (!graph) {
        return std::nullopt;
    }
    const SizeType k = graph->restriction_enclosure.row_size();
    const SizeType m = A.row_size() - k;
    // The verified Riccati Jacobian already used every quotient entry.
    // Subtracting a finite restriction entry cannot make an overflowed
    // quotient entry finite. If the graph was tightened to zero, the
    // quotient is simply the finite complementary input block.
    Matrix<X> quotient(m, m, zero);
    for (SizeType i = 0u; i != m; ++i) {
        for (SizeType j = 0u; j != m; ++j) {
            X value(A[order[k + i]][order[k + j]]);
            for (SizeType a = 0u; a != k; ++a) {
                value -= graph->graph_enclosure[i][a] * A[order[a]][order[k + j]];
            }
            quotient[i][j] = value;
        }
    }
    const Spectrum<ValidatedTag, PR> spectrum(precision);
    auto inside = spectrum(graph->restriction_enclosure);
    auto outside = spectrum(quotient);
    if (inside.status != SpectralStatus::SUCCESS ||
        outside.status != SpectralStatus::SUCCESS) {
        return std::nullopt;
    }
    for (const auto& root: inside.data->eigenvalues) {
        const X distance_squared = sqr(root.real_part() - center) +
                                   sqr(root.imaginary_part());
        if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
            if (!finite(distance_squared)) {
                return std::nullopt;
            }
        }
        if (!(distance_squared.upper_raw() < radius_squared.lower_raw())) {
            return std::nullopt;
        }
    }
    for (const auto& root: outside.data->eigenvalues) {
        const X distance_squared = sqr(root.real_part() - center) +
                                   sqr(root.imaginary_part());
        if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
            if (!finite(distance_squared)) {
                return std::nullopt;
            }
        }
        if (!(distance_squared.lower_raw() > radius_squared.upper_raw())) {
            return std::nullopt;
        }
    }
    Matrix<X> basis(A.row_size(), k, zero);
    for (SizeType i = 0u; i != A.row_size(); ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            basis[order[i]][j] = graph->basis_enclosure[i][j];
        }
    }
    return CertifiedSpectralSubspaceData<PR>{
        std::move(*graph), std::move(order), std::move(basis), std::move(quotient),
        std::move(inside.data->eigenvalues),
        std::move(outside.data->eigenvalues)};
}

//! \brief Coherent enclosures of a real two-block spectral decomposition.
//! \details For every A there exist point factors P, P^{-1}, R, D such that
//! A P = P diag(R,D). The interval entries are correlated enclosures.
template<class PR>
struct CertifiedSpectralDecompositionData {
    using X = FloatBounds<PR>;
    CertifiedSpectralSubspaceData<PR> subspace; //!< Inside subspace and both restriction blocks.
    Matrix<X> sylvester_enclosure; //!< H in chart coordinates.
    Matrix<X> complementary_basis_enclosure; //!< Outside spectral basis in original coordinates.
    Matrix<X> basis_enclosure; //!< Combined basis in original coordinates.
    Matrix<X> inverse_basis_enclosure; //!< Inverse of the coherent combined basis.
};

//! \brief Certify both spectral subspaces separated by the specified disk.
//! \details The selected Schur graph G gives the triangular form [R,C;0,D],
//! with C=A12 in chart coordinates. Certify the solution of R H-H D=-C
//! using the interval linear system and strict Krawczyk verification.
//! The exact combined basis in chart coordinates is [I,H;G,I+G H],
//! with inverse [I+H G,-H;-G,I]. Disjoint spectra guarantee uniqueness
//! of the point Sylvester solution, without requiring diagonalizable blocks.
//! Failure is inconclusive; the subspace-only operation remains available.
template<class PR>
std::optional<CertifiedSpectralDecompositionData<PR>>
certified_spectral_decomposition_from_schur(
    const Matrix<FloatBounds<PR>>& A,
    const std::vector<SizeType>& selected_blocks,
    const FloatBounds<PR>& center, const FloatBounds<PR>& radius, PR precision) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using Raw = typename AX::RawType;
    auto subspace = certified_spectral_subspace_from_schur(
        A, selected_blocks, center, radius, precision);
    if (!subspace) {
        return std::nullopt;
    }
    const auto& R = subspace->graph.restriction_enclosure;
    const auto& D = subspace->quotient_enclosure;
    const auto& G = subspace->graph.graph_enclosure;
    const auto& order = subspace->coordinate_order;
    const SizeType k = R.row_size(), m = D.row_size(), n = k + m;
    const SizeType unknowns = k * m;
    const X zero(0u, precision), one(1u, precision);
    const AX approximate_zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };

    // Enclose the row-major Sylvester operator for every coherent R,D.
    // Off-diagonal entries use one finite block entry at most. Each
    // diagonal R[i][i]-D[j][j] negates a checked Riccati diagonal, or
    // tightens that enclosure if the graph was refined to zero.
    Matrix<X> L(unknowns, unknowns, zero);
    Vector<X> rhs(unknowns, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != m; ++j) {
            rhs[i * m + j] = -A[order[i]][order[k + j]];
            for (SizeType a = 0u; a != k; ++a) {
                for (SizeType b = 0u; b != m; ++b) {
                    X value(zero);
                    if (j == b) {
                        value += R[i][a];
                    }
                    if (i == a) {
                        value -= D[b][j];
                    }
                    L[i * m + j][a * m + b] = value;
                }
            }
        }
    }
    Matrix<AX> midpoint(unknowns, unknowns, approximate_zero);
    Vector<AX> midpoint_rhs(unknowns, approximate_zero);
    for (SizeType i = 0u; i != unknowns; ++i) {
        // Each rhs entry negates an input coefficient whose midpoint
        // was checked during graph certification.
        midpoint_rhs[i] = AX(rhs[i]);
        for (SizeType j = 0u; j != unknowns; ++j) {
            midpoint[i][j] = AX(L[i][j]);
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!is_finite(midpoint[i][j].raw())) {
                    return std::nullopt;
                }
            }
        }
    }
    Matrix<AX> numerical_inverse(unknowns, unknowns, approximate_zero);
    try {
        numerical_inverse = inverse(midpoint);
    } catch (const std::exception&) {
        return std::nullopt;
    }
    // The dot product uses every entry of its inverse row, with a
    // finite right-hand side. A finite candidate also establishes
    // finiteness of that row in binary64. FloatMP with nonzero LU
    // pivots returns finite results or throws on exponent overflow.
    const Vector<AX> candidate = numerical_inverse * midpoint_rhs;
    Matrix<X> preconditioner(unknowns, unknowns, zero);
    Vector<X> h0(unknowns, zero);
    for (SizeType i = 0u; i != unknowns; ++i) {
        if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
            if (!is_finite(candidate[i].raw())) {
                return std::nullopt;
            }
        }
        h0[i] = X(candidate[i].raw());
        for (SizeType j = 0u; j != unknowns; ++j) {
            preconditioner[i][j] = X(numerical_inverse[i][j].raw());
        }
    }
    const Vector<X> residual = L * h0 - rhs;
    const Vector<X> correction = preconditioner * residual;
    const Matrix<X> defect =
        Matrix<X>::identity(unknowns, precision) - preconditioner * L;
    X norm(zero), error(zero), scale(one);
    for (SizeType i = 0u; i != unknowns; ++i) {
        if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
            if (!finite(correction[i])) {
                return std::nullopt;
            }
        }
        const X magnitude = abs(correction[i]);
        if (magnitude.upper_raw() > error.upper_raw()) {
            error = magnitude;
        }
        const X size = abs(h0[i]);
        if (size.upper_raw() > scale.upper_raw()) {
            scale = size;
        }
        X row_sum(zero);
        for (SizeType j = 0u; j != unknowns; ++j) {
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(defect[i][j])) {
                    return std::nullopt;
                }
            }
            row_sum += abs(defect[i][j]);
        }
        // The infinity norm is contractive only if every row sum is
        // strictly below one. This rejects an overflowing upper bound.
        if (!(row_sum.upper_raw() < one.lower_raw())) {
            return std::nullopt;
        }
        if (row_sum.upper_raw() > norm.upper_raw()) {
            norm = row_sum;
        }
    }
    // A norm-based radius proposes a box; only the rigorous gate accepts it.
    const X floor = X(4096u, precision) * X(Raw::eps(precision)) * scale;
    // The floor is positive, error is nonnegative, and contraction gives
    // 0 < 1 - norm <= 1. A finite enclosure has a positive upper bound.
    const X box_radius = X(2u, precision) * (error + floor) / (one - norm);
    if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
        if (!finite(box_radius)) {
            return std::nullopt;
        }
    }
    Vector<X> box(unknowns, zero);
    const auto upper = box_radius.upper_raw();
    for (SizeType i = 0u; i != unknowns; ++i) {
        box[i] = h0[i] + X(-upper, upper);
    }
    if (!krawczyk_certifies_unique_root(h0, residual, L, box, preconditioner)) {
        return std::nullopt;
    }

    Matrix<X> H(k, m, zero);
    for (SizeType i = 0u; i != k; ++i) {
        for (SizeType j = 0u; j != m; ++j) {
            H[i][j] = box[i * m + j];
        }
    }
    const Matrix<X> lower = Matrix<X>::identity(m, precision) + G * H;
    const Matrix<X> inverse_upper = Matrix<X>::identity(k, precision) + H * G;
    Matrix<X> complement(n, m, zero), basis(n, n, zero), inverse_basis(n, n, zero);
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != k; ++j) {
            basis[i][j] = subspace->basis_enclosure[i][j];
        }
    }
    for (SizeType i = 0u; i != n; ++i) {
        for (SizeType j = 0u; j != m; ++j) {
            const X value = i < k ? H[i][j] : lower[i - k][j];
            if (!finite(value)) {
                return std::nullopt;
            }
            complement[order[i]][j] = value;
            basis[order[i]][k + j] = value;
        }
        for (SizeType j = 0u; j != n; ++j) {
            X value(zero);
            if (i < k) {
                value = j < k ? inverse_upper[i][j] : -H[i][j - k];
            } else {
                value = j < k ? -G[i - k][j] : (i == j ? one : zero);
            }
            if (!finite(value)) {
                return std::nullopt;
            }
            inverse_basis[i][order[j]] = value;
        }
    }
    return CertifiedSpectralDecompositionData<PR>{
        std::move(*subspace), std::move(H), std::move(complement),
        std::move(basis), std::move(inverse_basis)};
}

//! \brief Coherent enclosures of a real multicluster spectral decomposition.
//! \details The restriction blocks and root lists follow the supplied disk order.
//! For every A, there are coherent point factors P, P^{-1}, and R_i in the
//! enclosures with P^{-1} A P = diag(R_1,...,R_q).
template<class PR>
struct CertifiedSpectralClustersData {
    using X = FloatBounds<PR>;
    std::vector<Matrix<X>> restrictions; //!< One nonempty restriction per disk.
    std::vector<std::vector<Complex<X>>> eigenvalues; //!< Root lists with multiplicity.
    Matrix<X> basis_enclosure; //!< Combined invariant basis in original coordinates.
    Matrix<X> inverse_basis_enclosure; //!< Inverse of the coherent combined basis.
};

//! \brief Certify a complete spectral partition by disjoint real-centered disks.
//! \param A Square real interval family.
//! \param disks Ordered pairs of singleton center and positive singleton radius.
//! \param precision Arithmetic precision.
//! \details Each disk must contain a nonempty spectral cluster, and the disks
//! must be strictly disjoint and cover the entire spectrum. Repeatedly split
//! the remaining quotient by the next disk and compose the two-block
//! similarities with outward interval arithmetic. The midpoint Schur block
//! classification only proposes the next split; the existing validated
//! spectral and Sylvester gates prove it. The last disk is verified directly.
//! All intermediate quotient enclosures may be overestimated; success is
//! sufficient and failure is inconclusive, not proof of no such partition.
template<class PR>
std::optional<CertifiedSpectralClustersData<PR>>
certified_spectral_clusters_from_schur(
    const Matrix<FloatBounds<PR>>& A,
    const std::vector<std::pair<FloatBounds<PR>, FloatBounds<PR>>>& disks,
    PR precision) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    ARIADNE_PRECONDITION(A.row_size() == A.column_size());
    const SizeType n = A.row_size();
    if (n == 0u || disks.empty() || disks.size() > n) {
        return std::nullopt;
    }
    const X zero(0u, precision);
    const AX approximate_zero(0u, precision);
    const auto finite = [](const X& value) {
        return is_finite(value.lower_raw()) && is_finite(value.upper_raw()) &&
               value.lower_raw() <= value.upper_raw();
    };
    for (SizeType i = 0u; i != disks.size(); ++i) {
        const auto& [center, radius] = disks[i];
        if (!finite(center) || !finite(radius) ||
            center.lower_raw() != center.upper_raw() ||
            radius.lower_raw() != radius.upper_raw() ||
            !(radius.lower_raw() > zero.upper_raw())) {
            return std::nullopt;
        }
        for (SizeType j = 0u; j != i; ++j) {
            const X gap = abs(center - disks[j].first);
            const X total_radius = radius + disks[j].second;
            // An overflowing sum has an infinite upper bound and fails
            // the strict separation test.
            if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                if (!finite(gap)) {
                    return std::nullopt;
                }
            }
            if (!(gap.lower_raw() > total_radius.upper_raw())) {
                return std::nullopt;
            }
        }
    }

    std::vector<Matrix<X>> restrictions;
    std::vector<std::vector<Complex<X>>> roots;
    Matrix<X> basis = Matrix<X>::identity(n, precision);
    Matrix<X> inverse_basis = Matrix<X>::identity(n, precision);
    Matrix<X> remainder(A);
    SizeType offset = 0u;
    for (SizeType cluster = 0u; cluster + 1u < disks.size(); ++cluster) {
        const auto& [center, radius] = disks[cluster];
        const SizeType m = remainder.row_size();
        if (m < 2u) {
            return std::nullopt;
        }
        Matrix<AX> midpoint(m, m, approximate_zero);
        for (SizeType i = 0u; i != m; ++i) {
            for (SizeType j = 0u; j != m; ++j) {
                if (!finite(remainder[i][j])) {
                    return std::nullopt;
                }
                midpoint[i][j] = AX(remainder[i][j]);
                if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
                    if (!is_finite(midpoint[i][j].raw())) {
                        return std::nullopt;
                    }
                }
            }
        }
        const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(midpoint);
        if (schur.status != SchurStatus::SUCCESS) {
            return std::nullopt;
        }
        const auto selected = schur.data->blocks_in_real_disk(
            AX(center), AX(radius), precision);
        if (!selected) {
            return std::nullopt;
        }
        auto split = certified_spectral_decomposition_from_schur(
            remainder, *selected, center, radius, precision);
        if (!split) {
            return std::nullopt;
        }

        // Compose on the right by diag(I_offset, Q) and on the left
        // by diag(I_offset, Q^{-1}), using the two coherent enclosures.
        // Do not transform A again: recurse on the certified quotient.
        Matrix<X> embedded = Matrix<X>::identity(n, precision);
        Matrix<X> embedded_inverse = Matrix<X>::identity(n, precision);
        for (SizeType i = 0u; i != m; ++i) {
            for (SizeType j = 0u; j != m; ++j) {
                embedded[offset + i][offset + j] = split->basis_enclosure[i][j];
                embedded_inverse[offset + i][offset + j] =
                    split->inverse_basis_enclosure[i][j];
            }
        }
        const Matrix<X> next_basis = basis * embedded;
        const Matrix<X> next_inverse = embedded_inverse * inverse_basis;
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                if (!finite(next_basis[i][j]) || !finite(next_inverse[i][j])) {
                    return std::nullopt;
                }
            }
        }
        basis = next_basis;
        inverse_basis = next_inverse;
        offset += split->subspace.graph.restriction_enclosure.row_size();
        restrictions.push_back(std::move(split->subspace.graph.restriction_enclosure));
        roots.push_back(std::move(split->subspace.inside_eigenvalues));
        remainder = std::move(split->subspace.quotient_enclosure);
    }

    // The final remainder must be nonempty and entirely in the last disk.
    // The validated root rectangles, not the midpoint seeds, prove coverage.
    const auto& [center, radius] = disks.back();
    const X radius_squared = sqr(radius);
    if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
        if (!finite(radius_squared) || !(radius_squared.lower_raw() > zero.upper_raw())) {
            return std::nullopt;
        }
    }
    const Spectrum<ValidatedTag, PR> spectrum(precision);
    auto last = spectrum(remainder);
    if (last.status != SpectralStatus::SUCCESS) {
        return std::nullopt;
    }
    for (const auto& root: last.data->eigenvalues) {
        const X distance_squared = sqr(root.real_part() - center) +
                                   sqr(root.imaginary_part());
        if constexpr (!std::is_same_v<PR, MultiplePrecision>) {
            if (!finite(distance_squared)) {
                return std::nullopt;
            }
        }
        if (!(distance_squared.upper_raw() < radius_squared.lower_raw())) {
            return std::nullopt;
        }
    }
    restrictions.push_back(std::move(remainder));
    roots.push_back(std::move(last.data->eigenvalues));
    return CertifiedSpectralClustersData<PR>{
        std::move(restrictions), std::move(roots),
        std::move(basis), std::move(inverse_basis)};
}

} // namespace Ariadne

#endif // ARIADNE_INVARIANT_SUBSPACE_HPP
