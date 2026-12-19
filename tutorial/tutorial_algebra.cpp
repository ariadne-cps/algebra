/***************************************************************************
 *            tutorial_algebra.cpp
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

#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ariadne-algebra.hpp"

using namespace Ariadne;

namespace {

void section(const char* title) {
    std::cout << "\n== " << title << " ==\n";
}

template<class PR>
void show_spectral_analysis(PR precision) {
    using AX = FloatApproximation<PR>;
    using VX = FloatBounds<PR>;
    const AX azero(0u, precision), aone(1u, precision);
    const VX zero(0u, precision), one(1u, precision);
    const auto require = [](bool condition, const char* message) {
        if (!condition) {
            throw std::runtime_error(message);
        }
    };
    const auto show_roots = [](const char* label, const auto& roots) {
        std::cout << label << " =";
        for (const auto& root: roots) {
            std::cout << " " << root;
        }
        std::cout << "\n";
    };

    section("Spectrum without an eigenbasis");
    // A defective Jordan block has two eigenvalues equal to 2, but
    // only one independent eigenvector. Spectrum does not require a basis.
    Matrix<AX> jordan(2u, 2u, azero);
    jordan[0u][0u] = AX(2u, precision);
    jordan[1u][1u] = AX(2u, precision);
    jordan[0u][1u] = aone;
    Matrix<VX> bounded_jordan(2u, 2u, zero);
    bounded_jordan[0u][0u] = VX(2u, precision);
    bounded_jordan[1u][1u] = VX(2u, precision);
    bounded_jordan[0u][1u] = one;
    const auto approximate_roots = Spectrum<ApproximateTag, PR>(precision)(jordan);
    const auto certified_roots = Spectrum<ValidatedTag, PR>(precision)(bounded_jordan);
    require(approximate_roots.status == SpectralStatus::SUCCESS && approximate_roots.data,
            "approximate Jordan spectrum");
    require(certified_roots.status == SpectralStatus::SUCCESS && certified_roots.data,
            "validated Jordan spectrum");
    show_roots("approximate spectrum", approximate_roots.data->eigenvalues);
    show_roots("validated spectrum (with multiplicity)", certified_roots.data->eigenvalues);
    const auto no_basis = EigenDecomposition<ValidatedTag, PR>(precision)(bounded_jordan);
    require(no_basis.status == EigenDecompositionStatus::INCONCLUSIVE && !no_basis.data,
            "a defective Jordan block must not have a certified eigenbasis");
    std::cout << "validated full eigenbasis: inconclusive\n";

    section("Real Schur form and invariant subspaces");
    // Approximate A*Q=Q*T. Reorder entire blocks, not individual
    // columns of Q; a nonreal conjugate pair occupies one 2x2 block.
    Matrix<AX> triangular(2u, 2u, azero);
    triangular[0u][0u] = AX(2u, precision);
    triangular[0u][1u] = aone;
    triangular[1u][1u] = AX(3u, precision);
    const auto schur = SchurDecomposition<ApproximateTag, PR>(precision)(triangular);
    require(schur.status == SchurStatus::SUCCESS && schur.data, "real Schur form");
    const auto& factors = *schur.data;
    std::cout << "Q = " << factors.orthogonal << "\n";
    std::cout << "T = " << factors.quasi_triangular << "\n";
    std::cout << "Schur block sizes =";
    for (const SizeType width: factors.block_sizes) {
        std::cout << " " << width;
    }
    std::cout << "\n";
    const auto leading = factors.leading_invariant_subspace(1u, precision);
    const auto reordered = factors.reorder_blocks({1u, 0u}, precision);
    const auto selected = factors.selected_invariant_subspace({1u}, precision);
    const AX center(3u, precision), radius = aone / AX(2u, precision);
    const auto blocks = factors.blocks_in_real_disk(center, radius, precision);
    const auto disk_space = factors.invariant_subspace_in_real_disk(center, radius, precision);
    require(leading && reordered && selected && blocks && disk_space, "Schur block selection");
    std::cout << "leading basis = " << leading->basis << "\n";
    std::cout << "reordered T = " << reordered->quasi_triangular << "\n";
    std::cout << "selected basis = " << selected->basis << "\n";
    std::cout << "selected restriction = " << selected->restriction << "\n";
    std::cout << "blocks in disk =";
    for (const SizeType index: *blocks) {
        std::cout << " " << index;
    }
    std::cout << "\n";
    std::cout << "disk-selected basis = " << disk_space->basis << "\n";
    Matrix<AX> rotation(2u, 2u, azero);
    rotation[0u][1u] = -aone;
    rotation[1u][0u] = aone;
    const auto pair = SchurDecomposition<ApproximateTag, PR>(precision)(rotation);
    require(pair.status == SchurStatus::SUCCESS && pair.data &&
                pair.data->block_sizes == std::vector<SizeType>{2u},
            "conjugate Schur block");
    std::cout << "rotation has one Schur block of size 2\n";
    const auto validated_schur = SchurDecomposition<ValidatedTag, PR>(precision)(bounded_jordan);
    require(validated_schur.status == SchurStatus::INCONCLUSIVE && !validated_schur.data,
            "validated Schur is not implemented");
    std::cout << "validated Schur: inconclusive (use the certificate APIs below)\n";

    section("Certified invariant graphs");
    // For [2,1;0,3], e0 spans a coordinate space and (1,1) spans
    // a fixed noncoordinate graph over the first coordinate.
    Matrix<VX> point(2u, 2u, zero);
    point[0u][0u] = VX(2u, precision);
    point[0u][1u] = one;
    point[1u][1u] = VX(3u, precision);
    const Matrix<VX> graph_center(1u, 1u, one);
    const auto coordinate = certified_coordinate_invariant_subspace(point, {0u}, precision);
    const auto fixed = certified_invariant_graph(point, graph_center, precision);
    const auto candidate = approximate_invariant_graph_from_schur(triangular, {1u}, precision);
    require(coordinate && fixed && candidate, "fixed invariant spaces");
    std::cout << "coordinate basis = " << coordinate->basis << "\n";
    std::cout << "fixed graph basis = " << fixed->basis << "\n";
    std::cout << "fixed graph restriction = " << fixed->restriction << "\n";
    std::cout << "approximate Schur graph = " << *candidate << "\n";

    // A21 now varies in [-1/1024,1/1024]. A single fixed graph no
    // longer works, but a locally unique graph for EACH A can be
    // certified with F(g)=A21+g-g^2 and inverse midpoint derivative -1.
    Matrix<VX> family(point);
    family[1u][0u] = VX(-1, 1, precision) / VX(1024u, precision);
    require(!certified_invariant_graph(family, graph_center, precision),
            "uncertain coupling must reject the fixed graph");
    const Matrix<VX> box(1u, 1u, one + VX(-1, 1, precision) / VX(16u, precision));
    const Matrix<VX> preconditioner(1u, 1u, VX(-1, precision));
    const auto local = certified_invariant_graph_near(family, graph_center, box, preconditioner, precision);
    const auto seeded = certified_invariant_graph_from_schur(family, {1u}, box, preconditioner, precision);
    const auto automatic = certified_invariant_graph_from_schur(family, {1u}, precision);
    require(local && seeded && automatic, "interval family invariant graphs");
    std::cout << "fixed graph on interval family: inconclusive\n";
    std::cout << "local graph enclosure = " << local->graph_enclosure << "\n";
    std::cout << "Schur-seeded graph enclosure = " << seeded->graph_enclosure << "\n";
    std::cout << "automatic graph enclosure = " << automatic->graph_enclosure << "\n";
    std::cout << "automatic restriction = " << automatic->restriction_enclosure << "\n";

    section("Certified spectral partitions");
    // A defective cluster at 2 is separated from 5 by the disk
    // centered at 2 with radius 1. Its restriction need not be diagonal.
    Matrix<VX> clustered(3u, 3u, zero);
    clustered[0u][0u] = VX(2u, precision);
    clustered[1u][1u] = VX(2u, precision);
    clustered[2u][2u] = VX(5u, precision);
    clustered[0u][1u] = one;
    clustered[0u][2u] = one;
    clustered[1u][2u] = one;
    const VX two_value(2u, precision), five(5u, precision);
    const auto subspace = certified_spectral_subspace_from_schur(clustered, {0u, 1u}, two_value, one, precision);
    const auto decomposition = certified_spectral_decomposition_from_schur(clustered, {0u, 1u}, two_value, one, precision);
    require(subspace && decomposition, "two-block spectral partition");
    show_roots("inside eigenvalues", subspace->inside_eigenvalues);
    show_roots("outside eigenvalues", subspace->outside_eigenvalues);
    std::cout << "chart graph = " << subspace->graph.graph_enclosure << "\n";
    std::cout << "original-coordinate basis = " << subspace->basis_enclosure << "\n";
    std::cout << "restriction = " << subspace->graph.restriction_enclosure << "\n";
    std::cout << "quotient = " << subspace->quotient_enclosure << "\n";
    std::cout << "Sylvester enclosure = " << decomposition->sylvester_enclosure << "\n";
    std::cout << "combined basis = " << decomposition->basis_enclosure << "\n";
    std::cout << "inverse basis = " << decomposition->inverse_basis_enclosure << "\n";

    // The full partition into three conjugation-closed disks can be
    // certified without a full eigenbasis: the restrictions remain blocks.
    Matrix<VX> multi(4u, 4u, zero);
    multi[0u][0u] = two_value;
    multi[1u][1u] = two_value;
    multi[2u][2u] = five;
    multi[3u][3u] = VX(8u, precision);
    multi[0u][1u] = one;
    multi[0u][2u] = one;
    multi[1u][2u] = one;
    multi[2u][3u] = one;
    const std::vector<std::pair<VX, VX>> disks{
        {two_value, one},
        {five, one},
        {VX(8u, precision), one}
    };
    const auto partition = certified_spectral_clusters_from_schur(multi, disks, precision);
    require(partition && partition->restrictions.size() == 3u, "three-block spectral partition");
    for (SizeType i = 0u; i != partition->restrictions.size(); ++i) {
        std::cout << "cluster " << i << " restriction = " << partition->restrictions[i] << "\n";
        show_roots("cluster eigenvalues", partition->eigenvalues[i]);
    }
    std::cout << "cluster basis = " << partition->basis_enclosure << "\n";
    std::cout << "cluster inverse basis = " << partition->inverse_basis_enclosure << "\n";
    require(!certified_spectral_clusters_from_schur(multi, {
                                                               {two_value, one},
                                                               {     five, one}
    },
                                                    precision),
            "incomplete disk cover must not certify");
    std::cout << "incomplete disk cover: inconclusive\n";
}

template<class X>
void show_polynomial_bases(typename X::PrecisionType precision) {
    using CU = UnivariateChebyshevPolynomial<X>;
    using CM = MultivariateChebyshevPolynomial<X>;
    using BU = UnivariateBernsteinPolynomial<X>;
    using BM = MultivariateBernsteinPolynomial<X>;
    using PR = typename X::PrecisionType;
    const X zero(0u, precision), one(1u, precision), two(2u, precision);
    const X half(0.5_x, precision), quarter(0.25_x, precision);
    const Vector<X> point{half, quarter};
    const Vector<X> offsets{quarter, zero}, scales{half, one};
    const auto show = [](const char* label, const auto& value) {
        std::cout << label << ": " << value << "\n";
    };

    section("Chebyshev polynomials on [-1,1]");
    const auto c = CU::coordinate(precision);
    const auto t2 = CU::basis(2u, precision);
    const auto t3 = CU::basis(3u, precision);
    show("T2", t2);
    show("2*t^2-1", c * c * two - one);
    show("T3(1/4)", t3(quarter));
    const auto cp = t2 + c;
    show("univariate monomial conversion", CU::from_monomial(cp.to_monomial())(half));
    show("univariate derivative", derivative(cp)(half));
    show("univariate primitive", antiderivative(cp)(half));
    show("univariate affine pullback", cp.affine_restrict(quarter, half)(half));
    show("T2(T2(t)) at t=1/2", compose(t2, t2)(half));
    auto cs = CU::basis(3u, precision) * quarter + c;
    show("Chebyshev discarded magnitude", cs.sweep(CU::constant(quarter).sup_norm()));
    show("Chebyshev truncation bound", cs.truncate(0u));
    const auto cx = CM::coordinate(2u, 0u, precision);
    const auto cy = CM::coordinate(2u, 1u, precision);
    const auto ct = CM::basis(MultiIndex{1u, 1u}, precision) + cx;
    show("tensor value", ct(point));
    show("tensor monomial conversion", CM::from_monomial(ct.to_monomial())(point));
    show("tensor partial derivative", derivative(ct, 0u)(point));
    show("tensor partial primitive", antiderivative(ct, 0u)(point));
    show("tensor affine pullback", ct.affine_restrict(offsets, scales)(point));
    show("scalar outer, tensor inner", compose(t2, cx)(point));
    show("tensor outer, scalar inner", compose(ct, Vector<CU>{c, t2})(half));
    show("tensor outer, tensor inner", compose(ct, Vector<CM>{cy, cx})(point));
    if constexpr (Same<X, FloatBounds<PR>>) {
        show("Chebyshev certified range", ct.range());
    }

    section("Bernstein polynomials on [0,1]");
    const auto b = BU::coordinate(precision);
    const auto b2 = BU::basis(2u, 2u, precision);
    show("B(2,2)(1/4)", b2(quarter));
    show("univariate monomial conversion", BU::from_monomial(b2.to_monomial())(half));
    show("univariate derivative", derivative(b2)(half));
    show("univariate primitive", antiderivative(b)(half));
    show("univariate affine pullback", b2.affine_restrict(quarter, half)(half));
    show("univariate composition", compose(b2, b2)(half));
    const auto elevated = b.elevate_degree(2u);
    const auto reduced = elevated.reduce_degree(1u);
    show("elevated middle coefficient", elevated[1u]);
    show("univariate reduction residual", reduced.second);
    const auto children = b2.subdivide(half);
    show("left child at 1/2", children.first(half));
    show("right child at 1/2", children.second(half));

    const auto bx = BM::coordinate(2u, 0u, precision);
    const auto by = BM::coordinate(2u, 1u, precision);
    const auto bt = bx * by + bx;
    show("tensor value", bt(point));
    show("tensor monomial conversion", BM::from_monomial(bt.to_monomial())(point));
    show("tensor partial derivative", derivative(bt, 0u)(point));
    show("tensor partial primitive", antiderivative(bt, 0u)(point));
    show("tensor affine pullback", bt.affine_restrict(offsets, scales)(point));
    show("scalar outer, tensor inner", compose(b2, bx)(point));
    show("tensor outer, scalar inner (t+t^3)", compose(bt, Vector<BU>{b, b2})(half));
    show("tensor outer, tensor inner", compose(bt, Vector<BM>{by, bx})(point));
    const auto te = bt.elevate_degree(0u, 2u).elevate_degree(MultiIndex{2u, 2u});
    const auto tr = te.reduce_degree(MultiIndex{1u, 1u});
    show("tensor elevated degrees", te.degrees());
    show("tensor reduced degrees", tr.first.degrees());
    show("tensor reduction residual", tr.second);
    show("single-axis reduction residual", te.reduce_degree(0u, 1u).second);
    const auto split = bt.subdivide(0u, half);
    show("tensor left child", split.first(point));
    show("tensor right child", split.second(point));
    BM controls(MultiIndex{2u, 0u}, precision);
    controls.set_coefficient(MultiIndex{0u, 0u}, -quarter);
    controls.set_coefficient(MultiIndex{1u, 0u}, quarter);
    controls.set_coefficient(MultiIndex{2u, 0u}, one);
    show("Bernstein discarded magnitude", controls.sweep(BU::constant(0u, quarter).sup_norm()));
    show("remaining coefficient norm", controls.sup_norm());
    if constexpr (Same<X, FloatBounds<PR>>) {
        show("Bernstein certified range", bt.range());
    }
}

} // namespace

int main() {
    DoublePrecision dp;

    section("Linear algebra");

    Vector<FloatDP> v({1.0_x, 2.0_x}, dp);
    Matrix<FloatDP> A({
                          {1.0_x, 2.0_x},
                          {3.0_x, 4.0_x}
    },
                      dp);

    std::cout << "v = " << v << "\n";
    std::cout << "A = " << A << "\n";
    std::cout << "transpose(A) = " << transpose(A) << "\n";

    // Exact floating-point operands can produce validated results: the
    // matrix-vector product encloses the rounding error in FloatDPBounds.
    Vector<FloatDPBounds> Av = A * v;
    std::cout << "A*v = " << Av << "\n";

    section("Eigenvalues and eigenvectors");

    // Real diagonalization: A*V=V*D, with columns of V corresponding
    // to the eigenvalues in ascending order. The validated variant
    // encloses the eigenpairs for every matrix in its input family.
    const auto show_eigenpairs = [](auto precision) {
        using PR = decltype(precision);
        using AX = FloatApproximation<PR>;
        using VX = FloatBounds<PR>;
        Matrix<AX> real_matrix(2u, 2u, AX(0u, precision));
        real_matrix[0u][0u] = AX(2u, precision);
        real_matrix[0u][1u] = AX(1u, precision);
        real_matrix[1u][0u] = AX(1u, precision);
        real_matrix[1u][1u] = AX(2u, precision);

        const auto approximate = EigenDecomposition<ApproximateTag, PR>(precision)(real_matrix);
        if (const auto* factors = approximate.real_data()) {
            std::cout << "approximate eigenvalues = " << factors->eigenvalues << "\n";
            std::cout << "approximate eigenvectors (columns) = " << factors->eigenvectors << "\n";
            std::cout << "diagonal matrix = " << factors->diagonal_matrix() << "\n";
        } else {
            std::cout << "approximate real eigendecomposition inconclusive\n";
        }

        Matrix<VX> validated_matrix(2u, 2u, VX(0u, precision));
        validated_matrix[0u][0u] = VX(2u, precision);
        validated_matrix[0u][1u] = VX(1u, precision);
        validated_matrix[1u][0u] = VX(1u, precision);
        validated_matrix[1u][1u] = VX(2u, precision);
        const auto validated = EigenDecomposition<ValidatedTag, PR>(precision)(validated_matrix);
        if (const auto* certificate = validated.real_data()) {
            std::cout << "validated eigenvalues = " << certificate->eigenvalues << "\n";
            std::cout << "validated eigenvectors = " << certificate->eigenvectors << "\n";
        } else {
            std::cout << "validated real eigendecomposition inconclusive\n";
        }

        // A real rotation has the nonreal conjugate eigenvalues +/- i.
        // Both paradigms use the same complex result representation.
        Matrix<AX> rotation(2u, 2u, AX(0u, precision));
        rotation[0u][1u] = AX(-1, precision);
        rotation[1u][0u] = AX(1u, precision);
        const auto complex = EigenDecomposition<ApproximateTag, PR>(precision)(rotation);
        if (const auto* factors = complex.complex_data()) {
            for (SizeType i = 0u; i != factors->eigenvalues.size(); ++i) {
                std::cout << "complex eigenvalue " << i << " = " << factors->eigenvalues[i] << "\n";
                std::cout << "complex eigenvector " << i << " = (" << factors->eigenvectors[0u][i] << ", " << factors->eigenvectors[1u][i] << ")\n";
            }
        } else {
            std::cout << "complex eigendecomposition inconclusive\n";
        }
        Matrix<VX> bounded_rotation(2u, 2u, VX(0u, precision));
        bounded_rotation[0u][1u] = VX(-1, precision);
        bounded_rotation[1u][0u] = VX(1u, precision);
        const auto certified_complex = EigenDecomposition<ValidatedTag, PR>(precision)(bounded_rotation);
        if (const auto* factors = certified_complex.complex_data()) {
            for (SizeType i = 0u; i != factors->eigenvalues.size(); ++i) {
                std::cout << "validated complex eigenvalue " << i << " = " << factors->eigenvalues[i] << "\n";
                std::cout << "validated complex eigenvector " << i << " = (" << factors->eigenvectors[0u][i] << ", " << factors->eigenvectors[1u][i] << ")\n";
            }
        } else {
            std::cout << "validated complex eigendecomposition inconclusive\n";
        }
    };
    show_eigenpairs(dp);
    show_eigenpairs(MultiplePrecision(80u));

    section("Spectral analysis in double precision");
    show_spectral_analysis(dp);
    section("Spectral analysis in multiple precision (80 bits)");
    show_spectral_analysis(MultiplePrecision(80u));

    section("Multi-indices and sparse expansions");

    // A MultiIndex stores the exponents of a multivariate monomial.
    // alpha=(2,1) represents x_0^2*x_1 and has total degree 3.
    MultiIndex alpha({2u, 1u});
    MultiIndex e0 = MultiIndex::unit(2u, 0u);

    std::cout << "alpha = " << alpha << "\n";
    std::cout << "degree(alpha) = " << alpha.degree() << "\n";
    std::cout << "unit multi-index e0 = " << e0 << "\n";

    // Expansion<MultiIndex,X> is a sparse collection of monomial
    // coefficients. Here:
    //
    //   p(x0,x1) = 1 + 2*x0 - x1 + 0.5*x0*x1.
    Expansion<MultiIndex, FloatDPApproximation> p(
        {
            {{0u, 0u},  1.0_x},
            {{1u, 0u},  2.0_x},
            {{0u, 1u}, -1.0_x},
            {{1u, 1u},  0.5_x}
    },
        dp);

    p.graded_sort();
    std::cout << "p = " << p << "\n";
    std::cout << "number of terms = " << p.number_of_terms() << "\n";
    std::cout << "coefficient of x0 = " << p[MultiIndex({1u, 0u})] << "\n";

    section("Power-basis polynomials");

    // Polynomial stores coefficients in the usual monomial basis.
    // Unlike Differential, it has no expansion centre: it is a global
    // algebraic polynomial representation.
    using ApproximationPolynomial = MultivariatePolynomial<FloatDPApproximation>;
    auto polynomial_variables = ApproximationPolynomial::variables(2u, dp);
    auto px = polynomial_variables[0];
    auto py = polynomial_variables[1];

    FloatDPApproximation one_a(1, dp);
    FloatDPApproximation two_a(2, dp);
    FloatDPApproximation half_a(0.5_x, dp);

    auto polynomial = ApproximationPolynomial::constant(2u, one_a);
    polynomial += two_a * px;
    polynomial -= py;
    polynomial += half_a * px * py;

    Vector<FloatDPApproximation> polynomial_point({0.25_x, -0.5_x}, dp);

    std::cout << "p = 1 + 2*x0 - x1 + 0.5*x0*x1 = " << polynomial << "\n";
    std::cout << "p" << polynomial_point << " = "
              << evaluate(polynomial, polynomial_point) << "\n";
    std::cout << "d/dx0 p = " << derivative(polynomial, 0u) << "\n";

    // The same polynomial examples run in both languages and both paradigms.
    show_polynomial_bases<FloatDPApproximation>(dp);
    show_polynomial_bases<FloatDPBounds>(dp);
    show_polynomial_bases<FloatMPApproximation>(MultiplePrecision(128u));
    show_polynomial_bases<FloatMPBounds>(MultiplePrecision(128u));

    section("Power series");

    // Series computes Taylor coefficients lazily.  For exp around zero
    // the coefficients are 1, 1, 1/2, 1/6, ...
    FloatDPApproximation zero(0, dp);
    Series<FloatDPApproximation> exp_series(Exp(), zero);

    std::cout << "exp series around 0 = " << exp_series << "\n";
    std::cout << "coefficients through degree 5 = "
              << exp_series.coefficients(5u) << "\n";
    const FloatDPBounds activation_centre(0, dp);
    const Series<FloatDPBounds> logistic_series(Sigmoid(), activation_centre);
    const Series<FloatDPBounds> softplus_series(Softplus(), activation_centre);
    std::cout << "sigmoid coefficients through degree 5 = " << logistic_series.coefficients(5u) << "\n";
    std::cout << "softplus coefficients through degree 5 = " << softplus_series.coefficients(5u) << "\n";

    section("Multivariate differential algebra");

    // Differential<X> represents a truncated multivariate jet.  The
    // variables below are centred at (1, 1/2) and retain terms through
    // total degree three.
    Vector<FloatDPBounds> centre({1.0_x, 0.5_x}, dp);
    auto vars = Differential<FloatDPBounds>::variables(3u, centre);
    auto x = vars[0];
    auto y = vars[1];

    auto f = sqr(x) + x * y + sin(y);

    std::cout << "f = x^2 + x*y + sin(y) at " << centre << "\n";
    std::cout << "jet(f) = " << f << "\n";
    std::cout << "value(f) = " << f.value() << "\n";
    std::cout << "gradient(f) = " << f.gradient() << "\n";
    std::cout << "d/dx f = " << derivative(f, 0u) << "\n";
    std::cout << "d/dy f = " << derivative(f, 1u) << "\n";

    section("Univariate differential algebra");

    // The univariate form is lighter when there is only one argument.
    // It stores Taylor coefficients through the requested degree while
    // exposing value, first derivative and second derivative directly.
    FloatDPBounds one(1, dp);
    auto t = UnivariateDifferential<FloatDPBounds>::variable(4u, one);
    auto g = exp(t);

    std::cout << "g = exp(t) at t=1: " << g << "\n";
    std::cout << "value(g) = " << g.value() << "\n";
    std::cout << "g'(1) = " << g.gradient() << "\n";
    std::cout << "g''(1) = " << g.hessian() << "\n";
    std::cout << "differential of g' = " << derivative(g) << "\n";
    std::cout << "sigmoid(t) jet = " << sigmoid(t) << "\n";
    std::cout << "softplus(t) jet = " << softplus(t) << "\n";

    section("Local branches and integer powers");

    using X = FloatDPBounds;
    const X half(0.5_x, dp), origin(0, dp);
    const Series<X> inverse_squares(Pow{}, half, -2);
    const FiniteSeries<X, 3u> cubic(Pow{}, origin, 3);
    std::cout << "Taylor coefficients of x^(-2) at 1/2 = " << inverse_squares.coefficients(3u) << "\n";
    std::cout << "Finite cubic coefficients at zero = ["
              << cubic[0u] << ", " << cubic[1u] << ", "
              << cubic[2u] << ", " << cubic[3u] << "]\n";
    std::cout << "asin(y) jet = " << asin(y) << "\n";
    std::cout << "atan(t) jet = " << atan(t) << "\n";
    // A strict comparison selects an entire local jet, not just its value.
    std::cout << "min(x,y) jet = " << min(x, y) << "\n";
    std::cout << "abs(-x) jet = " << abs(-x) << "\n";
    try {
        static_cast<void>(abs(Differential<X>::variable(1u, 2u, origin, 0u)));
    } catch (const std::runtime_error&) {
        std::cout << "abs at zero: no strict smooth branch\n";
    }

    section("Fixed-order differential algebra");

    // Use fixed storage when only first or second derivatives are needed.
    const auto first_variables = FirstDifferential<X>::variables(centre);
    const auto second_variables = SecondDifferential<X>::variables(centre);
    const auto first = sqr(first_variables[0u]) + first_variables[0u] * first_variables[1u];
    const auto second = sqr(second_variables[0u]) + second_variables[0u] * second_variables[1u];
    std::cout << "first-order gradient = " << first.gradient() << "\n";
    std::cout << "second-order Hessian = " << second.hessian() << "\n";
    std::cout << "independent variable Jacobian = " << second_variables.jacobian() << "\n";
    const auto u1 = UnivariateFirstDifferential<X>::variable(half);
    const auto u2 = UnivariateSecondDifferential<X>::variable(half);
    std::cout << "sigmoid derivative = " << sigmoid(u1).gradient() << "\n";
    std::cout << "softplus second derivative = " << softplus(u2).hessian() << "\n";

    section("Graded time jets");

    // In C++ compute appends one coefficient at a time; the input may
    // be a complete jet or a prefix of sufficient length.
    using G = Graded<X>;
    const G time = G::variable(origin, 3u);
    G exponential(time.characteristics());
    G cube(time.characteristics());
    while (exponential.size() < time.size()) {
        compute(exponential, Exp{}, time);
        compute(cube, Pow{}, time, 3);
    }
    std::cout << "exp(t) coefficients = " << exponential << "\n";
    std::cout << "t^3 coefficients = " << cube << "\n";
    G integral(origin);
    while (integral.size() <= exponential.size()) {
        antidifferentiate(integral, exponential);
    }
    std::cout << "integral with zero integration constant = " << integral << "\n";

    section("Time jets carrying parameter derivatives");

    // The inner degree is the parameter derivative order, independently
    // of the outer time degree. The coefficient of t^1 in exp(s+t)
    // is itself a differential of exp(s).
    using D = Differential<X>;
    using DG = Graded<D>;
    const DG parameter_time = DG::variable(D::variable(1u, 2u, origin, 0u), 3u);
    DG response(parameter_time.characteristics());
    while (response.size() < parameter_time.size()) {
        compute(response, Exp{}, parameter_time);
    }
    std::cout << "coefficient of t^1 = " << response[1u] << "\n";
    std::cout << "parameter gradient of that coefficient = " << response[1u].gradient() << "\n";

    return 0;
}
