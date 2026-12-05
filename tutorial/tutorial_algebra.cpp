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

#include "ariadne-algebra.hpp"

using namespace Ariadne;

namespace {

void section(const char* title) {
    std::cout << "\n== " << title << " ==\n";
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

    section("Chebyshev polynomials");

    // Chebyshev polynomials represent the same kind of algebraic object
    // in the T_k basis rather than the monomial power basis.
    using UnivariateChebyshev = UnivariateChebyshevPolynomial<FloatDPApproximation>;
    auto chebyshev_x = UnivariateChebyshev::coordinate(dp);
    auto T2 = UnivariateChebyshev::basis(2u, dp);
    auto T3 = UnivariateChebyshev::basis(3u, dp);
    FloatDPApproximation quarter(0.25_x, dp);

    std::cout << "T2 = " << T2 << "\n";
    std::cout << "2*x^2-1 = " << chebyshev_x * chebyshev_x * 2 - 1 << "\n";
    std::cout << "T3(0.25) = " << T3(quarter) << "\n";

    using MultivariateChebyshev = MultivariateChebyshevPolynomial<FloatDPApproximation>;
    auto chebyshev_x0 = MultivariateChebyshev::coordinate(2u, 0u, dp);
    auto chebyshev_x1 = MultivariateChebyshev::coordinate(2u, 1u, dp);

    std::cout << "(T1(x0)*T1(x1))" << polynomial_point << " = "
              << (chebyshev_x0 * chebyshev_x1)(polynomial_point) << "\n";

    section("Power series");

    // Series computes Taylor coefficients lazily.  For exp around zero
    // the coefficients are 1, 1, 1/2, 1/6, ...
    FloatDPApproximation zero(0, dp);
    Series<FloatDPApproximation> exp_series(Exp(), zero);

    std::cout << "exp series around 0 = " << exp_series << "\n";
    std::cout << "coefficients through degree 5 = "
              << exp_series.coefficients(5u) << "\n";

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

    return 0;
}
