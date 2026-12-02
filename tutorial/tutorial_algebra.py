#!/usr/bin/python3

from pyariadne_algebra import *


def section(title):
    print(f"\n== {title} ==")


def show(label, value):
    print(f"{label}: {value}")


def tutorial_algebra():
    dp = DoublePrecision()

    section("Linear algebra")

    v = FloatDPVector([1, 2], dp)
    A = FloatDPMatrix([[1, 2], [3, 4]], dp)

    show("v", v)
    show("A", A)
    show("transpose(A)", transpose(A))

    # As in C++, exact floating-point operands may produce a validated
    # result which encloses rounding error.
    show("A*v", A*v)

    section("Eigenvalues and eigenvectors")

    # The same two matrices and both arithmetic paradigms as in C++.
    # Columns of the returned eigenvector matrix match the eigenvalues.
    for precision, prefix in (
        (DoublePrecision(), "FloatDP"),
        (MultiplePrecision(80), "FloatMP"),
    ):
        approximate_matrix = globals()[prefix + "ApproximationMatrix"](
            [[2, 1], [1, 2]], precision
        )
        approximate_solver = globals()[prefix + "ApproximationEigenDecomposition"](
            precision
        )
        approximate = approximate_solver(approximate_matrix)
        if approximate.status == EigenDecompositionStatus.SUCCESS:
            factors = approximate.real_data()
            if factors is not None:
                show("approximate eigenvalues", factors.eigenvalues)
                show("approximate eigenvectors (columns)", factors.eigenvectors)
                show("diagonal matrix", factors.diagonal_matrix())

        validated_matrix = globals()[prefix + "BoundsMatrix"](
            [[2, 1], [1, 2]], precision
        )
        validated_solver = globals()[prefix + "BoundsEigenDecomposition"](precision)
        validated = validated_solver(validated_matrix)
        if validated.status == EigenDecompositionStatus.SUCCESS:
            certificate = validated.real_data()
            if certificate is not None:
                show("validated eigenvalues", certificate.eigenvalues)
                show("validated eigenvectors", certificate.eigenvectors)

        rotation = globals()[prefix + "ApproximationMatrix"](
            [[0, -1], [1, 0]], precision
        )
        complex_result = approximate_solver(rotation)
        if complex_result.status == EigenDecompositionStatus.SUCCESS:
            factors = complex_result.complex_data()
            if factors is not None:
                for index, value in enumerate(factors.eigenvalues):
                    show(f"complex eigenvalue {index}", value)
                    show(
                        f"complex eigenvector {index}",
                        (
                            factors.eigenvectors[0, index],
                            factors.eigenvectors[1, index],
                        ),
                    )

        certified_complex = validated_solver(
            globals()[prefix + "BoundsMatrix"]([[0, -1], [1, 0]], precision)
        )
        if certified_complex.status == EigenDecompositionStatus.SUCCESS:
            factors = certified_complex.complex_data()
            if factors is not None:
                for index, value in enumerate(factors.eigenvalues):
                    show(f"validated complex eigenvalue {index}", value)
                    show(f"validated complex eigenvector {index}",
                         (factors.eigenvectors[0, index], factors.eigenvectors[1, index]))

    section("Multi-indices and sparse expansions")

    # alpha=(2,1) represents x_0^2*x_1 and has total degree three.
    alpha = MultiIndex((2, 1))
    e0 = MultiIndex.unit(2, 0)

    show("alpha", alpha)
    show("degree(alpha)", alpha.degree())
    show("unit multi-index e0", e0)

    # p(x0,x1) = 1 + 2*x0 - x1 + 0.5*x0*x1.
    p = FloatDPApproximationExpansion({
        (0, 0): 1,
        (1, 0): 2,
        (0, 1): -1,
        (1, 1): 0.5,
    }, dp)

    p.graded_sort()
    show("p", p)
    show("number of terms", p.number_of_terms())
    show("coefficient of x0", p[MultiIndex((1, 0))])

    section("Power-basis polynomials")

    Polynomial = FloatDPApproximationMultivariatePolynomial
    polynomial_variables = Polynomial.variables(2, dp)
    px = polynomial_variables[0]
    py = polynomial_variables[1]

    one_a = FloatDPApproximation(1, dp)
    two_a = FloatDPApproximation(2, dp)
    half_a = FloatDPApproximation(exact(0.5), dp)

    polynomial = Polynomial.constant(2, one_a)
    polynomial = polynomial + two_a*px - py + half_a*px*py

    polynomial_point = FloatDPApproximationVector(
        [exact(0.25), exact(-0.5)], dp
    )

    show("p = 1 + 2*x0 - x1 + 0.5*x0*x1", polynomial)
    show(f"p{polynomial_point}", polynomial(polynomial_point))
    show("d/dx0 p", derivative(polynomial, 0))

    section("Chebyshev polynomials")

    UnivariateChebyshev = FloatDPApproximationUnivariateChebyshevPolynomial
    chebyshev_x = UnivariateChebyshev.coordinate(dp)
    T2 = UnivariateChebyshev.basis(2, dp)
    T3 = UnivariateChebyshev.basis(3, dp)
    quarter = FloatDPApproximation(exact(0.25), dp)

    show("T2", T2)
    show("2*x^2-1", chebyshev_x*chebyshev_x*two_a - one_a)
    show("T3(0.25)", T3(quarter))

    MultivariateChebyshev = FloatDPApproximationMultivariateChebyshevPolynomial
    chebyshev_x0 = MultivariateChebyshev.coordinate(2, 0, dp)
    chebyshev_x1 = MultivariateChebyshev.coordinate(2, 1, dp)

    show(
        f"(T1(x0)*T1(x1)){polynomial_point}",
        (chebyshev_x0*chebyshev_x1)(polynomial_point),
    )

    section("Power series")

    # Series computes Taylor coefficients lazily.
    zero = FloatDPApproximation(0, dp)
    exp_series = FloatDPApproximationSeries.exp(zero)

    show("exp series around 0", exp_series)
    show("coefficients through degree 5", exp_series.coefficients(5))

    section("Multivariate differential algebra")

    centre = FloatDPBoundsVector([exact(1), exact(0.5)], dp)
    variables = FloatDPBoundsDifferential.variables(3, centre)
    x = variables[0]
    y = variables[1]

    f = sqr(x) + x*y + sin(y)

    show(f"f = x^2 + x*y + sin(y) at {centre}", f)
    show("jet(f)", f)
    show("value(f)", f.value())
    show("gradient(f)", f.gradient())
    show("d/dx f", derivative(f, 0))
    show("d/dy f", derivative(f, 1))

    section("Univariate differential algebra")

    one = FloatDPBounds(1, dp)
    t = FloatDPBoundsUnivariateDifferential.variable(4, one)
    g = exp(t)

    show("g = exp(t) at t=1", g)
    show("value(g)", g.value())
    show("g'(1)", g.gradient())
    show("g''(1)", g.hessian())
    show("differential of g'", derivative(g))


if __name__ == "__main__":
    tutorial_algebra()
