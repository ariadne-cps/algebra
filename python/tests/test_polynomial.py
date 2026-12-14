#!/usr/bin/python3

import pytest
from pyariadne_algebra import *


def test_multivariate_polynomial():
    dp = DoublePrecision()
    Polynomial = FloatDPApproximationMultivariatePolynomial

    assert MultivariatePolynomial[FloatDPApproximation] == Polynomial

    variables = Polynomial.variables(2, dp)
    x = variables[0]
    y = variables[1]

    one = FloatDPApproximation(1, dp)
    p = Polynomial.constant(2, one) + x*x + y

    assert p.argument_size() == 2
    assert p.degree() == 2
    assert p.number_of_terms() == 3

    point = FloatDPApproximationVector([exact(0.25), exact(-0.5)], dp)
    value = p(point)
    assert isinstance(value, FloatDPApproximation)

    dpdx = derivative(p, 0)
    assert dpdx.degree() == 1


def test_univariate_chebyshev_polynomial():
    dp = DoublePrecision()
    Chebyshev = FloatDPApproximationUnivariateChebyshevPolynomial

    x = Chebyshev.coordinate(dp)
    T2 = Chebyshev.basis(2, dp)
    T3 = Chebyshev.basis(3, dp)

    assert T2.degree() == 2
    assert T3.degree() == 3

    point = FloatDPApproximation(exact(0.25), dp)
    assert isinstance(x(point), FloatDPApproximation)
    assert isinstance(T3(point), FloatDPApproximation)


def test_multivariate_chebyshev_polynomial():
    dp = DoublePrecision()
    Chebyshev = FloatDPApproximationMultivariateChebyshevPolynomial

    x = Chebyshev.coordinate(2, 0, dp)
    y = Chebyshev.coordinate(2, 1, dp)

    assert x.argument_size() == 2
    assert y.argument_size() == 2

    point = FloatDPApproximationVector([exact(0.25), exact(-0.5)], dp)
    value = (x*y)(point)
    assert isinstance(value, FloatDPApproximation)


CHEBYSHEV_CONFIGURATIONS = (
    (DoublePrecision(), FloatDPApproximation, FloatDPApproximationVector, False),
    (MultiplePrecision(128), FloatMPApproximation, FloatMPApproximationVector, False),
    (DoublePrecision(), FloatDPBounds, FloatDPBoundsVector, True),
    (MultiplePrecision(128), FloatMPBounds, FloatMPBoundsVector, True),
)


def check_chebyshev_scalar(value, reference, validated):
    if validated:
        assert refines(value, reference) and refines(reference, value)
    else:
        assert value.get_d() == reference.get_d()


@pytest.mark.parametrize("precision,scalar,vector,validated", CHEBYSHEV_CONFIGURATIONS)
def test_chebyshev_native_operations(precision, scalar, vector, validated):
    U = UnivariateChebyshevPolynomial[scalar]
    V = MultivariateChebyshevPolynomial[scalar]
    one = scalar(1, precision)
    two_value = scalar(2, precision)
    zero_value = scalar(0, precision)
    half = scalar(exact(0.5), precision)
    quarter = scalar(exact(0.25), precision)

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    # p(t) = 1 + 2*T2(t) = 4*t^2 - 1.
    p = U.constant(one)
    p[2] = two_value
    assert p.degree() == 2 and p.number_of_terms() == 2
    check(p(zero_value), -one)
    check(p(half), zero_value)
    check(derivative(p)(half), scalar(4, precision))
    check(antiderivative(p)(zero_value), zero_value)
    check(p.affine_restrict(quarter, half)(half), zero_value)
    check(affine_restrict(p, quarter, half)(zero_value), scalar(exact(-0.75), precision))
    copied = U(p)
    copied.set_coefficient(2, one)
    check(p[2], two_value)
    check(copied[2], one)
    if validated:
        enclosure = scalar(exact(-1.0), exact(3.0), precision)
        check(p.range(), enclosure)
        check(range(p), enclosure)
    else:
        assert not hasattr(p, "range")
    discarded = copied.truncate(0)
    assert discarded.raw() == U.constant(one).sup_norm().raw()
    assert copied.degree() == 0 and copied.number_of_terms() == 1
    discarded = copied.sweep(U.constant(one).sup_norm())
    assert discarded.raw() == U.constant(one).sup_norm().raw()
    assert copied.number_of_terms() == 0

    # q(s,t) = 1 + 2*T1(s)*T2(t).
    mixed = MultiIndex((1, 2))
    constant = MultiIndex((0, 0))
    q = V.constant(2, one)
    q[mixed] = two_value
    point = vector([exact(0.5), exact(0.0)], precision)
    assert q.degree() == 3 and q.number_of_terms() == 2
    check(q(point), zero_value)
    check(derivative(q, 0)(point), -two_value)
    check(V.basis(mixed, precision)(point), -half)
    offset = vector([exact(0.25), exact(0.0)], precision)
    scale = vector([exact(0.5), exact(1.0)], precision)
    check(q.affine_restrict(offset, scale)(point), zero_value)
    restored = V.from_monomial(q.to_monomial())
    check(restored[mixed], two_value)
    check(restored[constant], one)
    check(restored(point), zero_value)
    expansion = q.expansion()
    expansion[mixed] = one
    check(q[mixed], two_value)
    independent = V(expansion)
    check(independent[mixed], one)
    if validated:
        check(q.range(), scalar(exact(-1.0), exact(3.0), precision))
    discarded = independent.truncate(2)
    assert discarded.raw() == U.constant(one).sup_norm().raw()
    assert independent.argument_size() == 2
    assert independent.number_of_terms() == 1
    check(independent[constant], one)


@pytest.mark.parametrize("precision,scalar", (
    (DoublePrecision(), FloatDPBounds),
    (MultiplePrecision(128), FloatMPBounds),
))
def test_chebyshev_validated_python_range(precision, scalar):
    U = UnivariateChebyshevPolynomial[scalar]
    one = scalar(1, precision)
    p = U.constant(one)
    p[1] = scalar(exact(-2.0), exact(2.0), precision)
    p[2] = scalar(exact(-0.25), exact(0.125), precision)
    expected = scalar(exact(-1.25), exact(3.25), precision)
    assert refines(p.range(), expected) and refines(expected, p.range())
    original = U(p)
    cutoff = U.constant(scalar(exact(0.25), precision)).sup_norm()
    discarded = p.sweep(cutoff)
    assert discarded.raw() == cutoff.raw()
    assert p.number_of_terms() == 2
    for point in (scalar(-1, precision), scalar(0, precision), one):
        error = scalar(exact(-0.25), exact(0.25), precision)
        assert refines(original(point), p(point) + error)
