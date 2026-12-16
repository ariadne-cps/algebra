#!/usr/bin/python3

import pytest
import pyariadne_algebra as ar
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

@pytest.mark.parametrize("precision,scalar,vector", (
    (DoublePrecision(), FloatDPApproximation, FloatDPApproximationVector),
    (DoublePrecision(), FloatDPBounds, FloatDPBoundsVector),
    (MultiplePrecision(128), FloatMPApproximation, FloatMPApproximationVector),
    (MultiplePrecision(128), FloatMPBounds, FloatMPBoundsVector),
))
def test_polynomial_basis_bindings_smoke(precision, scalar, vector):
    """Check registration, construction and invocation; C++ tests own numerical correctness."""
    half = scalar(exact(0.5), precision)
    point = vector([exact(0.5), exact(0.25)], precision)
    for name in ("ChebyshevPolynomial", "BernsteinPolynomial"):
        U = getattr(ar, "Univariate" + name)[scalar]
        M = getattr(ar, "Multivariate" + name)[scalar]
        assert U is getattr(ar, scalar.__name__ + "Univariate" + name)
        assert M is getattr(ar, scalar.__name__ + "Multivariate" + name)
        u = U.coordinate(precision)
        x = M.coordinate(2, 0, precision)
        y = M.coordinate(2, 1, precision)
        assert isinstance(u(half), scalar)
        assert isinstance((x*y)(point), scalar)
