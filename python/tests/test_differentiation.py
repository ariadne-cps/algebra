#!/usr/bin/python3

import builtins

import pytest
import pyariadne_algebra as algebra
from pyariadne_algebra import *


def test_differential():
    dp = DoublePrecision()
    one = FloatDPBounds(1, dp)
    x = FloatDPBoundsDifferential.variable(1, 3, one, 0)
    y = sqr(x) + one

    assert y.degree() == 3
    assert definitely(y.value() == FloatDPBounds(2, dp))
    assert y.gradient().size() == 1

    dy = derivative(y, 0)
    assert dy.degree() == 2


def test_univariate_differential():
    dp = DoublePrecision()
    x = FloatDPBoundsUnivariateDifferential.variable(3, FloatDPBounds(1, dp))
    assert x.argument_size() == 1
    y = exp(x)
    assert y.degree() == 3
    expected = exp(FloatDPBounds(1, dp))
    assert definitely(y.value() > FloatDPBounds(2, dp))
    assert definitely(y.value() < FloatDPBounds(3, dp))
    assert possibly(y.value() == expected)

    dy = derivative(y)
    assert dy.degree() == 2


# Exercise the Python surface and representative mixed overloads.
@pytest.mark.parametrize("number, multi, uni, generic, precision", (
    (FloatDPBounds, FloatDPBoundsDifferential, FloatDPBoundsUnivariateDifferential,
     ValidatedNumber, DoublePrecision()),
    (FloatMPBounds, FloatMPBoundsDifferential, FloatMPBoundsUnivariateDifferential,
     ValidatedNumber, MultiplePrecision(128)),
    (FloatDPApproximation, FloatDPApproximationDifferential, FloatDPApproximationUnivariateDifferential,
     ApproximateNumber, DoublePrecision()),
    (FloatMPApproximation, FloatMPApproximationDifferential, FloatMPApproximationUnivariateDifferential,
     ApproximateNumber, MultiplePrecision(128)),
))
def test_differential_operations(number, multi, uni, generic, precision):
    zero, one = number(0, precision), number(1, precision)
    for x in (multi.variable(1, 2, one, 0), uni.variable(2, one)):
        cls = type(x)
        for result in (sigmoid(x), softplus(x), algebra.abs(x), builtins.abs(x),
                       algebra.min(x, zero), algebra.max(zero, x),
                       algebra.min(generic(0), x), algebra.max(x, generic(0))):
            assert isinstance(result, cls)
            assert result.degree() == x.degree()
        with pytest.raises(RuntimeError):
            algebra.min(x, x)
