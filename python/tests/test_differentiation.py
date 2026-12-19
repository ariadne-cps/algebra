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


@pytest.mark.parametrize("number, generic, precision", (
    (FloatDPBounds, ValidatedNumber, DoublePrecision()),
    (FloatMPBounds, ValidatedNumber, MultiplePrecision(128)),
    (FloatDPApproximation, ApproximateNumber, DoublePrecision()),
    (FloatMPApproximation, ApproximateNumber, MultiplePrecision(128)),
))
def test_fixed_differential_bindings(number, generic, precision):
    zero, one = number(0, precision), number(1, precision)
    for order, family in ((1, "FirstDifferential"), (2, "SecondDifferential")):
        multi = getattr(algebra, number.__name__ + family)
        uni = getattr(algebra, number.__name__ + "Univariate" + family)
        outer = uni.variable(one)
        for cls, x, constant in ((multi, multi.variable(2, one, 1), multi.constant(2, zero)),
                                 (uni, uni.variable(one), uni.constant(zero))):
            assert x.degree() == order
            assert isinstance(x.value(), number)
            assert isinstance(constant, cls)
            assert isinstance(x.gradient(), number) if cls is uni else x.gradient().size() == 2
            for result in (x+x, x*one, generic(2)*x, pow(x, 2), x**2,
                           sigmoid(x), asin(x/number(2, precision)),
                           builtins.abs(x), algebra.min(x, zero),
                           algebra.max(generic(0), x), compose(outer, x)):
                assert isinstance(result, cls)
                assert result.degree() == order
            if order == 2:
                assert isinstance(x.hessian(), number) if cls is uni else x.hessian().row_size() == 2
            with pytest.raises(RuntimeError):
                algebra.min(x, x)
        v = multi.variable(2, one, 1)
        assert isinstance(v[MultiIndex((0, 1))], number)
        with pytest.raises(IndexError):
            v[MultiIndex((0,))]
        with pytest.raises(IndexError):
            multi.variable(2, one, 2)


@pytest.mark.parametrize("number, precision", (
    (FloatDPBounds, DoublePrecision()),
    (FloatMPBounds, MultiplePrecision(128)),
    (FloatDPApproximation, DoublePrecision()),
    (FloatMPApproximation, MultiplePrecision(128)),
))
def test_fixed_differential_vectors(number, precision):
    for order, family in ((1, "FirstDifferential"), (2, "SecondDifferential")):
        scalar = getattr(algebra, number.__name__ + family)
        vector = getattr(algebra, number.__name__ + family + "Vector")
        x = scalar.variable(2, number(1, precision), 0)
        y = scalar.variable(2, number(2, precision), 1)
        v = vector([x, y])
        assert len(v) == v.result_size() == v.argument_size() == 2
        assert v.degree() == order
        assert isinstance(v[0], scalar)
        v[0] = y
        assert v.value().size() == 2
        assert v.jacobian().row_size() == 2
        assert isinstance(vector.variables(v.value()), vector)
        assert len(vector(0, 2, precision)) == 0
        with pytest.raises(IndexError):
            v[2]
