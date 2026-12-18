#!/usr/bin/python3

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


def test_multivariate_activations():
    for number, differential, raw, precision in (
        (FloatDPBounds, FloatDPBoundsDifferential, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsDifferential, FloatMP, MultiplePrecision(128)),
    ):
        zero = number(0, precision)
        u = differential.variable(2, 3, zero, 0)
        v = differential.variable(2, 3, zero, 1)
        g = u + number(2, precision)*v + sqr(u)
        logistic = sigmoid(g)
        smooth_relu = softplus(g)
        assert type(logistic) is differential
        assert type(smooth_relu) is differential

        def check(actual, expected):
            point = raw(exact(expected), precision)
            assert actual.lower().raw() == point == actual.upper().raw()

        check(logistic.value(), 0.5)
        check(logistic.gradient()[0], 0.25)
        check(logistic.gradient()[1], 0.5)
        check(derivative(derivative(logistic, 0), 0).value(), 0.5)
        check(derivative(derivative(logistic, 0), 1).value(), 0.0)
        check(smooth_relu.gradient()[0], 0.5)
        check(smooth_relu.gradient()[1], 1.0)
        check(derivative(derivative(smooth_relu, 0), 0).value(), 1.25)
        check(derivative(derivative(smooth_relu, 0), 1).value(), 0.5)
        check(derivative(derivative(smooth_relu, 1), 1).value(), 1.0)
