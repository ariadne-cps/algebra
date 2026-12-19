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


def test_strict_differential_branches():
    for number, multi, uni, generic, raw, precision in (
        (FloatDPBounds, FloatDPBoundsDifferential, FloatDPBoundsUnivariateDifferential,
         ValidatedNumber, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsDifferential, FloatMPBoundsUnivariateDifferential,
         ValidatedNumber, FloatMP, MultiplePrecision(128)),
        (FloatDPApproximation, FloatDPApproximationDifferential, FloatDPApproximationUnivariateDifferential,
         ApproximateNumber, FloatDP, DoublePrecision()),
        (FloatMPApproximation, FloatMPApproximationDifferential, FloatMPApproximationUnivariateDifferential,
         ApproximateNumber, FloatMP, MultiplePrecision(128)),
    ):
        def check(actual, expected):
            assert type(actual) is number
            point = raw(exact(expected), precision)
            if number in (FloatDPBounds, FloatMPBounds):
                assert actual.lower().raw() == point == actual.upper().raw()
            else:
                assert actual.raw() == point

        for differential in (multi, uni):
            def variable(value):
                if differential is multi:
                    return differential.variable(1, 3, value, 0)
                return differential.variable(3, value)

            def check_jet(jet, value, slope, curvature):
                assert type(jet) is differential
                assert jet.degree() == 3
                check(jet.value(), value)
                if differential is multi:
                    check(jet.gradient()[0], slope)
                    check(derivative(derivative(jet, 0), 0).value(), curvature)
                else:
                    check(jet.gradient(), slope)
                    check(jet.hessian(), curvature)

            t = variable(number(0, precision))
            low = t + sqr(t) + number(-2, precision)
            high = number(3, precision) - t - sqr(t)
            check_jet(algebra.min(low, high), -2, 1, 2)
            check_jet(algebra.min(high, low), -2, 1, 2)
            check_jet(algebra.max(low, high), 3, -1, -2)
            check_jet(algebra.max(high, low), 3, -1, -2)
            check_jet(algebra.abs(low), 2, -1, -2)
            check_jet(builtins.abs(high), 3, -1, -2)

            for scalar in (number(0, precision), generic(0)):
                check_jet(algebra.min(low, scalar), -2, 1, 2)
                check_jet(algebra.min(scalar, low), -2, 1, 2)
                check_jet(algebra.min(high, scalar), 0, 0, 0)
                check_jet(algebra.min(scalar, high), 0, 0, 0)
                check_jet(algebra.max(low, scalar), 0, 0, 0)
                check_jet(algebra.max(scalar, low), 0, 0, 0)
                check_jet(algebra.max(high, scalar), 3, -1, -2)
                check_jet(algebra.max(scalar, high), 3, -1, -2)
                with pytest.raises(RuntimeError):
                    algebra.min(t, scalar)
                with pytest.raises(RuntimeError):
                    algebra.max(scalar, t)

            with pytest.raises(RuntimeError):
                algebra.abs(t)
            with pytest.raises(RuntimeError):
                algebra.max(low, low)

            if number in (FloatDPBounds, FloatMPBounds):
                uncertain = variable(number({-1: 1}, precision))
                with pytest.raises(RuntimeError):
                    algebra.abs(uncertain)
                with pytest.raises(RuntimeError):
                    algebra.min(uncertain, generic(0))
                with pytest.raises(RuntimeError):
                    algebra.max(generic(0), uncertain)
