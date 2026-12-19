#!/usr/bin/python3

import builtins

import pytest

from pyariadne_algebra import *


def test_multi_index():
    alpha = MultiIndex((2, 1))
    assert len(alpha) == 2
    assert alpha[0] == 2
    assert alpha[1] == 1
    assert alpha.degree() == 3

    e0 = MultiIndex.unit(2, 0)
    assert e0.degree() == 1
    assert e0[0] == 1
    assert e0[1] == 0


def test_expansion():
    dp = DoublePrecision()
    p = FloatDPApproximationExpansion({
        (0, 0): 1,
        (1, 0): 2,
        (0, 1): -1,
        (1, 1): 0.5,
    }, dp)

    p.graded_sort()
    assert p.argument_size() == 2
    assert p.number_of_terms() == 4
    assert isinstance(p[MultiIndex((1, 0))], FloatDPApproximation)


def test_series():
    dp = DoublePrecision()
    s = FloatDPApproximationSeries.exp(FloatDPApproximation(0, dp))
    coefficients = s.coefficients(5)

    assert len(coefficients) == 6
    assert all(isinstance(c, FloatDPApproximation) for c in coefficients)


def test_sweepers():
    dp = DoublePrecision()

    threshold = ThresholdSweeperDP(dp, 1e-8)
    graded = GradedSweeperDP(dp, 4)

    threshold_base = SweeperDP(threshold)
    graded_base = SweeperDP(graded)

    assert isinstance(threshold_base, SweeperDP)
    assert isinstance(graded_base, SweeperDP)


def test_activation_series():
    for number, series, raw, precision in (
        (FloatDPApproximation, FloatDPApproximationSeries, FloatDP, DoublePrecision()),
        (FloatMPApproximation, FloatMPApproximationSeries, FloatMP, MultiplePrecision(128)),
        (FloatDPBounds, FloatDPBoundsSeries, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsSeries, FloatMP, MultiplePrecision(128)),
    ):
        logistic = series.sigmoid(number(0, precision))
        smooth_relu = series.softplus(number(0, precision))
        assert len(logistic.coefficients(12)) == 13
        assert len(smooth_relu.coefficients(12)) == 13
        for actual, expected in ((logistic[0], 0.5), (logistic[1], 0.25),
                                 (logistic[2], 0.0), (smooth_relu[1], 0.5),
                                 (smooth_relu[2], 0.125), (smooth_relu[3], 0.0)):
            assert type(actual) is number
            point = raw(exact(expected), precision)
            if number in (FloatDPBounds, FloatMPBounds):
                assert actual.lower().raw() == point == actual.upper().raw()
            else:
                assert actual.raw() == point

    dp = DoublePrecision()
    variable = FloatDPBoundsUnivariateDifferential.variable(4, FloatDPBounds(0, dp))
    assert sigmoid(variable).gradient().lower().raw() == FloatDP(exact(0.25), dp)
    assert softplus(variable).hessian().upper().raw() == FloatDP(exact(0.25), dp)

def test_inverse_circular_series():
    for number, series, raw, precision in (
        (FloatDPApproximation, FloatDPApproximationSeries, FloatDP, DoublePrecision()),
        (FloatMPApproximation, FloatMPApproximationSeries, FloatMP, MultiplePrecision(128)),
        (FloatDPBounds, FloatDPBoundsSeries, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsSeries, FloatMP, MultiplePrecision(128)),
    ):
        a = series.asin(number(0, precision))
        b = series.acos(number(0, precision))
        assert len(a.coefficients(7)) == len(b.coefficients(7)) == 8
        for actual, expected in ((a[0], 0), (a[1], 1), (a[2], 0),
                                 (b[1], -1), (b[2], 0)):
            assert type(actual) is number
            point = raw(expected, precision)
            if number in (FloatDPBounds, FloatMPBounds):
                assert actual.lower().raw() == point == actual.upper().raw()
            else:
                assert actual.raw() == point
        if number in (FloatDPBounds, FloatMPBounds):
            for actual, expected in ((a[3], number(1, precision) / 6),
                                     (b[3], number(-1, precision) / 6),
                                     (a[5], number(3, precision) / 40)):
                assert actual.lower().raw() <= expected.lower().raw()
                assert actual.upper().raw() >= expected.upper().raw()
        else:
            assert builtins.abs(a[3].raw().get_d() - 1 / 6) < 1e-14
            assert builtins.abs(b[3].raw().get_d() + 1 / 6) < 1e-14


def test_basic_and_integer_power_series():
    for number, series, raw, precision in (
        (FloatDPApproximation, FloatDPApproximationSeries, FloatDP, DoublePrecision()),
        (FloatMPApproximation, FloatMPApproximationSeries, FloatMP, MultiplePrecision(128)),
        (FloatDPBounds, FloatDPBoundsSeries, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsSeries, FloatMP, MultiplePrecision(128)),
    ):
        def check(actual, expected):
            assert type(actual) is number
            point = raw(exact(expected), precision)
            if number in (FloatDPBounds, FloatMPBounds):
                assert actual.lower().raw() == point == actual.upper().raw()
            else:
                assert actual.raw() == point

        zero = number(0, precision)
        positive = number(2, precision)
        negative = number(-2, precision)
        for expansion, expected in (
            (series.nul(positive), [0, 0, 0, 0]),
            (series.pos(positive), [2, 1, 0, 0]),
            (series.neg(positive), [-2, -1, 0, 0]),
            (series.hlf(positive), [1, 0.5, 0, 0]),
            (series.sqr(negative), [4, -4, 1, 0]),
            (series.abs(negative), [2, -1, 0, 0]),
            (series.abs(positive), [2, 1, 0, 0]),
            (series.pow(negative, 3), [-8, 12, -6, 1]),
            (series.pow(positive, -2), [0.25, -0.25, 0.1875, -0.125]),
            (series.rec(positive), [0.5, -0.25, 0.125, -0.0625]),
            (series.reciprocal(positive), [0.5, -0.25, 0.125, -0.0625]),
        ):
            coefficients = expansion.coefficients(3)
            assert len(coefficients) == len(expected)
            for k, point in enumerate(expected):
                check(coefficients[k], point)
                check(expansion[k], point)
            # Requesting a shorter prefix after a longer one is still exact in length.
            assert len(expansion.coefficients(1)) == 2

        for exponent in (0, 1, 2, 5, 9):
            expansion = series.pow(zero, exponent)
            for k, coefficient in enumerate(expansion.coefficients(7)):
                check(coefficient, 1 if k == exponent else 0)

        with pytest.raises(RuntimeError):
            series.abs(zero).coefficients(3)

        if number in (FloatDPBounds, FloatMPBounds):
            for interval in ({-1: 1}, {-1: 0}, {0: 1}):
                with pytest.raises(RuntimeError):
                    series.abs(number(interval, precision))[0]
