#!/usr/bin/python3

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
