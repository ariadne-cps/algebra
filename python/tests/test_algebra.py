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


def test_graded_jets():
    import pyariadne_algebra as algebra

    for number, graded, generic, raw, precision in (
        (FloatDPApproximation, FloatDPApproximationGraded, ApproximateNumber, FloatDP, DoublePrecision()),
        (FloatMPApproximation, FloatMPApproximationGraded, ApproximateNumber, FloatMP, MultiplePrecision(128)),
        (FloatDPBounds, FloatDPBoundsGraded, ValidatedNumber, FloatDP, DoublePrecision()),
        (FloatMPBounds, FloatMPBoundsGraded, ValidatedNumber, FloatMP, MultiplePrecision(128)),
    ):
        def jet(values):
            return graded([number(value, precision) for value in values])

        def check(actual, expected):
            assert type(actual) is graded
            assert len(actual) == actual.size() == len(expected)
            assert actual.degree() == len(expected) - 1
            for coefficient, value in zip(actual.coefficients(), expected):
                assert type(coefficient) is number
                point = raw(exact(value), precision)
                if number in (FloatDPBounds, FloatMPBounds):
                    assert coefficient.lower().raw() == point == coefficient.upper().raw()
                else:
                    assert coefficient.raw() == point

        a = jet([1, 2, 4, 8])
        b = jet([2, -1, 1, 0])
        zero = number(0, precision)
        one = number(1, precision)
        check(graded.constant(one, 0), [1])
        check(graded.constant(one, 3), [1, 0, 0, 0])
        check(graded.variable(zero, 3), [0, 1, 0, 0])
        check(graded(one), [1])
        check(+a, [1, 2, 4, 8])
        check(-a, [-1, -2, -4, -8])
        check(a+b, [3, 1, 5, 8])
        check(a-b, [-1, 3, 3, 8])
        check(a*b, [2, 3, 7, 14])
        check(a/b, [0.5, 1.25, 2.375, 4.5625])
        for c in (number(2, precision), generic(2)):
            check(a+c, [3, 2, 4, 8])
            check(c+a, [3, 2, 4, 8])
            check(a-c, [-1, 2, 4, 8])
            check(c-a, [1, -2, -4, -8])
            check(a*c, [2, 4, 8, 16])
            check(c*a, [2, 4, 8, 16])
            check(a/c, [0.5, 1, 2, 4])
            check(c/a, [2, -4, 0, 0])
            check(algebra.min(a, c), [1, 2, 4, 8])
            check(algebra.max(c, a), [2, 0, 0, 0])

        t = graded.variable(zero, 3)
        check(algebra.pow(t, 3), [0, 0, 0, 1])
        check(t**0, [1, 0, 0, 0])
        check(algebra.pow(a, -1), [1, -2, 0, 0])
        check(algebra.nul(a), [0, 0, 0, 0])
        check(algebra.hlf(a), [0.5, 1, 2, 4])
        check(algebra.sqr(t), [0, 0, 1, 0])
        check(algebra.rec(a), [1, -2, 0, 0])
        check(algebra.sqrt(jet([1, 2, 1, 0])), [1, 1, 0, 0])
        check(builtins.abs(-a), [1, 2, 4, 8])
        check(algebra.min(a, b), [1, 2, 4, 8])
        check(algebra.max(a, b), [2, -1, 1, 0])
        check(algebra.cos(graded.constant(zero, 3)), [1, 0, 0, 0])
        check(algebra.exp(graded.constant(zero, 3)), [1, 0, 0, 0])
        check(algebra.log(graded.constant(one, 3)), [0, 0, 0, 0])

        # Independent nonlinear coefficients where all expected values are exact.
        nonlinear = jet([0, 0, 1, 0])
        check(algebra.sin(nonlinear), [0, 0, 1, 0])
        check(algebra.tan(nonlinear), [0, 0, 1, 0])
        check(algebra.tanh(nonlinear), [0, 0, 1, 0])
        check(algebra.asin(nonlinear), [0, 0, 1, 0])
        check(algebra.atan(nonlinear), [0, 0, 1, 0])
        check(algebra.sigmoid(nonlinear), [0.5, 0, 0.25, 0])
        s, c = algebra.sincos(nonlinear)
        check(s, [0, 0, 1, 0])
        check(c, [1, 0, 0, 0])
        check(algebra.antiderivative(jet([2, 4, 6]), one), [1, 2, 2, 2])

        # Incremental APIs append one coefficient; input can be complete or streamed.
        r = graded(precision)
        partial = graded(precision)
        streamed = graded(precision)
        for k, coefficient in enumerate(nonlinear.coefficients()):
            partial.append(coefficient)
            r.append_sin(nonlinear)
            streamed.append_sin(partial)
            assert len(r) == len(streamed) == k+1
        check(r, [0, 0, 1, 0])
        check(streamed, [0, 0, 1, 0])
        product = graded(precision)
        for k in range(len(a)):
            product.append_mul(a, b)
            assert len(product) == k+1
        check(product, [2, 3, 7, 14])
        with pytest.raises(ValueError):
            product.append_mul(a, b)
        check(product, [2, 3, 7, 14])
        p = graded(precision)
        for k in range(len(t)):
            p.append_pow(t, 3)
            assert len(p) == k+1
        check(p, [0, 0, 0, 1])
        integral = graded(one)
        integrand = jet([2, 4, 6])
        for k in range(len(integrand)):
            integral.append_antiderivative(integrand)
        check(integral, [1, 2, 2, 2])

        # Access, mutation and invalid inputs.
        copy = graded(a)
        copy[-1] = zero
        check(copy, [1, 2, 4, 0])
        check(a, [1, 2, 4, 8])
        assert len(list(a)) == 4
        with pytest.raises(IndexError):
            a[len(a)]
        with pytest.raises(ValueError):
            graded([])
        with pytest.raises(ValueError):
            graded(precision).degree()
        with pytest.raises(ValueError):
            graded.variable(zero, 0)
        with pytest.raises(ValueError):
            a+graded(one)
        with pytest.raises(RuntimeError):
            algebra.abs(t)
        with pytest.raises(RuntimeError):
            algebra.min(a, a)
        failed = graded(precision)
        with pytest.raises(RuntimeError):
            failed.append_abs(t)
        assert len(failed) == 0
        if number in (FloatDPBounds, FloatMPBounds):
            uncertain = graded.variable(number({-1: 1}, precision), 3)
            with pytest.raises(RuntimeError):
                algebra.abs(uncertain)
            with pytest.raises(RuntimeError):
                algebra.max(uncertain, zero)
