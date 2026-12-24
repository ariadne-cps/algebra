#!/usr/bin/python3

import builtins

import pytest

import pyariadne_algebra as algebra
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


# Binding smoke tests: detailed numerical regression belongs in C++.
@pytest.mark.parametrize("number, series, precision", (
    (FloatDPApproximation, FloatDPApproximationSeries, DoublePrecision()),
    (FloatMPApproximation, FloatMPApproximationSeries, MultiplePrecision(128)),
    (FloatDPBounds, FloatDPBoundsSeries, DoublePrecision()),
    (FloatMPBounds, FloatMPBoundsSeries, MultiplePrecision(128)),
))
def test_series_factories(number, series, precision):
    centre = number(exact(0.5), precision)
    for name in ("nul", "pos", "neg", "hlf", "sqr", "rec", "reciprocal", "sqrt",
                 "exp", "log", "sin", "cos", "tan", "tanh", "sigmoid", "softplus",
                 "asin", "acos", "atan", "abs"):
        s = getattr(series, name)(centre)
        assert isinstance(s, series)
        assert len(s.coefficients(2)) == 3
        assert isinstance(s[1], number)
    assert isinstance(series.pow(centre, -2)[1], number)
    assert len(series.pow(number(0, precision), 3).coefficients(3)) == 4
    with pytest.raises(RuntimeError):
        series.abs(number(0, precision))[0]


@pytest.mark.parametrize("number, graded, generic, precision", (
    (FloatDPApproximation, FloatDPApproximationGraded, ApproximateNumber, DoublePrecision()),
    (FloatMPApproximation, FloatMPApproximationGraded, ApproximateNumber, MultiplePrecision(128)),
    (FloatDPBounds, FloatDPBoundsGraded, ValidatedNumber, DoublePrecision()),
    (FloatMPBounds, FloatMPBoundsGraded, ValidatedNumber, MultiplePrecision(128)),
))
def test_graded_jets(number, graded, generic, precision):
    zero, one = number(0, precision), number(1, precision)
    x = graded.variable(number(exact(0.5), precision), 2)
    y = graded.constant(one, 2)
    for result in (+x, -x, builtins.abs(x), x+y, x-y, x*y, x/y, x**2,
                   x+one, one+x, x/generic(2), generic(2)/x,
                   algebra.min(x, y), algebra.max(one, x)):
        assert isinstance(result, graded)
        assert len(result) == 3
    for name in ("nul", "pos", "neg", "hlf", "sqr", "rec", "sqrt", "exp", "log",
                 "sin", "cos", "tan", "tanh", "sigmoid", "softplus", "asin", "acos", "atan", "abs"):
        result = getattr(algebra, name)(x)
        assert isinstance(result, graded)
        assert len(result.coefficients()) == 3
    s, c = algebra.sincos(x)
    assert isinstance(s, graded) and isinstance(c, graded)
    assert len(algebra.antiderivative(x, zero)) == 4

    # Representative value and incremental dispatch, rather than a second
    # numerical regression suite for the C++ coefficient recurrences.
    t = graded.variable(zero, 2)
    expected = algebra.pow(t, 2)
    r = graded(precision)
    for k in builtins.range(len(t)):
        r.append_pow(t, 2)
        assert len(r) == k+1
    assert isinstance(r[2], number)
    if number in (FloatDPBounds, FloatMPBounds):
        assert definitely(r[2] == one)
        assert definitely(expected[2] == one)
    else:
        assert r[2].raw() == one.raw() == expected[2].raw()
    copy = graded(x.coefficients())
    copy[-1] = one
    assert isinstance(copy[-1], number)
    with pytest.raises(IndexError):
        copy[len(copy)]
    with pytest.raises(ValueError):
        r.append_pow(t, 2)
    with pytest.raises(RuntimeError):
        algebra.abs(t)


@pytest.mark.parametrize("number, generic, precision", (
    (FloatDPApproximation, ApproximateNumber, DoublePrecision()),
    (FloatMPApproximation, ApproximateNumber, MultiplePrecision(128)),
    (FloatDPBounds, ValidatedNumber, DoublePrecision()),
    (FloatMPBounds, ValidatedNumber, MultiplePrecision(128)),
))
def test_nested_graded_bindings(number, generic, precision):
    differential = getattr(algebra, number.__name__ + "Differential")
    graded = getattr(algebra, number.__name__ + "DifferentialGraded")
    centre = differential.variable(1, 2, number(exact(0.5), precision), 0)
    x = graded.variable(centre, 2)
    assert x.argument_size() == 1
    assert x.coefficient_degree() == x.degree() == 2
    assert isinstance(x[0], differential)
    for result in (algebra.sin(x), x**2, x+x, generic(2)*x, centre+x,
                   algebra.min(x, generic(1)), builtins.abs(x)):
        assert isinstance(result, graded)
        assert len(result) == 3
    r = graded(1, 2, precision)
    r.append_sin(x)
    assert isinstance(r[0], differential)
    assert len(graded(x.coefficients())) == 3
    with pytest.raises(ValueError):
        r.append(differential.variable(2, 2, number(0, precision), 0))

@pytest.mark.parametrize("raw, bounds, base, threshold_type, graded_type, precision", (
    (FloatDP, FloatDPBounds, SweeperDP, ThresholdSweeperDP, GradedSweeperDP, DoublePrecision()),
    (FloatMP, FloatMPBounds, SweeperMP, ThresholdSweeperMP, GradedSweeperMP, MultiplePrecision(128)),
))
def test_native_sweeper_policy_parity(raw, bounds, base, threshold_type, graded_type, precision):
    # Template lookup must resolve to the very same registered concrete classes.
    assert ThresholdSweeper[raw] is threshold_type
    assert GradedSweeper[raw] is graded_type
    # At MP128 this threshold differs from one by less than a DP ulp.
    delta = bounds(exact(2.0 ** (-80 if raw is FloatMP else -3)), precision)
    epsilon = (bounds(1, precision) + delta).upper().raw()
    threshold = ThresholdSweeper[raw](precision, epsilon)
    graded = GradedSweeper[raw](precision, 3)
    threshold_handle = base(threshold)
    graded_handle = base(graded)
    for policy in (threshold, graded, threshold_handle, graded_handle):
        assert type(policy.precision()) is type(precision)
        if raw is FloatMP:
            assert policy.precision().bits() == 128
    assert type(threshold.sweep_threshold()) is raw
    assert threshold.sweep_threshold() == epsilon
    assert threshold_handle.absolute_sweep_threshold() == epsilon
    assert threshold_handle.hard_degree_cap() is None
    assert graded.degree() == graded_handle.hard_degree_cap() == 3
    assert graded_handle.absolute_sweep_threshold() is None
    assert base(threshold_type(precision, 0.125)).absolute_sweep_threshold() == raw(exact(0.125), precision)
    assert base(base(threshold)).absolute_sweep_threshold() == epsilon
    if raw is FloatMP:
        assert threshold_handle.absolute_sweep_threshold().precision().bits() == 128
        with pytest.raises(ValueError, match="precision"):
            threshold_type(precision, raw(1, MultiplePrecision(256)))
