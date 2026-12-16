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


@pytest.mark.parametrize("precision,scalar,vector,validated", CHEBYSHEV_CONFIGURATIONS)
def test_chebyshev_composition(precision, scalar, vector, validated):
    U = UnivariateChebyshevPolynomial[scalar]
    V = MultivariateChebyshevPolynomial[scalar]
    UV = getattr(ar, scalar.__name__ + "UnivariateChebyshevPolynomialVector")
    VV = getattr(ar, scalar.__name__ + "MultivariateChebyshevPolynomialVector")
    one = scalar(1, precision)
    half = scalar(exact(0.5), precision)
    quarter = scalar(exact(0.25), precision)

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    x = U.coordinate(precision)
    t2 = U.basis(2, precision)
    p = V.basis(MultiIndex((2, 1)), precision) + scalar(2, precision) * V.coordinate(2, 0, precision) + scalar(3, precision)
    # T2(T2(t)) = T4(t).
    u_result = compose(t2, t2)
    check(u_result[4], one)
    check(u_result(half), -half)
    s = V.coordinate(3, 0, precision)
    v = V.coordinate(3, 2, precision) * half + quarter
    point = vector([exact(0.5), exact(1.0), exact(-0.25)], precision)
    check(compose(t2, s)(point), -half)

    inner = UV(2, U(precision))
    inner[0], inner[1] = x, t2
    result = compose(p, inner)
    check(result[4], half)
    check(result[0], scalar(exact(3.5), precision))
    check(result(half), scalar(exact(4.25), precision))
    assert len(inner) == 2
    detached = inner[0]
    detached[1] = scalar(2, precision)
    check(inner[0][1], one)

    tensor = VV(2, V(3, precision))
    tensor[0], tensor[1] = s, v
    result_tensor = compose(p, tensor)
    assert result_tensor.argument_size() == 3
    check(result_tensor(point), scalar(exact(3.9375), precision))
    check(result_tensor[MultiIndex((2, 0, 1))], half)

    # Empty vectors retain the target argument space and precision.
    constant = V.constant(0, one)
    check(compose(constant, UV(0, U(precision)))[0], one)
    empty = VV(0, V(3, precision))
    lifted = compose(constant, empty)
    assert lifted.argument_size() == 3
    check(lifted[MultiIndex((0, 0, 0))], one)
    with pytest.raises(Exception):
        compose(p, empty)
    with pytest.raises(ValueError):
        tensor[0] = V(2, precision)
    with pytest.raises(IndexError):
        _ = inner[2]
    with pytest.raises(IndexError):
        inner[2] = x


@pytest.mark.parametrize("precision,scalar,raw,raw_vector", (
    (DoublePrecision(), FloatDPBounds, FloatDP, FloatDPVector),
    (MultiplePrecision(128), FloatMPBounds, FloatMP, FloatMPVector),
))
def test_chebyshev_mixed_python_evaluation(precision, scalar, raw, raw_vector):
    U = UnivariateChebyshevPolynomial[scalar]
    V = MultivariateChebyshevPolynomial[scalar]
    one = scalar(1, precision)
    wide = scalar(exact(-1.0), exact(1.0), precision)
    uncertain = scalar(exact(2.0), exact(3.0), precision)
    p = U.constant(one)
    p[1], p[2] = wide, uncertain
    point = raw(exact(0.5), precision)
    expected = scalar(exact(-1.0), exact(0.5), precision)
    check_chebyshev_scalar(evaluate(p, point), expected, True)
    q = V.constant(2, one)
    q[MultiIndex((1, 0))] = wide
    q[MultiIndex((2, 1))] = uncertain
    argument = raw_vector(2, precision)
    argument[0], argument[1] = point, raw(exact(-0.25), precision)
    expected_tensor = scalar(exact(0.75), exact(1.875), precision)
    check_chebyshev_scalar(evaluate(q, argument), expected_tensor, True)


@pytest.mark.parametrize("precision,scalar,vector,validated", CHEBYSHEV_CONFIGURATIONS)
def test_chebyshev_univariate_conversion(precision, scalar, vector, validated):
    U = UnivariateChebyshevPolynomial[scalar]
    P = UnivariatePolynomial[scalar]
    E = getattr(ar, scalar.__name__ + "UnivariateExpansion")
    one = scalar(1, precision)
    zero_value = scalar(0, precision)
    half = scalar(exact(0.5), precision)

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    # In the monomial basis, 4*t^2-1; in Chebyshev, 1+2*T2(t).
    expansion = E(precision)
    expansion[0] = -one
    expansion[2] = scalar(4, precision)
    monomial = P(expansion)
    check(monomial(half), zero_value)
    check(evaluate(monomial, half), zero_value)
    assert monomial.degree() == 2 and monomial.number_of_terms() == 2
    chebyshev = U.from_monomial(monomial)
    check(chebyshev[0], one)
    check(chebyshev[2], scalar(2, precision))
    check(chebyshev[1], zero_value)
    check(chebyshev(half), zero_value)
    restored = chebyshev.to_monomial()
    assert isinstance(restored, P)
    check(restored[0], -one)
    check(restored[2], scalar(4, precision))
    check(restored(half), zero_value)

    # Expansion indices refer to the basis of the receiving polynomial.
    native = chebyshev.expansion()
    assert isinstance(native, E)
    native[2] = one
    check(chebyshev[2], scalar(2, precision))
    independent = U(native)
    check(independent[2], one)
    check(independent(zero_value), zero_value)
    power_copy = restored.expansion()
    power_copy[0] = one
    check(restored[0], -one)
    check(P(power_copy)[0], one)
    check(P.coordinate(precision)(half), half)
    check(P.constant(one)(half), one)
    check(U.from_monomial(P(precision))(half), zero_value)
    check(U(precision).to_monomial()(half), zero_value)
    assert U.from_monomial(P(precision)).number_of_terms() == 0


@pytest.mark.parametrize("precision,scalar", (
    (DoublePrecision(), FloatDPBounds),
    (MultiplePrecision(128), FloatMPBounds),
))
def test_chebyshev_univariate_conversion_uncertainty(precision, scalar):
    U = UnivariateChebyshevPolynomial[scalar]
    P = UnivariatePolynomial[scalar]
    p = P(precision)
    p[2] = scalar(exact(2.0), exact(3.0), precision)
    c = U.from_monomial(p)
    mode = scalar(exact(1.0), exact(1.5), precision)
    check_chebyshev_scalar(c[0], mode, True)
    check_chebyshev_scalar(c[2], mode, True)
    restored = c.to_monomial()
    for x in (-1.0, -0.5, 0.0, 0.5, 1.0):
        point = scalar(exact(x), precision)
        assert refines(p(point), c(point))
        assert refines(p(point), restored(point))


@pytest.mark.parametrize("precision,scalar,vector,validated", CHEBYSHEV_CONFIGURATIONS)
def test_chebyshev_arithmetic_api(precision, scalar, vector, validated):
    U = UnivariateChebyshevPolynomial[scalar]
    V = MultivariateChebyshevPolynomial[scalar]
    one = scalar(1, precision)
    zero_value = scalar(0, precision)
    two_value = scalar(2, precision)
    half = scalar(exact(0.5), precision)
    generic = ValidatedNumber("2") if validated else ApproximateNumber("2")

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    x = U.coordinate(precision)
    y = V.coordinate(2, 0, precision)
    argument = vector([exact(0.5), exact(-0.25)], precision)
    for cls, coordinate, point in ((U, x, half), (V, y, argument)):
        check(coordinate.zero_coefficient(), zero_value)
        constant = coordinate.create_constant(generic)
        check(constant(point), two_value)
        check(pos(coordinate)(point), half)
        check(neg(coordinate)(point), -half)
        check(nul(coordinate)(point), zero_value)
        assert nul(coordinate).number_of_terms() == 0
        check(hlf(coordinate)(point), scalar(exact(0.25), precision))
        check(sqr(coordinate)(point), scalar(exact(0.25), precision))
        check(pow(coordinate, 0)(point), one)
        check(pow(coordinate, 3)(point), scalar(exact(0.125), precision))
        check((coordinate ** 3)(point), scalar(exact(0.125), precision))
        check((coordinate ** 0)(point), one)
        with pytest.raises((TypeError, ValueError, OverflowError)):
            coordinate ** -1
        check((two_value - coordinate)(point), scalar(exact(1.5), precision))
        changed = cls(coordinate)
        alias = changed
        changed += coordinate
        assert changed is alias
        check(alias(point), one)
        changed -= coordinate
        changed *= coordinate
        check(alias(point), scalar(exact(0.25), precision))
        changed += one
        changed -= half
        changed *= two_value
        changed /= two_value
        assert changed is alias
        check(alias(point), scalar(exact(0.75), precision))
        check(coordinate(point), half)
    assert nul(y).argument_size() == 2
    assert y.create_constant(generic).argument_size() == 2
    check(U.constant(generic, precision)(half), two_value)
    check(V.constant(2, generic, precision)(argument), two_value)

    # Native generator coefficients, including the explicit zero T1 term.
    p = U(2, lambda k: (one, zero_value, two_value)[k])
    assert p.degree() == 2 and p.number_of_terms() == 3
    check(p[1], zero_value)
    check(p[2], two_value)
    check(p(half), zero_value)
    with pytest.raises(RuntimeError, match="generator failure"):
        def fail(k):
            raise RuntimeError("generator failure")
        U(2, fail)

BERNSTEIN_CONFIGURATIONS = (
    (DoublePrecision(), FloatDPApproximation, FloatDP, FloatDPBounds, False),
    (MultiplePrecision(128), FloatMPApproximation, FloatMP, FloatMPBounds, False),
    (DoublePrecision(), FloatDPBounds, FloatDP, FloatDPApproximation, True),
    (MultiplePrecision(128), FloatMPBounds, FloatMP, FloatMPApproximation, True),
)


@pytest.mark.parametrize("precision,scalar,raw,other,validated", BERNSTEIN_CONFIGURATIONS)
def test_bernstein_native_python(precision, scalar, raw, other, validated):
    B = UnivariateBernsteinPolynomial[scalar]
    P = UnivariatePolynomial[scalar]
    assert B == getattr(ar, scalar.__name__ + "UnivariateBernsteinPolynomial")
    zero_value = scalar(0, precision)
    one = scalar(1, precision)
    two_value = scalar(2, precision)
    half = scalar(exact(0.5), precision)
    quarter = scalar(exact(0.25), precision)

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    x = B.coordinate(precision)
    p = B.basis(2, 2, precision)
    assert p.degree() == 2 and p.number_of_terms() == 3
    assert type(p.precision()) is type(precision)
    if isinstance(precision, MultiplePrecision):
        assert p.precision().bits() == precision.bits()
    check(p.zero_coefficient(), zero_value)
    check(p(half), quarter)
    check(evaluate(p, raw(exact(0.5), precision)), quarter)
    mixed = evaluate(p, other(exact(0.5), precision))
    approximate = other if validated else scalar
    assert isinstance(mixed, approximate)
    assert mixed.get_d() == 0.25
    check((x*x)(half), quarter)
    check((x+x)(half), one)
    check((two_value-x)(half), scalar(exact(1.5), precision))
    check((x-one)(half), -half)
    check((one+x)(half), scalar(exact(1.5), precision))
    check((two_value*x)(half), one)
    check((x*two_value)(half), one)
    check((x/two_value)(half), quarter)
    check((+x)(half), half)
    check((-x)(half), -half)
    check(pos(x)(half), half)
    check(neg(x)(half), -half)
    check(nul(p)(half), zero_value)
    assert nul(p).degree() == 2
    check(hlf(x)(half), quarter)
    check(sqr(x)(half), quarter)
    for result in (x**3, pow(x, 3), x.power(3)):
        check(result(half), scalar(exact(0.125), precision))
    check((x**0)(half), one)
    changed = B(x)
    alias = changed
    changed += x
    changed -= x
    changed *= x
    changed += one
    changed -= half
    changed *= two_value
    changed /= two_value
    assert changed is alias
    check(alias(half), scalar(exact(0.75), precision))
    check(x(half), half)
    check(derivative(p)(half), one)
    check(antiderivative(x)(half), scalar(exact(0.125), precision))
    changed = B(p)
    assert changed.differentiate() is changed
    assert changed.antidifferentiate() is changed
    check(changed(half), quarter)
    check(compose(p, p)(half), scalar(exact(0.0625), precision))
    check(p.compose(p)(half), scalar(exact(0.0625), precision))
    check(affine_restrict(x, quarter, half)(half), half)
    check(p.affine_restrict(zero_value, half)(half), scalar(exact(0.0625), precision))
    left, right = p.subdivide(half)
    check(left(half), scalar(exact(0.0625), precision))
    check(right(half), scalar(exact(0.5625), precision))
    left[0] = one
    check(p[0], zero_value)
    check(right[0], quarter)
    elevated = x.elevate_degree(2)
    reduced, error = elevated.reduce_degree(1)
    assert reduced.degree() == 1
    check(reduced(half), half)
    assert error.raw() == B(0, precision).sup_norm().raw()
    constant, error = x.reduce_degree(0)
    check(constant[0], half)
    assert error.raw() == B.constant(0, half).sup_norm().raw()
    sweep = B(3, precision)
    sweep[0] = -quarter
    sweep.set_coefficient(2, quarter)
    sweep[3] = one
    cutoff = B.constant(0, quarter).sup_norm()
    assert sweep.sweep(cutoff).raw() == cutoff.raw()
    assert sweep.degree() == 3 and sweep.number_of_terms() == 4
    check(sweep[0], zero_value)
    check(sweep[2], zero_value)
    check(sweep[3], one)
    assert sup_norm(sweep).raw() == B.constant(0, one).sup_norm().raw()
    monomial = p.to_monomial()
    assert isinstance(monomial, P)
    check(monomial[2], one)
    check(B.from_monomial(monomial)(half), quarter)
    assert B.from_monomial(monomial, 3).degree() == 3
    check(B.from_monomial(P(precision))(half), zero_value)
    check(B.constant(3, one)(half), one)
    if validated:
        check(p.range(), scalar(exact(0.0), exact(1.0), precision))
        check(range(p), p.range())
    else:
        assert not hasattr(p, "range")
    with pytest.raises(IndexError):
        _ = p[3]
    with pytest.raises(IndexError):
        p[3] = one
    with pytest.raises(Exception):
        p.reduce_degree(3)
    with pytest.raises(Exception):
        p.subdivide(two_value)


@pytest.mark.parametrize("precision,scalar,raw", (
    (DoublePrecision(), FloatDPBounds, FloatDP),
    (MultiplePrecision(128), FloatMPBounds, FloatMP),
))
def test_bernstein_validated_python(precision, scalar, raw):
    B = UnivariateBernsteinPolynomial[scalar]
    p = B(2, precision)
    p[0] = scalar(exact(2.0), exact(3.0), precision)
    p[1] = scalar(exact(-1.0), exact(1.0), precision)
    p[2] = scalar(exact(4.0), exact(5.0), precision)
    expected = scalar(exact(1.0), exact(2.5), precision)
    result = evaluate(p, raw(exact(0.5), precision))
    assert isinstance(result, scalar)
    check_chebyshev_scalar(result, expected, True)
    check_chebyshev_scalar(p.range(), scalar(exact(-1.0), exact(5.0), precision), True)
    reduced, error = p.reduce_degree(1)
    remainder = scalar(-error.raw(), error.raw())
    for x in (0.0, 0.25, 0.5, 0.75, 1.0):
        point = scalar(exact(x), precision)
        assert refines(p(point), reduced(point) + remainder)
    original = B(p)
    cutoff = B.constant(0, scalar(1, precision)).sup_norm()
    error = p.sweep(cutoff)
    assert error.raw() == cutoff.raw()
    check_chebyshev_scalar(p[1], scalar(0, precision), True)
    remainder = scalar(-error.raw(), error.raw())
    for x in (0.0, 0.25, 0.5, 0.75, 1.0):
        point = scalar(exact(x), precision)
        assert refines(original(point), p(point) + remainder)

@pytest.mark.parametrize("precision,scalar,raw,other,validated", BERNSTEIN_CONFIGURATIONS)
def test_tensor_bernstein_python(precision, scalar, raw, other, validated):
    B = MultivariateBernsteinPolynomial[scalar]
    U = UnivariateBernsteinPolynomial[scalar]
    P = MultivariatePolynomial[scalar]
    V = getattr(ar, scalar.__name__ + "Vector")
    RV = getattr(ar, raw.__name__ + "Vector")
    OV = getattr(ar, other.__name__ + "Vector")
    UV = getattr(ar, scalar.__name__ + "UnivariateBernsteinPolynomialVector")
    BV = getattr(ar, scalar.__name__ + "MultivariateBernsteinPolynomialVector")
    assert B == getattr(ar, scalar.__name__ + "MultivariateBernsteinPolynomial")
    zero, one, two = (scalar(i, precision) for i in (0, 1, 2))
    half = scalar(exact(0.5), precision)
    quarter = scalar(exact(0.25), precision)

    def check(value, reference):
        check_chebyshev_scalar(value, reference, validated)

    def degrees(poly):
        index = poly.degrees()
        return tuple(index[i] for i in range(len(index)))

    point = V([exact(0.5), exact(0.25)], precision)
    x, y = B.coordinate(2, 0, precision), B.coordinate(2, 1, precision)
    p = x*y + x
    assert p.argument_size() == 2 and p.degree() == 2
    assert degrees(p) == (1, 1) and p.number_of_terms() == 4
    assert p.degree(1) == 1
    check(p[MultiIndex((1, 1))], two)
    check(p(point), scalar(exact(0.625), precision))
    check(evaluate(p, RV([exact(0.5), exact(0.25)], precision)), scalar(exact(0.625), precision))
    mixed = evaluate(p, OV([exact(0.5), exact(0.25)], precision))
    assert isinstance(mixed, other if validated else scalar)
    assert mixed.get_d() == 0.625
    check((p/two)(point), scalar(exact(0.3125), precision))
    check((two-p)(point), scalar(exact(1.375), precision))
    check((x**2)(point), quarter)
    check(nul(p)(point), zero)
    assert degrees(nul(p)) == degrees(p)
    changed = B(p)
    alias = changed
    changed += x
    changed -= x
    changed *= two
    changed /= two
    assert changed is alias
    check(changed(point), scalar(exact(0.625), precision))

    elevated = p.elevate_degree(0, 2).elevate_degree(MultiIndex((2, 2)))
    reduced, error = elevated.reduce_degree(MultiIndex((1, 1)))
    assert degrees(reduced) == degrees(p)
    assert error.raw() == B(2, precision).sup_norm().raw()
    check(reduced(point), p(point))
    reduced_axis, error = elevated.reduce_degree(0, 1)
    assert degrees(reduced_axis) == (1, 2)
    assert error.raw() == B(2, precision).sup_norm().raw()

    left, right = p.subdivide(0, half)
    check(left(point), scalar(exact(0.3125), precision))
    check(right(point), scalar(exact(0.9375), precision))
    check(derivative(p, 0)(point), scalar(exact(1.25), precision))
    check(antiderivative(x, 0)(point), scalar(exact(0.125), precision))
    changed = B(p)
    assert changed.differentiate(0) is changed
    assert changed.antidifferentiate(0) is changed
    check(changed(point), p(point))
    check(affine_restrict(p, V([exact(0.25), exact(0.0)], precision),
                          V([exact(0.5), exact(1.0)], precision))(point), p(point))
    monomial = p.to_monomial()
    assert isinstance(monomial, P)
    check(B.from_monomial(monomial)(point), p(point))
    assert degrees(B.from_monomial(monomial, MultiIndex((2, 2)))) == (2, 2)

    u = U.coordinate(precision)
    inner = UV(2, U(0, precision))
    inner[0], inner[1] = u, u*u
    check(compose(p, inner)(half), scalar(exact(0.625), precision))
    tensor = BV(2, B(2, precision))
    tensor[0], tensor[1] = y, x
    check(compose(p, tensor)(point), scalar(exact(0.375), precision))
    check(p.compose(tensor)(point), scalar(exact(0.375), precision))
    check(p.compose(inner)(half), scalar(exact(0.625), precision))
    check(compose(u*u, x)(point), quarter)
    empty = B.constant(MultiIndex(0), one)
    assert empty.argument_size() == 0 and empty.number_of_terms() == 1
    check(compose(empty, UV(0, U(0, precision)))[0], one)
    lifted = compose(empty, BV(0, B(2, precision)))
    assert lifted.argument_size() == 2
    check(lifted(point), one)
    with pytest.raises(ValueError):
        tensor[0] = B(3, precision)
    with pytest.raises(IndexError):
        _ = p[MultiIndex((1,))]
    with pytest.raises(IndexError):
        p[MultiIndex((2, 0))] = one
    with pytest.raises(Exception):
        p.reduce_degree(0, 2)

    swept = B(MultiIndex((2, 0)), precision)
    swept[MultiIndex((0, 0))] = -quarter
    swept.set_coefficient(MultiIndex((1, 0)), quarter)
    swept[MultiIndex((2, 0))] = one
    cutoff = U.constant(0, quarter).sup_norm()
    assert swept.sweep(cutoff).raw() == cutoff.raw()
    assert degrees(swept) == (2, 0)
    check(swept[MultiIndex((1, 0))], zero)
    assert sup_norm(swept).raw() == U.constant(0, one).sup_norm().raw()
    if validated:
        check(range(p), scalar(exact(0.0), exact(2.0), precision))
    else:
        assert not hasattr(p, "range")


@pytest.mark.parametrize("precision,scalar", (
    (DoublePrecision(), FloatDPBounds),
    (MultiplePrecision(128), FloatMPBounds),
))
def test_tensor_bernstein_python_certificate(precision, scalar):
    B = MultivariateBernsteinPolynomial[scalar]
    V = getattr(ar, scalar.__name__ + "Vector")
    p = B(MultiIndex((2, 1)), precision)
    p[MultiIndex((0, 0))] = scalar(exact(-1.0), exact(0.0), precision)
    p[MultiIndex((1, 0))] = scalar(exact(0.25), exact(0.5), precision)
    p[MultiIndex((2, 1))] = scalar(exact(1.0), exact(2.0), precision)
    reduced, error = p.reduce_degree(MultiIndex((1, 0)))
    remainder = scalar(-error.raw(), error.raw())
    for x in (0.0, 0.5, 1.0):
        for y in (0.0, 0.5, 1.0):
            point = V([exact(x), exact(y)], precision)
            assert refines(p(point), reduced(point) + remainder)
