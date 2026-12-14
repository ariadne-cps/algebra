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
