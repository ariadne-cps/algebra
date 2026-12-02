#!/usr/bin/python3
"""C++/Python matrix function and dissipative semigroup API parity."""

import math

import pytest
import pyariadne_algebra as ar


PRECISIONS = (
    (ar.DoublePrecision(), "FloatDP"),
    (ar.MultiplePrecision(80), "FloatMP"),
)


def endpoints(entry):
    """Convert endpoints only for the coarse analytic checks below."""
    return entry.lower().raw().get_d(), entry.upper().raw().get_d()


@pytest.mark.parametrize("precision,prefix", PRECISIONS)
def test_matrix_functions(precision, prefix):
    for paradigm in ("Approximation", "Bounds"):
        scalar_prefix = prefix + paradigm
        matrix = getattr(ar, scalar_prefix + "Matrix")
        exponential = getattr(ar, scalar_prefix + "MatrixExponential")(precision)
        phi_type = getattr(ar, scalar_prefix + "MatrixPhiFunctions")
        default = phi_type(precision)
        assert default.method() == ar.MatrixPhiFunctionsMethod.DIRECT

        # N^2=0: exp(N)=I+N and phi_k(N)=I/k!+N/(k+1)!.
        argument = matrix([[0, 6], [0, 0]], precision)
        result = exponential(argument)
        assert result.status == ar.MatrixExponentialStatus.SUCCESS
        assert result.data is not None
        assert result.data.row_size() == 2
        assert result.data.column_size() == 2

        def check(entry, expected):
            if paradigm == "Bounds":
                lower, upper = endpoints(entry)
                assert lower <= expected <= upper
                assert upper - lower < 1e-8
            else:
                assert abs(entry.get_d() - expected) < 1e-10

        check(result.data[0, 0], 1)
        check(result.data[0, 1], 6)
        check(result.data[1, 0], 0)

        for method in (ar.MatrixPhiFunctionsMethod.DIRECT, ar.MatrixPhiFunctionsMethod.AUGMENTED):
            solver = phi_type(precision, method)
            assert solver.method() == method
            functions = solver(argument, maximum_order=3)
            assert functions.status == ar.MatrixExponentialStatus.SUCCESS
            assert functions.data is not None
            assert len(functions.data) == 4
            for k, value in enumerate(functions.data):
                assert value.row_size() == 2
                assert value.column_size() == 2
                check(value[0, 0], 1 / math.factorial(k))
                check(value[0, 1], 6 / math.factorial(k + 1))
                check(value[1, 0], 0)

        empty = matrix(0, 0, precision)
        for unsuccessful in (exponential(empty), default(empty, 1)):
            assert unsuccessful.status == ar.MatrixExponentialStatus.UNSUPPORTED_DIMENSION
            assert unsuccessful.data is None


@pytest.mark.parametrize("precision,prefix", PRECISIONS)
def test_logarithmic_norms_and_semigroup(precision, prefix):
    bounds = getattr(ar, prefix + "Bounds")
    upper_bound = getattr(ar, prefix + "UpperBound")
    vector = getattr(ar, prefix + "Vector")
    scalar = getattr(ar, prefix)
    # Raw FloatMPVector has no list-plus-precision constructor.
    # Construct at the requested precision and assign exact point weights.
    weights = vector(2, precision)
    weights[0] = scalar(ar.exact(4.0), precision)
    weights[1] = scalar(ar.exact(1.0), precision)
    for paradigm in ("Approximation", "Bounds"):
        matrix = getattr(ar, prefix + paradigm + "Matrix")
        argument = matrix([[-2, 4], [0, -3]], precision)
        assert ar.log_norm(argument).raw().get_d() == 2
        assert ar.log_norm_1(argument).raw().get_d() == 1
        weighted = ar.weighted_log_norm(argument, weights)
        assert weighted.raw().get_d() == -1

    matrix = getattr(ar, prefix + "BoundsMatrix")
    argument = matrix([[-2, 4], [0, -3]], precision)
    coarse = ar.log_norm_2_upper(argument, refinement_steps=0)
    refined = ar.log_norm_2_upper(argument)
    assert isinstance(refined, upper_bound)
    assert coarse.raw().get_d() == 0
    assert -0.4384765625 < refined.raw().get_d() < -0.4375

    # The norm and the kernel integral decrease and saturate, respectively.
    mu = ar.weighted_log_norm(argument, weights)
    horizon = bounds(ar.exact(2.0), precision)
    endpoint = ar.semigroup_bound(mu, horizon)
    integral = ar.semigroup_integral_bound(mu, horizon)
    assert isinstance(endpoint, upper_bound)
    assert isinstance(integral, upper_bound)
    assert abs(endpoint.raw().get_d() - math.exp(-2)) < 1e-10
    assert abs(integral.raw().get_d() - (1 - math.exp(-2))) < 1e-10

    neutral = upper_bound(ar.exact(0.0), precision)
    assert ar.semigroup_integral_bound(neutral, horizon).raw().get_d() == 2
    uncertain_time = bounds(ar.exact(1.0), ar.exact(2.0), precision)
    assert abs(ar.semigroup_bound(mu, uncertain_time).raw().get_d() - math.exp(-1)) < 1e-10
