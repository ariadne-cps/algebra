#!/usr/bin/python3

from pyariadne_algebra import *


def section(title):
    print(f"\n== {title} ==")


def show(label, value):
    print(f"{label}: {value}")


def show_spectral_analysis(precision, prefix):
    approximate_matrix = globals()[prefix + "ApproximationMatrix"]
    bounds_matrix = globals()[prefix + "BoundsMatrix"]
    AX = globals()[prefix + "Approximation"]
    VX = globals()[prefix + "Bounds"]
    approximate_spectrum = globals()[prefix + "ApproximationSpectrum"](precision)
    validated_spectrum = globals()[prefix + "BoundsSpectrum"](precision)
    approximate_schur = globals()[prefix + "ApproximationSchurDecomposition"](precision)
    validated_schur = globals()[prefix + "BoundsSchurDecomposition"](precision)
    validated_eigen = globals()[prefix + "BoundsEigenDecomposition"](precision)
    one = VX(1, precision)

    section("Spectrum without an eigenbasis")
    # The defective Jordan block has two roots equal to 2, but no full eigenbasis.
    jordan = approximate_matrix([[2, 1], [0, 2]], precision)
    bounded_jordan = bounds_matrix([[2, 1], [0, 2]], precision)
    approximate_roots = approximate_spectrum(jordan)
    certified_roots = validated_spectrum(bounded_jordan)
    assert approximate_roots.status == SpectralStatus.SUCCESS and approximate_roots.data is not None
    assert certified_roots.status == SpectralStatus.SUCCESS and certified_roots.data is not None
    show("approximate spectrum", approximate_roots.data.eigenvalues)
    show("validated spectrum (with multiplicity)", certified_roots.data.eigenvalues)
    no_basis = validated_eigen(bounded_jordan)
    assert no_basis.status == EigenDecompositionStatus.INCONCLUSIVE and no_basis.data is None
    show("validated full eigenbasis", "inconclusive")

    section("Real Schur form and invariant subspaces")
    # Reordering acts on entire Schur blocks, including nonreal pairs.
    triangular = approximate_matrix([[2, 1], [0, 3]], precision)
    schur = approximate_schur(triangular)
    assert schur.status == SchurStatus.SUCCESS and schur.data is not None
    factors = schur.data
    show("Q", factors.orthogonal)
    show("T", factors.quasi_triangular)
    show("Schur block sizes", factors.block_sizes)
    leading = factors.leading_invariant_subspace(1, precision)
    reordered = factors.reorder_blocks([1, 0], precision)
    selected = factors.selected_invariant_subspace([1], precision)
    center, radius = AX(3, precision), AX(1, precision) / AX(2, precision)
    blocks = factors.blocks_in_real_disk(center, radius, precision)
    disk_space = factors.invariant_subspace_in_real_disk(center, radius, precision)
    assert all(value is not None for value in (leading, reordered, selected, blocks, disk_space))
    show("leading basis", leading.basis)
    show("reordered T", reordered.quasi_triangular)
    show("selected basis", selected.basis)
    show("selected restriction", selected.restriction)
    show("blocks in disk", blocks)
    show("disk-selected basis", disk_space.basis)
    rotation = approximate_matrix([[0, -1], [1, 0]], precision)
    pair = approximate_schur(rotation)
    assert pair.status == SchurStatus.SUCCESS and pair.data is not None
    assert pair.data.block_sizes == [2]
    print("rotation has one Schur block of size 2")
    unavailable = validated_schur(bounded_jordan)
    assert unavailable.status == SchurStatus.INCONCLUSIVE and unavailable.data is None
    show("validated Schur", "inconclusive (use the certificate APIs below)")

    section("Certified invariant graphs")
    # Coordinate space e0 and fixed graph (1,1) for the point matrix.
    point = bounds_matrix([[2, 1], [0, 3]], precision)
    graph_center = bounds_matrix([[1]], precision)
    coordinate = certified_coordinate_invariant_subspace(point, [0], precision)
    fixed = certified_invariant_graph(point, graph_center, precision)
    candidate = approximate_invariant_graph_from_schur(triangular, [1], precision)
    assert all(value is not None for value in (coordinate, fixed, candidate))
    show("coordinate basis", coordinate.basis)
    show("fixed graph basis", fixed.basis)
    show("fixed graph restriction", fixed.restriction)
    show("approximate Schur graph", candidate)

    # A21 varies in [-1/1024,1/1024]; certify a locally unique graph for
    # every member, not the midpoint eigenvector or a single fixed graph.
    family = bounds_matrix([[2, 1], [{"-0.0009765625": "0.0009765625"}, 3]], precision)
    assert certified_invariant_graph(family, graph_center, precision) is None
    box = bounds_matrix([[{"0.9375": "1.0625"}]], precision)
    preconditioner = bounds_matrix([[-1]], precision)
    local = certified_invariant_graph_near(family, graph_center, box, preconditioner, precision)
    seeded = certified_invariant_graph_from_schur(family, [1], box, preconditioner, precision)
    automatic = certified_invariant_graph_from_schur(family, [1], precision)
    assert all(value is not None for value in (local, seeded, automatic))
    show("fixed graph on interval family", "inconclusive")
    show("local graph enclosure", local.graph_enclosure)
    show("Schur-seeded graph enclosure", seeded.graph_enclosure)
    show("automatic graph enclosure", automatic.graph_enclosure)
    show("automatic restriction", automatic.restriction_enclosure)

    section("Certified spectral partitions")
    # Separate the defective cluster at 2 from 5 with a disk of radius 1.
    clustered = bounds_matrix([[2, 1, 1], [0, 2, 1], [0, 0, 5]], precision)
    two, five = VX(2, precision), VX(5, precision)
    subspace = certified_spectral_subspace_from_schur(clustered, [0, 1], two, one, precision)
    decomposition = certified_spectral_decomposition_from_schur(clustered, [0, 1], two, one, precision)
    assert subspace is not None and decomposition is not None
    show("inside eigenvalues", subspace.inside_eigenvalues)
    show("outside eigenvalues", subspace.outside_eigenvalues)
    show("chart graph", subspace.graph.graph_enclosure)
    show("original-coordinate basis", subspace.basis_enclosure)
    show("restriction", subspace.graph.restriction_enclosure)
    show("quotient", subspace.quotient_enclosure)
    show("Sylvester enclosure", decomposition.sylvester_enclosure)
    show("combined basis", decomposition.basis_enclosure)
    show("inverse basis", decomposition.inverse_basis_enclosure)

    # A complete partition into three disks retains block restrictions.
    multi = bounds_matrix([[2, 1, 1, 0], [0, 2, 1, 0],
                           [0, 0, 5, 1], [0, 0, 0, 8]], precision)
    disks = [(center, one) for center in (two, five, VX(8, precision))]
    partition = certified_spectral_clusters_from_schur(multi, disks, precision)
    assert partition is not None and len(partition.restrictions) == 3
    for i, (restriction, roots) in enumerate(zip(partition.restrictions, partition.eigenvalues)):
        show(f"cluster {i} restriction", restriction)
        show("cluster eigenvalues", roots)
    show("cluster basis", partition.basis_enclosure)
    show("cluster inverse basis", partition.inverse_basis_enclosure)
    assert certified_spectral_clusters_from_schur(multi, disks[:2], precision) is None
    show("incomplete disk cover", "inconclusive")


def show_polynomial_bases(precision, scalar, validated):
    CU = UnivariateChebyshevPolynomial[scalar]
    CM = MultivariateChebyshevPolynomial[scalar]
    BU = UnivariateBernsteinPolynomial[scalar]
    BM = MultivariateBernsteinPolynomial[scalar]
    V = globals()[scalar.__name__ + "Vector"]
    CUV = globals()[scalar.__name__ + "UnivariateChebyshevPolynomialVector"]
    CMV = globals()[scalar.__name__ + "MultivariateChebyshevPolynomialVector"]
    BUV = globals()[scalar.__name__ + "UnivariateBernsteinPolynomialVector"]
    BMV = globals()[scalar.__name__ + "MultivariateBernsteinPolynomialVector"]
    zero, one, two = (scalar(i, precision) for i in (0, 1, 2))
    half = scalar(exact(0.5), precision)
    quarter = scalar(exact(0.25), precision)
    point = V([exact(0.5), exact(0.25)], precision)
    offsets = V([exact(0.25), exact(0.0)], precision)
    scales = V([exact(0.5), exact(1.0)], precision)

    section("Chebyshev polynomials on [-1,1]")
    c = CU.coordinate(precision)
    t2 = CU.basis(2, precision)
    t3 = CU.basis(3, precision)
    show("T2", t2)
    show("2*t^2-1", c*c*two-one)
    show("T3(1/4)", t3(quarter))
    cp = t2+c
    show("univariate monomial conversion", CU.from_monomial(cp.to_monomial())(half))
    show("univariate derivative", derivative(cp)(half))
    show("univariate primitive", antiderivative(cp)(half))
    show("univariate affine pullback", cp.affine_restrict(quarter, half)(half))
    show("T2(T2(t)) at t=1/2", compose(t2, t2)(half))
    cs = CU.basis(3, precision)*quarter + c
    show("Chebyshev discarded magnitude", cs.sweep(CU.constant(quarter).sup_norm()))
    show("Chebyshev truncation bound", cs.truncate(0))
    cx = CM.coordinate(2, 0, precision)
    cy = CM.coordinate(2, 1, precision)
    ct = CM.basis(MultiIndex((1, 1)), precision)+cx
    show("tensor value", ct(point))
    show("tensor monomial conversion", CM.from_monomial(ct.to_monomial())(point))
    show("tensor partial derivative", derivative(ct, 0)(point))
    show("tensor partial primitive", antiderivative(ct, 0)(point))
    show("tensor affine pullback", ct.affine_restrict(offsets, scales)(point))
    show("scalar outer, tensor inner", compose(t2, cx)(point))
    ci = CUV(2, CU(precision))
    ci[0], ci[1] = c, t2
    show("tensor outer, scalar inner", compose(ct, ci)(half))
    cj = CMV(2, CM(2, precision))
    cj[0], cj[1] = cy, cx
    show("tensor outer, tensor inner", compose(ct, cj)(point))
    if validated:
        show("Chebyshev certified range", ct.range())

    section("Bernstein polynomials on [0,1]")
    b = BU.coordinate(precision)
    b2 = BU.basis(2, 2, precision)
    show("B(2,2)(1/4)", b2(quarter))
    show("univariate monomial conversion", BU.from_monomial(b2.to_monomial())(half))
    show("univariate derivative", derivative(b2)(half))
    show("univariate primitive", antiderivative(b)(half))
    show("univariate affine pullback", b2.affine_restrict(quarter, half)(half))
    show("univariate composition", compose(b2, b2)(half))
    elevated = b.elevate_degree(2)
    reduced, residual = elevated.reduce_degree(1)
    show("elevated middle coefficient", elevated[1])
    show("univariate reduction residual", residual)
    left, right = b2.subdivide(half)
    show("left child at 1/2", left(half))
    show("right child at 1/2", right(half))

    bx = BM.coordinate(2, 0, precision)
    by = BM.coordinate(2, 1, precision)
    bt = bx*by+bx
    show("tensor value", bt(point))
    show("tensor monomial conversion", BM.from_monomial(bt.to_monomial())(point))
    show("tensor partial derivative", derivative(bt, 0)(point))
    show("tensor partial primitive", antiderivative(bt, 0)(point))
    show("tensor affine pullback", bt.affine_restrict(offsets, scales)(point))
    show("scalar outer, tensor inner", compose(b2, bx)(point))
    bi = BUV(2, BU(0, precision))
    bi[0], bi[1] = b, b2
    show("tensor outer, scalar inner (t+t^3)", compose(bt, bi)(half))
    bj = BMV(2, BM(2, precision))
    bj[0], bj[1] = by, bx
    show("tensor outer, tensor inner", compose(bt, bj)(point))
    te = bt.elevate_degree(0, 2).elevate_degree(MultiIndex((2, 2)))
    tr, residual = te.reduce_degree(MultiIndex((1, 1)))
    show("tensor elevated degrees", te.degrees())
    show("tensor reduced degrees", tr.degrees())
    show("tensor reduction residual", residual)
    show("single-axis reduction residual", te.reduce_degree(0, 1)[1])
    left, right = bt.subdivide(0, half)
    show("tensor left child", left(point))
    show("tensor right child", right(point))
    controls = BM(MultiIndex((2, 0)), precision)
    controls.set_coefficient(MultiIndex((0, 0)), -quarter)
    controls.set_coefficient(MultiIndex((1, 0)), quarter)
    controls.set_coefficient(MultiIndex((2, 0)), one)
    show("Bernstein discarded magnitude", controls.sweep(BU.constant(0, quarter).sup_norm()))
    show("remaining coefficient norm", controls.sup_norm())
    if validated:
        show("Bernstein certified range", bt.range())


def tutorial_algebra():
    dp = DoublePrecision()

    section("Linear algebra")

    v = FloatDPVector([1, 2], dp)
    A = FloatDPMatrix([[1, 2], [3, 4]], dp)

    show("v", v)
    show("A", A)
    show("transpose(A)", transpose(A))

    # As in C++, exact floating-point operands may produce a validated
    # result which encloses rounding error.
    show("A*v", A*v)

    section("Eigenvalues and eigenvectors")

    # The same two matrices and both arithmetic paradigms as in C++.
    # Columns of the returned eigenvector matrix match the eigenvalues.
    for precision, prefix in (
        (DoublePrecision(), "FloatDP"),
        (MultiplePrecision(80), "FloatMP"),
    ):
        approximate_matrix = globals()[prefix + "ApproximationMatrix"](
            [[2, 1], [1, 2]], precision
        )
        approximate_solver = globals()[prefix + "ApproximationEigenDecomposition"](
            precision
        )
        approximate = approximate_solver(approximate_matrix)
        if approximate.status == EigenDecompositionStatus.SUCCESS:
            factors = approximate.real_data()
            if factors is not None:
                show("approximate eigenvalues", factors.eigenvalues)
                show("approximate eigenvectors (columns)", factors.eigenvectors)
                show("diagonal matrix", factors.diagonal_matrix())

        validated_matrix = globals()[prefix + "BoundsMatrix"](
            [[2, 1], [1, 2]], precision
        )
        validated_solver = globals()[prefix + "BoundsEigenDecomposition"](precision)
        validated = validated_solver(validated_matrix)
        if validated.status == EigenDecompositionStatus.SUCCESS:
            certificate = validated.real_data()
            if certificate is not None:
                show("validated eigenvalues", certificate.eigenvalues)
                show("validated eigenvectors", certificate.eigenvectors)

        rotation = globals()[prefix + "ApproximationMatrix"](
            [[0, -1], [1, 0]], precision
        )
        complex_result = approximate_solver(rotation)
        if complex_result.status == EigenDecompositionStatus.SUCCESS:
            factors = complex_result.complex_data()
            if factors is not None:
                for index, value in enumerate(factors.eigenvalues):
                    show(f"complex eigenvalue {index}", value)
                    show(
                        f"complex eigenvector {index}",
                        (
                            factors.eigenvectors[0, index],
                            factors.eigenvectors[1, index],
                        ),
                    )

        certified_complex = validated_solver(
            globals()[prefix + "BoundsMatrix"]([[0, -1], [1, 0]], precision)
        )
        if certified_complex.status == EigenDecompositionStatus.SUCCESS:
            factors = certified_complex.complex_data()
            if factors is not None:
                for index, value in enumerate(factors.eigenvalues):
                    show(f"validated complex eigenvalue {index}", value)
                    show(f"validated complex eigenvector {index}",
                         (factors.eigenvectors[0, index], factors.eigenvectors[1, index]))

    section("Spectral analysis in double precision")
    show_spectral_analysis(dp, "FloatDP")
    section("Spectral analysis in multiple precision (80 bits)")
    show_spectral_analysis(MultiplePrecision(80), "FloatMP")

    section("Multi-indices and sparse expansions")

    # alpha=(2,1) represents x_0^2*x_1 and has total degree three.
    alpha = MultiIndex((2, 1))
    e0 = MultiIndex.unit(2, 0)

    show("alpha", alpha)
    show("degree(alpha)", alpha.degree())
    show("unit multi-index e0", e0)

    # p(x0,x1) = 1 + 2*x0 - x1 + 0.5*x0*x1.
    p = FloatDPApproximationExpansion({
        (0, 0): 1,
        (1, 0): 2,
        (0, 1): -1,
        (1, 1): 0.5,
    }, dp)

    p.graded_sort()
    show("p", p)
    show("number of terms", p.number_of_terms())
    show("coefficient of x0", p[MultiIndex((1, 0))])

    section("Power-basis polynomials")

    Polynomial = FloatDPApproximationMultivariatePolynomial
    polynomial_variables = Polynomial.variables(2, dp)
    px = polynomial_variables[0]
    py = polynomial_variables[1]

    one_a = FloatDPApproximation(1, dp)
    two_a = FloatDPApproximation(2, dp)
    half_a = FloatDPApproximation(exact(0.5), dp)

    polynomial = Polynomial.constant(2, one_a)
    polynomial = polynomial + two_a*px - py + half_a*px*py

    polynomial_point = FloatDPApproximationVector(
        [exact(0.25), exact(-0.5)], dp
    )

    show("p = 1 + 2*x0 - x1 + 0.5*x0*x1", polynomial)
    show(f"p{polynomial_point}", polynomial(polynomial_point))
    show("d/dx0 p", derivative(polynomial, 0))

    # The same polynomial examples run in both languages and both paradigms.
    show_polynomial_bases(dp, FloatDPApproximation, False)
    show_polynomial_bases(dp, FloatDPBounds, True)
    show_polynomial_bases(MultiplePrecision(128), FloatMPApproximation, False)
    show_polynomial_bases(MultiplePrecision(128), FloatMPBounds, True)

    section("Power series")

    # Series computes Taylor coefficients lazily.
    zero = FloatDPApproximation(0, dp)
    exp_series = FloatDPApproximationSeries.exp(zero)

    show("exp series around 0", exp_series)
    show("coefficients through degree 5", exp_series.coefficients(5))
    activation_centre = FloatDPBounds(0, dp)
    show("sigmoid coefficients through degree 5", FloatDPBoundsSeries.sigmoid(activation_centre).coefficients(5))
    show("softplus coefficients through degree 5", FloatDPBoundsSeries.softplus(activation_centre).coefficients(5))

    section("Multivariate differential algebra")

    centre = FloatDPBoundsVector([exact(1), exact(0.5)], dp)
    variables = FloatDPBoundsDifferential.variables(3, centre)
    x = variables[0]
    y = variables[1]

    f = sqr(x) + x*y + sin(y)

    show(f"f = x^2 + x*y + sin(y) at {centre}", f)
    show("jet(f)", f)
    show("value(f)", f.value())
    show("gradient(f)", f.gradient())
    show("d/dx f", derivative(f, 0))
    show("d/dy f", derivative(f, 1))

    section("Univariate differential algebra")

    one = FloatDPBounds(1, dp)
    t = FloatDPBoundsUnivariateDifferential.variable(4, one)
    g = exp(t)

    show("g = exp(t) at t=1", g)
    show("value(g)", g.value())
    show("g'(1)", g.gradient())
    show("g''(1)", g.hessian())
    show("differential of g'", derivative(g))
    show("sigmoid(t) jet", sigmoid(t))
    show("softplus(t) jet", softplus(t))


    section("Local branches and integer powers")

    half, origin = FloatDPBounds(exact(0.5), dp), FloatDPBounds(0, dp)
    show("Taylor coefficients of x^(-2) at 1/2",
         FloatDPBoundsSeries.pow(half, -2).coefficients(3))
    # Python Series supports runtime degree prefixes, rather than a separate
    # FiniteSeries class for each C++ compile-time degree.
    show("finite cubic prefix at zero", FloatDPBoundsSeries.pow(origin, 3).coefficients(3))
    show("asin(y) jet", asin(y))
    show("atan(t) jet", atan(t))
    show("min(x,y) jet", min(x, y))
    show("abs(-x) jet", abs(-x))
    try:
        abs(FloatDPBoundsDifferential.variable(1, 2, origin, 0))
    except RuntimeError:
        show("abs at zero", "no strict smooth branch")

    section("Fixed-order differential algebra")

    first_variables = FloatDPBoundsFirstDifferentialVector.variables(centre)
    second_variables = FloatDPBoundsSecondDifferentialVector.variables(centre)
    fx, fy = first_variables[0], first_variables[1]
    sx, sy = second_variables[0], second_variables[1]
    first = sqr(fx) + fx*fy
    second = sqr(sx) + sx*sy
    show("first-order gradient", first.gradient())
    show("second-order Hessian", second.hessian())
    show("independent variable Jacobian", second_variables.jacobian())
    u1 = FloatDPBoundsUnivariateFirstDifferential.variable(half)
    u2 = FloatDPBoundsUnivariateSecondDifferential.variable(half)
    show("sigmoid derivative", sigmoid(u1).gradient())
    show("softplus second derivative", softplus(u2).hessian())

    section("Graded time jets")

    # Python module functions return complete jets. Explicit append methods
    # provide access to the incremental C++ coefficient recurrences.
    time = FloatDPBoundsGraded.variable(origin, 3)
    exponential = exp(time)
    cube = time**3
    streamed = FloatDPBoundsGraded(dp)
    for _ in time.coefficients():
        streamed.append_exp(time)
    show("exp(t) coefficients", exponential.coefficients())
    show("incremental exp(t) coefficients", streamed.coefficients())
    show("t^3 coefficients", cube.coefficients())
    show("integral with zero integration constant",
         antiderivative(exponential, origin).coefficients())

    section("Time jets carrying parameter derivatives")

    parameter = FloatDPBoundsDifferential.variable(1, 2, origin, 0)
    parameter_time = FloatDPBoundsDifferentialGraded.variable(parameter, 3)
    response = exp(parameter_time)
    show("time degree", response.degree())
    show("parameter degree", response.coefficient_degree())
    show("coefficient of t^1", response[1])
    show("parameter gradient of that coefficient", response[1].gradient())


if __name__ == "__main__":
    tutorial_algebra()
