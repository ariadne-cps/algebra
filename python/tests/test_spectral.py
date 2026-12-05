#!/usr/bin/python3
"""C++/Python spectral API parity at double and multiple precision."""

import pyariadne_algebra as algebra

from pyariadne_algebra import (
    DoublePrecision,
    EigenDecompositionStatus,
    MultiplePrecision,
    SpectralStatus,
    refines,
    certified_spectral_subspace_from_schur,
    certified_spectral_decomposition_from_schur,
    certified_spectral_clusters_from_schur,
    FloatDPApproximationEigenDecomposition,
    FloatDPApproximationMatrix,
    FloatDPApproximationSpectrum,
    FloatDPBoundsEigenDecomposition,
    FloatDPBoundsMatrix,
    FloatDPBoundsSpectrum,
    FloatMPApproximationEigenDecomposition,
    FloatMPApproximationMatrix,
    FloatMPApproximationSpectrum,
    FloatMPBoundsEigenDecomposition,
    FloatMPBoundsMatrix,
    FloatMPBoundsSpectrum,
)


def test_spectral_real_and_complex():
    for precision, approx_matrix, validated_matrix, approx_eigen, validated_eigen, approx_spectrum, validated_spectrum in (
        (
            DoublePrecision(),
            FloatDPApproximationMatrix,
            FloatDPBoundsMatrix,
            FloatDPApproximationEigenDecomposition,
            FloatDPBoundsEigenDecomposition,
            FloatDPApproximationSpectrum,
            FloatDPBoundsSpectrum,
        ),
        (
            MultiplePrecision(80),
            FloatMPApproximationMatrix,
            FloatMPBoundsMatrix,
            FloatMPApproximationEigenDecomposition,
            FloatMPBoundsEigenDecomposition,
            FloatMPApproximationSpectrum,
            FloatMPBoundsSpectrum,
        ),
    ):
        real = approx_matrix([[2, 1], [1, 2]], precision)
        eigen = approx_eigen(precision)(real)
        assert eigen.status == EigenDecompositionStatus.SUCCESS
        assert eigen.real_data() is not None
        assert eigen.complex_data() is None
        assert eigen.data is not None
        assert len(eigen.real_data().eigenvalues) == 2
        assert eigen.real_data().eigenvectors.row_size() == 2
        assert eigen.real_data().eigenvectors.column_size() == 2
        assert eigen.real_data().inverse_eigenvector_matrix() is not None
        values = eigen.real_data().eigenvalues
        assert abs(values[0].get_d() - 1.0) < 1e-10
        assert abs(values[1].get_d() - 3.0) < 1e-10
        basis = eigen.real_data().eigenvectors
        action = real * basis
        for row in range(2):
            for col in range(2):
                assert abs(
                    action[row, col].get_d()
                    - (basis[row, col] * values[col]).get_d()
                ) < 1e-10
        assert eigen.real_data().diagonal_matrix() is not None

        spectrum = approx_spectrum(precision)(real)
        assert spectrum.status == SpectralStatus.SUCCESS
        assert len(spectrum.data.eigenvalues) == 2

        bounded = validated_matrix([[2, 1], [1, 2]], precision)
        certificate = validated_eigen(precision)(bounded)
        assert certificate.status == EigenDecompositionStatus.SUCCESS
        assert certificate.real_data() is not None
        assert certificate.complex_data() is None
        assert len(certificate.real_data().eigenvalues) == 2

        certified_spectrum = validated_spectrum(precision)(bounded)
        assert certified_spectrum.status == SpectralStatus.SUCCESS
        assert len(certified_spectrum.data.eigenvalues) == 2

        rotation = approx_matrix([[0, -1], [1, 0]], precision)
        complex_result = approx_eigen(precision)(rotation)
        assert complex_result.status == EigenDecompositionStatus.SUCCESS
        assert complex_result.real_data() is None
        assert complex_result.complex_data() is not None
        complex_factors = complex_result.complex_data()
        assert len(complex_factors.eigenvalues) == 2
        assert complex_factors.eigenvectors.row_size() == 2
        assert complex_factors.eigenvectors.column_size() == 2
        for i in range(2):
            assert complex_factors.eigenvalues[i].real_part() is not None
            assert abs(complex_factors.eigenvalues[i].real_part().get_d()) < 1e-10
            assert abs(abs(complex_factors.eigenvalues[i].imaginary_part().get_d()) - 1.0) < 1e-10
            assert complex_factors.eigenvectors[0, i] is not None

        # The same public result type now carries certified complex factors.
        for entries, roots in (
            ([[0, -1], [1, 0]], [(0, -1), (0, 1)]),
            ([[4, 5, 0], [3, 4, -4], [-4, 0, 1]], [(9, 0), (0, -3), (0, 3)]),
            ([[0, 0, -1, 2], [0, 0, -2, 1], [1, 2, 0, 0], [-2, -1, 0, 0]],
             [(0, -1), (0, 1), (0, -3), (0, 3)]),
        ):
            certified = validated_eigen(precision)(validated_matrix(entries, precision))
            assert certified.status == EigenDecompositionStatus.SUCCESS
            assert certified.real_data() is None
            factors = certified.complex_data()
            assert factors is not None
            n = len(entries)
            assert factors.eigenvectors.row_size() == n
            assert factors.eigenvectors.column_size() == n
            assert factors.inverse_eigenvectors.row_size() == n
            assert factors.inverse_eigenvectors.column_size() == n
            assert len(factors.eigenvalues) == n
            spectrum_result = validated_spectrum(precision)(validated_matrix(entries, precision))
            assert spectrum_result.status == SpectralStatus.SUCCESS
            assert len(spectrum_result.data.eigenvalues) == n
            for real, imaginary in roots:
                spectral_hits = [
                    z for z in spectrum_result.data.eigenvalues
                    if refines(type(z.real_part())(real, precision), z.real_part())
                    and refines(type(z.imaginary_part())(imaginary, precision), z.imaginary_part())
                ]
                assert len(spectral_hits) == 1
                hits = [
                    z for z in factors.eigenvalues
                    if refines(type(z.real_part())(real, precision), z.real_part())
                    and refines(type(z.imaginary_part())(imaginary, precision), z.imaginary_part())
                ]
                assert len(hits) == 1
        repeated = validated_eigen(precision)(
            validated_matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], precision)
        )
        assert repeated.status == EigenDecompositionStatus.SUCCESS
        assert repeated.complex_data() is not None
        assert len(repeated.complex_data().eigenvalues) == 4

        # Dense clusters retain algebraic multiplicity without implying a basis.
        for entries, roots in (
            ([[2, 1, 1], [1, 2, 1], [1, 1, 2]], [(1, 0, 2), (4, 0, 1)]),
            ([[1, 1, -2], [1, 1, -2], [1, 1, -2]], [(0, 0, 3)]),
            ([[0, 0, 0, -1], [3, 1, -2, -1], [1, 1, -1, -2], [1, 0, 0, 0]],
             [(0, -1, 2), (0, 1, 2)]),
        ):
            cluster_result = validated_spectrum(precision)(validated_matrix(entries, precision))
            assert cluster_result.status == SpectralStatus.SUCCESS
            assert len(cluster_result.data.eigenvalues) == len(entries)
            for real, imaginary, multiplicity in roots:
                hits = [
                    z for z in cluster_result.data.eigenvalues
                    if refines(type(z.real_part())(real, precision), z.real_part())
                    and refines(type(z.imaginary_part())(imaginary, precision), z.imaginary_part())
                ]
                assert len(hits) == multiplicity

        # The public approximate facade recovers the dense repeated real
        # spectrum even when isolated-root QR/Newton cannot build a basis.
        approximate_real = approx_eigen(precision)(
            approx_matrix([[2, 1, -1], [1, 2, -1], [1, 1, 0]], precision)
        )
        assert approximate_real.status == EigenDecompositionStatus.SUCCESS
        assert approximate_real.complex_data() is None
        approximate_real_factors = approximate_real.real_data()
        assert approximate_real_factors is not None
        assert len(approximate_real_factors.eigenvalues) == 3
        for index, expected in enumerate((1, 1, 2)):
            assert abs(approximate_real_factors.eigenvalues[index].get_d() - expected) < 1e-8
        assert approximate_real_factors.inverse_eigenvector_matrix() is not None
        approximate_jordan = approx_eigen(precision)(
            approx_matrix([[1, 1, 0], [0, 1, 0], [0, 0, 2]], precision)
        )
        assert approximate_jordan.status == EigenDecompositionStatus.INCONCLUSIVE
        assert approximate_jordan.data is None

        # Repeated real point spectra preserve the real result variant.
        repeated_real = validated_eigen(precision)(
            validated_matrix([[2, 1, -1], [1, 2, -1], [1, 1, 0]], precision)
        )
        assert repeated_real.status == EigenDecompositionStatus.SUCCESS
        assert repeated_real.complex_data() is None
        real_factors = repeated_real.real_data()
        assert real_factors is not None
        assert len(real_factors.eigenvalues) == 3
        for value, expected in zip(real_factors.eigenvalues, (1, 1, 2)):
            assert refines(type(value)(expected, precision), value)
        assert real_factors.inverse_eigenvector_matrix() is not None
        real_defective = validated_eigen(precision)(
            validated_matrix([[-3, 9, -3, 8], [-2, 5, -1, 3],
                              [-5, 10, -2, 9], [-1, 3, -1, 4]], precision)
        )
        assert real_defective.status == EigenDecompositionStatus.INCONCLUSIVE
        assert real_defective.data is None

        # Repeated semisimple conjugate pairs have an approximate full basis.
        repeated_entries = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
        approximate_repeated = approx_eigen(precision)(approx_matrix(repeated_entries, precision))
        assert approximate_repeated.status == EigenDecompositionStatus.SUCCESS
        assert approximate_repeated.real_data() is None
        repeated_factors = approximate_repeated.complex_data()
        assert repeated_factors is not None
        assert len(repeated_factors.eigenvalues) == 4
        for sign in (-1, 1):
            assert sum(
                abs(z.real_part().get_d()) < 1e-8
                and abs(z.imaginary_part().get_d() - sign) < 1e-8
                for z in repeated_factors.eigenvalues
            ) == 2
        defective_entries = [[0, -1, 1, 0], [1, 0, 0, 1], [0, 0, 0, -1], [0, 0, 1, 0]]
        defective_complex = approx_eigen(precision)(approx_matrix(defective_entries, precision))
        assert defective_complex.status == EigenDecompositionStatus.INCONCLUSIVE
        assert defective_complex.data is None

        for entries in (repeated_entries, [[0, 0, 0, -1], [3, 1, -2, -1], [1, 1, -1, -2], [1, 0, 0, 0]]):
            certified_repeated = validated_eigen(precision)(validated_matrix(entries, precision))
            assert certified_repeated.status == EigenDecompositionStatus.SUCCESS
            factors = certified_repeated.complex_data()
            assert factors is not None
            assert len(factors.eigenvalues) == 4
            for sign in (-1, 1):
                assert sum(
                    refines(type(z.real_part())(0, precision), z.real_part())
                    and refines(type(z.imaginary_part())(sign, precision), z.imaginary_part())
                    for z in factors.eigenvalues
                ) == 2
        mixed_entries = [[3, 2, -5, -2, -1], [1, 4, -3, -1, -2],
                         [2, -1, -2, -1, 0], [1, 2, -2, -1, 0],
                         [0, 5, -2, -1, -2]]
        mixed = validated_eigen(precision)(validated_matrix(mixed_entries, precision))
        assert mixed.status == EigenDecompositionStatus.SUCCESS
        factors = mixed.complex_data()
        assert factors is not None
        assert len(factors.eigenvalues) == 5
        for real, imaginary, multiplicity in ((0, -1, 2), (0, 1, 2), (2, 0, 1)):
            assert sum(
                refines(type(z.real_part())(real, precision), z.real_part())
                and refines(type(z.imaginary_part())(imaginary, precision), z.imaginary_part())
                for z in factors.eigenvalues
            ) == multiplicity
        # The independent uncertain couplings preserve the fixed roots
        # but change the eigenvectors throughout the interval box.
        interval_family = validated_matrix(
            [[0, -1, 0, 0, {"0": "0.0009765625"}],
             [1, 0, 0, 0, 0],
             [0, 0, 0, -1, {"0": "0.0009765625"}],
             [0, 0, 1, 0, 0],
             [0, 0, 0, 0, 2]], precision
        )
        certified_family = validated_eigen(precision)(interval_family)
        assert certified_family.status == EigenDecompositionStatus.SUCCESS
        family_factors = certified_family.complex_data()
        assert family_factors is not None
        assert len(family_factors.eigenvalues) == 5
        for real, imaginary, multiplicity in ((0, -1, 2), (0, 1, 2), (2, 0, 1)):
            assert sum(
                refines(type(z.real_part())(real, precision), z.real_part())
                and refines(type(z.imaginary_part())(imaginary, precision), z.imaginary_part())
                for z in family_factors.eigenvalues
            ) == multiplicity
        # Equal interval bounds in independent rotation blocks allow
        # coincident or distinct roots. The certified supports are disjoint.
        varying_entries = [
            [0, 0, {"-1.0009765625": "-1"}, 0, 0],
            [0, 0, 0, {"-1.0009765625": "-1"}, 0],
            [1, 0, 0, 0, 0],
            [0, 1, 0, 0, 0],
            [0, 0, 0, 0, {"2": "3"}],
        ]
        varying = validated_eigen(precision)(validated_matrix(varying_entries, precision))
        assert varying.status == EigenDecompositionStatus.SUCCESS
        assert varying.real_data() is None
        varying_factors = varying.complex_data()
        assert varying_factors is not None
        assert len(varying_factors.eigenvalues) == 5
        for sign in (-1, 1):
            assert sum(
                refines(type(z.real_part())(0, precision), z.real_part())
                and refines(type(z.imaginary_part())(sign, precision), z.imaginary_part())
                for z in varying_factors.eigenvalues
            ) == 2
        varying_entries[0][1] = {"0": "0.0009765625"}
        varying_entries[2][3] = {"0": "0.0009765625"}
        rejected_coupling = validated_eigen(precision)(
            validated_matrix(varying_entries, precision)
        )
        assert rejected_coupling.status == EigenDecompositionStatus.INCONCLUSIVE
        assert rejected_coupling.data is None
        # Separate valid coordinate slices do not imply joint validity.
        defective_family = validated_matrix(
            [[1, {"0": "0.0009765625"}, 0],
             [0, 2, {"0": "0.0009765625"}],
             [0, 0, 1]], precision
        )
        rejected_family = validated_eigen(precision)(defective_family)
        assert rejected_family.status == EigenDecompositionStatus.INCONCLUSIVE
        assert rejected_family.data is None
        mixed_defective_entries = [[2, 1, -3, -1, 0], [1, 4, -3, -1, -2],
                                   [1, -1, -1, 0, 0], [1, 1, -1, -1, 1],
                                   [1, 5, -3, -2, -2]]
        mixed_defective = validated_eigen(precision)(
            validated_matrix(mixed_defective_entries, precision)
        )
        assert mixed_defective.status == EigenDecompositionStatus.INCONCLUSIVE
        assert mixed_defective.data is None
        certified_defective = validated_eigen(precision)(validated_matrix(defective_entries, precision))
        assert certified_defective.status == EigenDecompositionStatus.INCONCLUSIVE
        assert certified_defective.data is None


def test_certified_spectral_subspaces():
    for precision, matrix_type in (
        (DoublePrecision(), FloatDPBoundsMatrix),
        (MultiplePrecision(80), FloatMPBoundsMatrix),
    ):
        matrix = matrix_type([[2, 1, 0], [0, 2, 0], [0, 0, 5]], precision)
        scalar = type(matrix[0, 0])
        center = scalar(2, precision)
        radius = scalar(1, precision)
        result = certified_spectral_subspace_from_schur(matrix, [0, 1], center, radius, precision)
        assert result is not None
        assert result.basis_enclosure.row_size() == 3
        assert result.basis_enclosure.column_size() == 2
        assert result.restriction_enclosure.row_size() == 2
        assert result.graph.restriction_enclosure.row_size() == 2
        assert result.graph.basis_enclosure.column_size() == 2
        assert result.quotient_enclosure.row_size() == 1
        assert len(result.inside_eigenvalues) == 2
        assert len(result.outside_eigenvalues) == 1
        assert all(refines(center, z.real_part()) for z in result.inside_eigenvalues)
        assert refines(scalar(5, precision), result.outside_eigenvalues[0].real_part())
        assert certified_spectral_subspace_from_schur(
            matrix, [0, 1], center, scalar(3, precision), precision
        ) is None

        vertical = matrix_type([[5, 0, 0], [0, 2, 1], [0, 0, 2]], precision)
        result = certified_spectral_subspace_from_schur(
            vertical, [1, 2], center, radius, precision
        )
        assert result is not None
        assert result.coordinate_order == [1, 2, 0]
        for j in range(2):
            assert refines(scalar(0, precision), result.basis_enclosure[0, j])
            for i in range(2):
                expected = scalar(int(i == j), precision)
                value = result.basis_enclosure[i + 1, j]
                assert refines(expected, value) and refines(value, expected)
        assert len(result.inside_eigenvalues) == 2
        assert len(result.outside_eigenvalues) == 1
        assert refines(scalar(5, precision), result.quotient_enclosure[0, 0])


def test_certified_spectral_decomposition():
    for precision, matrix_type in (
        (DoublePrecision(), FloatDPBoundsMatrix),
        (MultiplePrecision(80), FloatMPBoundsMatrix),
    ):
        matrix = matrix_type([[2, 1, 1], [0, 2, 1], [0, 0, 5]], precision)
        scalar = type(matrix[0, 0])
        one = scalar(1, precision)
        three = scalar(3, precision)
        result = certified_spectral_decomposition_from_schur(
            matrix, [0, 1], scalar(2, precision), one, precision
        )
        assert result is not None
        assert result.subspace.coordinate_order == [0, 1, 2]
        assert result.basis_enclosure.row_size() == 3
        assert result.basis_enclosure.column_size() == 3
        assert result.inverse_basis_enclosure.row_size() == 3
        assert result.complementary_basis_enclosure.column_size() == 1
        assert refines(one / three, result.sylvester_enclosure[1, 0])
        assert refines(scalar(4, precision) / scalar(9, precision),
                       result.complementary_basis_enclosure[0, 0])
        assert refines(-one / three, result.inverse_basis_enclosure[1, 2])
        assert certified_spectral_decomposition_from_schur(
            matrix, [0, 1], scalar(2, precision), three, precision
        ) is None


def test_certified_spectral_clusters():
    for precision, matrix_type in (
        (DoublePrecision(), FloatDPBoundsMatrix),
        (MultiplePrecision(80), FloatMPBoundsMatrix),
    ):
        matrix = matrix_type([[2, 1, 1, 0], [0, 2, 1, 0],
                              [0, 0, 5, 1], [0, 0, 0, 8]], precision)
        scalar = type(matrix[0, 0])
        one = scalar(1, precision)
        disks = [(scalar(center, precision), one) for center in (2, 5, 8)]
        result = certified_spectral_clusters_from_schur(matrix, disks, precision)
        assert result is not None
        assert [block.row_size() for block in result.restrictions] == [2, 1, 1]
        assert [len(roots) for roots in result.eigenvalues] == [2, 1, 1]
        for (center, _), roots in zip(disks, result.eigenvalues):
            assert all(refines(center, root.real_part()) for root in roots)
        assert result.basis_enclosure.row_size() == 4
        assert result.inverse_basis_enclosure.column_size() == 4
        assert refines(scalar(7, precision) / scalar(108, precision),
                       result.basis_enclosure[0, 3])
        assert certified_spectral_clusters_from_schur(matrix, disks[:2], precision) is None



def test_schur_and_invariant_graph_api():
    for precision, prefix in ((DoublePrecision(), "FloatDP"), (MultiplePrecision(80), "FloatMP")):
        approximate_matrix = getattr(algebra, prefix + "ApproximationMatrix")
        bounds_matrix = getattr(algebra, prefix + "BoundsMatrix")
        approximate_schur = getattr(algebra, prefix + "ApproximationSchurDecomposition")
        validated_schur = getattr(algebra, prefix + "BoundsSchurDecomposition")
        matrix = approximate_matrix([[2, 1], [0, 3]], precision)
        result = approximate_schur(precision)(matrix)
        assert result.status == algebra.SchurStatus.SUCCESS
        factors = result.data
        assert factors is not None
        assert factors.block_sizes == [1, 1]
        q, t = factors.orthogonal, factors.quasi_triangular
        action, represented = matrix * q, q * t
        for i in range(2):
            for j in range(2):
                assert abs(action[i, j].get_d() - represented[i, j].get_d()) < 1e-8
        leading = factors.leading_invariant_subspace(1, precision)
        assert leading is not None and leading.basis.column_size() == 1
        assert factors.leading_invariant_subspace(0, precision) is None
        reordered = factors.reorder_blocks([1, 0], precision)
        assert reordered is not None
        assert abs(reordered.quasi_triangular[0, 0].get_d() - 3) < 1e-8
        assert abs(factors.quasi_triangular[0, 0].get_d() - 2) < 1e-8
        assert factors.reorder_blocks([0, 0], precision) is None
        scalar = type(matrix[0, 0])
        center, radius = scalar(3, precision), scalar(1, precision) / scalar(2, precision)
        assert factors.blocks_in_real_disk(center, radius, precision) == [1]
        for subspace in (factors.selected_invariant_subspace([1], precision),
                         factors.invariant_subspace_in_real_disk(center, radius, precision)):
            assert subspace is not None
            assert subspace.basis.row_size() == 2
            assert subspace.basis.column_size() == 1
            action = matrix * subspace.basis
            represented = subspace.basis * subspace.restriction
            assert all(abs(action[i, 0].get_d() - represented[i, 0].get_d()) < 1e-8 for i in range(2))
        assert factors.selected_invariant_subspace([], precision) is None

        # A conjugate pair is a complete real Schur block, not two scalar blocks.
        rotation = approximate_matrix([[0, -1], [1, 0]], precision)
        pair = approximate_schur(precision)(rotation)
        assert pair.status == algebra.SchurStatus.SUCCESS and pair.data is not None
        assert pair.data.block_sizes == [2]
        assert pair.data.leading_invariant_subspace(1, precision).basis.column_size() == 2
        candidate = algebra.approximate_invariant_graph_from_schur(matrix, [1], precision)
        assert candidate is not None and abs(candidate[0, 0].get_d() - 1) < 1e-8

        # No validated Schur backend: use the graph proof on the original family.
        point = bounds_matrix([[2, 1], [0, 3]], precision)
        unsupported = validated_schur(precision)(point)
        assert unsupported.status == algebra.SchurStatus.INCONCLUSIVE
        assert unsupported.data is None
        coordinate = algebra.certified_coordinate_invariant_subspace(point, [0], precision)
        assert coordinate is not None and coordinate.coordinates == [0]
        assert algebra.certified_coordinate_invariant_subspace(point, [1], precision) is None
        scalar = type(point[0, 0])
        one = scalar(1, precision)
        fixed = bounds_matrix([[1]], precision)
        certificate = algebra.certified_invariant_graph(point, fixed, precision)
        assert certificate is not None and refines(one, certificate.graph[0, 0])
        assert refines(scalar(3, precision), certificate.restriction[0, 0])
        family = bounds_matrix([[2, 1], [{"-0.0009765625": "0.0009765625"}, 3]], precision)
        assert algebra.certified_invariant_graph(family, fixed, precision) is None
        box = bounds_matrix([[{"0.9375": "1.0625"}]], precision)
        preconditioner = bounds_matrix([[-1]], precision)
        for enclosure in (
            algebra.certified_invariant_graph_near(family, fixed, box, preconditioner, precision),
            algebra.certified_invariant_graph_from_schur(family, [1], box, preconditioner, precision),
            algebra.certified_invariant_graph_from_schur(family, [1], precision),
        ):
            assert enclosure is not None
            assert refines(one, enclosure.graph_enclosure[0, 0])
            assert enclosure.basis_enclosure.row_size() == 2
            assert enclosure.restriction_enclosure.row_size() == 1
            action = family * enclosure.basis_enclosure
            represented = enclosure.basis_enclosure * enclosure.restriction_enclosure
            assert all(refines(scalar(0, precision), action[i, 0] - represented[i, 0])
                       for i in range(2))
        assert algebra.certified_invariant_graph_near(family, fixed, fixed, preconditioner, precision) is None
        assert algebra.certified_invariant_graph_from_schur(family, [], precision) is None
