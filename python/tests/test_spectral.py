#!/usr/bin/python3
"""C++/Python spectral API parity at double and multiple precision."""

from pyariadne_algebra import (
    DoublePrecision,
    EigenDecompositionStatus,
    MultiplePrecision,
    SpectralStatus,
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

        # No validated complex eigenbasis may be fabricated from a real Schur
        # approximation; a real-only certificate for this rotation is absent.
        not_certified = validated_eigen(precision)(
            validated_matrix([[0, -1], [1, 0]], precision)
        )
        assert not_certified.status != EigenDecompositionStatus.SUCCESS
        assert not_certified.real_data() is None
        assert not_certified.complex_data() is None
