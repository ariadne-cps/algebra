/***************************************************************************
 *            spectral_submodule.cpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Algebra.
 *
 *  Ariadne Algebra is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Algebra is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file python/bindings/spectral_submodule.cpp
 *  @brief Python access to the C++ spectrum and real/complex eigenbasis APIs.
 */

#include <sstream>
#include <string>
#include <utility>

#include <pybind11/stl.h>

#include "algebra/eigen_decomposition.hpp"
#include "algebra/invariant_subspace.hpp"
#include "algebra/spectrum.hpp"
#include "pybind11.hpp"

using namespace Ariadne;

void invariant_subspace_submodule(pybind11::module& module);

namespace {

template<class X>
void export_complex(pybind11::module& module, const std::string& prefix) {
    using CX = Complex<X>;
    using CM = detail::ComplexMatrix<X>;

    pybind11::class_<CX>(module, (prefix + "Complex").c_str())
        .def(pybind11::init<const X&, const X&>())
        .def("real_part", [](const CX& value) { return value.real_part(); })
        .def("imaginary_part", [](const CX& value) { return value.imaginary_part(); })
        .def("__str__", [](const CX& value) {
            std::ostringstream stream;
            stream << value;
            return stream.str();
        })
        .def("__repr__", [](const CX& value) {
            std::ostringstream stream;
            stream << value;
            return stream.str();
        });

    // The internal complex matrix stores independent Complex<X> elements;
    // returning an element by value retains the original numeric precision.
    pybind11::class_<CM>(module, (prefix + "ComplexMatrix").c_str())
        .def("row_size", &CM::row_size)
        .def("column_size", &CM::column_size)
        .def("__getitem__", [](const CM& matrix, const std::pair<SizeType, SizeType>& index) {
            if (index.first >= matrix.row_size() || index.second >= matrix.column_size()) {
                throw pybind11::index_error();
            }
            return matrix[index.first][index.second];
        });
}

template<class P, class PR>
void export_spectral_solver(pybind11::module& module, const std::string& prefix) {
    using X = FloatType<P, PR>;
    using SD = SpectrumData<P, PR>;
    using SR = SpectrumResult<P, PR>;
    using SS = Spectrum<P, PR>;
    using ED = detail::EigenDecompositionData<P, PR>;
    using CD = detail::ComplexEigenDecompositionData<P, PR>;
    using ER = EigenDecompositionResult<P, PR>;
    using ES = EigenDecomposition<P, PR>;

    pybind11::class_<SD>(module, (prefix + "SpectrumData").c_str())
        .def_readonly("eigenvalues", &SD::eigenvalues);
    pybind11::class_<SR>(module, (prefix + "SpectrumResult").c_str())
        .def_readonly("status", &SR::status)
        .def_readonly("data", &SR::data);
    pybind11::class_<SS>(module, (prefix + "Spectrum").c_str())
        .def(pybind11::init<PR>())
        .def("__call__", [](const SS& solver, const Matrix<X>& input) {
            return solver(input);
        });

    pybind11::class_<ED>(module, (prefix + "RealEigenDecompositionData").c_str())
        .def_readonly("eigenvalues", &ED::eigenvalues)
        .def_readonly("eigenvectors", &ED::eigenvectors)
        .def("diagonal_matrix", &ED::diagonal_matrix)
        .def("inverse_eigenvector_matrix", &ED::inverse_eigenvector_matrix);

    pybind11::class_<CD>(module, (prefix + "ComplexEigenDecompositionData").c_str())
        .def_readonly("eigenvalues", &CD::eigenvalues)
        .def_readonly("eigenvectors", &CD::eigenvectors)
        .def_readonly("inverse_eigenvectors", &CD::inverse_eigenvectors);

    pybind11::class_<ER>(module, (prefix + "EigenDecompositionResult").c_str())
        .def_readonly("status", &ER::status)
        .def_property_readonly("data", [](const ER& result) -> pybind11::object {
            if (const auto* real = result.real_data()) {
                return pybind11::cast(*real);
            }
            if (const auto* complex = result.complex_data()) {
                return pybind11::cast(*complex);
            }
            return pybind11::none();
        })
        .def("real_data", &ER::real_data, pybind11::return_value_policy::reference_internal)
        .def("complex_data", &ER::complex_data, pybind11::return_value_policy::reference_internal);

    pybind11::class_<ES>(module, (prefix + "EigenDecomposition").c_str())
        .def(pybind11::init<PR>())
        .def("__call__", [](const ES& solver, const Matrix<X>& input) {
            return solver(input);
        });
}

template<class PR>
void export_certified_spectral_subspace(pybind11::module& module, const std::string& prefix) {
    using X = FloatBounds<PR>;
    using D = CertifiedSpectralSubspaceData<PR>;
    pybind11::class_<D>(module, (prefix + "CertifiedSpectralSubspaceData").c_str())
        .def_readonly("graph", &D::graph)
        .def_property_readonly("graph_enclosure", [](const D& data) { return data.graph.graph_enclosure; })
        .def_readonly("coordinate_order", &D::coordinate_order)
        .def_readonly("basis_enclosure", &D::basis_enclosure)
        .def_property_readonly("restriction_enclosure", [](const D& data) { return data.graph.restriction_enclosure; })
        .def_readonly("quotient_enclosure", &D::quotient_enclosure)
        .def_readonly("inside_eigenvalues", &D::inside_eigenvalues)
        .def_readonly("outside_eigenvalues", &D::outside_eigenvalues);
    module.def("certified_spectral_subspace_from_schur",
               [](const Matrix<X>& A, const std::vector<SizeType>& blocks,
                  const X& center, const X& radius, PR precision) {
                   return certified_spectral_subspace_from_schur(A, blocks, center, radius, precision);
               });
    using B = CertifiedSpectralDecompositionData<PR>;
    pybind11::class_<B>(module, (prefix + "CertifiedSpectralDecompositionData").c_str())
        .def_readonly("subspace", &B::subspace)
        .def_readonly("sylvester_enclosure", &B::sylvester_enclosure)
        .def_readonly("complementary_basis_enclosure", &B::complementary_basis_enclosure)
        .def_readonly("basis_enclosure", &B::basis_enclosure)
        .def_readonly("inverse_basis_enclosure", &B::inverse_basis_enclosure);
    module.def("certified_spectral_decomposition_from_schur",
               [](const Matrix<X>& A, const std::vector<SizeType>& blocks,
                  const X& center, const X& radius, PR precision) {
                   return certified_spectral_decomposition_from_schur(A, blocks, center, radius, precision);
               });
    using C = CertifiedSpectralClustersData<PR>;
    pybind11::class_<C>(module, (prefix + "CertifiedSpectralClustersData").c_str())
        .def_readonly("restrictions", &C::restrictions)
        .def_readonly("eigenvalues", &C::eigenvalues)
        .def_readonly("basis_enclosure", &C::basis_enclosure)
        .def_readonly("inverse_basis_enclosure", &C::inverse_basis_enclosure);
    module.def("certified_spectral_clusters_from_schur",
               [](const Matrix<X>& A, const std::vector<std::pair<X, X>>& disks, PR precision) {
                   return certified_spectral_clusters_from_schur(A, disks, precision);
               });
}

} // namespace

/** @brief Export full eigenvalue/eigenvector APIs for DP/MP approximate and validated arithmetic. */
void spectral_submodule(pybind11::module& module) {
    pybind11::enum_<SpectralStatus>(module, "SpectralStatus")
        .value("SUCCESS", SpectralStatus::SUCCESS)
        .value("INCONCLUSIVE", SpectralStatus::INCONCLUSIVE)
        .value("UNSUPPORTED_DIMENSION", SpectralStatus::UNSUPPORTED_DIMENSION);

    pybind11::enum_<EigenDecompositionStatus>(module, "EigenDecompositionStatus")
        .value("SUCCESS", EigenDecompositionStatus::SUCCESS)
        .value("INCONCLUSIVE", EigenDecompositionStatus::INCONCLUSIVE)
        .value("UNSUPPORTED_DIMENSION", EigenDecompositionStatus::UNSUPPORTED_DIMENSION);

    invariant_subspace_submodule(module);

    export_complex<FloatDPApproximation>(module, "FloatDPApproximation");
    export_complex<FloatDPBounds>(module, "FloatDPBounds");
    export_complex<FloatMPApproximation>(module, "FloatMPApproximation");
    export_complex<FloatMPBounds>(module, "FloatMPBounds");

    export_spectral_solver<ApproximateTag, DoublePrecision>(module, "FloatDPApproximation");
    export_spectral_solver<ValidatedTag, DoublePrecision>(module, "FloatDPBounds");
    export_spectral_solver<ApproximateTag, MultiplePrecision>(module, "FloatMPApproximation");
    export_spectral_solver<ValidatedTag, MultiplePrecision>(module, "FloatMPBounds");
    export_certified_spectral_subspace<DoublePrecision>(module, "FloatDPBounds");
    export_certified_spectral_subspace<MultiplePrecision>(module, "FloatMPBounds");
}
