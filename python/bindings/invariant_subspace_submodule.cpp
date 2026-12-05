/***************************************************************************
 *            invariant_subspace_submodule.cpp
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

/** @file python/bindings/invariant_subspace_submodule.cpp
 *  @brief Python access to real Schur factors and invariant graph certificates.
 */

#include <string>
#include <vector>

#include <pybind11/stl.h>

#include "algebra/invariant_subspace.hpp"
#include "algebra/schur_decomposition.hpp"
#include "pybind11.hpp"

using namespace Ariadne;

namespace {

//! \brief Expose Schur factors without promoting approximate results to certificates.
template<class P, class PR>
void export_schur(pybind11::module& module, const std::string& prefix) {
    using X = FloatType<P, PR>;
    using I = SchurInvariantSubspaceData<P, PR>;
    using D = SchurDecompositionData<P, PR>;
    using R = SchurDecompositionResult<P, PR>;
    using S = SchurDecomposition<P, PR>;
    pybind11::class_<I>(module, (prefix + "SchurInvariantSubspaceData").c_str())
        .def_readonly("basis", &I::basis)
        .def_readonly("restriction", &I::restriction);
    pybind11::class_<D>(module, (prefix + "SchurDecompositionData").c_str())
        .def_readonly("orthogonal", &D::orthogonal)
        .def_readonly("quasi_triangular", &D::quasi_triangular)
        .def_readonly("block_sizes", &D::block_sizes)
        .def("leading_invariant_subspace", &D::leading_invariant_subspace,
             pybind11::arg("block_count"), pybind11::arg("precision"))
        .def("reorder_blocks", &D::reorder_blocks,
             pybind11::arg("block_order"), pybind11::arg("precision"))
        .def("selected_invariant_subspace", &D::selected_invariant_subspace,
             pybind11::arg("selected_blocks"), pybind11::arg("precision"))
        .def("blocks_in_real_disk", &D::blocks_in_real_disk,
             pybind11::arg("center"), pybind11::arg("radius"), pybind11::arg("precision"))
        .def("invariant_subspace_in_real_disk", &D::invariant_subspace_in_real_disk,
             pybind11::arg("center"), pybind11::arg("radius"), pybind11::arg("precision"));
    pybind11::class_<R>(module, (prefix + "SchurDecompositionResult").c_str())
        .def_readonly("status", &R::status)
        .def_readonly("data", &R::data);
    pybind11::class_<S>(module, (prefix + "SchurDecomposition").c_str())
        .def(pybind11::init<PR>(), pybind11::arg("precision"))
        .def("__call__", [](const S& solver, const Matrix<X>& input) { return solver(input); },
             pybind11::arg("matrix"));
}

//! \brief Expose the public graph operations, including supplied-box and automatic proofs.
template<class PR>
void export_invariant_graphs(pybind11::module& module, const std::string& prefix) {
    using X = FloatBounds<PR>;
    using AX = FloatApproximation<PR>;
    using C = CertifiedCoordinateInvariantSubspaceData<PR>;
    using G = CertifiedInvariantGraphData<PR>;
    using E = CertifiedInvariantGraphEnclosureData<PR>;
    pybind11::class_<C>(module, (prefix + "CertifiedCoordinateInvariantSubspaceData").c_str())
        .def_readonly("basis", &C::basis)
        .def_readonly("restriction", &C::restriction)
        .def_readonly("coordinates", &C::coordinates);
    pybind11::class_<G>(module, (prefix + "CertifiedInvariantGraphData").c_str())
        .def_readonly("basis", &G::basis)
        .def_readonly("restriction", &G::restriction)
        .def_readonly("graph", &G::graph);
    pybind11::class_<E>(module, (prefix + "CertifiedInvariantGraphEnclosureData").c_str())
        .def_readonly("graph_enclosure", &E::graph_enclosure)
        .def_readonly("basis_enclosure", &E::basis_enclosure)
        .def_readonly("restriction_enclosure", &E::restriction_enclosure);
    module.def("certified_coordinate_invariant_subspace",
        [](const Matrix<X>& input, const std::vector<SizeType>& coordinates, PR precision) {
            return certified_coordinate_invariant_subspace(input, coordinates, precision);
        }, pybind11::arg("matrix"), pybind11::arg("coordinates"), pybind11::arg("precision"));
    module.def("certified_invariant_graph",
        [](const Matrix<X>& input, const Matrix<X>& graph, PR precision) {
            return certified_invariant_graph(input, graph, precision);
        }, pybind11::arg("matrix"), pybind11::arg("graph"), pybind11::arg("precision"));
    module.def("certified_invariant_graph_near",
        [](const Matrix<X>& input, const Matrix<X>& center, const Matrix<X>& box,
           const Matrix<X>& preconditioner, PR precision) {
            return certified_invariant_graph_near(input, center, box, preconditioner, precision);
        }, pybind11::arg("matrix"), pybind11::arg("graph_center"), pybind11::arg("graph_box"),
           pybind11::arg("preconditioner"), pybind11::arg("precision"));
    module.def("approximate_invariant_graph_from_schur",
        [](const Matrix<AX>& input, const std::vector<SizeType>& blocks, PR precision) {
            return approximate_invariant_graph_from_schur(input, blocks, precision);
        }, pybind11::arg("matrix"), pybind11::arg("selected_blocks"), pybind11::arg("precision"));
    module.def("certified_invariant_graph_from_schur",
        [](const Matrix<X>& input, const std::vector<SizeType>& blocks,
           const Matrix<X>& box, const Matrix<X>& preconditioner, PR precision) {
            return certified_invariant_graph_from_schur(input, blocks, box, preconditioner, precision);
        }, pybind11::arg("matrix"), pybind11::arg("selected_blocks"), pybind11::arg("graph_box"),
           pybind11::arg("preconditioner"), pybind11::arg("precision"));
    module.def("certified_invariant_graph_from_schur",
        [](const Matrix<X>& input, const std::vector<SizeType>& blocks, PR precision) {
            return certified_invariant_graph_from_schur(input, blocks, precision);
        }, pybind11::arg("matrix"), pybind11::arg("selected_blocks"), pybind11::arg("precision"));
}

} // namespace

//! \brief Register Schur and invariant graph types before spectral partition result types.
void invariant_subspace_submodule(pybind11::module& module) {
    pybind11::enum_<SchurStatus>(module, "SchurStatus")
        .value("SUCCESS", SchurStatus::SUCCESS)
        .value("INCONCLUSIVE", SchurStatus::INCONCLUSIVE)
        .value("UNSUPPORTED_DIMENSION", SchurStatus::UNSUPPORTED_DIMENSION);
    export_schur<ApproximateTag, DoublePrecision>(module, "FloatDPApproximation");
    export_schur<ValidatedTag, DoublePrecision>(module, "FloatDPBounds");
    export_schur<ApproximateTag, MultiplePrecision>(module, "FloatMPApproximation");
    export_schur<ValidatedTag, MultiplePrecision>(module, "FloatMPBounds");
    export_invariant_graphs<DoublePrecision>(module, "FloatDPBounds");
    export_invariant_graphs<MultiplePrecision>(module, "FloatMPBounds");
}
