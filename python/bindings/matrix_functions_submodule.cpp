/***************************************************************************
 *            matrix_functions_submodule.cpp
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

/** @file python/bindings/matrix_functions_submodule.cpp
 *  @brief Python access to matrix functions and logarithmic semigroup bounds.
 */

#include <string>

#include <pybind11/stl.h>

#include "algebra/matrix_exponential.hpp"
#include "algebra/matrix_phi_functions.hpp"
#include "algebra/matrix_semigroup.hpp"
#include "pybind11.hpp"

using namespace Ariadne;

namespace {

//! \brief Export matrix function solvers and their result types.
//! \details Preserve the C++ arithmetic paradigm and precision;
//! unsuccessful computations expose None instead of fabricated data.
template<class P, class PR>
void export_matrix_functions(pybind11::module& module, const std::string& prefix) {
    using X = FloatType<P, PR>;
    using ES = MatrixExponential<P, PR>;
    using ER = MatrixExponentialResult<P, PR>;
    using PS = MatrixPhiFunctions<P, PR>;
    using FR = MatrixPhiFunctionsResult<P, PR>;

    pybind11::class_<ER>(module, (prefix + "MatrixExponentialResult").c_str())
        .def_readonly("status", &ER::status)
        .def_readonly("data", &ER::data);
    pybind11::class_<ES>(module, (prefix + "MatrixExponential").c_str())
        .def(pybind11::init<PR>(), pybind11::arg("precision"))
        .def("__call__", [](const ES& solver, const Matrix<X>& input) {
            return solver(input);
        }, pybind11::arg("matrix"));

    pybind11::class_<FR>(module, (prefix + "MatrixPhiFunctionsResult").c_str())
        .def_readonly("status", &FR::status)
        .def_readonly("data", &FR::data);
    pybind11::class_<PS>(module, (prefix + "MatrixPhiFunctions").c_str())
        .def(pybind11::init<PR>())
        .def(pybind11::init<PR, MatrixPhiFunctionsMethod>(),
             pybind11::arg("precision"), pybind11::arg("method"))
        .def("method", &PS::method)
        .def("__call__", [](const PS& solver, const Matrix<X>& input, unsigned maximum_order) {
            return solver(input, maximum_order);
        }, pybind11::arg("matrix"), pybind11::arg("maximum_order"));

    module.def("log_norm", [](const Matrix<X>& input) {
        return log_norm(input);
    }, pybind11::arg("matrix"), "Infinity logarithmic matrix norm.");
    module.def("log_norm_1", [](const Matrix<X>& input) {
        return log_norm_1(input);
    }, pybind11::arg("matrix"), "One-norm logarithmic matrix norm.");
    module.def("weighted_log_norm", [](const Matrix<X>& input, const Vector<typename X::RawType>& weights) {
        return weighted_log_norm(input, weights);
    }, pybind11::arg("matrix"), pybind11::arg("weights"),
        "Logarithmic norm in the infinity norm weighted by positive point weights.");
}

//! \brief Export certified Euclidean measures and semigroup estimates.
//! \details The one-sided upper-bound type is preserved, rather than
//! presenting a certified majorant as an exact logarithmic norm.
template<class PR>
void export_semigroup_bounds(pybind11::module& module) {
    using X = FloatBounds<PR>;
    using U = FloatUpperBound<PR>;
    module.def("log_norm_2_upper", [](const Matrix<X>& input, unsigned refinement_steps) {
        return log_norm_2_upper(input, refinement_steps);
    }, pybind11::arg("matrix"), pybind11::arg("refinement_steps") = 24u,
        "Certified upper bound of the Euclidean logarithmic matrix norm.");
    module.def("semigroup_bound", [](const U& mu, const X& time) {
        return semigroup_bound(mu, time);
    }, pybind11::arg("mu"), pybind11::arg("time"),
        "Certified upper bound of the semigroup operator norm.");
    module.def("semigroup_integral_bound", [](const U& mu, const X& time) {
        return semigroup_integral_bound(mu, time);
    }, pybind11::arg("mu"), pybind11::arg("time"),
        "Certified upper bound of the integrated semigroup operator norm.");
}

} // namespace

//! \brief Register matrix functions and semigroup primitives after the numeric and matrix types.
void matrix_functions_submodule(pybind11::module& module) {
    pybind11::enum_<MatrixExponentialStatus>(module, "MatrixExponentialStatus")
        .value("SUCCESS", MatrixExponentialStatus::SUCCESS)
        .value("INCONCLUSIVE", MatrixExponentialStatus::INCONCLUSIVE)
        .value("UNSUPPORTED_DIMENSION", MatrixExponentialStatus::UNSUPPORTED_DIMENSION);

    pybind11::enum_<MatrixPhiFunctionsMethod>(module, "MatrixPhiFunctionsMethod")
        .value("AUGMENTED", MatrixPhiFunctionsMethod::AUGMENTED)
        .value("DIRECT", MatrixPhiFunctionsMethod::DIRECT);

    export_matrix_functions<ApproximateTag, DoublePrecision>(module, "FloatDPApproximation");
    export_matrix_functions<ValidatedTag, DoublePrecision>(module, "FloatDPBounds");
    export_matrix_functions<ApproximateTag, MultiplePrecision>(module, "FloatMPApproximation");
    export_matrix_functions<ValidatedTag, MultiplePrecision>(module, "FloatMPBounds");
    export_semigroup_bounds<DoublePrecision>(module);
    export_semigroup_bounds<MultiplePrecision>(module);
}
