/***************************************************************************
 *            fixed_univariate_differential_submodule.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Algebra. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file fixed_univariate_differential_submodule.cpp
 *  @brief Python bindings for fixed-order univariate scalar differentials.
 */

#include "algebra/differential.hpp"
#include "algebra/fixed_differential.hpp"
#include "algebra/fixed_univariate_differential.hpp"

#include "differential-utilities.hpp"

using namespace Ariadne;

namespace {

template<class D, class X>
void export_fixed_univariate(pybind11::module& module, const char* family) {
    using PR = typename X::PrecisionType;
    const auto name = python_template_class_name<X>(family);
    pybind11::class_<D> cls(module, name.c_str());
    define_fixed_differential<D, X>(module, cls);
    cls.def(pybind11::init<PR>(), pybind11::arg("precision"));
    cls.def(pybind11::init<const X&>(), pybind11::arg("value"));
    cls.def(pybind11::init<const X&, const X&>(), pybind11::arg("value"), pybind11::arg("gradient"));
    cls.def(pybind11::init<const Series<X>&>(), pybind11::arg("series"));
    cls.def_static("constant", &D::constant, pybind11::arg("value"));
    cls.def_static("variable", &D::variable, pybind11::arg("value"));
    cls.def("gradient", [](const D& d) { return X(d.gradient()); });
    if constexpr (Same<D, UnivariateSecondDifferential<X>>) {
        cls.def(pybind11::init<const X&, const X&, const X&>(),
                pybind11::arg("value"), pybind11::arg("gradient"), pybind11::arg("half_hessian"));
        cls.def("hessian", [](const D& d) { return d.hessian(); });
        cls.def("half_hessian", [](const D& d) { return X(d.half_hessian()); });
    }
    module.def("compose", [](const D& f, const D& g) { return compose(f, g); });
}

template<class X>
void export_fixed_univariate_family(pybind11::module& module) {
    export_fixed_univariate<UnivariateFirstDifferential<X>, X>(module, "UnivariateFirstDifferential");
    export_fixed_univariate<UnivariateSecondDifferential<X>, X>(module, "UnivariateSecondDifferential");
}

} // namespace

void fixed_univariate_differential_submodule(pybind11::module& module) {
    export_fixed_univariate_family<FloatDPApproximation>(module);
    export_fixed_univariate_family<FloatDPBounds>(module);
    export_fixed_univariate_family<FloatMPApproximation>(module);
    export_fixed_univariate_family<FloatMPBounds>(module);
}
