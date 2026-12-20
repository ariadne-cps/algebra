/***************************************************************************
 *            fixed_differential_submodule.cpp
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

/** @file fixed_differential_submodule.cpp
 *  @brief Python bindings for fixed-order multivariate scalar differentials.
 */

#include "algebra/differential.hpp"
#include "algebra/fixed_differential.hpp"
#include "algebra/fixed_univariate_differential.hpp"

#include "differential-utilities.hpp"

using namespace Ariadne;

namespace {

template<class D, class U, class X>
void export_fixed_multivariate(pybind11::module& module, const char* family) {
    using PR = typename X::PrecisionType;
    const auto name = python_template_class_name<X>(family);
    pybind11::class_<D> cls(module, name.c_str());
    define_fixed_differential<D, X>(module, cls);
    cls.def(pybind11::init<SizeType, PR>(), pybind11::arg("argument_size"), pybind11::arg("precision"));
    cls.def(pybind11::init<const X&, const Covector<X>&>(), pybind11::arg("value"), pybind11::arg("gradient"));
    cls.def_static("constant", &D::constant, pybind11::arg("argument_size"), pybind11::arg("value"));
    cls.def_static("variable", [](SizeType as, const X& value, SizeType j) {
        if (j >= as) {
            throw pybind11::index_error("differential variable index out of range");
        }
        return D::variable(as, value, j); }, pybind11::arg("argument_size"), pybind11::arg("value"), pybind11::arg("index"));
    cls.def("gradient", [](const D& d) { return Covector<X>(d.gradient()); });
    cls.def("gradient", [](const D& d, SizeType j) {
        if (j >= d.argument_size()) {
            throw pybind11::index_error("gradient index out of range");
        }
        return X(d.gradient(j));
    });
    cls.def("__getitem__", [](const D& d, const MultiIndex& index) {
        if (index.number_of_variables() != d.argument_size() || index.degree() > d.degree()) {
            throw pybind11::index_error("multi-index outside differential shape");
        }
        return X(d[index]);
    });
    if constexpr (Same<D, SecondDifferential<X>>) {
        cls.def(pybind11::init<const X&, const Covector<X>&, const Matrix<X>&>(),
                pybind11::arg("value"), pybind11::arg("gradient"), pybind11::arg("half_hessian"));
        cls.def("hessian", [](const D& d) { return d.hessian(); });
    }
    module.def("compose", [](const U& f, const D& g) { return compose(f, g); });
}

/** @brief Export a vector of fixed-order jets with consistent characteristics. */
template<class D, class X>
void export_fixed_vector(pybind11::module& module, const char* family) {
    using DV = Vector<D>;
    using PR = typename X::PrecisionType;
    const auto name = python_template_class_name<X>(family);
    pybind11::class_<DV> cls(module, name.c_str());
    cls.def(pybind11::init<DV>());
    cls.def(pybind11::init<SizeType, SizeType, PR>(), pybind11::arg("result_size"),
            pybind11::arg("argument_size"), pybind11::arg("precision"));
    cls.def(pybind11::init([](const List<D>& entries) {
                if (entries.size() == 0u) {
                    throw pybind11::value_error("empty list requires explicit vector characteristics");
                }
                const D& first = entries[0];
                DV result(entries.size(), first);
                for (SizeType i = 0u; i < entries.size(); ++i) {
                    if (entries[i].argument_size() != first.argument_size() ||
                        entries[i].value().precision() != first.value().precision()) {
                        throw pybind11::value_error("differential vector characteristics must match");
                    }
                    result.set(i, entries[i]);
                }
                return result;
            }),
            pybind11::arg("entries"));
    cls.def("__len__", &DV::size);
    cls.def("size", &DV::size);
    cls.def("result_size", &DV::result_size);
    cls.def("argument_size", &DV::argument_size);
    cls.def("degree", &DV::degree);
    cls.def("value", &DV::value);
    cls.def("jacobian", &DV::jacobian);
    cls.def("__getitem__", [](const DV& v, SizeType i) {
        if (i >= v.size()) {
            throw pybind11::index_error("differential vector index out of range");
        }
        return D(v[i]);
    });
    cls.def("__setitem__", [](DV& v, SizeType i, const D& d) {
        if (i >= v.size()) {
            throw pybind11::index_error("differential vector index out of range");
        }
        if (d.argument_size() != v.argument_size() ||
            d.value().precision() != v[i].value().precision()) {
            throw pybind11::value_error("differential vector characteristics must match");
        }
        v.set(i, d);
    });
    cls.def_static("variables", &D::variables);
    module.def("value", [](const DV& v) { return v.value(); });
    module.def("jacobian", [](const DV& v) { return v.jacobian(); });
}

template<class X>
void export_fixed_multivariate_family(pybind11::module& module) {
    export_fixed_multivariate<FirstDifferential<X>, UnivariateFirstDifferential<X>, X>(module, "FirstDifferential");
    export_fixed_multivariate<SecondDifferential<X>, UnivariateSecondDifferential<X>, X>(module, "SecondDifferential");
    export_fixed_vector<FirstDifferential<X>, X>(module, "FirstDifferentialVector");
    export_fixed_vector<SecondDifferential<X>, X>(module, "SecondDifferentialVector");
}

} // namespace

void fixed_differential_submodule(pybind11::module& module) {
    export_fixed_multivariate_family<FloatDPApproximation>(module);
    export_fixed_multivariate_family<FloatDPBounds>(module);
    export_fixed_multivariate_family<FloatMPApproximation>(module);
    export_fixed_multivariate_family<FloatMPBounds>(module);
}
