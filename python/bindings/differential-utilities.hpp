/***************************************************************************
 *            differential-utilities.hpp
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

/** @file differential-utilities.hpp
 *  @brief Shared Python binding helpers for differential objects.
 */
#ifndef ARIADNE_PYTHON_DIFFERENTIAL_UTILITIES_HPP
#define ARIADNE_PYTHON_DIFFERENTIAL_UTILITIES_HPP

#include "algebra-utilities.hpp"

namespace Ariadne {

/** @brief Export strict local branch operations for native and generic scalar operands. */
template<class D, class X>
void define_differential_lattice(pybind11::module& module, pybind11::class_<D>& differential_class) {
    module.def("abs", [](const D& a) { return abs(a); });
    differential_class.def("__abs__", [](const D& a) { return abs(a); });
    module.def("min", [](const D& a, const D& b) { return min(a, b); });
    module.def("max", [](const D& a, const D& b) { return max(a, b); });
    module.def("min", [](const D& a, const X& b) { return min(a, b); });
    module.def("min", [](const X& a, const D& b) { return min(a, b); });
    module.def("max", [](const D& a, const X& b) { return max(a, b); });
    module.def("max", [](const X& a, const D& b) { return max(a, b); });
    if constexpr (HasGenericType<X>) {
        using Y = typename X::GenericType;
        if constexpr (!Same<X, Y>) {
            module.def("min", [](const D& a, const Y& b) { return min(a, b); });
            module.def("min", [](const Y& a, const D& b) { return min(a, b); });
            module.def("max", [](const D& a, const Y& b) { return max(a, b); });
            module.def("max", [](const Y& a, const D& b) { return max(a, b); });
        }
    }
}

/** @brief Export arithmetic and common accessors for a fixed scalar jet. */
template<class D, class X>
void define_fixed_differential(pybind11::module& module, pybind11::class_<D>& cls) {
    cls.def(pybind11::init<D>());
    cls.def("argument_size", &D::argument_size);
    cls.def("degree", &D::degree);
    cls.def("value", [](const D& d) { return X(d.value()); });
    cls.def("set_value", &D::set_value);
    cls.def("clear", &D::clear);
    cls.def("__str__", &__cstr__<D>);
    cls.def("__repr__", &__cstr__<D>);
    define_elementary_algebra<D, X>(module, cls);
    define_differential_lattice<D, X>(module, cls);
    using Y = typename X::GenericType;
    if constexpr (!Same<X, Y>) {
        define_mixed_arithmetic<D, Y>(module, cls);
    }
    cls.def("__pow__", [](const D& d, Int n) { return pow(d, n); }, pybind11::is_operator());
}

} // namespace Ariadne

#endif // ARIADNE_PYTHON_DIFFERENTIAL_UTILITIES_HPP
