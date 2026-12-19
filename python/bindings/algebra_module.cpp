/***************************************************************************
 *            algebra_module.cpp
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

#include "pybind11.hpp"

void algebra_submodule(pybind11::module& module);
void linear_algebra_submodule(pybind11::module& module);
void spectral_submodule(pybind11::module& module);
void matrix_functions_submodule(pybind11::module& module);
void polynomial_submodule(pybind11::module& module);
void differentiation_submodule(pybind11::module& module);
void fixed_univariate_differential_submodule(pybind11::module& module);
void fixed_differential_submodule(pybind11::module& module);
void graded_submodule(pybind11::module& module);
void nested_graded_submodule(pybind11::module& module);

void algebra_module(pybind11::module& module) {
    algebra_submodule(module);
    linear_algebra_submodule(module);
    spectral_submodule(module);
    matrix_functions_submodule(module);
    polynomial_submodule(module);
    differentiation_submodule(module);
    fixed_univariate_differential_submodule(module);
    fixed_differential_submodule(module);
    graded_submodule(module);
    nested_graded_submodule(module);
}
