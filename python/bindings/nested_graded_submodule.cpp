/***************************************************************************
 *            nested_graded_submodule.cpp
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

/** @file nested_graded_submodule.cpp
 *  @brief Python bindings for graded jets with differential coefficients.
 */

#include "graded-utilities.hpp"

void nested_graded_submodule(pybind11::module& module) {
    export_graded<Differential<FloatDPApproximation>>(module);
    export_graded<Differential<FloatDPBounds>>(module);
    export_graded<Differential<FloatMPApproximation>>(module);
    export_graded<Differential<FloatMPBounds>>(module);
}
