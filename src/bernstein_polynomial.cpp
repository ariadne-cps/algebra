/***************************************************************************
 *            bernstein_polynomial.cpp
 *
 *  Copyright  2026  Luca Geretti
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

/** @file bernstein_polynomial.cpp
 *  @brief Library instantiations of the native Bernstein representation.
 */
#include "algebra/bernstein_polynomial.tpl.hpp"

namespace Ariadne {

template class UnivariateBernsteinPolynomial<FloatDPApproximation>;
template class UnivariateBernsteinPolynomial<FloatMPApproximation>;
template class UnivariateBernsteinPolynomial<FloatDPBounds>;
template class UnivariateBernsteinPolynomial<FloatMPBounds>;

template class MultivariateBernsteinPolynomial<FloatDPApproximation>;
template class MultivariateBernsteinPolynomial<FloatMPApproximation>;
template class MultivariateBernsteinPolynomial<FloatDPBounds>;
template class MultivariateBernsteinPolynomial<FloatMPBounds>;

} // namespace Ariadne
