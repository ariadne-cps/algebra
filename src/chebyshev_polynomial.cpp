/***************************************************************************
 *            chebyshev_polynomial.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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

/*
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Library General Public License for more detai1ls.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

#include "algebra/chebyshev_polynomial.tpl.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

template class ChebyshevPolynomial<UniIndex, FloatDPApproximation>;
template class ChebyshevPolynomial<UniIndex, FloatMPApproximation>;

template class ChebyshevPolynomial<MultiIndex, FloatDPApproximation>;
template class ChebyshevPolynomial<MultiIndex, FloatMPApproximation>;

template class ChebyshevPolynomial<UniIndex, FloatDPBounds>;
template class ChebyshevPolynomial<UniIndex, FloatMPBounds>;
template class ChebyshevPolynomial<MultiIndex, FloatDPBounds>;
template class ChebyshevPolynomial<MultiIndex, FloatMPBounds>;

// Native directed-interval coefficients, using the same kernels as Bounds.
template class ChebyshevPolynomial<UniIndex, FloatDPUpperInterval>;
template class ChebyshevPolynomial<UniIndex, FloatMPUpperInterval>;
template class ChebyshevPolynomial<MultiIndex, FloatDPUpperInterval>;
template class ChebyshevPolynomial<MultiIndex, FloatMPUpperInterval>;

} // namespace Ariadne
