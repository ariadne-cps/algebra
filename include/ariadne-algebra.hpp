/***************************************************************************
 *            ariadne-algebra.hpp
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

/** @file ariadne-algebra.hpp
 *  @brief Umbrella header for Ariadne algebraic structures, polynomials, and differential operations.
 */
#ifndef ARIADNE_ARIADNE_ALGEBRA_HPP
#define ARIADNE_ARIADNE_ALGEBRA_HPP

// Include Spectrum before other algebra headers: the dependent alias
// TranscendentalType in numeric/complex.hpp is also declared in
// numeric/operators.hpp, and intervening sin overloads make GCC reject it.
#include "algebra/algebra.hpp"
#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/covector.hpp"
#include "algebra/declarations.hpp"
#include "algebra/determinant.hpp"
#include "algebra/diagonal_matrix.hpp"
#include "algebra/differential.hpp"
#include "algebra/eigen_decomposition.hpp"
#include "algebra/expansion.hpp"
#include "algebra/fixed_differential.hpp"
#include "algebra/fixed_univariate_differential.hpp"
#include "algebra/graded.hpp"
#include "algebra/invariant_subspace.hpp"
#include "algebra/matrix.hpp"
#include "algebra/matrix_exponential.hpp"
#include "algebra/matrix_phi_functions.hpp"
#include "algebra/matrix_semigroup.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/schur_decomposition.hpp"
#include "algebra/series.hpp"
#include "algebra/spectrum.hpp"
#include "algebra/sweeper.hpp"
#include "algebra/symmetric_matrix.hpp"
#include "algebra/univariate_differential.hpp"
#include "algebra/validated_root_contractors.hpp"
#include "algebra/vector.hpp"

#include "ariadne-interval.hpp"

#endif
