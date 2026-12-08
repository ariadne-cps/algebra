/***************************************************************************
 *            sweeper.cpp
 *
 *  Copyright  2010-20  Pieter Collins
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
 *  along with Ariadne Algebra.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "algebra/sweeper.hpp"

#include "algebra/sweeper.tpl.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

template class SweeperBase<FloatDP>;
template class SweeperBase<FloatMP>;

template class RelativeSweeperBase<FloatDP>;
template class RelativeSweeperBase<FloatMP>;
template class ErrorBudgetSweeper<FloatDP>;
template class ErrorBudgetSweeper<FloatMP>;
template class GradedPolicySweeper<FloatDP>;
template class GradedPolicySweeper<FloatMP>;

} // namespace Ariadne
