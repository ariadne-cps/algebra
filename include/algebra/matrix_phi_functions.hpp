/***************************************************************************
 *            algebra/matrix_phi_functions.hpp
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

/** @file algebra/matrix_phi_functions.hpp
 *  @brief Approximate and validated matrix phi functions via an augmented exponential.
 */
#ifndef ARIADNE_MATRIX_PHI_FUNCTIONS_HPP
#define ARIADNE_MATRIX_PHI_FUNCTIONS_HPP

#include <limits>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

#include "algebra/matrix_exponential.hpp"

namespace Ariadne {

//! \brief Result of a simultaneous computation of matrix phi functions.
//! \details On SUCCESS, data contains phi_0(A), ..., phi_p(A), in
//! ascending order. For ValidatedTag, all matrices enclose the
//! corresponding function of every coherent point matrix in the input.
//! No joint dependency representation across entries or orders is implied.
template<class P, class PR>
struct MatrixPhiFunctionsResult {
    MatrixExponentialStatus status;                        //!< Computation outcome.
    std::optional<std::vector<Matrix<FloatType<P, PR>>>> data; //!< Matrices indexed by order.
};

//! \brief Compute matrix phi functions without inverting the argument.
//! \details The entire functions used by exponential integrators are
//! \f[
//! \varphi_k(A)=\sum_{j=0}^{\infty}\frac{A^j}{(j+k)!},
//! \qquad k\geq0.
//! \f]
//! In particular, phi_0(A)=exp(A) and phi_k(0)=I/k!.
//! Form the block matrix M of order (p+1)n with M_00=A,
//! M_(i,i+1)=I for i=0,...,p-1, and all other blocks zero.
//! The (0,k) block of M^j equals A^(j-k) for j>=k and is zero
//! otherwise (including the identity term for k=0).
//! Summing the exponential series therefore gives
//! \f[ (\exp M)_{0k}=\varphi_k(A),\quad 0\leq k\leq p. \f]
//! This identity is valid for singular, defective, and nonnormal A.
//! MatrixExponential supplies the approximate or outward-rounded
//! exponential of the augmented matrix; block extraction preserves
//! its entrywise enclosure guarantee. Order zero delegates directly
//! to MatrixExponential. The input is converted to the requested
//! precision, outward in ValidatedTag.
//!
//! This is a reference implementation, not a structure-exploiting
//! action algorithm: the dense augmented exponential has cubic cost
//! in (p+1)n per matrix multiplication and quadratic storage.
//! Large orders can be expensive; use only the orders required by
//! the integrator. SUCCESS promises finite data, not a final accuracy
//! or enclosure-width tolerance. Allocation failures propagate.
//!
//! \par Mathematical and algorithmic reference
//! - A. H. Al-Mohy and N. J. Higham, "Computing the Action of the
//!   Matrix Exponential, with an Application to Exponential Integrators",
//!   SIAM J. Sci. Comput. 33(2), 488-511 (2011), Section 2,
//!   https://doi.org/10.1137/100788860.
//!   The block identity above is the full-matrix analogue of their
//!   augmented exponential for linear combinations of phi actions;
//!   their action algorithm and backward-error selection are not used.
//! \see MatrixExponential for the validated exponential backend.
template<class P, class PR>
class MatrixPhiFunctions {
  public:
    using X = FloatType<P, PR>;                       //!< Scalar arithmetic type.
    using ResultType = MatrixPhiFunctionsResult<P, PR>; //!< Result and status.

    //! \brief Select the arithmetic precision.
    explicit MatrixPhiFunctions(PR precision) : _precision(precision) {}

    //! \brief Compute all phi functions from order zero to maximum_order.
    //! \param A Square real matrix.
    //! \param maximum_order Largest requested phi index, inclusive.
    //! \return All requested matrices on success, otherwise no data.
    //! \pre A is square. Zero dimension is unsupported.
    ResultType operator()(const Matrix<X>& A, unsigned maximum_order) const {
        static_assert(std::is_same_v<P, ApproximateTag> ||
                      std::is_same_v<P, ValidatedTag>);
        using Status = MatrixExponentialStatus;
        ARIADNE_PRECONDITION(A.row_size() == A.column_size());
        const SizeType n = A.row_size();
        if (n == 0u) {
            return {Status::UNSUPPORTED_DIMENSION, std::nullopt};
        }
        // Check the augmented dimension and its entry count before
        // allocating, including the addition of the phi_0 block.
        const SizeType limit = std::numeric_limits<SizeType>::max();
        if (maximum_order >= limit / n) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const SizeType block_count = static_cast<SizeType>(maximum_order) + 1u;
        const SizeType dimension = n * block_count;
        if (dimension > limit / dimension) {
            return {Status::INCONCLUSIVE, std::nullopt};
        }
        const MatrixExponential<P, PR> exponential(_precision);
        if (maximum_order == 0u) {
            auto result = exponential(A);
            if (result.status != Status::SUCCESS || !result.data) {
                return {result.status, std::nullopt};
            }
            std::vector<Matrix<X>> matrices;
            matrices.push_back(std::move(*result.data));
            return {Status::SUCCESS, std::move(matrices)};
        }

        const X zero(0u, _precision);
        const X one(1u, _precision);
        Matrix<X> augmented(dimension, dimension, zero);
        for (SizeType i = 0u; i != n; ++i) {
            for (SizeType j = 0u; j != n; ++j) {
                augmented[i][j] = X(A[i][j], _precision);
            }
        }
        for (SizeType k = 1u; k != block_count; ++k) {
            for (SizeType i = 0u; i != n; ++i) {
                augmented[(k - 1u) * n + i][k * n + i] = one;
            }
        }
        const auto result = exponential(augmented);
        if (result.status != Status::SUCCESS || !result.data) {
            return {result.status, std::nullopt};
        }
        std::vector<Matrix<X>> matrices;
        matrices.reserve(block_count);
        for (SizeType k = 0u; k != block_count; ++k) {
            Matrix<X> phi(n, n, zero);
            for (SizeType i = 0u; i != n; ++i) {
                for (SizeType j = 0u; j != n; ++j) {
                    phi[i][j] = (*result.data)[i][k * n + j];
                }
            }
            matrices.push_back(std::move(phi));
        }
        return {Status::SUCCESS, std::move(matrices)};
    }

  private:
    PR _precision;
};

} // namespace Ariadne

#endif // ARIADNE_MATRIX_PHI_FUNCTIONS_HPP
