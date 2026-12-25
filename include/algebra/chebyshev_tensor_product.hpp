/***************************************************************************
 *            algebra/chebyshev_tensor_product.hpp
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

/*
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Library General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

/** @file algebra/chebyshev_tensor_product.hpp
 *  @brief Common tensor Chebyshev multiplication and certified raw coefficient accumulation.
 */

#ifndef ARIADNE_CHEBYSHEV_TENSOR_PRODUCT_HPP
#define ARIADNE_CHEBYSHEV_TENSOR_PRODUCT_HPP

#include <limits>
#include <map>
#include <stdexcept>

#include "algebra/expansion.hpp"
#include "algebra/multi_index.hpp"
#include "numeric/numeric.hpp"
#include "numeric/rounding.hpp"

namespace Ariadne::ChebyshevPolynomialDetail {

//! \brief Check a tensor total degree before narrowing to DegreeType.
template<class J>
DegreeType checked_tensor_degree(const J& index) {
    SizeType result = 0u;
    constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
    for (SizeType i = 0u; i != index.size(); ++i) {
        ARIADNE_PRECONDITION(static_cast<SizeType>(index[i]) <= limit - result);
        result += index[i];
    }
    return static_cast<DegreeType>(result);
}

//! \brief Accumulate the common tensor product into a native ordered coefficient workspace.
//! \details The coefficient policy controls multiplication, halving, accumulation
//! and the exact-zero test. Working coefficients need not be the stored type.
//! In particular an exact zero centre with nonzero local error is not zero.
template<class W, class X, class Y, class Product, class Half, class Accumulate, class IsZero>
auto tensor_product_coefficients(const Expansion<MultiIndex, X>& left,
                                 const Expansion<MultiIndex, Y>& right,
                                 Product product, Half halve, Accumulate add_to, IsZero is_zero)
    -> std::map<MultiIndex, W, ReverseLexicographicLess> {
    ARIADNE_PRECONDITION(left.argument_size() == right.argument_size());
    const SizeType dimension = left.argument_size();
    std::map<MultiIndex, W, ReverseLexicographicLess> coefficients;
    for (auto term1: left) {
        for (auto term2: right) {
            W contribution = product(term1.coefficient(), term2.coefficient());
            if (is_zero(contribution)) {
                continue;
            }
            auto a = term1.index();
            auto b = term2.index();
            const SizeType first_degree = checked_tensor_degree(a);
            const SizeType second_degree = checked_tensor_degree(b);
            constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
            ARIADNE_PRECONDITION(second_degree <= limit - first_degree);
            MultiIndex index(dimension);
            // T_i T_j = (T_(i+j) + T_|i-j|)/2. A zero mode needs no split.
            auto accumulate = [&](auto&& self, SizeType k, const W& coefficient) -> Void {
                if (k == dimension) {
                    auto [iter, inserted] = coefficients.try_emplace(index, coefficient);
                    if (not inserted) {
                        add_to(iter->second, coefficient);
                    }
                    return;
                }
                const DegreeType i = a[k];
                const DegreeType j = b[k];
                if (i == 0u || j == 0u) {
                    index[k] = static_cast<DegreeType>(i + j);
                    self(self, k + 1u, coefficient);
                } else {
                    const W half = halve(coefficient);
                    index[k] = static_cast<DegreeType>(i + j);
                    self(self, k + 1u, half);
                    index[k] = static_cast<DegreeType>(i >= j ? i - j : j - i);
                    self(self, k + 1u, half);
                }
            };
            accumulate(accumulate, 0u, contribution);
        }
    }
    return coefficients;
}

//! \brief Product of two exact raw coefficient tensors, with a uniform unit-box certificate.
//! \details Each output coefficient is the nearest-rounded centre of its local
//! working enclosure; the sum of its radii bounds the polynomial error on the
//! normalized box. No polynomial with a different stored coefficient type is
//! constructed. The result does not account for any input model remainder.
template<ARawFloat F>
struct CertifiedRawTensorProduct {
    Expansion<MultiIndex, F> expansion;
    Error<F> roundoff;
};

//! \brief Certify raw tensor multiplication using the existing scalar ball arithmetic.
//! \details Keep the scalar error precision identical to the centre precision.
//! Use upward ambient rounding for the scalar ball radius halving, and multiply
//! by an exact half rather than using unchecked centre halving. Restore the
//! caller's rounding mode on every exit. Reject nonfinite certificates.
template<ARawFloat F>
CertifiedRawTensorProduct<F> certified_raw_tensor_product(const Expansion<MultiIndex, F>& left,
                                                          const Expansion<MultiIndex, F>& right) {
    const auto pr = left.zero_coefficient().precision();
    if (left.argument_size() != right.argument_size() ||
        !(right.zero_coefficient().precision() == pr)) {
        throw std::invalid_argument("Raw Chebyshev product requires matching dimension and precision.");
    }
    const auto check_input = [&](const Expansion<MultiIndex, F>& expansion) {
        for (auto term: expansion) {
            const F coefficient(term.coefficient());
            if (!(coefficient.precision() == pr) || !is_finite(coefficient)) {
                throw std::invalid_argument("Raw Chebyshev product requires finite coefficients at matching precision.");
            }
        }
    };
    check_input(left);
    check_input(right);
    using Working = Ball<F, F>;
    RoundingSession<F> rounding;
    rounding.set(up);
    const Working half(F(0.5_x, pr), pr);
    const auto checked = [&](Working coefficient) {
        if (!(coefficient.precision() == pr) || !(coefficient.error_precision() == pr) ||
            !is_finite(coefficient.value_raw()) || !is_finite(coefficient.error_raw()) ||
            !(coefficient.error_raw() >= 0)) {
            throw std::overflow_error("Nonfinite or invalid raw Chebyshev coefficient certificate.");
        }
        return coefficient;
    };
    const auto multiply = [&](const F& a, const F& b) {
        return checked(Working(a, pr) * Working(b, pr));
    };
    const auto halve = [&](const Working& a) { return checked(a * half); };
    const auto add_to = [&](Working& a, const Working& b) { a = checked(a + b); };
    const auto is_zero = [](const Working& a) {
        return a.value_raw() == 0 && a.error_raw() == 0;
    };
    const auto coefficients = tensor_product_coefficients<Working>(left, right, multiply, halve, add_to, is_zero);
    CertifiedRawTensorProduct<F> result{Expansion<MultiIndex, F>(left.argument_size(), pr), Error<F>(0u, pr)};
    for (const auto& [index, coefficient]: coefficients) {
        if (coefficient.value_raw() != 0) {
            result.expansion.append(index, coefficient.value_raw());
        }
        result.roundoff += coefficient.error();
    }
    if (!is_finite(result.roundoff.raw())) {
        throw std::overflow_error("Nonfinite raw Chebyshev product roundoff.");
    }
    return result;
}

} // namespace Ariadne::ChebyshevPolynomialDetail

#endif // ARIADNE_CHEBYSHEV_TENSOR_PRODUCT_HPP
