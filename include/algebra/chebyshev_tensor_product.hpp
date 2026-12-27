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

#include <algorithm>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <vector>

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

//! \brief Checked mixed-radix layout for a bounded tensor coefficient workspace.
//! \details A zero slot count selects the ordered sparse accumulator instead.
struct TensorProductLayout {
    std::vector<SizeType> radices;
    std::vector<SizeType> strides;
    SizeType slots = 0u;
};

//! \brief Choose a layout without overflowing index or workspace sizes.
//! \details The rectangular support encloses all sum/difference indices.
//! Its size must fit the supplied limit and be commensurate with the number
//! of input term pairs. This is a conservative structural heuristic,
//! not an estimate of actual nonzero output occupancy.
template<class X, class Y>
TensorProductLayout tensor_product_layout(const Expansion<MultiIndex, X>& left,
                                          const Expansion<MultiIndex, Y>& right,
                                          SizeType slot_limit) {
    const SizeType dimension = left.argument_size();
    const SizeType left_count = left.number_of_terms();
    const SizeType right_count = right.number_of_terms();
    if (dimension == 0u || left_count == 0u || right_count == 0u || slot_limit == 0u) {
        return {};
    }
    std::vector<SizeType> left_max(dimension, 0u), right_max(dimension, 0u);
    for (auto term: left) {
        for (SizeType k = 0u; k != dimension; ++k) {
            left_max[k] = std::max(left_max[k], static_cast<SizeType>(term.index()[k]));
        }
    }
    for (auto term: right) {
        for (SizeType k = 0u; k != dimension; ++k) {
            right_max[k] = std::max(right_max[k], static_cast<SizeType>(term.index()[k]));
        }
    }
    TensorProductLayout layout;
    layout.radices.resize(dimension);
    layout.strides.resize(dimension);
    layout.slots = 1u;
    for (SizeType k = 0u; k != dimension; ++k) {
        if (left_max[k] >= slot_limit || right_max[k] >= slot_limit - left_max[k]) {
            return {};
        }
        const SizeType radix = left_max[k] + right_max[k] + 1u;
        if (radix > slot_limit / layout.slots) {
            return {};
        }
        layout.radices[k] = radix;
        layout.strides[k] = layout.slots;
        layout.slots *= radix;
    }
    // Reject more than sixteen slots per term pair, without multiplying counts.
    if (left_count <= (layout.slots - 1u) / 16u / right_count) {
        return {};
    }
    return layout;
}

//! \brief Accumulate the common tensor product into a native ordered coefficient workspace.
//! \details The coefficient policy controls multiplication, halving, accumulation
//! and the exact-zero test. Working coefficients need not be the stored type.
//! In particular an exact zero centre with nonzero local error is not zero.
//! The indexed path changes only the address of an accumulator; both paths
//! visit pairs and branches in exactly the same order and initialize a
//! coefficient from its first contribution, not from an artificial zero.
//! The optional sparse-only switch is for internal differential tests.
template<class W, class X, class Y, class Product, class Half, class Accumulate, class IsZero>
auto tensor_product_coefficients(const Expansion<MultiIndex, X>& left,
                                 const Expansion<MultiIndex, Y>& right,
                                 Product product, Half halve, Accumulate add_to, IsZero is_zero,
                                 bool allow_indexed = true)
    -> std::map<MultiIndex, W, ReverseLexicographicLess> {
    ARIADNE_PRECONDITION(left.argument_size() == right.argument_size());
    const SizeType dimension = left.argument_size();
    // Bound inline workspace storage; MP coefficient limbs are not included.
    constexpr SizeType maximum_slots = 131072u;
    constexpr SizeType maximum_inline_bytes = 16u * 1024u * 1024u;
    constexpr SizeType slot_limit = std::min(maximum_slots,
                                             maximum_inline_bytes / (sizeof(std::optional<W>) + sizeof(SizeType)));
    const auto layout = allow_indexed ? tensor_product_layout(left, right, slot_limit) : TensorProductLayout{};
    std::map<MultiIndex, W, ReverseLexicographicLess> coefficients;
    std::vector<std::optional<W>> indexed(layout.slots);
    std::vector<SizeType> touched;
    MultiIndex index(dimension);
    // Instantiate just the addressing choice outside the pair loop.
    // The coefficient arithmetic and tensor traversal are defined once.
    // Cache checked degrees by stored-term ordinal, not by coefficient or
    // mode. Keep the left index view for the whole inner loop. Validate a
    // degree only on its first nonzero product, just as in the original
    // traversal: zero contributions must not trigger overflow rejection.
    const bool cache_right = left.number_of_terms() > 1u &&
                             right.number_of_terms() <= maximum_slots;
    std::vector<std::optional<DegreeType>> right_degrees(
        cache_right ? right.number_of_terms() : 0u);
    auto multiply_all = [&]<bool Indexed>() {
        for (auto term1: left) {
            const auto a = term1.index();
            std::optional<DegreeType> first_degree;
            SizeType ordinal = 0u;
            for (auto term2: right) {
                const SizeType right_ordinal = ordinal++;
                W contribution = product(term1.coefficient(), term2.coefficient());
                if (is_zero(contribution)) {
                    continue;
                }
                const auto b = term2.index();
                if (!first_degree) {
                    first_degree = checked_tensor_degree(a);
                }
                DegreeType second_degree;
                if (cache_right) {
                    auto& cached = right_degrees[right_ordinal];
                    if (!cached) {
                        cached = checked_tensor_degree(b);
                    }
                    second_degree = *cached;
                } else {
                    second_degree = checked_tensor_degree(b);
                }
                constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
                ARIADNE_PRECONDITION(static_cast<SizeType>(second_degree) <= limit - *first_degree);
                // T_i T_j = (T_(i+j) + T_|i-j|)/2. A zero mode needs no split.
                auto accumulate = [&](auto&& self, SizeType k, SizeType key, const W& coefficient) -> Void {
                    if (k == dimension) {
                        if constexpr (Indexed) {
                            auto& slot = indexed[key];
                            if (slot) {
                                add_to(*slot, coefficient);
                            } else {
                                slot.emplace(coefficient);
                                touched.push_back(key);
                            }
                        } else {
                            auto [iter, inserted] = coefficients.try_emplace(index, coefficient);
                            if (not inserted) {
                                add_to(iter->second, coefficient);
                            }
                        }
                        return;
                    }
                    const DegreeType i = a[k];
                    const DegreeType j = b[k];
                    const auto descend = [&](DegreeType mode, const W& value) {
                        if constexpr (Indexed) {
                            self(self, k + 1u, key + static_cast<SizeType>(mode) * layout.strides[k], value);
                        } else {
                            index[k] = mode;
                            self(self, k + 1u, key, value);
                        }
                    };
                    if (i == 0u || j == 0u) {
                        descend(static_cast<DegreeType>(i + j), coefficient);
                    } else {
                        const W half = halve(coefficient);
                        descend(static_cast<DegreeType>(i + j), half);
                        descend(static_cast<DegreeType>(i >= j ? i - j : j - i), half);
                    }
                };
                accumulate(accumulate, 0u, 0u, contribution);
            }
        }
    };
    if (layout.slots != 0u) {
        multiply_all.template operator()<true>();
        // Reconstruct each touched index once. Preserve the existing
        // ordered return contract, including cancelled/zero accumulators.
        for (SizeType key: touched) {
            SizeType remainder = key;
            for (SizeType k = 0u; k != dimension; ++k) {
                index[k] = static_cast<DegreeType>(remainder % layout.radices[k]);
                remainder /= layout.radices[k];
            }
            coefficients.try_emplace(index, *indexed[key]);
        }
    } else {
        multiply_all.template operator()<false>();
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
                                                          const Expansion<MultiIndex, F>& right,
                                                          bool allow_indexed = true) {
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
    const auto coefficients = tensor_product_coefficients<Working>(left, right, multiply, halve, add_to, is_zero, allow_indexed);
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
