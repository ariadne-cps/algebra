/***************************************************************************
 *            algebra/bernstein_polynomial.tpl.hpp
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

/** @file algebra/bernstein_polynomial.tpl.hpp
 *  @brief Implementation of native Bernstein polynomial operations.
 */
#ifndef ARIADNE_BERNSTEIN_POLYNOMIAL_TPL_HPP
#define ARIADNE_BERNSTEIN_POLYNOMIAL_TPL_HPP

#include <algorithm>
#include <limits>

#include "algebra/bernstein_polynomial.hpp"
#include "numeric/integer.hpp"
#include "numeric/rational.hpp"
#include "utility/macros.hpp"

namespace Ariadne {

template<class X>
UnivariateBernsteinPolynomial<X>::UnivariateBernsteinPolynomial(SizeType degree, PrecisionType precision) {
    ARIADNE_PRECONDITION(degree <= std::numeric_limits<DegreeType>::max());
    ARIADNE_PRECONDITION(degree < std::numeric_limits<SizeType>::max());
    ARIADNE_PRECONDITION(degree < this->_coefficients.max_size());
    this->_coefficients.assign(degree + 1u, X(0u, precision));
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::constant(SizeType degree, const X& coefficient) -> UnivariateBernsteinPolynomial<X> {
    UnivariateBernsteinPolynomial<X> result(degree, coefficient.precision());
    std::fill(result._coefficients.begin(), result._coefficients.end(), coefficient);
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::coordinate(PrecisionType precision) -> UnivariateBernsteinPolynomial<X> {
    return basis(1u, 1u, precision);
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::basis(SizeType degree, SizeType index, PrecisionType precision) -> UnivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(index <= degree);
    UnivariateBernsteinPolynomial<X> result(degree, precision);
    result._coefficients[index] = X(1u, precision);
    return result;
}

template<class X>
DegreeType UnivariateBernsteinPolynomial<X>::degree() const {
    return static_cast<DegreeType>(this->_coefficients.size() - 1u);
}

template<class X>
SizeType UnivariateBernsteinPolynomial<X>::number_of_terms() const {
    return this->_coefficients.size();
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::precision() const -> PrecisionType {
    return this->_coefficients.front().precision();
}

template<class X>
X UnivariateBernsteinPolynomial<X>::zero_coefficient() const {
    return X(0u, this->precision());
}

template<class X>
const X& UnivariateBernsteinPolynomial<X>::operator[](SizeType index) const {
    ARIADNE_PRECONDITION(index < this->_coefficients.size());
    return this->_coefficients[index];
}

template<class X>
Void UnivariateBernsteinPolynomial<X>::set_coefficient(SizeType index, const X& coefficient) {
    ARIADNE_PRECONDITION(index < this->_coefficients.size());
    const X converted(coefficient, this->precision());
    this->_coefficients[index] = converted;
}

template<class X>
X UnivariateBernsteinPolynomial<X>::operator()(const X& argument) const {
    return this->_evaluate(argument);
}

namespace BernsteinPolynomialDetail {

/** @brief Elevate a control fibre into distinct, preallocated strided storage.
 *  Both buffers contain the required number of coefficients at the same
 *  precision; the caller checks degrees, shape and allocation.
 */
template<class X>
void elevate_fibre(const X* source, SizeType source_stride, SizeType source_degree,
                   X* target, SizeType target_stride, SizeType target_degree) {
    ARIADNE_PRECONDITION(target_degree >= source_degree);
    const auto pr = source[0u].precision();
    for (SizeType i = 0u; i <= source_degree; ++i) {
        target[i * target_stride] = source[i * source_stride];
    }
    // Descend through the coefficients so each step reads the previous degree.
    for (SizeType n = source_degree; n < target_degree; ++n) {
        target[(n + 1u) * target_stride] = target[n * target_stride];
        const X denominator(static_cast<Nat>(n + 1u), pr);
        for (SizeType i = n; i > 0u; --i) {
            const X left_weight = X(static_cast<Nat>(i), pr) / denominator;
            const X right_weight = X(static_cast<Nat>(n + 1u - i), pr) / denominator;
            target[i * target_stride] = left_weight * target[(i - 1u) * target_stride]
                                        + right_weight * target[i * target_stride];
        }
    }
}

} // namespace BernsteinPolynomialDetail

template<class X>
auto UnivariateBernsteinPolynomial<X>::elevate_degree(SizeType target_degree) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType source_degree = this->degree();
    ARIADNE_PRECONDITION(target_degree >= source_degree);
    UnivariateBernsteinPolynomial<X> result(target_degree, this->precision());
    BernsteinPolynomialDetail::elevate_fibre(this->_coefficients.data(), 1u, source_degree,
                                             result._coefficients.data(), 1u, target_degree);
    return result;
}

namespace BernsteinPolynomialDetail {

/** @brief Construct lower-degree control coefficients by two-sided inverse elevation.
 *  This is a candidate construction only; certify the residual in the caller's
 *  original polynomial representation.
 */
template<class X>
std::vector<X> reduce_fibre(std::vector<X> candidate, SizeType target_degree) {
    ARIADNE_PRECONDITION(not candidate.empty());
    ARIADNE_PRECONDITION(target_degree < candidate.size());
    const auto pr = candidate.front().precision();
    // Invert one elevation from both endpoints, stopping each recurrence at the middle.
    while (candidate.size() - 1u > target_degree) {
        const SizeType n = candidate.size() - 1u;
        std::vector<X> lower(n, X(0u, pr));
        if (n == 1u) {
            lower[0u] = hlf(candidate[0u]) + hlf(candidate[1u]);
        } else {
            lower.front() = candidate.front();
            lower.back() = candidate.back();
            const X factor(static_cast<Nat>(n), pr);
            for (SizeType i = 1u; i <= (n - 1u) / 2u; ++i) {
                const SizeType j = n - 1u - i;
                const X weight(static_cast<Nat>(i), pr);
                const X denominator(static_cast<Nat>(n - i), pr);
                const X left = (factor * candidate[i] - weight * lower[i - 1u]) / denominator;
                const X right = (factor * candidate[j + 1u] - weight * lower[j + 1u]) / denominator;
                if (i == j) {
                    lower[i] = hlf(left) + hlf(right);
                } else {
                    lower[i] = left;
                    lower[j] = right;
                }
            }
        }
        candidate = std::move(lower);
    }
    return candidate;
}

} // namespace BernsteinPolynomialDetail

template<class X>
auto UnivariateBernsteinPolynomial<X>::reduce_degree(SizeType target_degree) const
    -> std::pair<UnivariateBernsteinPolynomial<X>, MagType<X>> {
    ARIADNE_PRECONDITION(target_degree <= this->degree());
    if (target_degree == this->degree()) {
        return {*this, mag(this->zero_coefficient())};
    }
    UnivariateBernsteinPolynomial<X> candidate(target_degree, this->precision());
    candidate._coefficients = BernsteinPolynomialDetail::reduce_fibre(this->_coefficients, target_degree);
    // Subtraction elevates the candidate to the original degree using native arithmetic.
    // Partition of unity bounds every residual value by the largest coefficient magnitude.
    const auto error = (*this - candidate).sup_norm();
    return {std::move(candidate), error};
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::subdivide(const X& split) const
    -> std::pair<UnivariateBernsteinPolynomial<X>, UnivariateBernsteinPolynomial<X>> {
    if constexpr (Same<X, FloatBounds<PrecisionType>>) {
        ARIADNE_PRECONDITION(split.lower_raw() >= 0 && split.upper_raw() <= 1);
    } else {
        ARIADNE_PRECONDITION(split.raw() >= 0 && split.raw() <= 1);
    }
    const auto pr = min(this->precision(), split.precision());
    const X point(split, pr);
    const X complement = X(1u, pr) - point;
    const SizeType n = this->degree();
    UnivariateBernsteinPolynomial<X> left(n, pr);
    UnivariateBernsteinPolynomial<X> right(n, pr);
    std::vector<X> work;
    work.reserve(this->_coefficients.size());
    for (const X& coefficient : this->_coefficients) {
        work.emplace_back(coefficient, pr);
    }
    left._coefficients[0u] = work.front();
    right._coefficients[n] = work.back();
    for (SizeType level = 1u; level <= n; ++level) {
        const SizeType last = n - level;
        for (SizeType i = 0u; i <= last; ++i) {
            work[i] = complement * work[i] + point * work[i + 1u];
        }
        left._coefficients[level] = work.front();
        right._coefficients[last] = work[last];
    }
    return {std::move(left), std::move(right)};
}

template<class X>
template<class Operation>
auto UnivariateBernsteinPolynomial<X>::_combine(const UnivariateBernsteinPolynomial<X>& other, Operation operation) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType n = std::max(this->degree(), other.degree());
    const auto pr = min(this->precision(), other.precision());
    const auto left = this->elevate_degree(n);
    const auto right = other.elevate_degree(n);
    UnivariateBernsteinPolynomial<X> result(n, pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(left[i], pr), X(right[i], pr));
    }
    return result;
}

template<class X>
template<class Operation>
auto UnivariateBernsteinPolynomial<X>::_apply_scalar(const X& scalar, Operation operation) const -> UnivariateBernsteinPolynomial<X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X value(scalar, pr);
    UnivariateBernsteinPolynomial<X> result(this->degree(), pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(this->_coefficients[i], pr), value);
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator+(const UnivariateBernsteinPolynomial<X>& other) const -> UnivariateBernsteinPolynomial<X> {
    return this->_combine(other, [](const X& a, const X& b) -> X { return a + b; });
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator-(const UnivariateBernsteinPolynomial<X>& other) const -> UnivariateBernsteinPolynomial<X> {
    return this->_combine(other, [](const X& a, const X& b) -> X { return a - b; });
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator-() const -> UnivariateBernsteinPolynomial<X> {
    UnivariateBernsteinPolynomial<X> result(this->degree(), this->precision());
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = -this->_coefficients[i];
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator+(const X& scalar) const -> UnivariateBernsteinPolynomial<X> {
    return this->_apply_scalar(scalar, [](const X& a, const X& b) -> X { return a + b; });
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator-(const X& scalar) const -> UnivariateBernsteinPolynomial<X> {
    return this->_apply_scalar(scalar, [](const X& a, const X& b) -> X { return a - b; });
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator*(const X& scalar) const -> UnivariateBernsteinPolynomial<X> {
    return this->_apply_scalar(scalar, [](const X& a, const X& b) -> X { return a * b; });
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator/(const X& scalar) const -> UnivariateBernsteinPolynomial<X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X divisor(scalar, pr);
    if constexpr (Same<X, FloatBounds<PrecisionType>>) {
        ARIADNE_PRECONDITION(divisor.lower_raw() > 0 || divisor.upper_raw() < 0);
    } else {
        ARIADNE_PRECONDITION(divisor.raw() > 0 || divisor.raw() < 0);
    }
    return this->_apply_scalar(divisor, [](const X& a, const X& b) -> X { return a / b; });
}

namespace {

/** @brief Exact binomial row without fixed-width integer multiplication. */
inline std::vector<Integer> bernstein_binomial_row(SizeType degree) {
    std::vector<Integer> row;
    row.reserve(degree + 1u);
    row.emplace_back(1);
    for (SizeType i = 1u; i <= degree; ++i) {
        row.push_back(quot(row.back() * Integer(static_cast<Nat>(degree - i + 1u)), Integer(static_cast<Nat>(i))));
    }
    return row;
}

} // namespace

template<class X>
auto UnivariateBernsteinPolynomial<X>::from_monomial(const UnivariatePolynomial<X>& p) -> UnivariateBernsteinPolynomial<X> {
    return from_monomial(p, p.expansion().empty() ? 0u : static_cast<SizeType>(p.degree()));
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::from_monomial(const UnivariatePolynomial<X>& p, SizeType target_degree) -> UnivariateBernsteinPolynomial<X> {
    const SizeType source_degree = p.expansion().empty() ? 0u : static_cast<SizeType>(p.degree());
    ARIADNE_PRECONDITION(target_degree >= source_degree);
    const X zero = p.expansion().zero_coefficient();
    const auto pr = zero.precision();
    UnivariateBernsteinPolynomial<X> result(target_degree, pr);
    if (p.expansion().empty()) {
        return result;
    }
    const auto denominator = bernstein_binomial_row(target_degree);
    // u^k = sum_{i=k}^n C(i,k)/C(n,k) B_{i,n}(u).
    for (SizeType i = 0u; i <= target_degree; ++i) {
        const auto numerator = bernstein_binomial_row(i);
        for (auto term : p.expansion()) {
            const SizeType k = static_cast<DegreeType>(term.index());
            if (k <= i && not same(term.coefficient(), zero)) {
                const Rational weight(numerator[k], denominator[k]);
                result._coefficients[i] += X(weight, pr) * term.coefficient();
            }
        }
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::to_monomial() const -> UnivariatePolynomial<X> {
    const X zero = this->zero_coefficient();
    const auto pr = this->precision();
    const SizeType n = this->degree();
    UnivariatePolynomial<X> result(SizeOne(), zero);
    const auto outer_binomial = bernstein_binomial_row(n);
    // a_k = C(n,k) sum_{i=0}^k (-1)^(k-i) C(k,i) b_i.
    // Append in descending order for monomial Horner evaluation.
    for (SizeType count = n + 1u; count != 0u; --count) {
        const SizeType k = count - 1u;
        const auto inner_binomial = bernstein_binomial_row(k);
        X coefficient = zero;
        for (SizeType i = 0u; i <= k; ++i) {
            if (not same(this->_coefficients[i], zero)) {
                const Rational weight(outer_binomial[k] * inner_binomial[i], Integer(1));
                const X contribution = X(weight, pr) * this->_coefficients[i];
                if ((k - i) % 2u == 0u) {
                    coefficient += contribution;
                } else {
                    coefficient -= contribution;
                }
            }
        }
        if (not same(coefficient, zero)) {
            result.expansion().append(UniIndex(static_cast<DegreeType>(k)), coefficient);
        }
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::operator*(const UnivariateBernsteinPolynomial<X>& other) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType m = this->degree();
    const SizeType n = other.degree();
    ARIADNE_PRECONDITION(n <= std::numeric_limits<DegreeType>::max() - m);
    ARIADNE_PRECONDITION(n < std::numeric_limits<SizeType>::max() - m);
    if (m == 0u) {
        return other * this->_coefficients.front();
    }
    if (n == 0u) {
        return *this * other._coefficients.front();
    }
    const auto pr = min(this->precision(), other.precision());
    UnivariateBernsteinPolynomial<X> result(m + n, pr);
    const auto left_binomial = bernstein_binomial_row(m);
    const auto right_binomial = bernstein_binomial_row(n);
    const auto product_binomial = bernstein_binomial_row(m + n);
    for (SizeType i = 0u; i <= m; ++i) {
        const X a(this->_coefficients[i], pr);
        for (SizeType j = 0u; j <= n; ++j) {
            const X b(other._coefficients[j], pr);
            const Rational weight(left_binomial[i] * right_binomial[j], product_binomial[i + j]);
            result._coefficients[i + j] += X(weight, pr) * (a * b);
        }
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::power(Nat exponent) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType n = this->degree();
    ARIADNE_PRECONDITION(n == 0u || exponent <= std::numeric_limits<DegreeType>::max() / n);
    ARIADNE_PRECONDITION(n == 0u || exponent <= (std::numeric_limits<SizeType>::max() - 1u) / n);
    if (exponent == 0u) {
        return constant(0u, X(1u, this->precision()));
    }
    if (exponent == 1u) {
        return *this;
    }
    auto base = *this;
    auto result = constant(0u, X(1u, this->precision()));
    while (exponent != 0u) {
        if (exponent % 2u != 0u) {
            result *= base;
        }
        exponent /= 2u;
        if (exponent != 0u) {
            base *= base;
        }
    }
    return result;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::compose(const UnivariateBernsteinPolynomial<X>& inner) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType n = this->degree();
    const SizeType m = inner.degree();
    ARIADNE_PRECONDITION(m == 0u || n <= std::numeric_limits<DegreeType>::max() / m);
    ARIADNE_PRECONDITION(m == 0u || n <= (std::numeric_limits<SizeType>::max() - 1u) / m);
    const auto pr = min(this->precision(), inner.precision());
    if (n == 0u) {
        return constant(0u, X(this->_coefficients.front(), pr));
    }
    if (m == 0u) {
        return constant(0u, (*this)(X(inner._coefficients.front(), pr)));
    }
    // Reject an unrepresentable result cardinality before constructing intermediates.
    ARIADNE_PRECONDITION(n * m < this->_coefficients.max_size());
    UnivariateBernsteinPolynomial<X> argument(m, pr);
    for (SizeType i = 0u; i <= m; ++i) {
        argument._coefficients[i] = X(inner._coefficients[i], pr);
    }
    const auto complement = X(1u, pr) - argument;
    std::vector<UnivariateBernsteinPolynomial<X>> work;
    work.reserve(this->number_of_terms());
    for (const X& coefficient : this->_coefficients) {
        work.push_back(constant(0u, X(coefficient, pr)));
    }
    // Each level increases the representation degree by m. Both summands
    // have identical degrees, so no additional elevation is required.
    for (SizeType active = work.size(); active > 1u; --active) {
        for (SizeType i = 0u; i + 1u < active; ++i) {
            work[i] = complement * work[i] + argument * work[i + 1u];
        }
    }
    return std::move(work.front());
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::affine_restrict(const X& offset, const X& scale) const -> UnivariateBernsteinPolynomial<X> {
    const auto pr = min(this->precision(), min(offset.precision(), scale.precision()));
    const X left(offset, pr);
    UnivariateBernsteinPolynomial<X> argument(1u, pr);
    argument._coefficients[0u] = left;
    argument._coefficients[1u] = left + X(scale, pr);
    return this->compose(argument);
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::differentiate(SizeType coordinate) -> UnivariateBernsteinPolynomial<X>& {
    ARIADNE_PRECONDITION(coordinate == 0u);
    const SizeType n = this->degree();
    const auto pr = this->precision();
    UnivariateBernsteinPolynomial<X> result(n == 0u ? 0u : n - 1u, pr);
    if (n != 0u) {
        const X factor(static_cast<Nat>(n), pr);
        for (SizeType i = 0u; i < n; ++i) {
            result._coefficients[i] = factor * (this->_coefficients[i + 1u] - this->_coefficients[i]);
        }
    }
    *this = std::move(result);
    return *this;
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::antidifferentiate(SizeType coordinate) -> UnivariateBernsteinPolynomial<X>& {
    ARIADNE_PRECONDITION(coordinate == 0u);
    const SizeType n = this->degree();
    ARIADNE_PRECONDITION(n < std::numeric_limits<DegreeType>::max());
    ARIADNE_PRECONDITION(n < std::numeric_limits<SizeType>::max() - 1u);
    const auto pr = this->precision();
    UnivariateBernsteinPolynomial<X> result(n + 1u, pr);
    const X denominator(static_cast<Nat>(n + 1u), pr);
    for (SizeType i = 0u; i <= n; ++i) {
        result._coefficients[i + 1u] = result._coefficients[i] + this->_coefficients[i] / denominator;
    }
    *this = std::move(result);
    return *this;
}

namespace BernsteinPolynomialDetail {

/** @brief Sweep a dense control net and return the maximum discarded magnitude.
 *  Both scalar and tensor Bernstein bases form a partition of unity.
 */
template<class X>
auto sweep_coefficients(std::vector<X>& coefficients, const X& zero, const MagType<X>& cutoff) -> MagType<X> {
    ARIADNE_PRECONDITION(cutoff.raw() >= 0);
    auto discarded = mag(zero);
    for (X& coefficient : coefficients) {
        const auto magnitude = mag(coefficient);
        if (magnitude.raw() <= cutoff.raw()) {
            if (magnitude.raw() > discarded.raw()) {
                discarded = magnitude;
            }
            coefficient = zero;
        }
    }
    return discarded;
}

} // namespace BernsteinPolynomialDetail

template<class X>
auto UnivariateBernsteinPolynomial<X>::sweep(const MagType<X>& cutoff) -> MagType<X> {
    return BernsteinPolynomialDetail::sweep_coefficients(this->_coefficients, this->zero_coefficient(), cutoff);
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::sweep(const MagType<X>& cutoff) -> MagType<X> {
    return BernsteinPolynomialDetail::sweep_coefficients(this->_coefficients, this->zero_coefficient(), cutoff);
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::sup_norm() const -> MagType<X> {
    auto result = mag(this->zero_coefficient());
    for (const X& coefficient : this->_coefficients) {
        const auto magnitude = mag(coefficient);
        if (magnitude.raw() > result.raw()) {
            result = magnitude;
        }
    }
    return result;
}

template<class X>
X UnivariateBernsteinPolynomial<X>::range() const requires Same<X, FloatBounds<PrecisionType>> {
    auto lower = this->_coefficients.front().lower_raw();
    auto upper = this->_coefficients.front().upper_raw();
    for (const X& coefficient : this->_coefficients) {
        lower = min(lower, coefficient.lower_raw());
        upper = max(upper, coefficient.upper_raw());
    }
    return X(lower, upper);
}

template<class X>
MultivariateBernsteinPolynomial<X>::MultivariateBernsteinPolynomial(const MultiIndex& degrees, PrecisionType precision)
    : _degrees(degrees) {
    _coefficients.assign(_checked_cardinality(degrees), X(0u, precision));
}

template<class X>
SizeType MultivariateBernsteinPolynomial<X>::_checked_cardinality(const MultiIndex& degrees) const {
    SizeType count = 1u;
    SizeType total = 0u;
    for (SizeType i = 0u; i < degrees.size(); ++i) {
        const SizeType n = degrees[i];
        ARIADNE_PRECONDITION(n <= std::numeric_limits<DegreeType>::max() - total);
        total += n;
        ARIADNE_PRECONDITION(n < std::numeric_limits<SizeType>::max());
        const SizeType extent = n + 1u;
        ARIADNE_PRECONDITION(count <= _coefficients.max_size() / extent);
        count *= extent;
    }
    return count;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::constant(const MultiIndex& degrees, const X& coefficient)
    -> MultivariateBernsteinPolynomial<X> {
    MultivariateBernsteinPolynomial<X> result(degrees, coefficient.precision());
    std::fill(result._coefficients.begin(), result._coefficients.end(), coefficient);
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::coordinate(SizeType argument_size, SizeType i, PrecisionType precision)
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(i < argument_size);
    const MultiIndex index = MultiIndex::unit(argument_size, i);
    return basis(index, index, precision);
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::basis(const MultiIndex& degrees, const MultiIndex& index, PrecisionType precision)
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(index.size() == degrees.size());
    for (SizeType i = 0u; i < degrees.size(); ++i) {
        ARIADNE_PRECONDITION(index[i] <= degrees[i]);
    }
    MultivariateBernsteinPolynomial<X> result(degrees, precision);
    result._coefficients[result._offset(index)] = X(1u, precision);
    return result;
}

template<class X>
MultiIndex MultivariateBernsteinPolynomial<X>::_monomial_degrees(const MultivariatePolynomial<X>& p) {
    MultiIndex degrees(p.argument_size());
    for (auto term : p.expansion()) {
        const auto index = term.index();
        ARIADNE_PRECONDITION(index.size() == degrees.size());
        for (SizeType k = 0u; k < degrees.size(); ++k) {
            degrees[k] = std::max(degrees[k], index[k]);
        }
    }
    return degrees;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::from_monomial(const MultivariatePolynomial<X>& p)
    -> MultivariateBernsteinPolynomial<X> {
    return from_monomial(p, _monomial_degrees(p));
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::from_monomial(const MultivariatePolynomial<X>& p, const MultiIndex& target_degrees)
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(target_degrees.size() == p.argument_size());
    const MultiIndex source = _monomial_degrees(p);
    for (SizeType k = 0u; k < source.size(); ++k) {
        ARIADNE_PRECONDITION(source[k] <= target_degrees[k]);
    }
    const X zero = p.expansion().zero_coefficient();
    MultivariateBernsteinPolynomial<X> result(target_degrees, zero.precision());
    // The dense buffer first holds monomial coefficients, including zeros.
    // Accumulate duplicates, irrespective of the source expansion order.
    for (auto term : p.expansion()) {
        if (not same(term.coefficient(), zero)) {
            result._coefficients[result._offset(term.index())] += term.coefficient();
        }
    }
    for (SizeType k = 0u; k < result.argument_size(); ++k) {
        result._transform_basis_axis(k, true);
    }
    return result;
}

template<class X>
MultiIndex MultivariateBernsteinPolynomial<X>::_index(SizeType offset) const {
    ARIADNE_PRECONDITION(offset < number_of_terms());
    MultiIndex index(argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        const SizeType extent = static_cast<SizeType>(_degrees[k]) + 1u;
        index[k] = static_cast<DegreeType>(offset % extent);
        offset /= extent;
    }
    return index;
}

template<class X>
void MultivariateBernsteinPolynomial<X>::_transform_basis_axis(SizeType coordinate, Bool to_bernstein) {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _degrees[coordinate];
    if (n == 0u) {
        return;
    }
    const SizeType extent = n + 1u;
    const SizeType fibres = number_of_terms() / extent;
    const X zero = zero_coefficient();
    const auto pr = this->precision();
    const auto outer_binomial = bernstein_binomial_row(n);
    const auto source = _coefficients;
    // The axis transform is triangular. Construct each row's exact rational
    // weights once, and apply that row to every independent strided fibre.
    for (SizeType i = 0u; i <= n; ++i) {
        const auto inner_binomial = bernstein_binomial_row(i);
        std::vector<X> weights;
        weights.reserve(i + 1u);
        for (SizeType j = 0u; j <= i; ++j) {
            const Rational weight = to_bernstein
                ? Rational(inner_binomial[j], outer_binomial[j])
                : Rational(outer_binomial[i] * inner_binomial[j], Integer(1));
            weights.emplace_back(weight, pr);
        }
        for (SizeType f = 0u; f < fibres; ++f) {
            const SizeType start = (f / stride) * (stride * extent) + f % stride;
            X value = zero;
            for (SizeType j = 0u; j <= i; ++j) {
                const X& coefficient = source[start + j * stride];
                if (same(coefficient, zero)) {
                    continue;
                }
                const X contribution = weights[j] * coefficient;
                if (not to_bernstein && (i - j) % 2u != 0u) {
                    value -= contribution;
                } else {
                    value += contribution;
                }
            }
            _coefficients[start + i * stride] = value;
        }
    }
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::to_monomial() const -> MultivariatePolynomial<X> {
    auto work = *this;
    for (SizeType k = 0u; k < argument_size(); ++k) {
        work._transform_basis_axis(k, false);
    }
    const X zero = zero_coefficient();
    MultivariatePolynomial<X> result(argument_size(), zero);
    // Descending dense offset is descending reverse lexicographic order:
    // coordinate zero varies fastest. This is the monomial Horner ordering.
    for (SizeType count = work.number_of_terms(); count != 0u; --count) {
        const SizeType offset = count - 1u;
        if (not same(work._coefficients[offset], zero)) {
            result.expansion().append(work._index(offset), work._coefficients[offset]);
        }
    }
    return result;
}

template<class X>
SizeType MultivariateBernsteinPolynomial<X>::argument_size() const {
    return _degrees.size();
}

template<class X>
const MultiIndex& MultivariateBernsteinPolynomial<X>::degrees() const {
    return _degrees;
}

template<class X>
DegreeType MultivariateBernsteinPolynomial<X>::degree() const {
    return _degrees.degree();
}

template<class X>
DegreeType MultivariateBernsteinPolynomial<X>::degree(SizeType coordinate) const {
    ARIADNE_PRECONDITION(coordinate < argument_size());
    return _degrees[coordinate];
}

template<class X>
SizeType MultivariateBernsteinPolynomial<X>::number_of_terms() const {
    return _coefficients.size();
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::precision() const -> PrecisionType {
    return _coefficients.front().precision();
}

template<class X>
X MultivariateBernsteinPolynomial<X>::zero_coefficient() const {
    return X(0u, this->precision());
}

template<class X>
SizeType MultivariateBernsteinPolynomial<X>::_offset(const MultiIndex& index) const {
    ARIADNE_PRECONDITION(index.size() == argument_size());
    SizeType offset = 0u;
    SizeType stride = 1u;
    for (SizeType i = 0u; i < argument_size(); ++i) {
        ARIADNE_PRECONDITION(index[i] <= _degrees[i]);
        offset += stride * static_cast<SizeType>(index[i]);
        stride *= static_cast<SizeType>(_degrees[i]) + 1u;
    }
    return offset;
}

template<class X>
const X& MultivariateBernsteinPolynomial<X>::operator[](const MultiIndex& index) const {
    return _coefficients[_offset(index)];
}

template<class X>
Void MultivariateBernsteinPolynomial<X>::set_coefficient(const MultiIndex& index, const X& coefficient) {
    const SizeType offset = this->_offset(index);
    const X converted(coefficient, this->precision());
    _coefficients[offset] = converted;
}

template<class X>
X MultivariateBernsteinPolynomial<X>::operator()(const Vector<X>& argument) const {
    return this->_evaluate(argument);
}

template<class X>
SizeType MultivariateBernsteinPolynomial<X>::_axis_stride(SizeType coordinate) const {
    ARIADNE_PRECONDITION(coordinate < argument_size());
    SizeType stride = 1u;
    for (SizeType i = 0u; i < coordinate; ++i) {
        stride *= static_cast<SizeType>(_degrees[i]) + 1u;
    }
    return stride;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::_read_fibre(SizeType coordinate, SizeType stride, SizeType fibre) const
    -> UnivariateBernsteinPolynomial<X> {
    const SizeType n = _degrees[coordinate];
    const SizeType start = (fibre / stride) * (stride * (n + 1u)) + fibre % stride;
    UnivariateBernsteinPolynomial<X> result(n, this->precision());
    for (SizeType i = 0u; i <= n; ++i) {
        result.set_coefficient(i, _coefficients[start + i * stride]);
    }
    return result;
}

template<class X>
void MultivariateBernsteinPolynomial<X>::_write_fibre(SizeType stride, SizeType fibre,
                                                       const UnivariateBernsteinPolynomial<X>& values) {
    const SizeType extent = values.number_of_terms();
    const SizeType start = (fibre / stride) * (stride * extent) + fibre % stride;
    for (SizeType i = 0u; i < extent; ++i) {
        _coefficients[start + i * stride] = values[i];
    }
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::elevate_degree(SizeType coordinate, SizeType target_degree) const
    -> MultivariateBernsteinPolynomial<X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _degrees[coordinate];
    ARIADNE_PRECONDITION(target_degree >= n);
    ARIADNE_PRECONDITION(target_degree <= std::numeric_limits<DegreeType>::max());
    if (target_degree == n) {
        return *this;
    }
    MultiIndex target(_degrees);
    target[coordinate] = static_cast<DegreeType>(target_degree);
    MultivariateBernsteinPolynomial<X> result(target, this->precision());
    const SizeType fibres = number_of_terms() / (n + 1u);
    for (SizeType f = 0u; f < fibres; ++f) {
        const SizeType source_start = (f / stride) * (stride * (n + 1u)) + f % stride;
        const SizeType target_start = (f / stride) * (stride * (target_degree + 1u)) + f % stride;
        BernsteinPolynomialDetail::elevate_fibre(_coefficients.data() + source_start, stride, n,
                                                 result._coefficients.data() + target_start, stride, target_degree);
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::elevate_degree(const MultiIndex& target_degrees) const
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(target_degrees.size() == argument_size());
    for (SizeType i = 0u; i < argument_size(); ++i) {
        ARIADNE_PRECONDITION(target_degrees[i] >= _degrees[i]);
    }
    static_cast<void>(_checked_cardinality(target_degrees));
    auto result = *this;
    for (SizeType i = 0u; i < argument_size(); ++i) {
        if (target_degrees[i] != result.degree(i)) {
            result = result.elevate_degree(i, target_degrees[i]);
        }
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::_reduce_axis(SizeType coordinate, SizeType target_degree) const
    -> MultivariateBernsteinPolynomial<X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _degrees[coordinate];
    ARIADNE_PRECONDITION(target_degree <= n);
    if (target_degree == n) {
        return *this;
    }
    MultiIndex target(_degrees);
    target[coordinate] = static_cast<DegreeType>(target_degree);
    MultivariateBernsteinPolynomial<X> result(target, this->precision());
    const SizeType fibres = number_of_terms() / (n + 1u);
    for (SizeType f = 0u; f < fibres; ++f) {
        // Construct the candidate directly in coefficient space. Only the
        // final tensor residual needs a certificate.
        const SizeType source_start = (f / stride) * (stride * (n + 1u)) + f % stride;
        std::vector<X> values;
        values.reserve(n + 1u);
        for (SizeType i = 0u; i <= n; ++i) {
            values.emplace_back(_coefficients[source_start + i * stride], this->precision());
        }
        const auto reduced = BernsteinPolynomialDetail::reduce_fibre(std::move(values), target_degree);
        const SizeType extent = reduced.size();
        const SizeType target_start = (f / stride) * (stride * extent) + f % stride;
        for (SizeType i = 0u; i < extent; ++i) {
            result._coefficients[target_start + i * stride] = reduced[i];
        }
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::reduce_degree(SizeType coordinate, SizeType target_degree) const
    -> std::pair<MultivariateBernsteinPolynomial<X>, MagType<X>> {
    ARIADNE_PRECONDITION(coordinate < argument_size());
    ARIADNE_PRECONDITION(target_degree <= _degrees[coordinate]);
    MultiIndex target(_degrees);
    target[coordinate] = static_cast<DegreeType>(target_degree);
    return reduce_degree(target);
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::reduce_degree(const MultiIndex& target_degrees) const
    -> std::pair<MultivariateBernsteinPolynomial<X>, MagType<X>> {
    ARIADNE_PRECONDITION(target_degrees.size() == argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        ARIADNE_PRECONDITION(target_degrees[k] <= _degrees[k]);
    }
    if (target_degrees == _degrees) {
        return {*this, mag(zero_coefficient())};
    }
    auto candidate = *this;
    for (SizeType k = 0u; k < argument_size(); ++k) {
        if (target_degrees[k] != candidate.degree(k)) {
            candidate = candidate._reduce_axis(k, target_degrees[k]);
        }
    }
    // Subtraction elevates to the original multidegree. Tensor Bernstein
    // basis functions are nonnegative and sum to one on the unit box.
    const auto error = (*this - candidate).sup_norm();
    return {std::move(candidate), error};
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::subdivide(SizeType coordinate, const X& split) const
    -> std::pair<MultivariateBernsteinPolynomial<X>, MultivariateBernsteinPolynomial<X>> {
    const SizeType stride = _axis_stride(coordinate);
    if constexpr (Same<X, FloatBounds<PrecisionType>>) {
        ARIADNE_PRECONDITION(split.lower_raw() >= 0 && split.upper_raw() <= 1);
    } else {
        ARIADNE_PRECONDITION(split.raw() >= 0 && split.raw() <= 1);
    }
    const auto pr = min(this->precision(), split.precision());
    MultivariateBernsteinPolynomial<X> left(_degrees, pr);
    MultivariateBernsteinPolynomial<X> right(_degrees, pr);
    const SizeType fibres = number_of_terms() / (static_cast<SizeType>(_degrees[coordinate]) + 1u);
    for (SizeType f = 0u; f < fibres; ++f) {
        const auto children = _read_fibre(coordinate, stride, f).subdivide(split);
        left._write_fibre(stride, f, children.first);
        right._write_fibre(stride, f, children.second);
    }
    return {std::move(left), std::move(right)};
}

template<class X>
template<class Operation>
auto MultivariateBernsteinPolynomial<X>::_combine(const MultivariateBernsteinPolynomial<X>& other, Operation operation) const
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(argument_size() == other.argument_size());
    MultiIndex target(_degrees);
    for (SizeType i = 0u; i < argument_size(); ++i) {
        target[i] = std::max(_degrees[i], other._degrees[i]);
    }
    static_cast<void>(_checked_cardinality(target));
    const auto pr = min(this->precision(), other.precision());
    const auto left = this->elevate_degree(target);
    const auto right = other.elevate_degree(target);
    MultivariateBernsteinPolynomial<X> result(target, pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(left._coefficients[i], pr), X(right._coefficients[i], pr));
    }
    return result;
}

template<class X>
template<class Operation>
auto MultivariateBernsteinPolynomial<X>::_apply_scalar(const X& scalar, Operation operation) const
    -> MultivariateBernsteinPolynomial<X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X value(scalar, pr);
    MultivariateBernsteinPolynomial<X> result(_degrees, pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(_coefficients[i], pr), value);
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator+(const MultivariateBernsteinPolynomial<X>& other) const
    -> MultivariateBernsteinPolynomial<X> {
    return _combine(other, [](const X& a, const X& b) -> X { return a + b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator-(const MultivariateBernsteinPolynomial<X>& other) const
    -> MultivariateBernsteinPolynomial<X> {
    return _combine(other, [](const X& a, const X& b) -> X { return a - b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator-() const -> MultivariateBernsteinPolynomial<X> {
    MultivariateBernsteinPolynomial<X> result(_degrees, this->precision());
    for (SizeType i = 0u; i < number_of_terms(); ++i) {
        result._coefficients[i] = -_coefficients[i];
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator+(const X& scalar) const -> MultivariateBernsteinPolynomial<X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a + b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator-(const X& scalar) const -> MultivariateBernsteinPolynomial<X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a - b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator*(const X& scalar) const -> MultivariateBernsteinPolynomial<X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a * b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator/(const X& scalar) const -> MultivariateBernsteinPolynomial<X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X divisor(scalar, pr);
    if constexpr (Same<X, FloatBounds<PrecisionType>>) {
        ARIADNE_PRECONDITION(divisor.lower_raw() > 0 || divisor.upper_raw() < 0);
    } else {
        ARIADNE_PRECONDITION(divisor.raw() > 0 || divisor.raw() < 0);
    }
    return _apply_scalar(divisor, [](const X& a, const X& b) -> X { return a / b; });
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::operator*(const MultivariateBernsteinPolynomial<X>& other) const
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(argument_size() == other.argument_size());
    const SizeType dim = argument_size();
    MultiIndex target(dim);
    for (SizeType k = 0u; k < dim; ++k) {
        const SizeType m = _degrees[k];
        const SizeType n = other._degrees[k];
        ARIADNE_PRECONDITION(n <= std::numeric_limits<DegreeType>::max() - m);
        target[k] = static_cast<DegreeType>(m + n);
    }
    static_cast<void>(_checked_cardinality(target));
    if (degree() == 0u) {
        return other * _coefficients.front();
    }
    if (other.degree() == 0u) {
        return *this * other._coefficients.front();
    }
    const auto pr = min(this->precision(), other.precision());
    MultivariateBernsteinPolynomial<X> result(target, pr);
    std::vector<std::vector<Integer>> left_binomial, right_binomial, product_binomial;
    std::vector<SizeType> left_extents, right_extents, product_strides;
    SizeType stride = 1u;
    for (SizeType k = 0u; k < dim; ++k) {
        left_binomial.push_back(bernstein_binomial_row(_degrees[k]));
        right_binomial.push_back(bernstein_binomial_row(other._degrees[k]));
        product_binomial.push_back(bernstein_binomial_row(target[k]));
        left_extents.push_back(static_cast<SizeType>(_degrees[k]) + 1u);
        right_extents.push_back(static_cast<SizeType>(other._degrees[k]) + 1u);
        product_strides.push_back(stride);
        stride *= static_cast<SizeType>(target[k]) + 1u;
    }
    std::vector<SizeType> alpha(dim);
    // Decode dense indices in mixed radix, and form the exact product of
    // all axis weights before a single conversion to working precision.
    for (SizeType i = 0u; i < number_of_terms(); ++i) {
        SizeType remaining = i;
        for (SizeType k = 0u; k < dim; ++k) {
            alpha[k] = remaining % left_extents[k];
            remaining /= left_extents[k];
        }
        const X a(_coefficients[i], pr);
        for (SizeType j = 0u; j < other.number_of_terms(); ++j) {
            SizeType rest = j;
            SizeType offset = 0u;
            Integer numerator(1);
            Integer denominator(1);
            for (SizeType k = 0u; k < dim; ++k) {
                const SizeType beta = rest % right_extents[k];
                rest /= right_extents[k];
                const SizeType gamma = alpha[k] + beta;
                offset += gamma * product_strides[k];
                numerator = numerator * left_binomial[k][alpha[k]] * right_binomial[k][beta];
                denominator = denominator * product_binomial[k][gamma];
            }
            const Rational weight(numerator, denominator);
            const X b(other._coefficients[j], pr);
            result._coefficients[offset] += X(weight, pr) * (a * b);
        }
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::power(Nat exponent) const -> MultivariateBernsteinPolynomial<X> {
    const SizeType total = degree();
    ARIADNE_PRECONDITION(total == 0u || exponent <= std::numeric_limits<DegreeType>::max() / total);
    MultiIndex target(argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        target[k] = static_cast<DegreeType>(static_cast<SizeType>(_degrees[k]) * exponent);
    }
    // All intermediate multidegrees are componentwise bounded by the final one.
    static_cast<void>(_checked_cardinality(target));
    if (exponent == 0u) {
        return constant(target, X(1u, this->precision()));
    }
    if (exponent == 1u) {
        return *this;
    }
    auto base = *this;
    auto result = constant(MultiIndex::zero(argument_size()), X(1u, this->precision()));
    while (exponent != 0u) {
        if (exponent % 2u != 0u) {
            result *= base;
        }
        exponent /= 2u;
        if (exponent != 0u) {
            base *= base;
        }
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::_calculus(SizeType coordinate, Bool integrate) const
    -> MultivariateBernsteinPolynomial<X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _degrees[coordinate];
    MultiIndex target(_degrees);
    if (integrate) {
        ARIADNE_PRECONDITION(n < std::numeric_limits<DegreeType>::max());
        target[coordinate] = static_cast<DegreeType>(n + 1u);
    } else {
        target[coordinate] = static_cast<DegreeType>(n == 0u ? 0u : n - 1u);
    }
    // Construction checks the total degree and cardinality before allocation.
    MultivariateBernsteinPolynomial<X> result(target, this->precision());
    if (not integrate && n == 0u) {
        return result;
    }
    const SizeType fibres = number_of_terms() / (n + 1u);
    for (SizeType f = 0u; f < fibres; ++f) {
        auto values = _read_fibre(coordinate, stride, f);
        if (integrate) {
            values.antidifferentiate();
        } else {
            values.differentiate();
        }
        result._write_fibre(stride, f, values);
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::differentiate(SizeType coordinate) -> MultivariateBernsteinPolynomial<X>& {
    *this = _calculus(coordinate, false);
    return *this;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::antidifferentiate(SizeType coordinate) -> MultivariateBernsteinPolynomial<X>& {
    *this = _calculus(coordinate, true);
    return *this;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::_lift(const UnivariateBernsteinPolynomial<X>& p)
    -> MultivariateBernsteinPolynomial<X> {
    MultivariateBernsteinPolynomial<X> result(MultiIndex{p.degree()}, p.precision());
    for (SizeType i = 0u; i < p.number_of_terms(); ++i) {
        result._coefficients[i] = p[i];
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::compose(const Vector<MultivariateBernsteinPolynomial<X>>& inner) const
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(inner.size() == argument_size());
    const auto prototype = inner.zero_element();
    const SizeType dim = prototype.argument_size();
    auto pr = min(this->precision(), prototype.precision());
    MultiIndex target(dim);
    for (SizeType i = 0u; i < inner.size(); ++i) {
        ARIADNE_PRECONDITION(inner[i].argument_size() == dim);
        pr = min(pr, inner[i].precision());
        const SizeType n = _degrees[i];
        if (n == 0u) {
            continue;
        }
        for (SizeType k = 0u; k < dim; ++k) {
            const SizeType previous = target[k];
            const SizeType m = inner[i].degree(k);
            ARIADNE_PRECONDITION(m <= (std::numeric_limits<DegreeType>::max() - previous) / n);
            target[k] = static_cast<DegreeType>(previous + n*m);
        }
    }
    // Every intermediate representation is bounded componentwise by target.
    static_cast<void>(_checked_cardinality(target));
    const MultiIndex zero_degrees(dim);
    std::vector<MultivariateBernsteinPolynomial<X>> work;
    work.reserve(number_of_terms());
    for (const X& coefficient : _coefficients) {
        work.emplace_back(constant(zero_degrees, X(coefficient, pr)));
    }
    SizeType count = work.size();
    for (SizeType i = 0u; i < argument_size(); ++i) {
        const SizeType extent = static_cast<SizeType>(_degrees[i]) + 1u;
        if (extent == 1u) {
            continue;
        }
        const auto point = inner[i] * X(1u, pr);
        const auto complement = X(1u, pr) - point;
        const SizeType fibres = count / extent;
        for (SizeType f = 0u; f < fibres; ++f) {
            const SizeType start = f * extent;
            BernsteinPolynomialDetail::evaluate_fibre(work.data() + start, extent, point, complement);
            if (f != start) {
                work[f] = std::move(work[start]);
            }
        }
        count = fibres;
    }
    return std::move(work.front());
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::compose(const Vector<UnivariateBernsteinPolynomial<X>>& inner) const
    -> UnivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(inner.size() == argument_size());
    const auto pr = inner.zero_element().precision();
    Vector<MultivariateBernsteinPolynomial<X>> lifted(inner.size(), MultivariateBernsteinPolynomial<X>(1u, pr));
    for (SizeType i = 0u; i < inner.size(); ++i) {
        lifted.set(i, _lift(inner[i]));
    }
    const auto tensor = this->compose(lifted);
    UnivariateBernsteinPolynomial<X> result(tensor.degree(0u), tensor.precision());
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result.set_coefficient(i, tensor._coefficients[i]);
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::affine_restrict(const Vector<X>& offset, const Vector<X>& scale) const
    -> MultivariateBernsteinPolynomial<X> {
    ARIADNE_PRECONDITION(offset.size() == argument_size());
    ARIADNE_PRECONDITION(scale.size() == argument_size());
    const auto pr = min(this->precision(), min(offset.zero_element().precision(), scale.zero_element().precision()));
    auto result = *this * X(1u, pr);
    for (SizeType i = 0u; i < argument_size(); ++i) {
        const SizeType n = _degrees[i];
        if (n == 0u) {
            continue;
        }
        const SizeType stride = _axis_stride(i);
        const SizeType fibres = number_of_terms() / (n + 1u);
        const X shift(offset[i], pr);
        const X slope(scale[i], pr);
        for (SizeType f = 0u; f < fibres; ++f) {
            const auto transformed = result._read_fibre(i, stride, f).affine_restrict(shift, slope);
            result._write_fibre(stride, f, transformed);
        }
    }
    return result;
}

template<class X>
auto MultivariateBernsteinPolynomial<X>::sup_norm() const -> MagType<X> {
    auto result = mag(this->zero_coefficient());
    for (const X& coefficient : _coefficients) {
        const auto magnitude = mag(coefficient);
        if (magnitude.raw() > result.raw()) {
            result = magnitude;
        }
    }
    return result;
}

template<class X>
X MultivariateBernsteinPolynomial<X>::range() const requires Same<X, FloatBounds<PrecisionType>> {
    auto lower = _coefficients.front().lower_raw();
    auto upper = _coefficients.front().upper_raw();
    for (const X& coefficient : _coefficients) {
        lower = min(lower, coefficient.lower_raw());
        upper = max(upper, coefficient.upper_raw());
    }
    return X(lower, upper);
}

} // namespace Ariadne

#endif
