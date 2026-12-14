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
 *  @brief Implementation of univariate Bernstein polynomial operations.
 */
#ifndef ARIADNE_BERNSTEIN_POLYNOMIAL_TPL_HPP
#define ARIADNE_BERNSTEIN_POLYNOMIAL_TPL_HPP

#include <algorithm>
#include <limits>

#include "algebra/bernstein_polynomial.hpp"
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
    const auto pr = min(this->precision(), argument.precision());
    const X point(argument, pr);
    const X complement = X(1u, pr) - point;
    std::vector<X> work;
    work.reserve(this->_coefficients.size());
    for (const X& coefficient : this->_coefficients) {
        work.emplace_back(coefficient, pr);
    }
    for (SizeType active = work.size(); active > 1u; --active) {
        for (SizeType i = 0u; i + 1u < active; ++i) {
            work[i] = complement * work[i] + point * work[i + 1u];
        }
    }
    return work.front();
}

template<class X>
auto UnivariateBernsteinPolynomial<X>::elevate_degree(SizeType target_degree) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType source_degree = this->degree();
    ARIADNE_PRECONDITION(target_degree >= source_degree);
    const auto pr = this->precision();
    UnivariateBernsteinPolynomial<X> result(target_degree, pr);
    std::copy(this->_coefficients.begin(), this->_coefficients.end(), result._coefficients.begin());
    // Descend through the coefficients so each step reads the previous degree.
    for (SizeType n = source_degree; n < target_degree; ++n) {
        result._coefficients[n + 1u] = result._coefficients[n];
        const X denominator(static_cast<Nat>(n + 1u), pr);
        for (SizeType i = n; i > 0u; --i) {
            const X left_weight = X(static_cast<Nat>(i), pr) / denominator;
            const X right_weight = X(static_cast<Nat>(n + 1u - i), pr) / denominator;
            result._coefficients[i] = left_weight * result._coefficients[i - 1u]
                                    + right_weight * result._coefficients[i];
        }
    }
    return result;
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

} // namespace Ariadne

#endif
