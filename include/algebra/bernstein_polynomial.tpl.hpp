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

template<class I, class X>
BernsteinPolynomial<I, X>::BernsteinPolynomial(const I& degrees, PrecisionType precision)
    : _degrees(degrees) {
    _coefficients.assign(_checked_cardinality(degrees), X(0u, precision));
}

template<class I, class X>
SizeType BernsteinPolynomial<I, X>::_checked_cardinality(const I& degrees) const {
    SizeType count = 1u;
    SizeType total = 0u;
    for (SizeType i = 0u; i < _dimension(degrees); ++i) {
        const SizeType n = _axis_degree(degrees, i);
        ARIADNE_PRECONDITION(n <= std::numeric_limits<DegreeType>::max() - total);
        total += n;
        ARIADNE_PRECONDITION(n < std::numeric_limits<SizeType>::max());
        const SizeType extent = n + 1u;
        ARIADNE_PRECONDITION(count <= _coefficients.max_size() / extent);
        count *= extent;
    }
    return count;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_constant(const I& degrees, const X& coefficient) -> BernsteinPolynomial<I, X> {
    BernsteinPolynomial<I, X> result(degrees, coefficient.precision());
    std::fill(result._coefficients.begin(), result._coefficients.end(), coefficient);
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_basis(const I& degrees, const I& index, PrecisionType precision) -> BernsteinPolynomial<I, X> {
    ARIADNE_PRECONDITION(_dimension(index) == _dimension(degrees));
    for (SizeType i = 0u; i < _dimension(degrees); ++i) {
        ARIADNE_PRECONDITION(_axis_degree(index, i) <= _axis_degree(degrees, i));
    }
    BernsteinPolynomial<I, X> result(degrees, precision);
    result._coefficients[result._offset(index)] = X(1u, precision);
    return result;
}

namespace {

/** @brief Exact binomial row without fixed-width integer multiplication. */
inline std::vector<Integer> bernstein_binomial_row(SizeType row_degree) {
    std::vector<Integer> row;
    row.reserve(row_degree + 1u);
    row.emplace_back(1);
    for (SizeType i = 1u; i <= row_degree; ++i) {
        row.push_back(quot(row.back() * Integer(static_cast<Nat>(row_degree - i + 1u)), Integer(static_cast<Nat>(i))));
    }
    return row;
}

} // namespace

template<class I, class X>
I BernsteinPolynomial<I, X>::_monomial_degrees(const Polynomial<I, X>& p) {
    if constexpr (Same<I, UniIndex>) {
        return _checked_index(p.expansion().empty() ? 0u : static_cast<SizeType>(p.degree()));
    } else {
        I degrees = _zero_degrees(p.argument_size());
        for (auto term: p.expansion()) {
            const auto index = term.index();
            ARIADNE_PRECONDITION(index.size() == degrees.size());
            for (SizeType k = 0u; k < degrees.size(); ++k) {
                degrees[k] = std::max(degrees[k], index[k]);
            }
        }
        return degrees;
    }
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_from_monomial(const Polynomial<I, X>& p, const I& target_degrees) -> BernsteinPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const SizeType target_degree = target_degrees.degree();
        const SizeType source_degree = p.expansion().empty() ? 0u : static_cast<SizeType>(p.degree());
        ARIADNE_PRECONDITION(target_degree >= source_degree);
        const X zero = p.expansion().zero_coefficient();
        const auto pr = zero.precision();
        BernsteinPolynomial<I, X> result(target_degrees, pr);
        if (p.expansion().empty()) {
            return result;
        }
        const auto denominator = bernstein_binomial_row(target_degree);
        // u^k = sum_{i=k}^n C(i,k)/C(n,k) B_{i,n}(u).
        for (SizeType i = 0u; i <= target_degree; ++i) {
            const auto numerator = bernstein_binomial_row(i);
            for (auto term: p.expansion()) {
                const SizeType k = static_cast<DegreeType>(term.index());
                if (k <= i && not same(term.coefficient(), zero)) {
                    const Rational weight(numerator[k], denominator[k]);
                    result._coefficients[i] += X(weight, pr) * term.coefficient();
                }
            }
        }
        return result;
    } else {
        ARIADNE_PRECONDITION(_dimension(target_degrees) == p.argument_size());
        const I source = _monomial_degrees(p);
        for (SizeType k = 0u; k < _dimension(source); ++k) {
            ARIADNE_PRECONDITION(_axis_degree(source, k) <= _axis_degree(target_degrees, k));
        }
        const X zero = p.expansion().zero_coefficient();
        BernsteinPolynomial<I, X> result(target_degrees, zero.precision());
        // The dense buffer first holds monomial coefficients, including zeros.
        // Accumulate duplicates, irrespective of the source expansion order.
        for (auto term: p.expansion()) {
            if (not same(term.coefficient(), zero)) {
                result._coefficients[result._offset(term.index())] += term.coefficient();
            }
        }
        for (SizeType k = 0u; k < result.argument_size(); ++k) {
            result._transform_basis_axis(k, true);
        }
        return result;
    }
}

template<class I, class X>
I BernsteinPolynomial<I, X>::_index(SizeType offset) const {
    ARIADNE_PRECONDITION(offset < number_of_terms());
    I index = _zero_degrees(argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        const SizeType extent = static_cast<SizeType>(_axis_degree(_degrees, k)) + 1u;
        _axis_degree(index, k) = static_cast<DegreeType>(offset % extent);
        offset /= extent;
    }
    return index;
}

template<class I, class X>
void BernsteinPolynomial<I, X>::_transform_basis_axis(SizeType coordinate, Bool to_bernstein) {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _axis_degree(_degrees, coordinate);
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

template<class I, class X>
auto BernsteinPolynomial<I, X>::to_monomial() const -> Polynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const X zero = this->zero_coefficient();
        const auto pr = this->precision();
        const SizeType n = this->degree();
        Polynomial<I, X> result(SizeOne(), zero);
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
    } else {
        auto work = *this;
        for (SizeType k = 0u; k < argument_size(); ++k) {
            work._transform_basis_axis(k, false);
        }
        const X zero = zero_coefficient();
        Polynomial<I, X> result(argument_size(), zero);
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
}

template<class I, class X>
SizeType BernsteinPolynomial<I, X>::argument_size() const {
    return _dimension(_degrees);
}

template<class I, class X>
const I& BernsteinPolynomial<I, X>::degrees() const {
    return _degrees;
}

template<class I, class X>
DegreeType BernsteinPolynomial<I, X>::degree() const {
    return _degrees.degree();
}

template<class I, class X>
DegreeType BernsteinPolynomial<I, X>::degree(SizeType coordinate) const {
    ARIADNE_PRECONDITION(coordinate < argument_size());
    return _axis_degree(_degrees, coordinate);
}

template<class I, class X>
SizeType BernsteinPolynomial<I, X>::number_of_terms() const {
    return _coefficients.size();
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::precision() const -> PrecisionType {
    return _coefficients.front().precision();
}

template<class I, class X>
X BernsteinPolynomial<I, X>::zero_coefficient() const {
    return X(0u, this->precision());
}

template<class I, class X>
SizeType BernsteinPolynomial<I, X>::_offset(const I& index) const {
    ARIADNE_PRECONDITION(_dimension(index) == argument_size());
    SizeType offset = 0u;
    SizeType stride = 1u;
    for (SizeType i = 0u; i < argument_size(); ++i) {
        ARIADNE_PRECONDITION(_axis_degree(index, i) <= _axis_degree(_degrees, i));
        offset += stride * static_cast<SizeType>(_axis_degree(index, i));
        stride *= static_cast<SizeType>(_axis_degree(_degrees, i)) + 1u;
    }
    return offset;
}

template<class I, class X>
const X& BernsteinPolynomial<I, X>::operator[](DegreeArgument index) const {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(index < _coefficients.size());
        return _coefficients[index];
    } else {
        return _coefficients[_offset(index)];
    }
}

template<class I, class X>
Void BernsteinPolynomial<I, X>::set_coefficient(DegreeArgument index, const X& coefficient) {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(index < _coefficients.size());
        _coefficients[index] = X(coefficient, this->precision());
    } else {
        const SizeType offset = _offset(index);
        _coefficients[offset] = X(coefficient, this->precision());
    }
}

template<class I, class X>
X BernsteinPolynomial<I, X>::operator()(const Argument<X>& argument) const {
    return this->_evaluate(argument);
}

template<class I, class X>
SizeType BernsteinPolynomial<I, X>::_axis_stride(SizeType coordinate) const {
    ARIADNE_PRECONDITION(coordinate < argument_size());
    SizeType stride = 1u;
    for (SizeType i = 0u; i < coordinate; ++i) {
        stride *= static_cast<SizeType>(_axis_degree(_degrees, i)) + 1u;
    }
    return stride;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_read_fibre(SizeType coordinate, SizeType stride, SizeType fibre) const -> UnivariateBernsteinPolynomial<X> {
    const SizeType n = _axis_degree(_degrees, coordinate);
    const SizeType start = (fibre / stride) * (stride * (n + 1u)) + fibre % stride;
    UnivariateBernsteinPolynomial<X> result(n, this->precision());
    for (SizeType i = 0u; i <= n; ++i) {
        result.set_coefficient(i, _coefficients[start + i * stride]);
    }
    return result;
}

template<class I, class X>
void BernsteinPolynomial<I, X>::_write_fibre(SizeType stride, SizeType fibre, const UnivariateBernsteinPolynomial<X>& values) {
    const SizeType extent = values.number_of_terms();
    const SizeType start = (fibre / stride) * (stride * extent) + fibre % stride;
    for (SizeType i = 0u; i < extent; ++i) {
        _coefficients[start + i * stride] = values[i];
    }
}

template<class I, class X>
void BernsteinPolynomial<I, X>::_elevate_fibre(const X* source, SizeType source_stride, SizeType source_degree, X* target, SizeType target_stride, SizeType target_degree) {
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
            target[i * target_stride] = left_weight * target[(i - 1u) * target_stride] + right_weight * target[i * target_stride];
        }
    }
}

template<class I, class X>
std::vector<X> BernsteinPolynomial<I, X>::_reduce_fibre(std::vector<X> candidate, SizeType target_degree) {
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

template<class I, class X>
auto BernsteinPolynomial<I, X>::_elevate_axis(SizeType coordinate, SizeType target_degree) const -> BernsteinPolynomial<I, X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _axis_degree(_degrees, coordinate);
    ARIADNE_PRECONDITION(target_degree >= n);
    ARIADNE_PRECONDITION(target_degree <= std::numeric_limits<DegreeType>::max());
    if (target_degree == n) {
        return *this;
    }
    I target(_degrees);
    _axis_degree(target, coordinate) = static_cast<DegreeType>(target_degree);
    BernsteinPolynomial<I, X> result(target, this->precision());
    const SizeType fibres = number_of_terms() / (n + 1u);
    for (SizeType f = 0u; f < fibres; ++f) {
        const SizeType source_start = (f / stride) * (stride * (n + 1u)) + f % stride;
        const SizeType target_start = (f / stride) * (stride * (target_degree + 1u)) + f % stride;
        _elevate_fibre(_coefficients.data() + source_start, stride, n,
                       result._coefficients.data() + target_start, stride, target_degree);
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_elevate_degrees(const I& target_degrees) const -> BernsteinPolynomial<I, X> {
    ARIADNE_PRECONDITION(_dimension(target_degrees) == argument_size());
    for (SizeType i = 0u; i < argument_size(); ++i) {
        ARIADNE_PRECONDITION(_axis_degree(target_degrees, i) >= _axis_degree(_degrees, i));
    }
    static_cast<void>(_checked_cardinality(target_degrees));
    auto result = *this;
    for (SizeType i = 0u; i < argument_size(); ++i) {
        if (_axis_degree(target_degrees, i) != result.degree(i)) {
            result = result._elevate_axis(i, _axis_degree(target_degrees, i));
        }
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_reduce_axis(SizeType coordinate, SizeType target_degree) const -> BernsteinPolynomial<I, X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _axis_degree(_degrees, coordinate);
    ARIADNE_PRECONDITION(target_degree < n);
    I target(_degrees);
    _axis_degree(target, coordinate) = static_cast<DegreeType>(target_degree);
    BernsteinPolynomial<I, X> result(target, this->precision());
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
        const auto reduced = _reduce_fibre(std::move(values), target_degree);
        const SizeType extent = reduced.size();
        const SizeType target_start = (f / stride) * (stride * extent) + f % stride;
        for (SizeType i = 0u; i < extent; ++i) {
            result._coefficients[target_start + i * stride] = reduced[i];
        }
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_reduce_degrees(const I& target_degrees) const -> std::pair<BernsteinPolynomial<I, X>, MagType<X>> {
    ARIADNE_PRECONDITION(_dimension(target_degrees) == argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        ARIADNE_PRECONDITION(_axis_degree(target_degrees, k) <= _axis_degree(_degrees, k));
    }
    if (target_degrees == _degrees) {
        return {*this, mag(zero_coefficient())};
    }
    auto candidate = *this;
    for (SizeType k = 0u; k < argument_size(); ++k) {
        if (_axis_degree(target_degrees, k) < candidate.degree(k)) {
            candidate = candidate._reduce_axis(k, _axis_degree(target_degrees, k));
        }
    }
    // Subtraction elevates to the original multidegree. Tensor Bernstein
    // basis functions are nonnegative and sum to one on the unit box.
    const auto error = (*this - candidate).sup_norm();
    return {std::move(candidate), error};
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_subdivide_axis(SizeType coordinate, const X& split) const -> std::pair<BernsteinPolynomial<I, X>, BernsteinPolynomial<I, X>> {
    const SizeType stride = _axis_stride(coordinate);
    using Raw = RawFloatType<PrecisionType>;
    const Raw zero(0u, split.precision());
    const Raw one(1u, split.precision());
    if constexpr (_validated_coefficients) {
        const auto& lower = _lower_endpoint(split);
        const auto& upper = _upper_endpoint(split);
        ARIADNE_PRECONDITION(zero <= lower && lower <= upper && upper <= one);
    } else {
        ARIADNE_PRECONDITION(zero <= split.raw() && split.raw() <= one);
    }
    const auto pr = min(this->precision(), split.precision());
    const X point(split, pr);
    const X complement = X(1u, pr) - point;
    const SizeType n = _axis_degree(_degrees, coordinate);
    const SizeType extent = n + 1u;
    BernsteinPolynomial left(_degrees, pr), right(_degrees, pr);
    std::vector<X> work;
    work.reserve(extent);
    for (SizeType f = 0u; f < number_of_terms() / extent; ++f) {
        const SizeType start = (f / stride) * (stride * extent) + f % stride;
        work.clear();
        for (SizeType i = 0u; i < extent; ++i) {
            work.emplace_back(_coefficients[start + i * stride], pr);
        }
        left._coefficients[start] = work.front();
        right._coefficients[start + n * stride] = work.back();
        for (SizeType level = 1u; level <= n; ++level) {
            const SizeType last = n - level;
            for (SizeType i = 0u; i <= last; ++i) {
                work[i] = complement * work[i] + point * work[i + 1u];
            }
            left._coefficients[start + level * stride] = work.front();
            right._coefficients[start + last * stride] = work[last];
        }
    }
    return {std::move(left), std::move(right)};
}

template<class I, class X>
template<class Operation>
auto BernsteinPolynomial<I, X>::_combine(const BernsteinPolynomial& other, Operation operation) const -> BernsteinPolynomial<I, X> {
    ARIADNE_PRECONDITION(argument_size() == other.argument_size());
    I target(_degrees);
    for (SizeType i = 0u; i < argument_size(); ++i) {
        _axis_degree(target, i) = std::max(_axis_degree(_degrees, i), _axis_degree(other._degrees, i));
    }
    static_cast<void>(_checked_cardinality(target));
    const auto pr = min(this->precision(), other.precision());
    const auto left = this->_elevate_degrees(target);
    const auto right = other._elevate_degrees(target);
    BernsteinPolynomial<I, X> result(target, pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(left._coefficients[i], pr), X(right._coefficients[i], pr));
    }
    return result;
}

template<class I, class X>
template<class Operation>
auto BernsteinPolynomial<I, X>::_apply_scalar(const X& scalar, Operation operation) const -> BernsteinPolynomial<I, X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X value(scalar, pr);
    BernsteinPolynomial<I, X> result(_degrees, pr);
    for (SizeType i = 0u; i < result.number_of_terms(); ++i) {
        result._coefficients[i] = operation(X(_coefficients[i], pr), value);
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator+(const BernsteinPolynomial& other) const -> BernsteinPolynomial<I, X> {
    return _combine(other, [](const X& a, const X& b) -> X { return a + b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator-(const BernsteinPolynomial& other) const -> BernsteinPolynomial<I, X> {
    return _combine(other, [](const X& a, const X& b) -> X { return a - b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator-() const -> BernsteinPolynomial<I, X> {
    BernsteinPolynomial<I, X> result(_degrees, this->precision());
    for (SizeType i = 0u; i < number_of_terms(); ++i) {
        result._coefficients[i] = -_coefficients[i];
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator+(const X& scalar) const -> BernsteinPolynomial<I, X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a + b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator-(const X& scalar) const -> BernsteinPolynomial<I, X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a - b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator*(const X& scalar) const -> BernsteinPolynomial<I, X> {
    return _apply_scalar(scalar, [](const X& a, const X& b) -> X { return a * b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator/(const X& scalar) const -> BernsteinPolynomial<I, X> {
    const auto pr = min(this->precision(), scalar.precision());
    const X divisor(scalar, pr);
    if constexpr (_validated_coefficients) {
        ARIADNE_PRECONDITION(_lower_endpoint(divisor) > 0 || _upper_endpoint(divisor) < 0);
    } else {
        ARIADNE_PRECONDITION(divisor.raw() > 0 || divisor.raw() < 0);
    }
    return _apply_scalar(divisor, [](const X& a, const X& b) -> X { return a / b; });
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::operator*(const BernsteinPolynomial& other) const -> BernsteinPolynomial<I, X> {
    ARIADNE_PRECONDITION(argument_size() == other.argument_size());
    const SizeType dim = argument_size();
    I target = _zero_degrees(dim);
    for (SizeType k = 0u; k < dim; ++k) {
        const SizeType m = _axis_degree(_degrees, k);
        const SizeType n = _axis_degree(other._degrees, k);
        ARIADNE_PRECONDITION(n <= std::numeric_limits<DegreeType>::max() - m);
        _axis_degree(target, k) = static_cast<DegreeType>(m + n);
    }
    static_cast<void>(_checked_cardinality(target));
    if (degree() == 0u) {
        return other * _coefficients.front();
    }
    if (other.degree() == 0u) {
        return *this * other._coefficients.front();
    }
    const auto pr = min(this->precision(), other.precision());
    BernsteinPolynomial<I, X> result(target, pr);
    std::vector<std::vector<Integer>> left_binomial, right_binomial, product_binomial;
    std::vector<SizeType> left_extents, right_extents, product_strides;
    SizeType stride = 1u;
    for (SizeType k = 0u; k < dim; ++k) {
        left_binomial.push_back(bernstein_binomial_row(_axis_degree(_degrees, k)));
        right_binomial.push_back(bernstein_binomial_row(_axis_degree(other._degrees, k)));
        product_binomial.push_back(bernstein_binomial_row(_axis_degree(target, k)));
        left_extents.push_back(static_cast<SizeType>(_axis_degree(_degrees, k)) + 1u);
        right_extents.push_back(static_cast<SizeType>(_axis_degree(other._degrees, k)) + 1u);
        product_strides.push_back(stride);
        stride *= static_cast<SizeType>(_axis_degree(target, k)) + 1u;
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

template<class I, class X>
auto BernsteinPolynomial<I, X>::power(Nat exponent) const -> BernsteinPolynomial<I, X> {
    const SizeType total = degree();
    ARIADNE_PRECONDITION(total == 0u || exponent <= std::numeric_limits<DegreeType>::max() / total);
    I target = _zero_degrees(argument_size());
    for (SizeType k = 0u; k < argument_size(); ++k) {
        _axis_degree(target, k) = static_cast<DegreeType>(static_cast<SizeType>(_axis_degree(_degrees, k)) * exponent);
    }
    // All intermediate multidegrees are componentwise bounded by the final one.
    static_cast<void>(_checked_cardinality(target));
    if (exponent == 0u) {
        return _constant(target, X(1u, this->precision()));
    }
    if (exponent == 1u) {
        return *this;
    }
    auto base = *this;
    auto result = _constant(_zero_degrees(argument_size()), X(1u, this->precision()));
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

template<class I, class X>
auto BernsteinPolynomial<I, X>::_calculus(SizeType coordinate, Bool integrate) const -> BernsteinPolynomial<I, X> {
    const SizeType stride = _axis_stride(coordinate);
    const SizeType n = _axis_degree(_degrees, coordinate);
    I target(_degrees);
    if (integrate) {
        ARIADNE_PRECONDITION(n < std::numeric_limits<DegreeType>::max());
        _axis_degree(target, coordinate) = static_cast<DegreeType>(n + 1u);
    } else {
        _axis_degree(target, coordinate) = static_cast<DegreeType>(n == 0u ? 0u : n - 1u);
    }
    // Construction checks the total degree and cardinality before allocation.
    BernsteinPolynomial<I, X> result(target, this->precision());
    if (not integrate && n == 0u) {
        return result;
    }
    const SizeType fibres = number_of_terms() / (n + 1u);
    const SizeType extent = _axis_degree(target, coordinate) + SizeType(1u);
    const auto pr = this->precision();
    const X factor(static_cast<Nat>(integrate ? n + 1u : n), pr);
    for (SizeType f = 0u; f < fibres; ++f) {
        const SizeType source_start = (f / stride) * (stride * (n + 1u)) + f % stride;
        const SizeType target_start = (f / stride) * (stride * extent) + f % stride;
        if (integrate) {
            for (SizeType i = 0u; i <= n; ++i) {
                result._coefficients[target_start + (i + 1u) * stride] = result._coefficients[target_start + i * stride] + _coefficients[source_start + i * stride] / factor;
            }
        } else {
            for (SizeType i = 0u; i < n; ++i) {
                result._coefficients[target_start + i * stride] = factor * (_coefficients[source_start + (i + 1u) * stride] - _coefficients[source_start + i * stride]);
            }
        }
    }
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::differentiate(SizeType coordinate) -> BernsteinPolynomial<I, X>& {
    *this = _calculus(coordinate, false);
    return *this;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::antidifferentiate(SizeType coordinate) -> BernsteinPolynomial<I, X>& {
    *this = _calculus(coordinate, true);
    return *this;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::_lift(const UnivariateBernsteinPolynomial<X>& p) -> MultivariateBernsteinPolynomial<X> {
    MultivariateBernsteinPolynomial<X> result(MultiIndex{p.degree()}, p.precision());
    result._coefficients = p._coefficients;
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::compose(const Argument<BernsteinPolynomial>& inner) const -> BernsteinPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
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
        BernsteinPolynomial<I, X> argument(m, pr);
        for (SizeType i = 0u; i <= m; ++i) {
            argument._coefficients[i] = X(inner._coefficients[i], pr);
        }
        const auto complement = X(1u, pr) - argument;
        std::vector<BernsteinPolynomial<I, X>> work;
        work.reserve(this->number_of_terms());
        for (const X& coefficient: this->_coefficients) {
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
    } else {
        ARIADNE_PRECONDITION(inner.size() == argument_size());
        const auto prototype = inner.zero_element();
        const SizeType dim = prototype.argument_size();
        auto pr = min(this->precision(), prototype.precision());
        I target = _zero_degrees(dim);
        for (SizeType i = 0u; i < inner.size(); ++i) {
            ARIADNE_PRECONDITION(inner[i].argument_size() == dim);
            pr = min(pr, inner[i].precision());
            const SizeType n = _axis_degree(_degrees, i);
            if (n == 0u) {
                continue;
            }
            for (SizeType k = 0u; k < dim; ++k) {
                const SizeType previous = _axis_degree(target, k);
                const SizeType m = inner[i].degree(k);
                ARIADNE_PRECONDITION(m <= (std::numeric_limits<DegreeType>::max() - previous) / n);
                _axis_degree(target, k) = static_cast<DegreeType>(previous + n * m);
            }
        }
        // Every intermediate representation is bounded componentwise by target.
        static_cast<void>(_checked_cardinality(target));
        const I zero_degrees = _zero_degrees(dim);
        std::vector<BernsteinPolynomial<I, X>> work;
        work.reserve(number_of_terms());
        for (const X& coefficient: _coefficients) {
            work.emplace_back(_constant(zero_degrees, X(coefficient, pr)));
        }
        SizeType count = work.size();
        for (SizeType i = 0u; i < argument_size(); ++i) {
            const SizeType extent = static_cast<SizeType>(_axis_degree(_degrees, i)) + 1u;
            if (extent == 1u) {
                continue;
            }
            const auto point = inner[i] * X(1u, pr);
            const auto complement = X(1u, pr) - point;
            const SizeType fibres = count / extent;
            for (SizeType f = 0u; f < fibres; ++f) {
                const SizeType start = f * extent;
                _evaluate_fibre(work.data() + start, extent, point, complement);
                if (f != start) {
                    work[f] = std::move(work[start]);
                }
            }
            count = fibres;
        }
        return std::move(work.front());
    }
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::compose(const Vector<UnivariateBernsteinPolynomial<X>>& inner) const -> UnivariateBernsteinPolynomial<X>
    requires Same<I, MultiIndex>
{
    ARIADNE_PRECONDITION(inner.size() == argument_size());
    const auto pr = inner.zero_element().precision();
    Vector<MultivariateBernsteinPolynomial<X>> lifted(inner.size(), MultivariateBernsteinPolynomial<X>(1u, pr));
    for (SizeType i = 0u; i < inner.size(); ++i) {
        lifted.set(i, _lift(inner[i]));
    }
    auto tensor = this->compose(lifted);
    UnivariateBernsteinPolynomial<X> result(tensor.degree(0u), tensor.precision());
    result._coefficients = std::move(tensor._coefficients);
    return result;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::affine_restrict(const Argument<X>& offset, const Argument<X>& scale) const -> BernsteinPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const auto pr = min(this->precision(), min(offset.precision(), scale.precision()));
        const X left(offset, pr);
        const X slope(scale, pr);
        const X right = left + slope;
        const X zero_value(0u, pr), one(1u, pr);
        // Use the subdivision path only for a provably contained, forward
        // map with point parameters at working precision. Keep the general
        // composition contract for uncertain maps, reversal and extrapolation.
        const Bool contained = [&] {
            if constexpr (_validated_coefficients) {
                return _lower_endpoint(left) == _upper_endpoint(left) && _lower_endpoint(slope) == _upper_endpoint(slope) && _lower_endpoint(left) >= 0 && _lower_endpoint(slope) >= 0 && _upper_endpoint(right) <= 1;
            } else {
                return left.raw() >= 0 && slope.raw() >= 0 && right.raw() <= 1;
            }
        }();
        if (contained) {
            const SizeType n = this->degree();
            if (n == 0u) {
                return constant(0u, X(_coefficients.front(), pr));
            }
            if (same(slope, zero_value)) {
                return constant(n, (*this)(left));
            }
            if (same(left, zero_value)) {
                if (same(slope, one)) {
                    return *this * one;
                }
                return this->subdivide(right).first;
            }
            if (same(right, one)) {
                return this->subdivide(left).second;
            }
            // Direct blossom formulas avoid a division for the common
            // linear/quadratic cases and preserve exact dyadic coefficients.
            if (n <= 2u) {
                const auto blend = [&](const X& a, const X& b, const X& point) -> X {
                    return (one - point) * a + point * b;
                };
                BernsteinPolynomial result(n, pr);
                const X c0(_coefficients[0u], pr), c1(_coefficients[1u], pr);
                const X a0 = blend(c0, c1, left);
                const X b0 = blend(c0, c1, right);
                if (n == 1u) {
                    result._coefficients[0u] = a0;
                    result._coefficients[1u] = b0;
                } else {
                    const X c2(_coefficients[2u], pr);
                    const X a1 = blend(c1, c2, left);
                    const X b1 = blend(c1, c2, right);
                    result._coefficients[0u] = blend(a0, a1, left);
                    result._coefficients[1u] = blend(a0, a1, right);
                    result._coefficients[2u] = blend(b0, b1, right);
                }
                return result;
            }
            // First keep [0,right], then keep [left/right,1] in that
            // child's coordinates. Both cuts use outward arithmetic.
            // If rounding cannot certify the second split lies in [0,1],
            // retain the unrestricted affine composition path.
            const X relative = left / right;
            const Bool valid_split = [&] {
                if constexpr (_validated_coefficients) {
                    return _lower_endpoint(relative) >= 0 && _upper_endpoint(relative) <= 1;
                } else {
                    return relative.raw() >= 0 && relative.raw() <= 1;
                }
            }();
            if (valid_split) {
                const auto prefix = this->subdivide(right).first;
                return prefix.subdivide(relative).second;
            }
        }
        BernsteinPolynomial<I, X> argument(1u, pr);
        argument._coefficients[0u] = left;
        argument._coefficients[1u] = right;
        return this->compose(argument);
    } else {
        ARIADNE_PRECONDITION(offset.size() == argument_size());
        ARIADNE_PRECONDITION(scale.size() == argument_size());
        const auto pr = min(this->precision(), min(offset.zero_element().precision(), scale.zero_element().precision()));
        auto result = *this * X(1u, pr);
        for (SizeType i = 0u; i < argument_size(); ++i) {
            const SizeType n = _axis_degree(_degrees, i);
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
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::sweep(const MagType<X>& cutoff) -> MagType<X> {
    const auto& bound = cutoff.raw();
    ARIADNE_PRECONDITION(bound >= nul(bound));
    const X zero = this->zero_coefficient();
    auto discarded = mag(zero);
    for (X& coefficient: _coefficients) {
        const auto magnitude = mag(coefficient);
        if (magnitude.raw() <= bound) {
            if (magnitude.raw() > discarded.raw()) {
                discarded = magnitude;
            }
            coefficient = zero;
        }
    }
    return discarded;
}

template<class I, class X>
auto BernsteinPolynomial<I, X>::sup_norm() const -> MagType<X> {
    auto result = mag(this->zero_coefficient());
    for (const X& coefficient: _coefficients) {
        const auto magnitude = mag(coefficient);
        if (magnitude.raw() > result.raw()) {
            result = magnitude;
        }
    }
    return result;
}

template<class I, class X>
X BernsteinPolynomial<I, X>::range() const
    requires(Same<X, FloatBounds<PrecisionType>> || Same<X, FloatUpperInterval<PrecisionType>>)
{
    auto lower = _lower_endpoint(_coefficients.front());
    auto upper = _upper_endpoint(_coefficients.front());
    for (const X& coefficient: _coefficients) {
        lower = min(lower, _lower_endpoint(coefficient));
        upper = max(upper, _upper_endpoint(coefficient));
    }
    if constexpr (Same<X, FloatUpperInterval<PrecisionType>>) {
        return X(lower, upper, this->precision());
    } else {
        return X(lower, upper);
    }
}

} // namespace Ariadne

#endif
