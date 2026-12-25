/***************************************************************************
 *            algebra/chebyshev_polynomial.tpl.hpp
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

/** @file algebra/chebyshev_polynomial.tpl.hpp
 *  @brief Template implementations for Chebyshev polynomial operations.
 */
#include <iomanip>
#include <limits>
#include <utility>
#include <vector>

#include "algebra/algebra_operations.tpl.hpp"
#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/covector.hpp"
#include "algebra/differential.hpp"
#include "algebra/evaluate.tpl.hpp"
#include "algebra/expansion.hpp"
#include "algebra/expansion.inl.hpp"
#include "algebra/expansion.tpl.hpp"
#include "algebra/matrix.hpp"
#include "algebra/series.hpp"
#include "algebra/vector.hpp"
#include "numeric/numeric.hpp"
#include "numeric/rounding.hpp"
#include "utility/exceptions.hpp"

#include "algebra/multi_index-noaliasing.hpp"

namespace Ariadne {

template<class I, class X>
ChebyshevPolynomial<I, X>::ChebyshevPolynomial(const Expansion<I, X>& terms)
    : _terms(terms) {
    if constexpr (Same<I, MultiIndex>) {
        _terms.reverse_lexicographic_sort();
    }
    for (auto iter = _terms.begin(); iter != _terms.end(); ++iter) {
        static_cast<void>(_checked_degree(iter->index()));
        auto next = iter;
        ++next;
        ARIADNE_PRECONDITION(next == _terms.end() || iter->index() != next->index());
    }
}

template<class I, class X>
template<class Q>
Q ChebyshevPolynomial<I, X>::_compose_univariate(const UnivariateChebyshevPolynomial<X>& p, const Q& inner, Q zero) {
    const auto pr = zero.precision();
    Q result = zero;
    Q previous = zero + X(1u, pr);
    Q current = zero + inner;
    const X two_value(2u, pr);
    SizeType basis_degree = 1u;
    for (auto term: p.expansion()) {
        const X coefficient(term.coefficient(), pr);
        if (same(coefficient, zero.zero_coefficient())) {
            continue;
        }
        const SizeType k = static_cast<DegreeType>(term.index());
        if (k == 0u) {
            result += coefficient;
        } else {
            while (basis_degree < k) {
                Q next = (current * inner) * two_value - previous;
                previous = std::move(current);
                current = std::move(next);
                ++basis_degree;
            }
            result += current * coefficient;
        }
    }
    return result;
}

template<class I, class X>
template<class Q>
Q ChebyshevPolynomial<I, X>::_compose_tensor(const MultivariateChebyshevPolynomial<X>& p, const Vector<Q>& inner, Q zero) {
    const auto pr = zero.precision();
    Q result = zero;
    std::vector<std::map<DegreeType, Q>> cache(inner.size());
    for (auto term: p.expansion()) {
        const X coefficient(term.coefficient(), pr);
        if (same(coefficient, zero.zero_coefficient())) {
            continue;
        }
        Q contribution = zero + coefficient;
        for (SizeType i = 0u; i != inner.size(); ++i) {
            const DegreeType basis_degree = term.index()[i];
            if (basis_degree == 0u) {
                continue;
            }
            auto entry = cache[i].find(basis_degree);
            if (entry == cache[i].end()) {
                const auto basis = UnivariateChebyshevPolynomial<X>::basis(basis_degree, pr);
                entry = cache[i].emplace(basis_degree, compose(basis, inner[i])).first;
            }
            contribution = contribution * entry->second;
        }
        result += contribution;
    }
    return result;
}

template<class I, class X>
template<class Emit>
void ChebyshevPolynomial<I, X>::_differentiate_basis(DegreeType basis_degree, const X& coefficient, Emit emit) {
    if (basis_degree == 0u) {
        return;
    }
    const auto pr = coefficient.precision();
    const X scaled = coefficient * X(static_cast<Nat>(basis_degree), pr);
    for (SizeType k = basis_degree; k != 0u;) {
        --k;
        emit(static_cast<DegreeType>(k), k == 0u ? scaled : X(scaled * 2));
        if (k == 0u) {
            break;
        }
        --k;
    }
}

template<class I, class X>
template<class Emit>
void ChebyshevPolynomial<I, X>::_integrate_basis(DegreeType basis_degree, const X& coefficient, Emit emit) {
    const auto pr = coefficient.precision();
    ARIADNE_PRECONDITION(basis_degree < std::numeric_limits<DegreeType>::max());
    if (basis_degree == 0u) {
        emit(DegreeType(1u), coefficient);
        return;
    }
    if (basis_degree == 1u) {
        const X quarter = hlf(hlf(coefficient));
        emit(DegreeType(2u), quarter);
        emit(DegreeType(0u), quarter);
        return;
    }
    const SizeType k = basis_degree;
    const X upper_weight = X(1u, pr) / X(static_cast<Nat>(2u * (k + 1u)), pr);
    const X lower_weight = X(1u, pr) / X(static_cast<Nat>(2u * (k - 1u)), pr);
    emit(static_cast<DegreeType>(k + 1u), X(coefficient * upper_weight));
    emit(static_cast<DegreeType>(k - 1u), X(-coefficient * lower_weight));
    if (k % 2u != 0u) {
        const X weight = upper_weight + lower_weight;
        // T_(k-1)(0) = (-1)^((k-1)/2); the other even basis value has opposite sign.
        emit(DegreeType(0u), X(coefficient * (((k - 1u) / 2u) % 2u == 0u ? weight : -weight)));
    }
}

template<class I, class X>
template<class Map, class J>
void ChebyshevPolynomial<I, X>::_accumulate_calculus_term(Map& terms, const J& index, const X& coefficient) {
    auto [iter, inserted] = terms.try_emplace(index, coefficient);
    if (not inserted) {
        iter->second += coefficient;
    }
}

template<class I, class X>
template<class ConvertBasis>
Expansion<MultiIndex, X> ChebyshevPolynomial<I, X>::_convert_tensor_basis(const Expansion<MultiIndex, X>& source, ConvertBasis convert_basis) {
    using Factor = std::vector<std::pair<DegreeType, X>>;
    const X zero = source.zero_coefficient();
    const SizeType dimension = source.argument_size();
    std::map<DegreeType, Factor> cache;
    std::map<MultiIndex, X, ReverseLexicographicLess> coefficients;
    for (auto term: source) {
        if (same(term.coefficient(), zero)) {
            continue;
        }
        const auto input_index = term.index();
        MultiIndex output_index = MultiIndex::zero(dimension);
        std::vector<std::pair<SizeType, const Factor*>> factors;
        for (SizeType i = 0u; i != dimension; ++i) {
            const DegreeType basis_degree = input_index[i];
            if (basis_degree == 0u) {
                continue;
            }
            auto [entry, inserted] = cache.try_emplace(basis_degree);
            if (inserted) {
                // Both scalar conversions return only nonzero coefficients.
                const auto converted = convert_basis(basis_degree);
                for (auto coefficient: converted.expansion()) {
                    entry->second.emplace_back(static_cast<DegreeType>(coefficient.index()), coefficient.coefficient());
                }
            }
            factors.emplace_back(i, &entry->second);
        }
        // Only nonconstant coordinates take part in the recursion.
        auto accumulate = [&](auto&& self, SizeType k, const X& value) -> Void {
            if (k == factors.size()) {
                auto [entry, inserted] = coefficients.try_emplace(output_index, value);
                if (not inserted) {
                    entry->second += value;
                }
                return;
            }
            const auto& factor = factors[k];
            for (const auto& [basis_degree, coefficient]: *factor.second) {
                output_index[factor.first] = basis_degree;
                self(self, k + 1u, X(value * coefficient));
            }
        };
        accumulate(accumulate, 0u, term.coefficient());
    }
    Expansion<MultiIndex, X> result(dimension, zero.precision());
    for (const auto& [index, coefficient]: coefficients) {
        if (not same(coefficient, zero)) {
            result.append(index, coefficient);
        }
    }
    return result;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::from_monomial(const Polynomial<I, X>& p) -> ChebyshevPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const X zero = p.expansion().zero_coefficient();
        ChebyshevPolynomial<I, X> result(zero.precision());
        if (p.expansion().empty()) {
            return result;
        }
        const SizeType basis_degree = p.degree();
        std::vector<X> coefficients(basis_degree + 1u, zero);
        for (auto term: p.expansion()) {
            coefficients[static_cast<DegreeType>(term.index())] += term.coefficient();
        }

        // Expand x^k in the Chebyshev basis using x*T_0=T_1
        // and x*T_j=(T_{j-1}+T_{j+1})/2 for j>0.
        std::vector<X> power(basis_degree + 1u, zero);
        std::vector<X> next(basis_degree + 1u, zero);
        std::vector<X> converted(basis_degree + 1u, zero);
        power[0u] = X(1u, zero.precision());
        for (SizeType k = 0u;; ++k) {
            if (not same(coefficients[k], zero)) {
                for (SizeType j = 0u; j <= k; ++j) {
                    if (not same(power[j], zero)) {
                        converted[j] += coefficients[k] * power[j];
                    }
                }
            }
            if (k == basis_degree) {
                break;
            }
            std::fill(next.begin(), next.end(), zero);
            next[1u] = power[0u];
            for (SizeType j = 1u; j <= k; ++j) {
                const X half = hlf(power[j]);
                next[j - 1u] += half;
                next[j + 1u] += half;
            }
            power.swap(next);
        }
        for (SizeType j = 0u; j <= basis_degree; ++j) {
            if (not same(converted[j], zero)) {
                result._terms.append(static_cast<DegreeType>(j), converted[j]);
            }
        }
        return result;
    } else {
        const X zero = p.expansion().zero_coefficient();
        // Reject unrepresentable total degrees before any tensor expansion.
        for (auto term: p.expansion()) {
            static_cast<void>(_checked_degree(term.index()));
        }
        auto terms = _convert_tensor_basis(p.expansion(), [&](DegreeType basis_degree) {
            UnivariatePolynomial<X> power(SizeOne(), zero);
            power.expansion().append(UniIndex(basis_degree), X(1u, zero.precision()));
            return UnivariateChebyshevPolynomial<X>::from_monomial(power);
        });
        ChebyshevPolynomial<I, X> result(p.argument_size(), zero.precision());
        result._terms = std::move(terms);
        return result;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::to_monomial() const -> Polynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const X zero = this->zero_coefficient();
        Polynomial<I, X> result(SizeOne(), zero);
        if (_terms.empty()) {
            return result;
        }
        const SizeType basis_degree = this->degree();
        std::vector<X> previous(basis_degree + 1u, zero);
        std::vector<X> current(basis_degree + 1u, zero);
        std::vector<X> next(basis_degree + 1u, zero);
        std::vector<X> converted(basis_degree + 1u, zero);
        current[0u] = X(1u, zero.precision());
        auto iter = _terms.begin();
        for (SizeType k = 0u;; ++k) {
            // The final stored term has index basis_degree, where the loop stops.
            if (iter->index() == k) {
                if (not same(iter->coefficient(), zero)) {
                    for (SizeType j = 0u; j <= k; ++j) {
                        if (not same(current[j], zero)) {
                            converted[j] += iter->coefficient() * current[j];
                        }
                    }
                }
                ++iter;
            }
            if (k == basis_degree) {
                break;
            }
            std::fill(next.begin(), next.end(), zero);
            if (k == 0u) {
                next[1u] = current[0u];
            } else {
                // T_{k+1}=2*x*T_k-T_{k-1} in the monomial basis.
                for (SizeType j = 0u; j <= k; ++j) {
                    next[j + 1u] += current[j] * 2;
                }
                for (SizeType j = 0u; j < k; ++j) {
                    next[j] -= previous[j];
                }
            }
            previous.swap(current);
            current.swap(next);
        }
        // Monomial Horner evaluation expects descending indices.
        for (SizeType j = basis_degree + 1u; j != 0u; --j) {
            if (not same(converted[j - 1u], zero)) {
                result.expansion().append(UniIndex(static_cast<DegreeType>(j - 1u)), converted[j - 1u]);
            }
        }
        return result;
    } else {
        const auto pr = this->precision();
        auto terms = _convert_tensor_basis(_terms, [&](DegreeType basis_degree) {
            return UnivariateChebyshevPolynomial<X>::basis(basis_degree, pr).to_monomial();
        });
        Polynomial<I, X> result(this->argument_size(), this->zero_coefficient());
        result.expansion() = std::move(terms);
        return result;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::affine_restrict(const Argument<X>& offset, const Argument<X>& scale) const -> ChebyshevPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        const auto pr = min(this->precision(), min(offset.precision(), scale.precision()));
        ChebyshevPolynomial<I, X> inner(pr);
        const X zero(0u, pr);
        const X shift(offset, pr);
        const X slope(scale, pr);
        if (not same(shift, zero)) {
            inner.set_coefficient(0u, shift);
        }
        if (not same(slope, zero)) {
            inner.set_coefficient(1u, slope);
        }
        return compose(*this, inner);
    } else {
        const SizeType dimension = this->argument_size();
        ARIADNE_PRECONDITION(offset.size() == dimension);
        ARIADNE_PRECONDITION(scale.size() == dimension);
        const auto pr = min(this->precision(), min(offset.zero_element().precision(), scale.zero_element().precision()));
        const X zero(0u, pr);
        Vector<ChebyshevPolynomial<I, X>> inner(dimension, ChebyshevPolynomial<I, X>(dimension, pr));
        for (SizeType i = 0u; i != dimension; ++i) {
            const X shift(offset[i], pr);
            const X slope(scale[i], pr);
            if (not same(shift, zero)) {
                inner[i].set_coefficient(MultiIndex::zero(dimension), shift);
            }
            if (not same(slope, zero)) {
                inner[i].set_coefficient(MultiIndex::unit(dimension, i), slope);
            }
        }
        return compose(*this, inner);
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::_compose(const UnivariateChebyshevPolynomial<X>& q) const -> UnivariateChebyshevPolynomial<X>
    requires Same<I, UniIndex>
{
    return _compose_univariate(*this, q, UnivariateChebyshevPolynomial<X>(min(this->precision(), q.precision())));
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::_compose(const MultivariateChebyshevPolynomial<X>& q) const -> MultivariateChebyshevPolynomial<X>
    requires Same<I, UniIndex>
{
    return _compose_univariate(*this, q, MultivariateChebyshevPolynomial<X>(q.argument_size(), min(this->precision(), q.precision())));
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::_compose(const Vector<UnivariateChebyshevPolynomial<X>>& q) const -> UnivariateChebyshevPolynomial<X>
    requires Same<I, MultiIndex>
{
    ARIADNE_PRECONDITION(q.size() == this->argument_size());
    const auto pr = min(this->precision(), q.zero_element().precision());
    return _compose_tensor(*this, q, UnivariateChebyshevPolynomial<X>(pr));
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::_compose(const Vector<MultivariateChebyshevPolynomial<X>>& q) const -> MultivariateChebyshevPolynomial<X>
    requires Same<I, MultiIndex>
{
    ARIADNE_PRECONDITION(q.size() == this->argument_size());
    const auto prototype = q.zero_element();
    const auto pr = min(this->precision(), prototype.precision());
    return _compose_tensor(*this, q, MultivariateChebyshevPolynomial<X>(prototype.argument_size(), pr));
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::differentiate(SizeType coordinate) -> ChebyshevPolynomial<I, X>& {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(coordinate == 0u);
        const X zero = this->zero_coefficient();
        std::map<DegreeType, X> terms;
        for (auto term: _terms) {
            if (not same(term.coefficient(), zero)) {
                _differentiate_basis(static_cast<DegreeType>(term.index()), term.coefficient(),
                                     [&](DegreeType basis_degree, const X& coefficient) {
                                         _accumulate_calculus_term(terms, basis_degree, coefficient);
                                     });
            }
        }
        ChebyshevPolynomial<I, X> result(this->precision());
        for (const auto& [basis_degree, coefficient]: terms) {
            if (not same(coefficient, zero)) {
                result._terms.append(basis_degree, coefficient);
            }
        }
        *this = std::move(result);
        return *this;
    } else {
        ARIADNE_PRECONDITION(coordinate < this->argument_size());
        const X zero = this->zero_coefficient();
        std::map<MultiIndex, X, ReverseLexicographicLess> terms;
        for (auto term: _terms) {
            if (not same(term.coefficient(), zero)) {
                MultiIndex index = term.index();
                _differentiate_basis(index[coordinate], term.coefficient(),
                                     [&](DegreeType basis_degree, const X& coefficient) {
                                         index[coordinate] = basis_degree;
                                         _accumulate_calculus_term(terms, index, coefficient);
                                     });
            }
        }
        ChebyshevPolynomial<I, X> result(this->argument_size(), this->precision());
        for (const auto& [index, coefficient]: terms) {
            if (not same(coefficient, zero)) {
                result._terms.append(index, coefficient);
            }
        }
        *this = std::move(result);
        return *this;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::antidifferentiate(SizeType coordinate) -> ChebyshevPolynomial<I, X>& {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(coordinate == 0u);
        const X zero = this->zero_coefficient();
        std::map<DegreeType, X> terms;
        for (auto term: _terms) {
            if (not same(term.coefficient(), zero)) {
                _integrate_basis(static_cast<DegreeType>(term.index()), term.coefficient(),
                                 [&](DegreeType basis_degree, const X& coefficient) {
                                     _accumulate_calculus_term(terms, basis_degree, coefficient);
                                 });
            }
        }
        ChebyshevPolynomial<I, X> result(this->precision());
        for (const auto& [basis_degree, coefficient]: terms) {
            if (not same(coefficient, zero)) {
                result._terms.append(basis_degree, coefficient);
            }
        }
        *this = std::move(result);
        return *this;
    } else {
        ARIADNE_PRECONDITION(coordinate < this->argument_size());
        const X zero = this->zero_coefficient();
        std::map<MultiIndex, X, ReverseLexicographicLess> terms;
        for (auto term: _terms) {
            if (not same(term.coefficient(), zero)) {
                MultiIndex index = term.index();
                ARIADNE_PRECONDITION(_checked_degree(index) < std::numeric_limits<DegreeType>::max());
                _integrate_basis(index[coordinate], term.coefficient(),
                                 [&](DegreeType basis_degree, const X& coefficient) {
                                     index[coordinate] = basis_degree;
                                     _accumulate_calculus_term(terms, index, coefficient);
                                 });
            }
        }
        ChebyshevPolynomial<I, X> result(this->argument_size(), this->precision());
        for (const auto& [index, coefficient]: terms) {
            if (not same(coefficient, zero)) {
                result._terms.append(index, coefficient);
            }
        }
        *this = std::move(result);
        return *this;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::operator[](CoefficientIndex index) const -> const X& {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(index <= std::numeric_limits<DegreeType>::max());
        return _terms[UniIndex(static_cast<DegreeType>(index))];
    } else {
        ARIADNE_PRECONDITION(index.size() == this->argument_size());
        return _terms[index];
    }
}

template<class I, class X>
Void ChebyshevPolynomial<I, X>::set_coefficient(CoefficientIndex index, const X& coefficient) {
    if constexpr (Same<I, UniIndex>) {
        ARIADNE_PRECONDITION(index <= std::numeric_limits<DegreeType>::max());
        const X value = coefficient;
        _terms.set(UniIndex(static_cast<DegreeType>(index)), value);
    } else {
        ARIADNE_PRECONDITION(index.size() == this->argument_size());
        static_cast<void>(_checked_degree(index));
        // Copy inputs before an insertion can invalidate references into the expansion.
        const MultiIndex key = index;
        const X value = coefficient;
        auto iter = _terms.begin();
        while (iter != _terms.end() && reverse_lexicographic_less(iter->index(), key)) {
            ++iter;
        }
        if (iter != _terms.end() && iter->index() == key) {
            iter->coefficient() = value;
        } else {
            _terms.insert(iter, key, value);
        }
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::constant(const X& x) -> ChebyshevPolynomial<I, X>
    requires Same<I, UniIndex>
{
    ChebyshevPolynomial<I, X> cmr(x.precision());
    cmr._terms.append(0u, x);
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::constant(Number<NumberParadigm> c, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, UniIndex>
{
    ChebyshevPolynomial<I, X> cmr(pr);
    cmr._terms.append(0u, _number_coefficient(c, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::coordinate(PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, UniIndex>
{
    ChebyshevPolynomial<I, X> cmr(pr);
    cmr._terms.append(1u, X(1, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::basis(SizeType k, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, UniIndex>
{
    ARIADNE_PRECONDITION(k <= std::numeric_limits<DegreeType>::max());
    ChebyshevPolynomial<I, X> cmr(pr);
    cmr._terms.append(static_cast<DegreeType>(k), X(1, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::constant(SizeType as, const X& c) -> ChebyshevPolynomial<I, X>
    requires Same<I, MultiIndex>
{
    ChebyshevPolynomial<I, X> cmr(as, c.precision());
    cmr._terms.append(MultiIndex::zero(as), c);
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::constant(SizeType as, Number<NumberParadigm> c, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, MultiIndex>
{
    ChebyshevPolynomial<I, X> cmr(as, pr);
    cmr._terms.append(MultiIndex::zero(as), _number_coefficient(c, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::coordinate(SizeType as, SizeType i, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, MultiIndex>
{
    ChebyshevPolynomial<I, X> cmr(as, pr);
    cmr._terms.append(MultiIndex::unit(as, i), X(1, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::basis(SizeType as, SizeType i, SizeType k, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, MultiIndex>
{
    ARIADNE_PRECONDITION(i < as);
    ARIADNE_PRECONDITION(k <= std::numeric_limits<DegreeType>::max());
    ChebyshevPolynomial<I, X> cmr(as, pr);
    cmr._terms.append(MultiIndex::unit(as, i) * static_cast<DegreeType>(k), X(1, pr));
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::basis(const MultiIndex& index, PR pr) -> ChebyshevPolynomial<I, X>
    requires Same<I, MultiIndex>
{
    static_cast<void>(_checked_degree(index));
    ChebyshevPolynomial<I, X> result(index.size(), pr);
    result._terms.append(index, X(1u, pr));
    return result;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::create_constant(Number<NumberParadigm> c) -> ChebyshevPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        return ChebyshevPolynomial<I, X>::constant(c, this->precision());
    } else {
        return ChebyshevPolynomial<I, X>::constant(this->argument_size(), c, this->precision());
    }
}

template<class I, class X>
X ChebyshevPolynomial<I, X>::range() const
    requires (Same<X, FloatBounds<PR>> || Same<X, FloatUpperInterval<PR>>)
{
    X constant = this->zero_coefficient();
    MagType<X> radius = mag(this->zero_coefficient());
    for (auto term: this->_terms) {
        if (_checked_degree(term.index()) == 0u) {
            constant = term.coefficient();
        } else {
            radius += mag(term.coefficient());
        }
    }
    // The radius is an outward-rounded positive upper bound.
    if constexpr (Same<X, FloatUpperInterval<PR>>) {
        // Construct both directed endpoints at the polynomial's native precision.
        return constant + X(-radius.raw(), radius.raw(), this->precision());
    } else {
        return constant + X(-radius.raw(), radius.raw());
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::truncate(DegreeType max_degree) -> MagType<X> {
    ChebyshevPolynomial<I, X> retained(_terms.argument_size(), this->precision());
    MagType<X> discarded = mag(this->zero_coefficient());
    for (auto term: this->_terms) {
        if (_checked_degree(term.index()) > max_degree) {
            discarded += mag(term.coefficient());
        } else {
            retained._terms.append(term.index(), term.coefficient());
        }
    }
    *this = std::move(retained);
    return discarded;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::sweep(const MagType<X>& cutoff) -> MagType<X> {
    const auto& bound = cutoff.raw();
    ARIADNE_PRECONDITION(bound >= nul(bound));
    ChebyshevPolynomial<I, X> retained(_terms.argument_size(), this->precision());
    MagType<X> discarded = mag(this->zero_coefficient());
    for (auto term: this->_terms) {
        const auto magnitude = mag(term.coefficient());
        if (magnitude.raw() <= bound) {
            discarded += magnitude;
        } else {
            retained._terms.append(term.index(), term.coefficient());
        }
    }
    *this = std::move(retained);
    return discarded;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::sup_norm() const -> MagType<X> {
    MagType<X> r = mag(this->zero_coefficient());
    for (auto term: this->_terms) {
        r += mag(term.coefficient());
    }
    return r;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Nul, const ChebyshevPolynomial& cm) -> ChebyshevPolynomial<I, X> {
    return ChebyshevPolynomial<I, X>(cm._terms.argument_size(), cm.precision());
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Hlf, ChebyshevPolynomial cm) -> ChebyshevPolynomial<I, X> {
    for (auto term: cm._terms) {
        term.coefficient() = hlf(term.coefficient());
    }
    return cm;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Pos, ChebyshevPolynomial cm) -> ChebyshevPolynomial<I, X> {
    for (auto term: cm._terms) {
        term.coefficient() = +term.coefficient();
    }
    return cm;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Neg, ChebyshevPolynomial cm) -> ChebyshevPolynomial<I, X> {
    for (auto term: cm._terms) {
        term.coefficient() = -term.coefficient();
    }
    return cm;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Sqr, ChebyshevPolynomial cm) -> ChebyshevPolynomial<I, X> {
    return cm * cm;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Add, ChebyshevPolynomial cm, const X& s) -> ChebyshevPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        if (cm._terms.empty()) {
            cm._terms.append(0u, s);
        } else if (cm._terms.front().index() == 0) {
            cm._terms.front().coefficient() += s;
        } else {
            cm._terms.prepend(0u, s);
        }
        return cm;
    } else {
        // Reverse lexicographic order places the zero multi-index last.
        if (not cm._terms.empty() && cm._terms.back().index().degree() == 0u) {
            cm._terms.back().coefficient() += s;
        } else {
            cm._terms.append(MultiIndex::zero(cm.argument_size()), s);
        }
        return cm;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Mul, ChebyshevPolynomial cm, const X& s) -> ChebyshevPolynomial<I, X> {
    for (auto term: cm._terms) {
        term.coefficient() *= s;
    }
    return cm;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Add, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2) -> ChebyshevPolynomial<I, X> {
    const auto dimension = cm1._terms.argument_size();
    ARIADNE_PRECONDITION(dimension == cm2._terms.argument_size());
    ChebyshevPolynomial<I, X> cmr(dimension, min(cm1.precision(), cm2.precision()));
    auto iter1 = cm1._terms.begin();
    auto iter2 = cm2._terms.begin();
    while (iter1 != cm1._terms.end() && iter2 != cm2._terms.end()) {
        if (iter1->index() == iter2->index()) {
            cmr._terms.append(iter1->index(), iter1->coefficient() + iter2->coefficient());
            ++iter1;
            ++iter2;
        } else if ([&] {
                       if constexpr (Same<I, UniIndex>) {
                           return iter1->index() < iter2->index();
                       } else {
                           return reverse_lexicographic_less(iter1->index(), iter2->index());
                       }
                   }()) {
            cmr._terms.append(iter1->index(), iter1->coefficient());
            ++iter1;
        } else { // iter1->index()>iter2->index()
            cmr._terms.append(iter2->index(), iter2->coefficient());
            ++iter2;
        }
    }
    while (iter1 != cm1._terms.end()) {
        cmr._terms.append(iter1->index(), iter1->coefficient());
        ++iter1;
    }
    while (iter2 != cm2._terms.end()) {
        cmr._terms.append(iter2->index(), iter2->coefficient());
        ++iter2;
    }
    return cmr;
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Sub, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2) -> ChebyshevPolynomial<I, X> {
    return add(cm1, neg(cm2));
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::apply(Mul, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2) -> ChebyshevPolynomial<I, X> {
    if constexpr (Same<I, UniIndex>) {
        PR pr = min(cm1.precision(), cm2.precision());
        if (cm1._terms.empty() || cm2._terms.empty()) {
            return ChebyshevPolynomial<I, X>(pr);
        }
        const SizeType first_degree = cm1.degree();
        const SizeType second_degree = cm2.degree();
        constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
        ARIADNE_PRECONDITION(second_degree <= limit - first_degree);
        X z(pr);
        Array<X> buf(first_degree + second_degree + 1u, z);
        for (auto term1: cm1._terms) {
            for (auto term2: cm2._terms) {
                X coefficient_product = term1.coefficient() * term2.coefficient();
                const SizeType i1 = static_cast<DegreeType>(term1.index());
                const SizeType i2 = static_cast<DegreeType>(term2.index());
                buf[i1 >= i2 ? i1 - i2 : i2 - i1] += coefficient_product;
                buf[i1 + i2] += coefficient_product;
            }
        }
        ChebyshevPolynomial<I, X> cmr(pr);
        for (SizeType i = 0; i != buf.size(); ++i) {
            cmr._terms.append(static_cast<DegreeType>(i), hlf(buf[i]));
        }
        return cmr;
    } else {
        ARIADNE_PRECONDITION(cm1.argument_size() == cm2.argument_size());
        const SizeType n = cm1.argument_size();
        PR pr = min(cm1.precision(), cm2.precision());
        ChebyshevPolynomial<I, X> result(n, pr);
        const X& z = result.zero_coefficient();

        // T_i(t) T_j(t) = (T_{i+j}(t) + T_{|i-j|}(t))/2.
        // If either degree is zero, the two contributions coincide.
        std::map<MultiIndex, X, ReverseLexicographicLess> coefficients;
        for (auto term1: cm1._terms) {
            for (auto term2: cm2._terms) {
                X product = term1.coefficient() * term2.coefficient();
                if (same(product, z)) {
                    continue;
                }
                auto a = term1.index();
                auto b = term2.index();
                // Every sum/difference branch is bounded by the all-sum total degree.
                const SizeType first_degree = _checked_degree(a);
                const SizeType second_degree = _checked_degree(b);
                constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
                ARIADNE_PRECONDITION(second_degree <= limit - first_degree);
                MultiIndex index(n);
                auto accumulate = [&](auto&& self, SizeType k, const X& c) -> Void {
                    if (k == n) {
                        auto [iter, inserted] = coefficients.try_emplace(index, c);
                        if (not inserted) {
                            iter->second += c;
                        }
                        return;
                    }
                    DegreeType i = a[k];
                    DegreeType j = b[k];
                    if (i == 0u || j == 0u) {
                        index[k] = static_cast<DegreeType>(i + j);
                        self(self, k + 1u, c);
                    } else {
                        X half = c / 2;
                        index[k] = static_cast<DegreeType>(i + j);
                        self(self, k + 1u, half);
                        index[k] = static_cast<DegreeType>(i >= j ? i - j : j - i);
                        self(self, k + 1u, half);
                    }
                };
                accumulate(accumulate, 0u, product);
            }
        }

        for (const auto& [index, coefficient]: coefficients) {
            if (not same(coefficient, z)) {
                result._terms.append(index, coefficient);
            }
        }
        return result;
    }
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::operator()(const Argument<X>& x) const -> X {
    return _evaluate(*this, x);
}

template<class I, class X>
auto ChebyshevPolynomial<I, X>::_write(OutputStream& os) const -> OutputStream& {
    if constexpr (Same<I, UniIndex>) {
        for (auto term: this->_terms) {
            String c = to_str(term.coefficient());
            if (c.find('-') >= c.find_first_of("0123456789")) {
                os << "+";
            }
            os << c << "*T" << term.index();
        }
        return os;
    } else {
        for (auto term_iter = this->_terms.begin(); term_iter != this->_terms.end(); ++term_iter) {
            const auto& term = *term_iter;
            String cs = to_str(term.coefficient());
            if (cs.find('-') >= cs.find_first_of("0123456789") && term_iter != this->_terms.begin()) {
                os << "+";
            }
            os << cs;
            for (SizeType i = 0; i != this->argument_size(); ++i) {
                if (term.index()[i] != 0) {
                    os << "*T" << term.index()[i] << "(x" << i << ")";
                }
            }
        }
        return os;
    }
}

} // namespace Ariadne
