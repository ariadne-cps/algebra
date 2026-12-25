/***************************************************************************
 *            algebra/chebyshev_polynomial.hpp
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
 *  GNU Library General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

/** @file algebra/chebyshev_polynomial.hpp
 *  @brief Chebyshev polynomials and their algebraic operations.
 */

#ifndef ARIADNE_CHEBYSHEV_POLYNOMIAL_HPP
#define ARIADNE_CHEBYSHEV_POLYNOMIAL_HPP

#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <type_traits>

#include "algebra/covector.hpp"
#include "algebra/declarations.hpp"
#include "algebra/expansion.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/operations.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "interval/interval.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/pointer.hpp"
#include "utility/typedefs.hpp"

namespace Ariadne {

/** @brief Sparse Chebyshev polynomial on the normalized scalar interval or tensor box.
 *  Preserve increasing scalar index order and reverse lexicographic tensor
 *  order; these affect coefficient access and numerical accumulation.
 */
template<class I, class X>
class ChebyshevPolynomial : public DispatchAlgebraOperations<ChebyshevPolynomial<I, X>, X> {
    static_assert(Same<I, UniIndex> || Same<I, MultiIndex>);
    using P = typename X::Paradigm;
    using PR = typename X::PrecisionType;
    // Directed interval endpoints have UpperTag, not a Number paradigm.
    using NumberParadigm = std::conditional_t<Same<X, FloatUpperInterval<PR>>, ValidatedTag, P>;
    static X _number_coefficient(const Number<NumberParadigm>& value, PR pr) {
        if constexpr (Same<X, FloatUpperInterval<PR>>) {
            return factory(X(pr)).create(value);
        } else {
            return X(value, pr);
        }
    }
    using Terms = std::conditional_t<Same<I, UniIndex>, SortedExpansion<I, X, IndexLess>, Expansion<I, X>>;
    Terms _terms;

  public:
    using Paradigm = P;
    using PrecisionType = PR;
    using NumericType = X;
    using IndexType = I;
    using ArgumentSizeType = typename IndexTraits<I>::SizeOfType;
    template<class Y>
    using Argument = typename IndexTraits<I>::template Argument<Y>;
    using ConstIterator = typename Expansion<I, X>::ConstIterator;
    using CoefficientIndex = std::conditional_t<Same<I, UniIndex>, SizeType, const I&>;

    /** @brief Construct a zero polynomial with the supplied dimension and precision. */
    ChebyshevPolynomial(ArgumentSizeType as, PR pr) : _terms(as, pr) {}
    /** @brief Construct a scalar zero polynomial. */
    ChebyshevPolynomial(PR pr)
        requires Same<I, UniIndex>
        : _terms(SizeOne(), pr) {}
    /** @brief Construct from a sparse expansion, checking uniqueness and order. */
    explicit ChebyshevPolynomial(const Expansion<I, X>& terms);
    /** @brief Construct scalar modes from a coefficient generator. */
    ChebyshevPolynomial(DegreeType d, const std::function<X(DegreeType)>& g)
        requires Same<I, UniIndex>
        : _terms(SizeOne(), get_characteristics(g(0))) {
        for (SizeType i = 0; i <= static_cast<SizeType>(d); ++i) {
            const DegreeType index = static_cast<DegreeType>(i);
            _terms.append(index, g(index));
        }
    }

    /** @brief Construct a scalar constant from a number and precision. */
    static ChebyshevPolynomial constant(Number<NumberParadigm> y, PR pr)
        requires Same<I, UniIndex>;
    /** @brief Construct a scalar constant. */
    static ChebyshevPolynomial constant(const X& c)
        requires Same<I, UniIndex>;
    /** @brief Construct a tensor constant from a number and precision. */
    static ChebyshevPolynomial constant(SizeType as, Number<NumberParadigm> y, PR pr)
        requires Same<I, MultiIndex>;
    /** @brief Construct a tensor constant. */
    static ChebyshevPolynomial constant(SizeType as, const X& c)
        requires Same<I, MultiIndex>;
    /** @brief Construct the scalar identity. */
    static ChebyshevPolynomial coordinate(PR pr)
        requires Same<I, UniIndex>;
    /** @brief Construct a coordinate of the tensor box. */
    static ChebyshevPolynomial coordinate(SizeType as, SizeType i, PR pr)
        requires Same<I, MultiIndex>;
    /** @brief Construct a scalar Chebyshev basis element. */
    static ChebyshevPolynomial basis(SizeType k, PR pr)
        requires Same<I, UniIndex>;
    /** @brief Construct a tensor basis element active along one axis. */
    static ChebyshevPolynomial basis(SizeType as, SizeType i, SizeType k, PR pr)
        requires Same<I, MultiIndex>;
    /** @brief Construct a tensor basis element. */
    static ChebyshevPolynomial basis(const MultiIndex& index, PR pr)
        requires Same<I, MultiIndex>;
    /** @brief Construct a constant compatible with this polynomial. */
    ChebyshevPolynomial create_constant(Number<NumberParadigm> y);

    /** @brief Convert monomials in the same coordinates to Chebyshev form. */
    static ChebyshevPolynomial from_monomial(const Polynomial<I, X>& p);
    /** @brief Convert to sparse monomials in the same coordinates. */
    Polynomial<I, X> to_monomial() const;
    /** @brief Pull back by a scalar or coordinatewise affine transformation. */
    ChebyshevPolynomial affine_restrict(const Argument<X>& offset, const Argument<X>& scale) const;
    friend ChebyshevPolynomial affine_restrict(const ChebyshevPolynomial& p, const Argument<X>& offset, const Argument<X>& scale) {
        return p.affine_restrict(offset, scale);
    }

    /** @brief Substitute a scalar inner polynomial into a scalar outer polynomial. */
    friend UnivariateChebyshevPolynomial<X> compose(const ChebyshevPolynomial& p, const UnivariateChebyshevPolynomial<X>& q)
        requires Same<I, UniIndex>
    { return p._compose(q); }
    /** @brief Substitute a tensor inner polynomial into a scalar outer polynomial. */
    friend MultivariateChebyshevPolynomial<X> compose(const ChebyshevPolynomial& p, const MultivariateChebyshevPolynomial<X>& q)
        requires Same<I, UniIndex>
    { return p._compose(q); }
    /** @brief Substitute scalar inner polynomials into a tensor outer polynomial. */
    friend UnivariateChebyshevPolynomial<X> compose(const ChebyshevPolynomial& p, const Vector<UnivariateChebyshevPolynomial<X>>& q)
        requires Same<I, MultiIndex>
    { return p._compose(q); }
    /** @brief Substitute tensor inner polynomials into a tensor outer polynomial. */
    friend MultivariateChebyshevPolynomial<X> compose(const ChebyshevPolynomial& p, const Vector<MultivariateChebyshevPolynomial<X>>& q)
        requires Same<I, MultiIndex>
    { return p._compose(q); }

    /** @brief Differentiate along the selected normalized coordinate. */
    ChebyshevPolynomial& differentiate(SizeType coordinate = 0u);
    /** @brief Integrate along the selected normalized coordinate, anchored at zero. */
    ChebyshevPolynomial& antidifferentiate(SizeType coordinate = 0u);
    friend ChebyshevPolynomial derivative(ChebyshevPolynomial p, SizeType coordinate = 0u) {
        p.differentiate(coordinate);
        return p;
    }
    friend ChebyshevPolynomial antiderivative(ChebyshevPolynomial p, SizeType coordinate = 0u) {
        p.antidifferentiate(coordinate);
        return p;
    }

    /** @brief Return the dimension for a tensor polynomial. */
    SizeType argument_size() const
        requires Same<I, MultiIndex>
    { return _terms.argument_size(); }
    /** @brief Return the largest stored total degree, including structural zeros. */
    DegreeType degree() const {
        if constexpr (Same<I, UniIndex>) {
            return _terms.empty() ? DegreeType(0u) : static_cast<DegreeType>(_terms.back().index());
        } else {
            DegreeType result = 0u;
            for (auto term: _terms) {
                result = std::max(result, _checked_degree(term.index()));
            }
            return result;
        }
    }
    /** @brief Return the stored coefficient precision. */
    PR precision() const { return _terms.zero_coefficient().precision(); }
    /** @brief Return the characteristics required to construct a compatible zero. */
    auto characteristics() const {
        if constexpr (Same<I, UniIndex>) {
            return precision();
        } else {
            return Tuple<SizeType, PR>(argument_size(), precision());
        }
    }
    /** @brief Return the stored zero coefficient. */
    const X& zero_coefficient() const { return _terms.zero_coefficient(); }
    /** @brief Read the coefficient at the checked index. */
    const X& operator[](CoefficientIndex index) const;
    /** @brief Replace the coefficient at the checked index, retaining ordering. */
    Void set_coefficient(CoefficientIndex index, const X& coefficient);
    /** @brief Count stored modes, including structural zeros. */
    SizeType number_of_terms() const { return _terms.number_of_terms(); }
    /** @brief Return the native sparse expansion. */
    const Expansion<I, X>& expansion() const { return _terms; }
    /** @brief Return a validated range enclosure on the unit box. */
    X range() const
        requires (Same<X, FloatBounds<PR>> || Same<X, FloatUpperInterval<PR>>);
    friend X range(const ChebyshevPolynomial& p)
        requires (Same<X, FloatBounds<PR>> || Same<X, FloatUpperInterval<PR>>)
    { return p.range(); }
    /** @brief Discard terms of total degree above the limit, returning their magnitude sum. */
    MagType<X> truncate(DegreeType max_degree);
    /** @brief Discard terms at or below the magnitude cutoff, returning their magnitude sum. */
    MagType<X> sweep(const MagType<X>& cutoff);
    /** @brief Return the coefficient magnitude sum. */
    MagType<X> sup_norm() const;
    friend MagType<X> sup_norm(const ChebyshevPolynomial& p) { return p.sup_norm(); }

    /** @brief Test equality of the operands. */
    friend decltype(auto) operator==(const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2)
        requires Same<I, UniIndex>
    {
        return cm1._terms == cm2._terms;
    }

    /** @brief Return the sum or unary positive value. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial operator+(ChebyshevPolynomial p, const Y& c)
        requires Same<I, UniIndex>
    {
        X xc = p.zero_coefficient();
        xc = c;
        return p + xc;
    }
    /** @brief Return the difference or additive inverse. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial operator-(ChebyshevPolynomial p, const Y& c)
        requires Same<I, UniIndex>
    {
        X xc = p.zero_coefficient();
        xc = c;
        return p - xc;
    }
    /** @brief Return the product. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial operator*(const Y& c, ChebyshevPolynomial p)
        requires Same<I, UniIndex>
    {
        X xc = p.zero_coefficient();
        xc = c;
        return xc * p;
    }
    /** @brief Return the product. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial operator*(ChebyshevPolynomial p, const Y& c)
        requires Same<I, UniIndex>
    {
        X xc = p.zero_coefficient();
        xc = c;
        return p * xc;
    }
    /** @brief Return the quotient. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial operator/(ChebyshevPolynomial p, const Y& c)
        requires Same<I, UniIndex>
    {
        X xc = p.zero_coefficient();
        xc = c;
        return p / xc;
    }

    /** @brief Scale a tensor polynomial by a number. */
    friend ChebyshevPolynomial operator*(const Number<NumberParadigm>& s, ChebyshevPolynomial p)
        requires Same<I, MultiIndex>
    {
        return _number_coefficient(s, p.precision()) * p;
    }
    /** @brief Write the polynomial to a stream. */
    friend OutputStream& operator<<(OutputStream& os, const ChebyshevPolynomial& p) { return p._write(os); }
    /** @brief Evaluate with homogeneous coefficient and argument types. */
    X operator()(const Argument<X>& x) const;
    /** @brief Evaluate a scalar argument in the promoted arithmetic type. */
    template<class Y>
    friend decltype(auto) evaluate(const ChebyshevPolynomial& p, const Y& x)
        requires Same<I, UniIndex>
    {
        return _evaluate(p, x);
    }
    /** @brief Evaluate a homogeneous tensor argument. */
    friend X evaluate(const ChebyshevPolynomial& p, const Vector<X>& x)
        requires Same<I, MultiIndex>
    {
        return p(x);
    }
    /** @brief Evaluate a tensor argument in the promoted arithmetic type. */
    template<class Y>
    friend auto evaluate(const ChebyshevPolynomial& p, const Vector<Y>& x) -> ArithmeticType<X, Y>
        requires Same<I, MultiIndex>
    { return _evaluate(p, x); }

    /** @brief Implement dispatched polynomial operations. */
    static ChebyshevPolynomial apply(Pos, ChebyshevPolynomial cm);
    static ChebyshevPolynomial apply(Nul, const ChebyshevPolynomial& cm);
    static ChebyshevPolynomial apply(Hlf, ChebyshevPolynomial cm);
    static ChebyshevPolynomial apply(Neg, ChebyshevPolynomial cm);
    static ChebyshevPolynomial apply(Sqr, ChebyshevPolynomial cm);
    static ChebyshevPolynomial apply(Add, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2);
    static ChebyshevPolynomial apply(Sub, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2);
    static ChebyshevPolynomial apply(Mul, const ChebyshevPolynomial& cm1, const ChebyshevPolynomial& cm2);
    static ChebyshevPolynomial apply(Add, ChebyshevPolynomial cm, const X& s);
    static ChebyshevPolynomial apply(Mul, ChebyshevPolynomial cm, const X& s);
    /** @brief Write the native basis representation. */
    OutputStream& _write(OutputStream& os) const;
    /** @brief Retain the existing public scalar mixed-evaluation entry point. */
    template<class Y>
    static auto _evaluate(const ChebyshevPolynomial& f, const Y& x) -> ArithmeticType<X, Y>
        requires Same<I, UniIndex>
    {
        typedef ArithmeticType<X, Y> R;
        R r = x * 0;
        if (f._terms.empty()) {
            return r;
        }
        R p = x * 0 + 1;
        R c(x);
        R n(x);
        R tx = c * 2;
        SizeType k = 1;
        auto iter = f._terms.begin();
        if (iter->index() == 0) {
            r = iter->coefficient();
            ++iter;
        }
        while (iter != f._terms.end()) {
            while (k < iter->index()) {
                n = tx * c - p;
                p = c;
                c = n;
                ++k;
            }
            r += c * iter->coefficient();
            ++iter;
        }
        return r;
    }

  private:
    /** @brief Check the structural total degree before narrowing to DegreeType. */
    template<class J>
    static DegreeType _checked_degree(const J& index) {
        if constexpr (Same<I, UniIndex>) {
            return static_cast<DegreeType>(index);
        } else {
            SizeType result = 0u;
            constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
            for (SizeType i = 0u; i != index.size(); ++i) {
                ARIADNE_PRECONDITION(static_cast<SizeType>(index[i]) <= limit - result);
                result += index[i];
            }
            return static_cast<DegreeType>(result);
        }
    }
    /** @brief Workspace for lazily generated scalar basis values. */
    template<class R>
    class _ChebyshevValues {
        mutable List<R> _lst;

      public:
        /** @brief Construct a \c _ChebyshevValues from x. */
        _ChebyshevValues(const R& x) : _lst() {
            _lst.reserve(16);
            _lst.append(R(1, x.precision()));
            _lst.append(x);
        }
        /** @brief Return the selected element or component. */
        const R& operator[](SizeType i) const {
            for (SizeType j = _lst.size(); j <= i; ++j) {
                _lst.append(2 * _lst[1] * _lst[j - 1] - _lst[j - 2]);
            }
            return _lst[i];
        }
    };

    /** @brief Evaluate a tensor polynomial using cached basis values. */
    template<class Y>
    static auto _evaluate(const ChebyshevPolynomial& f, const Vector<Y>& x) -> ArithmeticType<X, Y>
        requires Same<I, MultiIndex>
    {
        using R = ArithmeticType<X, Y>;
        ARIADNE_PRECONDITION(x.size() == f.argument_size());

        R r(x.zero_element());
        if (f._terms.empty()) {
            return r;
        }

        List<_ChebyshevValues<R>> values;
        values.reserve(x.size());
        for (SizeType i = 0u; i != x.size(); ++i) {
            values.append(_ChebyshevValues<R>(R(x[i])));
        }

        for (auto entry: f._terms) {
            R term(entry.coefficient());
            for (SizeType i = 0u; i != x.size(); ++i) {
                term *= values[i][entry.index()[i]];
            }
            r += term;
        }
        return r;
    }

    /** @brief Compose a scalar outer polynomial using the native recurrence. */
    template<class Q>
    static Q _compose_univariate(const UnivariateChebyshevPolynomial<X>& p, const Q& inner, Q zero);
    /** @brief Compose a tensor outer polynomial using cached scalar basis compositions. */
    template<class Q>
    static Q _compose_tensor(const MultivariateChebyshevPolynomial<X>& p, const Vector<Q>& inner, Q zero);
    /** @brief Emit derivative contributions of a single mode. */
    template<class Emit>
    static void _differentiate_basis(DegreeType basis_degree, const X& coefficient, Emit emit);
    /** @brief Emit integral contributions of a single mode. */
    template<class Emit>
    static void _integrate_basis(DegreeType basis_degree, const X& coefficient, Emit emit);
    /** @brief Accumulate independent calculus contributions. */
    template<class Map, class J>
    static void _accumulate_calculus_term(Map& terms, const J& index, const X& coefficient);
    /** @brief Convert the active factors of a tensor expansion. */
    template<class ConvertBasis>
    static Expansion<MultiIndex, X> _convert_tensor_basis(const Expansion<MultiIndex, X>& source, ConvertBasis convert_basis);

    /** @brief Native scalar-to-scalar composition. */
    UnivariateChebyshevPolynomial<X> _compose(const UnivariateChebyshevPolynomial<X>& q) const
        requires Same<I, UniIndex>;
    /** @brief Native scalar-to-tensor composition. */
    MultivariateChebyshevPolynomial<X> _compose(const MultivariateChebyshevPolynomial<X>& q) const
        requires Same<I, UniIndex>;
    /** @brief Native tensor-to-scalar composition. */
    UnivariateChebyshevPolynomial<X> _compose(const Vector<UnivariateChebyshevPolynomial<X>>& q) const
        requires Same<I, MultiIndex>;
    /** @brief Native tensor-to-tensor composition. */
    MultivariateChebyshevPolynomial<X> _compose(const Vector<MultivariateChebyshevPolynomial<X>>& q) const
        requires Same<I, MultiIndex>;
};

/** @brief Operations supported by Chebyshev polynomial objects. */
template<class I, class X>
struct AlgebraOperations<ChebyshevPolynomial<I, X>, X> : public ChebyshevPolynomial<I, X> {};

} // namespace Ariadne

#endif // ARIADNE_CHEBYSHEV_POLYNOMIAL_HPP
