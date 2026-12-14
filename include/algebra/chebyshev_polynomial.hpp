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

#include "algebra/covector.hpp"
#include "algebra/expansion.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/operations.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/pointer.hpp"
#include "utility/typedefs.hpp"

namespace Ariadne {

struct IndexLess;

template<class X>
class UnivariateChebyshevPolynomial;
template<class X>
class MultivariateChebyshevPolynomial;

/** @brief Univariate polynomial in the Chebyshev basis. */
template<class X>
class UnivariateChebyshevPolynomial
    : public DispatchAlgebraOperations<UnivariateChebyshevPolynomial<X>, X> {
    typedef typename X::Paradigm P;
    typedef typename X::PrecisionType PR;
    SortedExpansion<UniIndex, X, IndexLess> _terms;

  public:
    template<class XX>
    using ChebyshevPolynomial = UnivariateChebyshevPolynomial<XX>;

    typedef P Paradigm;
    typedef PR PrecisionType;

    typedef X NumericType;

    /** @brief Construct a \c UnivariateChebyshevPolynomial from pr. */
    UnivariateChebyshevPolynomial(PR pr) : _terms(SizeOne(), pr) {}
    /** @brief Construct from native Chebyshev coefficients, sorting indices and rejecting duplicates. */
    explicit UnivariateChebyshevPolynomial(const Expansion<UniIndex, X>& terms);
    /** @brief Convert a monomial polynomial to Chebyshev coefficients without changing coefficient type. */
    static UnivariateChebyshevPolynomial<X> from_monomial(const UnivariatePolynomial<X>& p);
    /** @brief Convert to the monomial basis; interval coefficient dependencies may be lost. */
    UnivariatePolynomial<X> to_monomial() const;
    /** @brief Pull back by x=offset+scale*t; a subdomain restriction when the image lies in [-1,1]. */
    UnivariateChebyshevPolynomial<X> affine_restrict(const X& offset, const X& scale) const;
    /** @brief Pull back the polynomial by a scalar affine coordinate map. */
    friend UnivariateChebyshevPolynomial<X> affine_restrict(const UnivariateChebyshevPolynomial<X>& p, const X& offset, const X& scale) {
        return p.affine_restrict(offset, scale);
    }
    /** @brief Compose a univariate outer polynomial with a univariate inner polynomial. */
    friend UnivariateChebyshevPolynomial<X> compose(const UnivariateChebyshevPolynomial<X>& p, const UnivariateChebyshevPolynomial<X>& q) {
        return p._compose(q);
    }
    /** @brief Compose a univariate outer polynomial with a tensor-product inner polynomial. */
    friend MultivariateChebyshevPolynomial<X> compose(const UnivariateChebyshevPolynomial<X>& p, const MultivariateChebyshevPolynomial<X>& q) {
        return p._compose(q);
    }

  private:
    /** @brief Native composition with either Chebyshev representation. */
    UnivariateChebyshevPolynomial<X> _compose(const UnivariateChebyshevPolynomial<X>& q) const;
    /** @brief Native composition into the argument space of q. */
    MultivariateChebyshevPolynomial<X> _compose(const MultivariateChebyshevPolynomial<X>& q) const;

  public:
    /** @brief Differentiate in place with respect to the selected coordinate. */
    UnivariateChebyshevPolynomial<X>& differentiate(SizeType coordinate = 0u);
    /** @brief Integrate in place, choosing the antiderivative zero at coordinate value zero. */
    UnivariateChebyshevPolynomial<X>& antidifferentiate(SizeType coordinate = 0u);
    /** @brief Return the polynomial derivative. */
    friend UnivariateChebyshevPolynomial<X> derivative(UnivariateChebyshevPolynomial<X> p, SizeType coordinate = 0u) {
        p.differentiate(coordinate);
        return p;
    }
    /** @brief Return the polynomial antiderivative anchored at coordinate value zero. */
    friend UnivariateChebyshevPolynomial<X> antiderivative(UnivariateChebyshevPolynomial<X> p, SizeType coordinate = 0u) {
        p.antidifferentiate(coordinate);
        return p;
    }
    /** @brief Construct a \c UnivariateChebyshevPolynomial from d, g. */
    UnivariateChebyshevPolynomial(DegreeType d, const std::function<X(DegreeType)>& g) : _terms(SizeOne(), get_characteristics(g(0))) {
        for (SizeType i = 0; i <= static_cast<SizeType>(d); ++i) {
            const DegreeType index = static_cast<DegreeType>(i);
            _terms.append(index, g(index));
        }
    }

    /** @brief Construct a constant with the supplied value. */
    static ChebyshevPolynomial<X> constant(Number<P> y, PR pr);
    /** @brief Construct a constant with the supplied value. */
    static ChebyshevPolynomial<X> constant(const X& c);
    /** @brief Construct or return the selected coordinate. */
    static ChebyshevPolynomial<X> coordinate(PR pr);
    /** @brief Return the selected basis element. */
    static ChebyshevPolynomial<X> basis(SizeType k, PR pr);

    /** @brief Construct a constant object with the supplied value. */
    UnivariateChebyshevPolynomial<X> create_constant(Number<P> y);

    /** @brief Return the highest stored basis degree, or zero for an empty expansion. */
    DegreeType degree() const { return _terms.empty() ? DegreeType(0u) : static_cast<DegreeType>(_terms.back().index()); }
    /** @brief Return the working precision. */
    PR precision() const { return _terms.zero_coefficient().precision(); }
    /** @brief Characteristics for constructing a compatible zero polynomial. */
    PR characteristics() const { return this->precision(); }
    /** @brief Return a zero with the coefficient characteristics. */
    const X& zero_coefficient() const { return _terms.zero_coefficient(); }
    /** @brief Return the selected element or component. */
    const X& operator[](SizeType i) const {
        ARIADNE_PRECONDITION(i <= std::numeric_limits<DegreeType>::max());
        return _terms[UniIndex(static_cast<DegreeType>(i))];
    }
    /** @brief Insert or replace the selected basis coefficient, preserving index order. */
    Void set_coefficient(SizeType i, const X& coefficient);
    /** @brief Return the number of stored basis terms, including any explicit zeros. */
    SizeType number_of_terms() const { return _terms.number_of_terms(); }
    /** @brief Return the read-only native Chebyshev coefficient expansion. */
    const Expansion<UniIndex, X>& expansion() const { return _terms; }

    /** @brief Enclose the polynomial on the normalized unit domain using coefficient magnitudes. */
    X range() const requires Same<X, FloatBounds<PR>>;
    /** @brief Return the certified coefficient-based range enclosure on the unit domain. */
    friend X range(const ChebyshevPolynomial<X>& p) requires Same<X, FloatBounds<PR>> { return p.range(); }

    /** @brief Remove terms above max_degree (total degree for a tensor polynomial).
     *  @return Sum of discarded coefficient magnitudes on the unit domain, certified for Bounds
     *          coefficients and approximate for Approximation coefficients.
     */
    MagType<X> truncate(DegreeType max_degree);
    /** @brief Remove all terms with coefficient magnitude at most the stored cutoff, including constants.
     *  @return Sum of discarded magnitudes, certified for Bounds and approximate for Approximation.
     *  The cutoff is per term, not a budget for the total error.
     */
    MagType<X> sweep(const MagType<X>& cutoff);

    /** @brief Return the coefficient-magnitude sum bounding the supremum norm on the unit domain. */
    MagType<X> sup_norm() const;
    /** @brief Return the supremum norm. */
    friend MagType<X> sup_norm(ChebyshevPolynomial<X> cm) { return cm.sup_norm(); }

    /** @brief Test equality of the operands. */
    friend decltype(auto) operator==(const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2) {
        return cm1._terms == cm2._terms;
    }

  private: // FIXME: Put these concrete-generic operations in proper place
    /** @brief Return the sum or unary positive value. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial<X> operator+(ChebyshevPolynomial<X> p, const Y& c) {
        X xc = p.zero_coefficient();
        xc = c;
        return p + xc;
    }
    /** @brief Return the difference or additive inverse. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial<X> operator-(ChebyshevPolynomial<X> p, const Y& c) {
        X xc = p.zero_coefficient();
        xc = c;
        return p - xc;
    }
    /** @brief Return the product. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial<X> operator*(const Y& c, ChebyshevPolynomial<X> p) {
        X xc = p.zero_coefficient();
        xc = c;
        return xc * p;
    }
    /** @brief Return the product. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial<X> operator*(ChebyshevPolynomial<X> p, const Y& c) {
        X xc = p.zero_coefficient();
        xc = c;
        return p * xc;
    }
    /** @brief Return the quotient. */
    template<AssignableTo<X> Y>
    friend ChebyshevPolynomial<X> operator/(ChebyshevPolynomial<X> p, const Y& c) {
        X xc = p.zero_coefficient();
        xc = c;
        return p / xc;
    }

  public:
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ChebyshevPolynomial<X>& cm) { return cm._write(os); }

    /** @brief Apply the callable to the supplied arguments. */
    X operator()(const X& x) const;
    /** @brief Evaluate at the supplied argument. */
    template<class Y>
    friend decltype(auto) evaluate(const ChebyshevPolynomial<X>& p, const Y& y) { return _evaluate(p, y); }

  private:

  public:
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Pos, ChebyshevPolynomial<X> cm);
    /** @brief Return zero with the operand's characteristics. */
    static ChebyshevPolynomial<X> apply(Nul, const ChebyshevPolynomial<X>& cm);
    /** @brief Halve each basis coefficient. */
    static ChebyshevPolynomial<X> apply(Hlf, ChebyshevPolynomial<X> cm);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Neg, ChebyshevPolynomial<X> cm);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Add, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Sub, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Mul, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Add, ChebyshevPolynomial<X> cm1, const X& s2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Mul, ChebyshevPolynomial<X> cm1, const X& s2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Sqr, ChebyshevPolynomial<X> cm);

    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

  public:
    /** @brief Evaluate at the supplied argument. */
    template<class Y>
    static auto _evaluate(const ChebyshevPolynomial<X>& f, const Y& v) -> ArithmeticType<X, Y>;
};

/** @brief Operations supported by algebra objects. */
template<class X>
struct AlgebraOperations<UnivariateChebyshevPolynomial<X>, X> : public UnivariateChebyshevPolynomial<X> {};

template<class X>
/** @brief Evaluate at the supplied argument. */
template<class Y>
auto UnivariateChebyshevPolynomial<X>::_evaluate(const UnivariateChebyshevPolynomial<X>& f, const Y& x) -> ArithmeticType<X, Y> {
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

/** @brief Multivariate polynomial in the tensor-product Chebyshev basis. */
template<class X>
class MultivariateChebyshevPolynomial
    : public DispatchAlgebraOperations<MultivariateChebyshevPolynomial<X>, X> {
    typedef typename X::Paradigm P;
    typedef typename X::PrecisionType PR;
    Expansion<MultiIndex, X> _terms;

    //! \brief Check the structural total degree before narrowing to DegreeType.
    static DegreeType _checked_degree(const MultiIndexData& index) {
        SizeType result = 0u;
        constexpr SizeType limit = std::numeric_limits<DegreeType>::max();
        for (SizeType i = 0u; i != index.size(); ++i) {
            ARIADNE_PRECONDITION(static_cast<SizeType>(index[i]) <= limit - result);
            result += index[i];
        }
        return static_cast<DegreeType>(result);
    }

  public:
    template<class XX>
    using ChebyshevPolynomial = MultivariateChebyshevPolynomial<XX>;

    typedef P Paradigm;
    typedef PR PrecisionType;
    typedef X NumericType;
    typedef typename Expansion<MultiIndex, X>::ConstIterator ConstIterator;

    /** @brief Construct a \c MultivariateChebyshevPolynomial from as, pr. */
    MultivariateChebyshevPolynomial(SizeType as, PR pr) : _terms(as, pr) {}
    /** @brief Construct from native tensor-product Chebyshev coefficients, sorting indices and rejecting duplicates. */
    explicit MultivariateChebyshevPolynomial(const Expansion<MultiIndex, X>& terms);
    /** @brief Convert a monomial polynomial to tensor-product Chebyshev coefficients. */
    static MultivariateChebyshevPolynomial<X> from_monomial(const MultivariatePolynomial<X>& p);
    /** @brief Convert to the monomial basis; interval coefficient dependencies may be lost. */
    MultivariatePolynomial<X> to_monomial() const;
    /** @brief Pull back by x_i=offset_i+scale_i*t_i, preserving argument dimension. */
    MultivariateChebyshevPolynomial<X> affine_restrict(const Vector<X>& offset, const Vector<X>& scale) const;
    /** @brief Pull back the polynomial by a diagonal affine coordinate map. */
    friend MultivariateChebyshevPolynomial<X> affine_restrict(const MultivariateChebyshevPolynomial<X>& p, const Vector<X>& offset, const Vector<X>& scale) {
        return p.affine_restrict(offset, scale);
    }
    /** @brief Compose a tensor-product outer polynomial with univariate coordinate polynomials. */
    friend UnivariateChebyshevPolynomial<X> compose(const MultivariateChebyshevPolynomial<X>& p, const Vector<UnivariateChebyshevPolynomial<X>>& q) {
        return p._compose(q);
    }
    /** @brief Compose a tensor-product outer polynomial with tensor-product coordinate polynomials. */
    friend MultivariateChebyshevPolynomial<X> compose(const MultivariateChebyshevPolynomial<X>& p, const Vector<MultivariateChebyshevPolynomial<X>>& q) {
        return p._compose(q);
    }

  private:
    /** @brief Compose into a univariate argument space. */
    UnivariateChebyshevPolynomial<X> _compose(const Vector<UnivariateChebyshevPolynomial<X>>& q) const;
    /** @brief Compose into the common tensor-product argument space. */
    MultivariateChebyshevPolynomial<X> _compose(const Vector<MultivariateChebyshevPolynomial<X>>& q) const;

  public:
    /** @brief Differentiate in place with respect to the selected coordinate. */
    MultivariateChebyshevPolynomial<X>& differentiate(SizeType coordinate);
    /** @brief Integrate in place, choosing the antiderivative zero at coordinate value zero. */
    MultivariateChebyshevPolynomial<X>& antidifferentiate(SizeType coordinate);
    /** @brief Return the polynomial derivative. */
    friend MultivariateChebyshevPolynomial<X> derivative(MultivariateChebyshevPolynomial<X> p, SizeType coordinate) {
        p.differentiate(coordinate);
        return p;
    }
    /** @brief Return the polynomial antiderivative anchored at coordinate value zero. */
    friend MultivariateChebyshevPolynomial<X> antiderivative(MultivariateChebyshevPolynomial<X> p, SizeType coordinate) {
        p.antidifferentiate(coordinate);
        return p;
    }

    /** @brief Construct a constant with the supplied value. */
    static ChebyshevPolynomial<X> constant(SizeType as, Number<P> y, PR pr);
    /** @brief Construct a constant with the supplied value. */
    static ChebyshevPolynomial<X> constant(SizeType as, const X& c);
    /** @brief Construct or return the selected coordinate. */
    static ChebyshevPolynomial<X> coordinate(SizeType as, SizeType i, PR pr);
    /** @brief Return the selected basis element. */
    static ChebyshevPolynomial<X> basis(SizeType as, SizeType i, SizeType k, PR pr);
    /** @brief Construct a tensor-product basis element with the supplied multi-index. */
    static ChebyshevPolynomial<X> basis(const MultiIndex& index, PR pr);

    /** @brief Construct a constant object with the supplied value. */
    ChebyshevPolynomial<X> create_constant(Number<P> y);

    /** @brief Return the number of scalar arguments. */
    SizeType argument_size() const { return this->_terms.argument_size(); }
    /** @brief Return the highest stored total basis degree, or zero for an empty expansion. */
    DegreeType degree() const {
        DegreeType result = 0u;
        for (auto term: this->_terms) {
            result = std::max(result, _checked_degree(term.index()));
        }
        return result;
    }
    /** @brief Return the working precision. */
    PR precision() const { return this->_terms.zero_coefficient().precision(); }
    /** @brief Characteristics for constructing a compatible zero tensor polynomial. */
    Tuple<SizeType, PR> characteristics() const { return Tuple<SizeType, PR>(this->argument_size(), this->precision()); }
    /** @brief Return a zero with the coefficient characteristics. */
    const X& zero_coefficient() const { return _terms.zero_coefficient(); }
    /** @brief Return the basis coefficient, or zero for an absent index. */
    const X& operator[](const MultiIndex& index) const;
    /** @brief Insert or replace the basis coefficient, preserving reverse lexicographic order. */
    Void set_coefficient(const MultiIndex& index, const X& coefficient);
    /** @brief Return the number of stored basis terms, including any explicit zeros. */
    SizeType number_of_terms() const { return _terms.number_of_terms(); }
    /** @brief Return the read-only native tensor-product Chebyshev coefficient expansion. */
    const Expansion<MultiIndex, X>& expansion() const { return _terms; }

    /** @brief Enclose the polynomial on the normalized unit domain using coefficient magnitudes. */
    X range() const requires Same<X, FloatBounds<PR>>;
    /** @brief Return the certified coefficient-based range enclosure on the unit domain. */
    friend X range(const ChebyshevPolynomial<X>& p) requires Same<X, FloatBounds<PR>> { return p.range(); }

    /** @brief Remove terms above max_degree (total degree for a tensor polynomial).
     *  @return Sum of discarded coefficient magnitudes on the unit domain, certified for Bounds
     *          coefficients and approximate for Approximation coefficients.
     */
    MagType<X> truncate(DegreeType max_degree);
    /** @brief Remove all terms with coefficient magnitude at most the stored cutoff, including constants.
     *  @return Sum of discarded magnitudes, certified for Bounds and approximate for Approximation.
     *  The cutoff is per term, not a budget for the total error.
     */
    MagType<X> sweep(const MagType<X>& cutoff);

    /** @brief Return the coefficient-magnitude sum bounding the supremum norm on the unit domain. */
    MagType<X> sup_norm() const;
    /** @brief Return the supremum norm. */
    friend MagType<X> sup_norm(const ChebyshevPolynomial<X>& cm) { return cm.sup_norm(); }

    /** @brief Return the product. */
    friend ChebyshevPolynomial<X> operator*(const Number<P>& s1, ChebyshevPolynomial<X> cm2) { return X(s1, cm2.precision()) * cm2; }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ChebyshevPolynomial<X>& cm) { return cm._write(os); }

    /** @brief Apply the callable to the supplied arguments. */
    X operator()(const Vector<X>& x) const;
    /** @brief Evaluate at the supplied argument. */
    friend X evaluate(const ChebyshevPolynomial<X>& f, const Vector<X>& x) { return f(x); }
    /** @brief Evaluate with mixed coefficient and argument types, retaining the arithmetic result type. */
    template<class Y>
    friend auto evaluate(const ChebyshevPolynomial<X>& f, const Vector<Y>& x) -> ArithmeticType<X, Y> {
        return _evaluate(f, x);
    }

  private:

  public:
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Pos, ChebyshevPolynomial<X> cm);
    /** @brief Return zero with the operand's characteristics. */
    static ChebyshevPolynomial<X> apply(Nul, const ChebyshevPolynomial<X>& cm);
    /** @brief Halve each basis coefficient. */
    static ChebyshevPolynomial<X> apply(Hlf, ChebyshevPolynomial<X> cm);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Neg, ChebyshevPolynomial<X> cm);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Sqr, ChebyshevPolynomial<X> cm);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Add, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Sub, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Mul, const ChebyshevPolynomial<X>& cm1, const ChebyshevPolynomial<X>& cm2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Add, ChebyshevPolynomial<X> cm1, const Scalar<X>& s2);
    /** @brief Apply the supplied operation to the operands. */
    static ChebyshevPolynomial<X> apply(Mul, ChebyshevPolynomial<X> cm1, const Scalar<X>& s2);

  private:
    /** @brief Common native and mixed tensor-product evaluation kernel. */
    template<class Y>
    static auto _evaluate(const ChebyshevPolynomial<X>& f, const Vector<Y>& x) -> ArithmeticType<X, Y>;

  public:
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;
};

/** @brief Operations supported by algebra objects. */
template<class X>
struct AlgebraOperations<MultivariateChebyshevPolynomial<X>, X> : public MultivariateChebyshevPolynomial<X> {};

namespace ChebyshevPolynomialDetail {

/** @brief Workspace of Chebyshev basis values for polynomial evaluation. */
template<class X>
class ChebyshevValues {
    mutable List<X> _lst;

  public:
    /** @brief Construct a \c ChebyshevValues from x. */
    ChebyshevValues(const X& x) : _lst() {
        _lst.reserve(16);
        _lst.append(X(1, x.precision()));
        _lst.append(x);
    }
    /** @brief Return the selected element or component. */
    const X& operator[](SizeType i) const {
        for (SizeType j = _lst.size(); j <= i; ++j) {
            _lst.append(2 * _lst[1] * _lst[j - 1] - _lst[j - 2]);
        }
        return _lst[i];
    }
};

} // namespace ChebyshevPolynomialDetail

template<class X>
template<class Y>
auto MultivariateChebyshevPolynomial<X>::_evaluate(const ChebyshevPolynomial<X>& f, const Vector<Y>& x) -> ArithmeticType<X, Y> {
    using R = ArithmeticType<X, Y>;
    ARIADNE_PRECONDITION(x.size() == f.argument_size());

    R r(x.zero_element());
    if (f._terms.empty()) {
        return r;
    }

    List<ChebyshevPolynomialDetail::ChebyshevValues<R>> values;
    values.reserve(x.size());
    for (SizeType i = 0u; i != x.size(); ++i) {
        values.append(ChebyshevPolynomialDetail::ChebyshevValues<R>(R(x[i])));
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

} // namespace Ariadne

#endif // ARIADNE_CHEBYSHEV_POLYNOMIAL_HPP
