/***************************************************************************
 *            algebra/vector.hpp
 *
 *  Copyright  2013-20  Pieter Collins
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

/** @file algebra/vector.hpp
 *  @brief Vectors and generic vector arithmetic.
 */

#ifndef ARIADNE_VECTOR_HPP
#define ARIADNE_VECTOR_HPP

#define SIMPLE_VECTOR_OPERATORS

#include <limits>
#include <span>

#include "algebra/declarations.hpp"
#include "numeric/builtin.hpp"
#include "slice.hpp"
#include "utility/container.hpp"
#include "utility/macros.hpp"
#include "utility/metaprogramming.hpp"
#include "utility/range.hpp"
#include "utility/uniform_array.hpp"

namespace Ariadne {

//! \ingroup LinearAlgebraSubModule
//! \brief A scalar of type \a X; defined as an synonym (typedef) of \a X.
template<class X>
using Scalar = X;

/************ Vector *********************************************************/

template<class X>
class Vector;
template<class X>
class Covector;
template<class X>
class Matrix;

template<class V>
struct IsVector : False {};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V>
struct IsVectorExpression : IsVector<V> {};

template<class V>
struct IsCovector : False {};
/** @brief Compile-time predicate testing whether a type is covector expression. */
template<class V>
struct IsCovectorExpression : IsVector<V> {};

template<class M>
struct IsMatrix : False {};
/** @brief Compile-time predicate testing whether a type is matrix expression. */
template<class M>
struct IsMatrixExpression : IsMatrix<M> {};

template<class X>
struct IsNumber;
/** @brief Compile-time predicate testing whether a type is algebra. */
template<class A>
struct IsAlgebra;

template<class X>
struct IsScalar {
    static const Bool value = !IsVector<X>::value && !IsCovector<X>::value && !IsMatrix<X>::value;
};

template<class V>
using ScalarType = typename V::ScalarType;

template<class X>
concept AScalar = IsScalar<X>::value;
template<class V>
concept AVector = IsVector<V>::value;
template<class V>
concept AMatrix = IsMatrix<V>::value;
template<class V>
concept AVectorExpression = IsVectorExpression<V>::value;
template<class V>
concept AMatrixExpression = IsMatrixExpression<V>::value;

template<class M, class X>
concept AMatrixExpressionOver = AMatrixExpression<M> and Convertible<typename M::ScalarType, X>;

template<class X>
concept HasCreateZero = requires(const X& x) { x.create_zero(); };
template<class X>
concept HasNul = requires(X x) { nul(x); };

template<class X>
using SupremumNormType = decltype(max(abs(declval<X>()), abs(declval<X>())));
template<class X>
using EuclideanNormType = decltype(sqrt(sqr(declval<X>()) + sqr(declval<X>())));

/** @brief Construct a zero object with compatible characteristics. */
template<class X>
X create_zero(const X& x) {
    if constexpr (HasCreateZero<X>) {
        return x.create_zero();
    } else if constexpr (HasNul<X>) {
        return nul(x);
    } else {
        return static_cast<X>(0u);
    }
}

/** @brief Return a zero with the element characteristics. */
template<class T>
inline T zero_element(const Matrix<T>& m) { return m.zero_element(); }
/** @brief Return a zero with the element characteristics. */
template<class T>
inline T zero_element(const Covector<T>& u) { return u.zero_element(); }
/** @brief Return a zero with the element characteristics. */
template<class T>
inline T zero_element(const Vector<T>& v) { return v.zero_element(); }
/** @brief Return a zero with the element characteristics. */
template<class T>
inline T zero_element(const Scalar<T>& s) { return create_zero(s); }

/** @brief Construct default precision from the supplied arguments. */
template<class PR>
PR make_default_precision();

/** @brief Construct zero from the supplied arguments. */
template<class X>
X make_zero() {
    if constexpr (DefaultConstructible<X>) {
        return X();
    } else if constexpr (HasPrecisionType<X>) {
        typedef typename X::PrecisionType PR;
        if constexpr (Constructible<X, PR>) {
            PR pr = make_default_precision<PR>();
            return X(pr);
        } else {
            abort();
        }
    } else {
        abort();
    }
}

template<class X>
class VectorRange;

#ifdef SIMPLE_VECTOR_OPERATORS

/** @brief Declare vector operations for the supported operand types. */
struct DeclareVectorOperations {
    /** @brief Return the sum or unary positive value. */
    template<class X>
    friend Vector<X> operator+(const Vector<X>& v);
    /** @brief Return the difference or additive inverse. */
    template<class X>
    friend Vector<NegationType<X>> operator-(const Vector<X>& v);
    /** @brief Return the sum or unary positive value. */
    template<class X1, class X2>
    friend Vector<SumType<X1, X2>> operator+(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Return the difference or additive inverse. */
    template<class X1, class X2>
    friend Vector<DifferenceType<X1, X2>> operator-(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ProductType<Scalar<X1>, X2>> operator*(X1 const& x1, const Vector<X2>& v2);
    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ProductType<X1, Scalar<X2>>> operator*(const Vector<X1>& v1, X2 const& x2);
    /** @brief Return the quotient. */
    template<class X1, class X2>
    friend Vector<QuotientType<X1, Scalar<X2>>> operator/(const Vector<X1>& v1, X2 const& x2);
    /** @brief Add the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceSumType<X1, X2>>& operator+=(Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Subtract the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceDifferenceType<X1, X2>>& operator-=(Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Multiply by the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceProductType<X1, X2>>& operator*=(Vector<X1>& v1, X2 const& x2);
    /** @brief Divide by the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceQuotientType<X1, X2>>& operator/=(Vector<X1>& v1, X2 const& x2);
    /** @brief Return the additive zero with the operand characteristics. */
    template<class X>
    friend Vector<X> nul(const Vector<X>& v);
    /** @brief Return the unary positive value. */
    template<class X>
    friend Vector<X> pos(const Vector<X>& v);
    /** @brief Return the additive inverse. */
    template<class X>
    friend Vector<NegationType<X>> neg(const Vector<X>& v);
    /** @brief Return the sum of the operands. */
    template<class X1, class X2>
    friend Vector<SumType<X1, X2>> add(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Return the difference of the operands. */
    template<class X1, class X2>
    friend Vector<DifferenceType<X1, X2>> sub(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Return the product of the operands. */
    template<class X1, class X2>
    friend Vector<ProductType<Scalar<X1>, X2>> mul(X1 const& x1, const Vector<X2>& v2);
    /** @brief Return the product of the operands. */
    template<class X1, class X2>
    friend Vector<ProductType<X1, Scalar<X2>>> mul(const Vector<X1>& v1, X2 const& x2);
    /** @brief Return the quotient of the operands. */
    template<class X1, class X2>
    friend Vector<QuotientType<X1, Scalar<X2>>> div(const Vector<X1>& v1, X2 const& x2);
    /** @brief Return the norm. */
    template<class X>
    friend decltype(abs(declval<X>())) norm(const Vector<X>& v);
    /** @brief Return the supremum norm. */
    template<class X>
    friend decltype(mag(declval<X>())) sup_norm(const Vector<X>& v);
    /** @brief Return the Euclidean norm. */
    template<class X>
    friend decltype(sqrt(sqr(declval<X>()))) two_norm(const Vector<X>& v);
    /** @brief Return the scalar product of the operands. */
    template<class X1, class X2>
    friend ArithmeticType<X1, X2> dot(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Test equality of the operands. */
    template<class X1, class X2>
    friend EqualsType<X1, X2> operator==(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Test inequality of the operands. */
    template<class X1, class X2>
    friend decltype(declval<X1>() != declval<X2>()) operator!=(const Vector<X1>& v1, const Vector<X2>& v2);
    /** @brief Write the value to the output stream. */
    template<class X>
    friend OutputStream& operator<<(OutputStream& os, const Vector<X>& v);
};

#else // SIMPLE_VECTOR_OPERATORS

struct DeclareVectorOperations {};

#endif // SIMPLE_VECTOR_OPERATORS

template<class V>
struct VectorExpression : public DeclareVectorOperations {
    /** @brief Apply the callable to the supplied arguments. */
    const V& operator()() const { return static_cast<const V&>(*this); }
};
/** @brief Container interface for vector elements. */
template<class V>
struct VectorContainer : public VectorExpression<V> {};

/** @brief Tag selecting default. */
struct DefaultTag {};

/** @brief Opt-in policy for vector elements requiring checked structural homogeneity. */
template<class X>
struct VectorAccessPolicy {
    static constexpr bool controlled = false;
};

//! \ingroup LinearAlgebraSubModule
//! \brief Vectors over some type \a X.
//! Corresponds to elements of a \em module over a mathematical \em ring, or a <em>vector space</em> over a field.
//! May also be used if \a X is an \em algebra \a A over another field.
//! It must be possible to add and multiply any two elements of the vector.
template<class X>
class Vector
    : public VectorContainer<Vector<X>>,
      private VectorAccessPolicy<X> {
    UniformArray<X> _ary;
    static constexpr bool controlled = VectorAccessPolicy<X>::controlled;

    /** @brief Check a fully constructed imported array before exposing it. */
    Void _validate_components() const {
        if constexpr (controlled) {
            for (SizeType i = 0u; i != this->_ary.size(); ++i) {
                VectorAccessPolicy<X>::validate(this->_ary[i], this->_ary.element_characteristics());
            }
        }
    }

    /** @brief Generate each component once, using a checked write before exposing the result. */
    template<class G>
    static UniformArray<X> _checked_generate(SizeType n, const G& g, const X& prototype, SizeType start = 0u) {
        const auto chrs = get_characteristics(prototype);
        VectorAccessPolicy<X>::validate(prototype, chrs);
        UniformArray<X> result(n, prototype);
        for (SizeType i = start; i != n; ++i) {
            const X value(g(i));
            VectorAccessPolicy<X>::validate(value, chrs);
            result.set(i, value);
        }
        return result;
    }

    template<class G>
    static UniformArray<X> _generate(SizeType n, const G& g) {
        if constexpr (controlled) {
            ARIADNE_PRECONDITION(n != 0u);
            const X first(g(0u));
            return _checked_generate(n, g, first, 1u);
        } else {
            return UniformArray<X>((assert(n != 0), n), g);
        }
    }

    template<class G, class... PRS>
    static UniformArray<X> _generate(SizeType n, const G& g, const PRS&... prs) {
        if constexpr (controlled) {
            return _checked_generate(n, g, X(prs...));
        } else {
            return UniformArray<X>(n, g, prs...);
        }
    }

    template<class G, class... PRS>
    static UniformArray<X> _generate(SizeType n, const G& g, const Tuple<PRS...>& prs) {
        if constexpr (controlled) {
            return _checked_generate(n, g, make_from_a_tuple<X>(prs));
        } else {
            return UniformArray<X>(n, g, prs);
        }
    }

    template<class Y, class... PRS>
    static UniformArray<X> _convert_vector(const Vector<Y>& v, const PRS&... prs) {
        if constexpr (VectorAccessPolicy<Y>::controlled || controlled) {
            const auto g = [&](SizeType i) { return X(v[i], prs...); };
            const X prototype(v.zero_element(), prs...);
            if constexpr (controlled) {
                return _checked_generate(v.size(), g, prototype);
            } else {
                return UniformArray<X>(v.size(), g, prototype);
            }
        } else {
            return UniformArray<X>(v.array(), prs...);
        }
    }

  public:
    //!@{
    //! \name Type definitions

    //! \brief The type used to index the elements.
    typedef SizeType IndexType;

    //! \brief The type of the scalar element.
    typedef X ScalarType;
    typedef X ValueType;

    //!@}

    //!@{
    //! \name Constructors

    //! \brief Default constructor constructs a vector with no elements.
    Vector() : _ary() {}
    //! \brief Construct a vector of size \a n, with elements initialised to \a t.
    explicit Vector(SizeType n, const X& t) : _ary(n, t) { this->_validate_components(); }
    //! Construct a vector from parameters of \a X.
    template<class... PRS>
        requires Constructible<X, PRS...>
    explicit Vector(SizeType n, PRS... prs) : Vector(n, X(prs...)) {}
    //! \brief Construct from an array of the same type.
    explicit Vector(const Array<X>& ary) : _ary(ary) { this->_validate_components(); }
    /** @brief Move-construct the object from the supplied instance. */
    explicit Vector(Array<X>&& ary) : _ary(ary) { this->_validate_components(); }
    //! \brief Construct from an array of the same type.
    explicit Vector(const UniformArray<X>& ary) : _ary(ary) { this->_validate_components(); }
    /** @brief Move-construct the object from the supplied instance. */
    explicit Vector(UniformArray<X>&& ary) : _ary(ary) { this->_validate_components(); }
    //! \brief Construct from a list of the same type.
    explicit Vector(const List<X>& lst) : _ary(lst.begin(), lst.end()) { this->_validate_components(); }
    //! \brief Convert from an initializer list of the same type.
    Vector(InitializerList<X> lst) : _ary(lst.begin(), lst.end()) { this->_validate_components(); }

    //! \brief Construct from an initializer list of generic type and a precision parameter.
    template<class... PRS>
        requires Constructible<X, Real, PRS...>
    explicit Vector(const InitializerList<Real>& lst, PRS... prs);
    /** @brief Construct a \c Vector from lst, prs. */
    template<class... PRS>
        requires Constructible<X, ExactDouble, PRS...> and (not Constructible<X, Real, PRS...>)
    explicit Vector(const InitializerList<ExactDouble>& lst, PRS... prs);
    /** @brief Construct a \c Vector from lst, prs. */
    template<class... PRS>
        requires Constructible<X, Dbl, PRS...>
    explicit Vector(const InitializerList<Dbl>& lst, PRS... prs);
    /** @brief Construct a \c Vector from lst, prs. */
    template<class... PRS>
        requires Constructible<X, ExactDouble, ExactDouble, PRS...>
    explicit Vector(const InitializerList<Pair<ExactDouble, ExactDouble>>& lst, PRS... prs);

    //! \brief Construct from an array of generic type and a precision parameter.
    template<class Y, class... PRS>
        requires Constructible<X, Y, PRS...>
    explicit Vector(const Array<Y>& ary, PRS... prs) : _ary(ary, prs...) { this->_validate_components(); }
    //! \brief Construct from an vector of generic type and a precision parameter.
    template<class Y, class... PRS>
        requires Constructible<X, Y, PRS...>
    explicit Vector(const Vector<Y>& v, PRS... prs) : _ary(_convert_vector(v, prs...)) { this->_validate_components(); }
    //! \brief Generate from a function (object) \a g of type \a G mapping an index to a value and precision parameters.
    template<class G>
        requires InvocableReturning<X, G, SizeType>
    explicit Vector(SizeType n, const G& g) : _ary(_generate(n, g)) {}
    //! \brief Generate from a function (object) \a g of type \a G mapping an index to a value and precision parameters.
    template<class G, class... PRS>
        requires InvocableReturning<X, G, SizeType> and Constructible<X, PRS...>
    explicit Vector(SizeType n, const G& g, PRS... prs) : _ary(_generate(n, g, prs...)) {}
    //! \brief Construct from an array of generic type and a tuple of precision parameters.
    template<class G, class... PRS>
        requires InvocableReturning<X, G, SizeType> and Constructible<X, PRS...>
    explicit Vector(SizeType n, const G& g, Tuple<PRS...> prs) : _ary(_generate(n, g, prs)) {}

    //! \brief Convert from an %VectorExpression of a different type.
    template<class VE>
        requires Convertible<typename VE::ScalarType, X>
    Vector(const VectorExpression<VE>& ve) : _ary(ve().size(), ve().zero_element()) {
        for (SizeType i = 0; i != this->size(); ++i) {
            if constexpr (controlled) {
                this->set(i, X(ve()[i]));
            } else {
                this->_ary[i] = ve()[i];
            }
        }
    }
    //! \brief Construct from an %VectorExpression of a different type.
    template<class VE>
        requires ExplicitlyConvertible<typename VE::ScalarType, X>
    explicit Vector(const VectorExpression<VE>& ve) : _ary(ve().size(), X(ve().zero_element())) {
        for (SizeType i = 0; i != this->size(); ++i) {
            if constexpr (controlled) {
                this->set(i, X(ve()[i]));
            } else {
                this->_ary[i] = X(ve()[i]);
            }
        }
    }

    //! \brief Copy constructor.
    Vector(const Vector<X>& v) = default;
    //! \brief Move constructor.
    Vector(Vector<X>&& v) = default;
    //! \brief Copy assignment.
    Vector<X>& operator=(const Vector<X>& v) = default;
    //!@}

    //!@{
    //! \name Static constructors

    //! \brief The zero vector of size \a n.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Vector<X> zero(SizeType n, PRS... prs) { return Vector<X>(n, X(0u, prs...)); }
    //! \brief The vector of size \a n with all entries equal to one.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Vector<X> one(SizeType n, PRS... prs) { return Vector<X>(n, X(1u, prs...)); }
    //! \brief The unit vector \f$e_i\f$ with value one in the \a i<sup>th</sup> entry, and zero otherwise.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Vector<X> unit(SizeType n, SizeType i, PRS... prs) {
        ARIADNE_ASSERT(i < n);
        Vector<X> result(n, X(0u, prs...));
        if constexpr (controlled) {
            result.set(i, X(1u, prs...));
        } else {
            result[i] = X(1u, prs...);
        }
        return result;
    }
    //! \brief The unit vector \f$e_i\f$ with value one in the \a i<sup>th</sup> entry, and zero otherwise.
    template<class... PRS>
        requires Constructible<X, Nat, PRS...>
    static Array<Vector<X>> basis(SizeType n, PRS... prs) {
        Array<Vector<X>> result(n, Vector<X>(n, prs...));
        for (SizeType i = 0; i != n; ++i) {
            result[i] = unit(n, i, prs...);
        }
        return result;
    }
    //!@}

    //!@{
    //! \name Data access

    //! \brief Resize to hold \a n elements.
    //! The previous values need not be preserved, and the new values need not be initialised.
    Void resize(SizeType n) { this->_ary.resize(n, this->zero_element()); }
    //! \brief The number of elements of the vector.
    SizeType size() const { return this->_ary.size(); }
    //! \brief A reference to the value stored in the \a i<sup>th</sup> element.
    ElementReference<X> at(SizeType i)
        requires(!controlled)
    {
        ARIADNE_PRECONDITION_MSG(i < this->size(), *this << "[" << i << "]");
        return this->_ary.at(i);
    }
    //! \brief A constant reference to the value stored in the \a i<sup>th</sup> element.
    const X& at(SizeType i) const {
        ARIADNE_PRECONDITION_MSG(i < this->size(), *this << "[" << i << "]");
        return this->_ary.at(i);
    }
    //! \brief Get the value stored in the \a i<sup>th</sup> element.
    const X& get(SizeType i) const { return (*this)[i]; }
    //! \brief Set the value stored in the \a i<sup>th</sup> element to \a x.
    //! \details Check bounds and the common construction characteristics
    //! through UniformArray::set, independently of debug assertions.
    Void set(SizeType i, const X& x) {
        ARIADNE_PRECONDITION(i < this->size());
        if constexpr (controlled) {
            VectorAccessPolicy<X>::validate(x, this->_ary.element_characteristics());
        }
        this->_ary.set(i, x);
    }
    //! \brief Subscripting operator. Unchecked access.
    ElementReference<X>& operator[](SizeType i)
        requires(!controlled)
    { return this->_ary[i]; }
    //! \brief Constant subscripting operator.
    const X& operator[](SizeType i) const {
        if constexpr (controlled) {
            ARIADNE_PRECONDITION(i < this->size());
        }
        return this->_ary[i];
    }
    //! \brief Range subscripting operator.
    VectorRange<Vector<X>> operator[](Range rng)
        requires(!controlled);
    //! \brief Constant range subscripting operator.
    VectorRange<const Vector<X>> operator[](Range rng) const;
    //! \brief The class parameters of the ring containing the Vector's elements.
    Ariadne::CharacteristicsType<X> element_characteristics() const {
        return this->_ary.element_characteristics();
    }
    //! \brief The zero of the ring containing the Vector's elements. This may be dependent on class parameters.
    const X zero_element() const {
        return make_from_characteristics<X>(this->element_characteristics());
    }
    //! \brief The raw data array.
    decltype(auto) array() const {
        if constexpr (controlled) {
            return std::span<const X>(_ary.begin(), _ary.size());
        } else {
            return (_ary);
        }
    }
    //!@}

#ifdef DOXYGEN
    //! \brief Equality operator.
    friend template<class X1, class X2>
    decltype(declval<X1>() == declval<X2>()) operator==(const Vector<X1>& v1, const Vector<X2>& v2);
    //! \brief Inequality operator.
    friend template<class X1, class X2>
    decltype(declval<X1>() != declval<X2>()) operator!=(const Vector<X1>& v1, const Vector<X2>& v2);

    //! \brief %Vector unary plus.
    friend template<class X>
    Vector<X> operator+(const Vector<X>& v);
    //! \brief %Vector negation.
    friend template<class X>
    Vector<NegationType<X>> operator-(const Vector<X>& v);
    //! \brief %Vector addition.
    friend template<class X1, class X2>
    Vector<decltype(declval<X1>() + declval<X2>())> operator+(const Vector<X1>& v1, const Vector<X2>& v2);
    //! \brief %Vector subtraction.
    friend template<class X1, class X2>
    Vector<decltype(declval<X1>() + declval<X2>())>(const Vector<X1>& v1, const Vector<X>& v2);
    //! \brief %Scalar multiplication.
    friend template<class X1, class X2>
    Vector<decltype(declval<X1>() + declval<X2>())>(const X1& s, const Vector<X2>& v);
    //! \brief %Scalar multiplication.
    friend template<class X1, class X2>
    Vector<decltype(declval<X1>() + declval<X2>())>(const Vector<X1>& v, const X2& s);
    //! \brief %Scalar division.
    friend template<class X1, class X2>
    Vector<decltype(declval<X1>() + declval<X2>())>(const Vector<X1>& v, const X2& s);

    friend template<class X>
    /** @brief Return the additive zero with the operand characteristics. */
    Vector<X> nul(const Vector<X>& v);
    friend template<class X>
    /** @brief Return the unary positive value. */
    decltype(auto) pos(const Vector<X>& v) { return +v; }
    friend template<class X>
    /** @brief Return the additive inverse. */
    decltype(auto) neg(const Vector<X>& v) { return -v; }
    friend template<class X1, class X2>
    /** @brief Return the sum of the operands. */
    decltype(auto) add(const Vector<X1>& v1, const Vector<X2>& v2) { return v1 + v2; }
    friend template<class X1, class X2>
    /** @brief Return the difference of the operands. */
    decltype(auto) sub(const Vector<X1>& v1, const Vector<X2>& v2) { return v1 - v2; }
    friend template<class X1, class X2>
    /** @brief Return the product of the operands. */
    decltype(auto) mul(X1 const& s1, const Vector<X2>& v2) { return s1 * v2; }
    friend template<class X1, class X2>
    /** @brief Return the product of the operands. */
    decltype(auto) mul(const Vector<X1>& v1, X2 const& s2) { return v1 * s2; }
    friend template<class X1, class X2>
    /** @brief Return the quotient of the operands. */
    decltype(auto) div(const Vector<X1>& v1, X2 const& s2) { return v1 / s2; }

    //! \brief The supremum norm.
    friend template<class X>
    X norm(const Vector<X>& v);
    //! \brief The inner product.
    friend template<class X>
    X dot(const Vector<X>& v1, const Vector<X>& v2);

    //! \brief Join (catenate, make the direct sum of) two vectors.
    friend template<class X>
    Vector<X> join(const Vector<X>& v1, const Vector<X>& v2);
    //! \brief Join (catenate, make the direct sum of) three vectors.
    friend template<class X>
    Vector<X> join(const Vector<X>& v1, const Vector<X>& v2, const Vector<X>& v3);
    //! \brief Join a vector and a scalar.
    friend template<class X>
    Vector<X> join(const Vector<X>& v1, const X& s2);
    //! \brief Join a scalar and a vector.
    friend template<class X>
    Vector<X> join(const X& s1, const Vector<X>& v2);
    //! \brief Join two scalars. // FIXME: Removed due to poor detection of scalar types
    // friend template<class X> requires AScalar<X> Vector<X> join(const X& s1, const X& s2);

    //! \brief Write to an output stream.
    friend template<class X>
    OutputStream& operator<<(OutputStream& os, const Vector<X>& v);
    //! \brief Read from an output stream.
    friend template<class X>
    InputStream& operator>>(InputStream& is, Vector<X>& v);
#endif // DOXYGEN
};

template<class X>
struct IsVector<Vector<X>> : True {};

//! \ingroup LinearAlgebraSubModule
//! A view into a subvector of a vector of class \a V.
//! \see Vector, Range
template<class V>
class VectorRange
    : public VectorContainer<VectorRange<V>> {
    const V& _v;
    Range _rng;

  public:
    typedef typename V::ScalarType ScalarType;
    /** @brief Construct a \c VectorRange from v, rng. */
    VectorRange(const V& v, Range rng) : _v(v), _rng(rng) {
        if constexpr (VectorAccessPolicy<ScalarType>::controlled) {
            ARIADNE_PRECONDITION(rng.start() <= rng.stop());
            ARIADNE_PRECONDITION(rng.stop() <= v.size());
        }
    }
    /** @brief Return the number of elements. */
    SizeType size() const { return _rng.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _v.zero_element(); }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const {
        if constexpr (VectorAccessPolicy<ScalarType>::controlled) {
            ARIADNE_PRECONDITION(i < this->size());
        }
        return _v[i + _rng.start()];
    }

    /** @brief Replace the selected value. */
    Void set(SizeType i, const ScalarType& x)
        requires(!VectorAccessPolicy<ScalarType>::controlled)
    { _v[i + _rng.start()] = x; }
    /** @brief Return the selected element or component. */
    ScalarType& operator[](SizeType i)
        requires(!VectorAccessPolicy<ScalarType>::controlled)
    { return _v[i + _rng.start()]; }
    /** @brief Assign the supplied value and return this object. */
    template<class VE>
    VectorRange<V>& operator=(const VectorExpression<VE>& ve)
        requires(!VectorAccessPolicy<ScalarType>::controlled)
    {
        ARIADNE_PRECONDITION(this->size() == ve().size());
        for (SizeType i = 0; i != this->size(); ++i) {
            (*this)[i] = ve()[i];
        }
        return *this;
    }
};

/** @brief Project onto the selected coordinates. */
template<class V>
inline VectorRange<const V> project(const VectorExpression<V>& v, Range rng) {
    return VectorRange<const V>(v(), rng);
}
/** @brief Project onto the selected coordinates. */
template<class V>
inline VectorRange<V> project(VectorContainer<V>& v, Range rng) {
    return VectorRange<V>(v(), rng);
}
template<class X>
inline VectorRange<Vector<X>> Vector<X>::operator[](Range rng)
    requires(!controlled)
{
    return project(*this, rng);
}
template<class X>
inline VectorRange<const Vector<X>> Vector<X>::operator[](Range rng) const {
    return project(*this, rng);
}

/** @brief Write the value to the output stream. */
template<AVectorExpression V>
OutputStream& operator<<(OutputStream& os, const V& v) {
    typedef decltype(v[0]) X;
    return os << Vector<X>(v);
}

#ifdef SIMPLE_VECTOR_OPERATORS

/** @brief Provide vector operations for the supported operand types. */
struct ProvideVectorOperations {
    /** @brief Return the sum or unary positive value. */
    template<class X>
    friend Vector<X> operator+(const Vector<X>& v) {
        return Vector<X>(v.size(), [&v](SizeType i) { return +v[i]; }, +v.zero_element());
    }

    /** @brief Return the difference or additive inverse. */
    template<class X>
    friend Vector<NegationType<X>> operator-(const Vector<X>& v) {
        return Vector<NegationType<X>>(v.size(), [&v](SizeType i) { return -v[i]; }, -v.zero_element());
    }

    /** @brief Return the sum or unary positive value. */
    template<class X1, class X2>
    friend Vector<SumType<X1, X2>> operator+(const Vector<X1>& v1, const Vector<X2>& v2) {
        ARIADNE_PRECONDITION(v1.size() == v2.size());
        return Vector<SumType<X1, X2>>(v1.size(), [&v1, &v2](SizeType i) { return v1[i] + v2[i]; }, v1.zero_element() + v2.zero_element());
    }

    /** @brief Return the difference or additive inverse. */
    template<class X1, class X2>
    friend Vector<DifferenceType<X1, X2>> operator-(const Vector<X1>& v1, const Vector<X2>& v2) {
        ARIADNE_PRECONDITION(v1.size() == v2.size());
        return Vector<DifferenceType<X1, X2>>(v1.size(), [&v1, &v2](SizeType i) { return v1[i] - v2[i]; }, v1.zero_element() - v2.zero_element());
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ProductType<Scalar<X1>, X2>> operator*(X1 const& x1, const Vector<X2>& v2) {
        return Vector<ProductType<Scalar<X1>, X2>>(v2.size(), [&x1, &v2](SizeType i) { return x1 * v2[i]; }, x1 * v2.zero_element());
    }

    /** @brief Return the product. */
    template<class X1, class X2>
    friend Vector<ProductType<X1, Scalar<X2>>> operator*(const Vector<X1>& v1, X2 const& x2) {
        return Vector<ProductType<X1, Scalar<X2>>>(v1.size(), [&v1, &x2](SizeType i) { return v1[i] * x2; }, v1.zero_element() * x2);
    }

    /** @brief Return the quotient. */
    template<class X1, class X2>
    friend Vector<QuotientType<X1, Scalar<X2>>> operator/(const Vector<X1>& v1, X2 const& x2) {
        return Vector<QuotientType<X1, Scalar<X2>>>(v1.size(), [&v1, &x2](SizeType i) { return v1[i] / x2; }, v1.zero_element() / x2);
    }

    /** @brief Add the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceSumType<X1, X2>>& operator+=(Vector<X1>& v1, const Vector<X2>& v2) {
        ARIADNE_PRECONDITION(v1.size() == v2.size());
        if constexpr (VectorAccessPolicy<X1>::controlled) {
            v1 = v1 + v2;
        } else {
            for (SizeType i = 0; i != v1.size(); ++i) {
                v1[i] += v2[i];
            }
        }
        return v1;
    }

    /** @brief Subtract the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceDifferenceType<X1, X2>>& operator-=(Vector<X1>& v1, const Vector<X2>& v2) {
        ARIADNE_PRECONDITION(v1.size() == v2.size());
        if constexpr (VectorAccessPolicy<X1>::controlled) {
            v1 = v1 - v2;
        } else {
            for (SizeType i = 0; i != v1.size(); ++i) {
                v1[i] -= v2[i];
            }
        }
        return v1;
    }

    /** @brief Multiply by the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceProductType<X1, X2>>& operator*=(Vector<X1>& v1, X2 const& s2) {
        if constexpr (VectorAccessPolicy<X1>::controlled) {
            v1 = v1 * s2;
        } else {
            for (SizeType i = 0; i != v1.size(); ++i) {
                v1[i] *= s2;
            }
        }
        return v1;
    }

    /** @brief Divide by the operand in place. */
    template<class X1, class X2>
    friend Vector<InplaceQuotientType<X1, X2>>& operator/=(Vector<X1>& v1, X2 const& s2) {
        if constexpr (VectorAccessPolicy<X1>::controlled) {
            v1 = v1 / s2;
        } else {
            for (SizeType i = 0; i != v1.size(); ++i) {
                v1[i] /= s2;
            }
        }
        return v1;
    }

    /** @brief Return the additive zero with the operand characteristics. */
    template<class X>
    friend Vector<X> nul(const Vector<X>& v) { return Vector<X>(v.size(), v.zero_element()); }
    /** @brief Return the unary positive value. */
    template<class X>
    friend Vector<X> pos(const Vector<X>& v) { return +v; }
    /** @brief Return the additive inverse. */
    template<class X>
    friend Vector<NegationType<X>> neg(const Vector<X>& v) { return -v; }
    /** @brief Return the sum of the operands. */
    template<class X1, class X2>
    friend Vector<SumType<X1, X2>> add(const Vector<X1>& v1, const Vector<X2>& v2) { return v1 + v2; }
    /** @brief Return the difference of the operands. */
    template<class X1, class X2>
    friend Vector<DifferenceType<X1, X2>> sub(const Vector<X1>& v1, const Vector<X2>& v2) { return v1 - v2; }
    /** @brief Return the product of the operands. */
    template<class X1, class X2>
    friend Vector<ProductType<Scalar<X1>, X2>> mul(X1 const& s1, const Vector<X2>& v2) { return s1 * v2; }
    /** @brief Return the product of the operands. */
    template<class X1, class X2>
    friend Vector<ProductType<X1, Scalar<X2>>> mul(const Vector<X1>& v1, X2 const& s2) { return v1 * s2; }
    /** @brief Return the quotient of the operands. */
    template<class X1, class X2>
    friend Vector<QuotientType<X1, Scalar<X2>>> div(const Vector<X1>& v1, X2 const& s2) { return v1 / s2; }

    /** @brief Return the scalar product of the operands. */
    template<class X1, class X2>
    friend ArithmeticType<X1, X2> dot(const Vector<X1>& v1, const Vector<X2>& v2) {
        ARIADNE_PRECONDITION(v1.size() == v2.size());
        ArithmeticType<X1, X2> r = v1.zero_element() * v2.zero_element();
        for (SizeType i = 0; i != v1.size(); ++i) {
            r += v1[i] * v2[i];
        }
        return r;
    }

    /** @brief Return the norm. */
    template<class X>
    friend decltype(abs(declval<X>())) norm(const Vector<X>& v) {
        decltype(abs(declval<X>())) r = abs(v.zero_element());
        for (SizeType i = 0; i != v.size(); ++i) {
            r = max(r, abs(v[i]));
        }
        return r;
    }

    /** @brief Return the supremum norm. */
    template<class X>
    friend decltype(mag(declval<X>())) sup_norm(const Vector<X>& v) {
        decltype(mag(declval<X>())) r = mag(v.zero_element());
        for (SizeType i = 0; i != v.size(); ++i) {
            r = max(r, mag(v[i]));
        }
        return r;
    }

    /** @brief Return the Euclidean norm. */
    template<class X>
    friend decltype(sqrt(sqr(declval<X>()))) two_norm(const Vector<X>& v) {
        decltype(sqr(declval<X>())) s = sqr(v.zero_element());
        for (SizeType i = 0; i != v.size(); ++i) {
            s = add(s, sqr(v[i]));
        }
        return sqrt(s);
    }

    /** @brief Test equality of the operands. */
    template<class X1, class X2>
    friend EqualsType<X1, X2> operator==(const Vector<X1>& v1, const Vector<X2>& v2) {
        decltype(v1[0] == v2[0]) r(true);
        for (SizeType i = 0; i != v1.size(); ++i) {
            r = r && (v1[i] == v2[i]);
        }
        return r;
    }

    /** @brief Test inequality of the operands. */
    template<class X1, class X2>
    friend decltype(declval<X1>() != declval<X2>()) operator!=(const Vector<X1>& v1, const Vector<X2>& v2) {
        decltype(v1[0] != v2[0]) r(false);
        for (SizeType i = 0; i != v1.size(); ++i) {
            r = r || (v1[i] != v2[i]);
        }
        return r;
    }

    /** @brief Write the value to the output stream. */
    template<class X>
    friend OutputStream& operator<<(OutputStream& os, const Vector<X>& v) {
        if (v.size() == 0) {
            os << "[";
        }
        for (SizeType i = 0; i != v.size(); ++i) {
            os << (i == 0u ? "[" : ",") << v[i];
        }
        return os << "]";
    }
};

/** @brief Test equality of the operands. */
template<class X1, class X2>
EqualsType<X1, X2> operator==(const Vector<X1>& v1, const Vector<X2>& v2);
/** @brief Test inequality of the operands. */
template<class X1, class X2>
decltype(declval<X1>() != declval<X2>()) operator!=(const Vector<X1>& v1, const Vector<X2>& v2);

#else

/** @brief Return the sum or unary positive value. */
template<AVectorExpression V>
inline const V& operator+(const V& v) { return v; }

template<class V>
struct VectorNegation {
    typedef NegationType<typename V::ScalarType> ScalarType;
    const V& _v;
    /** @brief Construct a \c VectorNegation from v. */
    VectorNegation(const V& v) : _v(v) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _v.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return -_v.zero_element(); }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const { return -_v[i]; }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V>
struct IsVectorExpression<VectorNegation<V>> : True {};

/** @brief Return the difference or additive inverse. */
template<AVectorExpression V>
inline VectorNegation<V> operator-(const V& v) {
    return VectorNegation<V>(v);
}

template<class V1, class V2>
struct VectorSum {
    typedef SumType<typename V1::ScalarType, typename V2::ScalarType> ScalarType;
    const V1& _v1;
    const V2& _v2;
    /** @brief Construct a \c VectorSum from v1, v2. */
    VectorSum(const V1& v1, const V2& v2) : _v1(v1), _v2(v2) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _v1.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _v1.zero_element() + _v2.zero_element(); }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const { return _v1[i] + _v2[i]; }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V1, class V2>
struct IsVectorExpression<VectorSum<V1, V2>> : True {};

/** @brief Return the sum or unary positive value. */
template<AVectorExpression V1, AVectorExpression V2>
inline VectorSum<V1, V2> operator+(const V1& v1, const V2& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    return VectorSum<V1, V2>(v1, v2);
}

template<class V1, class V2>
struct VectorDifference {
    typedef DifferenceType<typename V1::ScalarType, typename V2::ScalarType> ScalarType;
    const V1& _v1;
    const V2& _v2;
    /** @brief Construct a \c VectorDifference from v1, v2. */
    VectorDifference(const V1& v1, const V2& v2) : _v1(v1), _v2(v2) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _v1.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _v1.zero_element() - _v2.zero_element(); }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const { return _v1[i] - _v2[i]; }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V1, class V2>
struct IsVectorExpression<VectorDifference<V1, V2>> : True {};

/** @brief Return the difference or additive inverse. */
template<AVectorExpression V1, AVectorExpression V2>
inline VectorDifference<V1, V2> operator-(const V1& v1, const V2& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    return VectorDifference<V1, V2>(v1, v2);
}

template<class V1, class X2>
struct VectorScalarProduct {
    typedef ProductType<typename V1::ScalarType, X2> ScalarType;
    const V1& _v1;
    const X2& _x2;
    /** @brief Construct a \c VectorScalarProduct from v1, x2. */
    VectorScalarProduct(const V1& v1, const X2& x2) : _v1(v1), _x2(x2) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _v1.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _v1.zero_element() * _x2; }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const { return _v1[i] * _x2; }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V1, class X2>
struct IsVectorExpression<VectorScalarProduct<V1, X2>> : True {};

/** @brief Return the product. */
template<AScalar X1, AVectorExpression V2>
inline VectorScalarProduct<V2, X1> operator*(const X1& x1, const V2& v2) {
    return VectorScalarProduct<V2, X1>(v2, x1);
}

/** @brief Return the product. */
template<AVectorExpression V1, AScalar X2>
inline VectorScalarProduct<V1, X2> operator*(const V1& v1, const X2& x2) {
    return VectorScalarProduct<V1, X2>(v1, x2);
}

template<class V1, class X2>
struct VectorScalarQuotient {
    typedef QuotientType<typename V1::ScalarType, X2> ScalarType;
    const V1& _v1;
    const X2& _x2;
    /** @brief Construct a \c VectorScalarQuotient from v1, x2. */
    VectorScalarQuotient(const V1& v1, const X2& x2) : _v1(v1), _x2(x2) {}
    /** @brief Return the number of elements. */
    SizeType size() const { return _v1.size(); }
    /** @brief Return a zero with the element characteristics. */
    ScalarType zero_element() const { return _v1.zero_element() / _x2; }
    /** @brief Return the selected element or component. */
    ScalarType operator[](SizeType i) const { return _v1[i] / _x2; }
};
/** @brief Compile-time predicate testing whether a type is vector expression. */
template<class V1, class X2>
struct IsVectorExpression<VectorScalarQuotient<V1, X2>> : True {};

/** @brief Return the quotient. */
template<AVectorExpression V1, AScalar X2 >> inline VectorScalarQuotient<V1, X2> operator/(const V1& v1, const X2& x2) {
    return VectorScalarQuotient<V1, X2>(v1, x2);
}

template<class V>
using ScalarType = typename V::ScalarType;

#endif

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const Vector<X>& v1, const Vector<X>& v2) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        ARIADNE_PRECONDITION(v1.element_characteristics() == v2.element_characteristics());
        ARIADNE_PRECONDITION(v2.size() <= std::numeric_limits<SizeType>::max() - v1.size());
        Vector<X> result(v1.size() + v2.size(), v1.zero_element());
        for (SizeType i = 0u; i != v1.size(); ++i) {
            result.set(i, v1[i]);
        }
        for (SizeType i = 0u; i != v2.size(); ++i) {
            result.set(v1.size() + i, v2[i]);
        }
        return result;
    } else {
        Array<X> ra(v1.size() + v2.size(), Uninitialised());
        X* rp = ra.begin();
        for (const X* vp = v1.array().begin(); vp != v1.array().end(); ++rp, ++vp) {
            new (rp) X(*vp);
        }
        for (const X* vp = v2.array().begin(); vp != v2.array().end(); ++rp, ++vp) {
            new (rp) X(*vp);
        }
        return Vector<X>(std::move(ra));
    }
}

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const Vector<X>& v1, const Vector<X>& v2, const Vector<X>& v3) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        return join(join(v1, v2), v3);
    } else {
        Vector<X> r(v1.size() + v2.size() + v3.size(), v1.zero_element());
        for (SizeType i = 0; i != v1.size(); ++i) {
            r[i] = v1[i];
        }
        for (SizeType i = 0; i != v2.size(); ++i) {
            r[v1.size() + i] = v2[i];
        }
        for (SizeType i = 0; i != v3.size(); ++i) {
            r[v1.size() + v2.size() + i] = v3[i];
        }
        return r;
    }
}

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const Vector<X>& v1, const typename Vector<X>::ScalarType& x2, const Vector<X>& v3) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        return join(join(v1, x2), v3);
    } else {
        Vector<X> r(v1.size() + 1u + v3.size(), v1.zero_element());
        for (SizeType i = 0; i != v1.size(); ++i) {
            r[i] = v1[i];
        }
        r[v1.size()] = x2;
        for (SizeType i = 0; i != v3.size(); ++i) {
            r[v1.size() + 1u + i] = v3[i];
        }
        return r;
    }
}

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const typename Vector<X>::ScalarType& x1, const Vector<X>& v2) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        return join(Vector<X>(1u, x1), v2);
    } else {
        Vector<X> r(1u + v2.size(), v2.zero_element());
        r[0u] = x1;
        for (SizeType i = 0; i != v2.size(); ++i) {
            r[1u + i] = v2[i];
        }
        return r;
    }
}

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const Vector<X>& v1, const typename Vector<X>::ScalarType& x2) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        return join(v1, Vector<X>(1u, x2));
    } else {
        Vector<X> r(v1.size() + 1u, v1.zero_element());
        for (SizeType i = 0; i != v1.size(); ++i) {
            r[i] = v1[i];
        }
        r[v1.size()] = x2;
        return r;
    }
}

// template<AScalar X>
// Vector<X> join(const X& x1, const X& x2)
//{
//     Vector<X> r(2u);
//     r[0u]=x1;
//     r[1u]=x2;
//     return r;
// }

/** @brief Join the operands in their natural order. */
template<class X>
Vector<X> join(const Vector<X>& v1, const Vector<X>& v2, const typename Vector<X>::ScalarType& x3) {
    if constexpr (VectorAccessPolicy<X>::controlled) {
        return join(join(v1, v2), x3);
    } else {
        Vector<X> r(v1.size() + v2.size() + 1u, v1.zero_element());
        for (SizeType i = 0; i != v1.size(); ++i) {
            r[i] = v1[i];
        }
        for (SizeType i = 0; i != v2.size(); ++i) {
            r[v1.size() + i] = v2[i];
        }
        r[v1.size() + v2.size()] = x3;
        return r;
    }
}

/** @brief Return a uniform upper bound on the model error. */
template<class X>
inline decltype(error(declval<X>())) sup_error(const Vector<X>& v) {
    decltype(error(declval<X>())) r = error(v.zero_element());
    for (SizeType i = 0; i != v.size(); ++i) {
        r = max(r, error(v[i]));
    }
    return r;
}

/** @brief Return the error bound. */
template<class X>
inline decltype(error(declval<X>())) error(const Vector<X>& v) {
    return sup_error(v);
}

/** @brief Return the common refinement of the enclosures. */
template<class X>
inline Vector<decltype(refinement(declval<X>(), declval<X>()))> refinement(const Vector<X>& v1, const Vector<X>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    Vector<X> r(v1.size(), v1.zero_element());
    for (SizeType i = 0; i != v1.size(); ++i) {
        r[i] = refinement(v1[i], v2[i]);
    }
    return r;
}

/** @brief Test whether the first enclosure is contained in the second. */
template<class X>
inline decltype(refines(declval<X>(), declval<X>())) refines(const Vector<X>& v1, const Vector<X>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    for (SizeType i = 0; i != v1.size(); ++i) {
        if (!refines(v1[i], v2[i])) {
            return false;
        }
    }
    return true;
}

/** @brief Test whether the enclosure contains the supplied value. */
template<class VX, class EX>
inline decltype(models(declval<VX>(), declval<EX>())) models(const Vector<VX>& v1, const Vector<EX>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    for (SizeType i = 0; i != v1.size(); ++i) {
        if (!models(v1[i], v2[i])) {
            return false;
        }
    }
    return true;
}

/** @brief Test whether the representation matches the supplied value. */
template<class VX, class EX>
inline decltype(represents(declval<VX>(), declval<EX>())) represents(const Vector<VX>& v1, const Vector<EX>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    for (SizeType i = 0; i != v1.size(); ++i) {
        if (!represents(v1[i], v2[i])) {
            return false;
        }
    }
    return true;
}

/** @brief Test whether the enclosures cannot represent a common value. */
template<class X1, class X2>
inline decltype(inconsistent(declval<X1>(), declval<X2>())) inconsistent(const Vector<X1>& v1, const Vector<X2>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    for (SizeType i = 0; i != v1.size(); ++i) {
        if (inconsistent(v1[i], v2[i])) {
            return true;
        }
    }
    return false;
}

/** @brief Test whether the enclosures admit a common value. */
template<class X1, class X2>
inline decltype(consistent(declval<X1>(), declval<X2>())) consistent(const Vector<X1>& v1, const Vector<X2>& v2) {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    for (SizeType i = 0; i != v1.size(); ++i) {
        if (!consistent(v1[i], v2[i])) {
            return false;
        }
    }
    return true;
}

/** @brief Construct a vector by evaluating the generator at each index. */
template<class G>
decltype(auto) generate_vector(SizeType n, const G& g) {
    typedef ResultOf<G(SizeType)> R;
    return Vector<R>(n, g);
}

/** @brief Apply the supplied operation independently to corresponding elements. */
template<class F, class X>
auto elementwise(const F& f, const Vector<X>& v) -> Vector<ResultOf<F(X)>> {
    typedef ResultOf<F(X)> R;
    return Vector<R>(v.size(), [&](SizeType i) { return f(v[i]); }, f(v.zero_element()));
}

/** @brief Apply the supplied operation independently to corresponding elements. */
template<class F, class X1, class X2>
auto elementwise(const F& f, const Vector<X1>& v1, const Vector<X2>& v2) -> Vector<ResultOf<F(X1, X2)>> {
    ARIADNE_PRECONDITION(v1.size() == v2.size());
    typedef ResultOf<F(X1, X2)> R;
    return Vector<R>(v1.size(), [&](SizeType i) { return f(v1[i], v2[i]); });
}

template<class X>
using MidpointType = RemoveConst<decltype(midpoint(declval<X>()))>;

/** @brief Return the midpoint. */
template<class X>
inline Vector<MidpointType<X>> midpoint(const Vector<X>& v) {
    Vector<MidpointType<X>> r(v.size(), midpoint(v.zero_element()));
    for (SizeType i = 0; i != v.size(); ++i) {
        r[i] = midpoint(v[i]);
    }
    return r;
}

template<class X>
using SingletonType = decltype(cast_singleton(declval<X>()));

template<class X, class PR>
using ConcreteSingletonType = decltype(cast_singleton(declval<X>(), declval<PR>()));

/** @brief Convert to the singleton representation. */
template<class X>
inline decltype(auto) cast_singleton(const Vector<X>& v) {
    return elementwise([&](const X& x) { return cast_singleton(x); }, v);
}

template<class X>
using BoundsType = decltype(make_bounds(declval<X>()));

/** @brief Construct bounds from the supplied arguments. */
template<class X>
inline Vector<BoundsType<X>> make_bounds(const Vector<X>& v) {
    Vector<BoundsType<X>> r(v.size(), make_bounds(v.zero_element()));
    for (SizeType i = 0; i != v.size(); ++i) {
        r[i] = make_bounds(v[i]);
    }
    return r;
}

template<class X>
using ExactType = RemoveConst<RemoveReference<decltype(cast_exact(declval<X>()))>>;

/** @brief Convert to the exact representation. */
template<class X>
inline Vector<ExactType<X>> cast_exact(const Vector<X>& v) {
    Vector<ExactType<X>> r(v.size(), cast_exact(v.zero_element()));
    for (SizeType i = 0; i != v.size(); ++i) {
        r[i] = cast_exact(v[i]);
    }
    return r;
}

template<class X>
template<class... PRS>
    requires Constructible<X, ExactDouble, PRS...> and (not Constructible<X, Real, PRS...>)
Vector<X>::Vector(const InitializerList<ExactDouble>& lst, PRS... prs)
    : _ary(Array<ExactDouble>(lst), prs...) {
    this->_validate_components();
}

template<class X>
template<class... PRS>
    requires Constructible<X, Real, PRS...>
Vector<X>::Vector(const InitializerList<Real>& lst, PRS... prs)
    : _ary(Array<Real>(lst), prs...) {
    this->_validate_components();
}

template<class X>
template<class... PRS>
    requires Constructible<X, ExactDouble, ExactDouble, PRS...>
Vector<X>::Vector(const InitializerList<Pair<ExactDouble, ExactDouble>>& lst, PRS... prs)
    : _ary(lst.size(), X(prs...)) {
    SizeType i = 0;
    for (auto iter = lst.begin(); iter != lst.end(); ++iter) {
        if constexpr (controlled) {
            this->set(i, X(iter->first, iter->second, prs...));
        } else {
            _ary[i] = X(iter->first, iter->second, prs...);
        }
        ++i;
    }
}

template<class X>
template<class... PRS>
    requires Constructible<X, Dbl, PRS...>
Vector<X>::Vector(const InitializerList<Dbl>& lst, PRS... prs)
    : _ary(Array<Dbl>(lst), prs...) {
    this->_validate_components();
}

} // namespace Ariadne

#include "numeric/float.decl.hpp"
namespace Ariadne {
// template<class T> concept HasMemberCharacteristics = requires (T const& t) { t.characteristics(); };

/** @brief Return the characteristics required to construct compatible values. */
inline decltype(auto) characteristics(const Rational&) { return Tuple<>(); }
/** @brief Return the characteristics required to construct compatible values. */
template<class PR>
decltype(auto) characteristics(const Float<PR>& x) { return x.precision(); }
/** @brief Return the characteristics required to construct compatible values. */
template<class FLT>
decltype(auto) characteristics(const Rounded<FLT>& x) { return x.precision(); }
/** @brief Return the characteristics required to construct compatible values. */
template<class X>
    requires HasCharacteristics<X>
decltype(auto) characteristics(const Covector<X>& x) {
    return std::make_pair(x.size(), characteristics(x.zero_element()));
}
/** @brief Return the characteristics required to construct compatible values. */
template<class X>
    requires(!HasCharacteristics<X>)
decltype(auto) characteristics(const Covector<X>& x) {
    return std::make_pair(x.size(), Tuple<>());
}
} // namespace Ariadne

#endif
